"""After building, run python3 tests/test_chunks.py [--mpi] with netCDF4, numpy and PyYAML."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import subprocess
import sys
import tempfile

from netCDF4 import Dataset
import numpy as np
import yaml


ROOT = Path(__file__).resolve().parents[1]
START = datetime(2021, 1, 1)
IDS = [104, 108, 112, 116]
PARAMS = ["250000;1200;0.2;0.5", "150000;1100;0.3;0.4",
          "180000;1080;0.28;0.55", "220000;1500;0.35;0.65"]


def run(folder, lengths=(12,), *, chunk=0, dt=1, minutes=1, level=False,
        ranks=1, start=0, restart=None, linear=False, invalid=False, output=None):
    period = minutes if output is None else output
    folder.mkdir()
    (folder / "input").mkdir()
    params = ["3600000;1200;0;0.5"] * 4 if linear else PARAMS
    with (folder / "params.csv").open("w") as table:
        print("index,node,level,parents,params", file=table)
        for i, link in enumerate(IDS):
            print(i, link, i, i - 1 if i else "", params[i], sep=",", file=table)

    offset = start
    for i, length in enumerate(lengths):
        with Dataset(folder / f"input/{i:03}.nc", "w") as nc:
            nc.createDimension("LinkID", len(IDS))
            nc.createDimension("Time", length)
            nc.createVariable("LinkID", "i4", ("LinkID",))[:] = IDS
            rain = 2 + np.arange(offset, offset + length) % 13
            ro = nc.createVariable("ro", "f4", ("LinkID", "Time"))
            ro[:] = np.arange(1, 5)[:, None] * rain
            offset += length

    cfg = yaml.safe_load((ROOT / "data/config.yaml").read_text())
    cfg["parameters"]["filename"] = "params.csv"
    origin = START + timedelta(minutes=start * minutes)
    cfg["time"].update(start_date=str(origin), calendar="julian")
    cfg["solver"].update(dt=dt, traversal="level" if level else "counter")
    cfg["runoff"].update(folder="input", resolution=minutes, chunk_size=chunk)
    cfg["output"].update(resolution=period, series_filepath="q", max_output_filepath="max",
                         snapshot_filepath="snap", max_output=1)
    if restart:
        cfg["initial_conditions"].update(flag=1, filename=str(restart), varname="snapshot",
                                         id_varname="LinkID")
    cmd = [ROOT / "bin/routing", "config.yaml"]
    if ranks > 1:
        cfg["mpi"] = {"partition_file": "table.part"}
        subprocess.run([sys.executable, ROOT / "tools/partition.py", "build", "params.csv",
                        str(ranks), "table.part"], cwd=folder, check=True)
        cmd = ["mpirun", "-n", str(ranks), *cmd]
    (folder / "config.yaml").write_text(yaml.safe_dump(cfg))
    p = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=60)
    if invalid:
        assert p.returncode and "solver.dt" in p.stdout, p.stdout
        return
    assert p.returncode == 0 and "NetCDF error" not in p.stdout, p.stdout

    def read(prefix):
        values = {}
        for path in sorted(folder.glob(prefix + "_*.nc")):
            with Dataset(path) as nc:
                for j, link in enumerate(nc["LinkID"][:]):
                    if prefix == "q":
                        t = nc["time"]
                        stamp = datetime.fromisoformat(t.units.split("since ")[1])
                        times = (stamp - origin).total_seconds() / 60 + t[:]
                        row = values.setdefault(int(link), [])
                        assert len(t) > 0
                        np.testing.assert_array_equal(times, (len(row) + np.arange(len(t))) * period)
                        row.extend(nc["outputs"][:, j])
                    else:
                        values.setdefault(int(link), []).append(nc["snapshot"][j])
        assert sorted(values) == (IDS[1:] if prefix == "q" else IDS)
        rows = np.array([values[k] for k in sorted(values)])
        assert np.isfinite(rows).all()
        return rows

    q, maxima, snap = map(read, ["q", "max", "snap"])
    assert q.shape[1] == (sum(lengths) * minutes + period - 1) // period
    chunks = sum((n + chunk - 1) // chunk for n in lengths) if chunk else len(lengths)
    assert maxima.shape[1] == snap.shape[1] == chunks
    return q, maxima.max(axis=1), snap[:, -1]


def check(root, mpi):
    whole = run(root / "whole")
    split = run(root / "minute", chunk=1)
    print("Last Q108 (whole, minute)", whole[0][0, -1], split[0][0, -1])
    print("Final snapshot Q108", whole[2][1], split[2][1])
    for a, b in zip(whole, split):
        np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(whole[0].max(axis=1), whole[1][1:])

    # For lambda=0, dq/dt = (inflow - q)/40. Every parent starts at 1.
    # One interval has one start sample and a separate evolved snapshot.
    q, peak, end = run(root / "single", (1,), linear=True)
    np.testing.assert_array_equal(q, np.ones((3, 1)))
    np.testing.assert_array_equal(peak, np.ones(4))
    expected = 1 + (np.array([2, 5, 7, 9]) - 1) * (1 - np.exp(-1 / 40))
    np.testing.assert_allclose(end, expected, rtol=1e-7)
    next_q, _, _ = run(root / "jump", (2,), linear=True)
    np.testing.assert_array_equal(next_q[:, 1], end[1:])

    for dt, minutes in [(0.5, 1), (2.5, 5), (2, 6)]:
        a = run(root / f"whole{dt}", dt=dt, minutes=minutes)
        b = run(root / f"split{dt}", (3, 1, 8), chunk=2, dt=dt, minutes=minutes, level=True)
        for x, y in zip(a, b):
            np.testing.assert_array_equal(x, y)
    # Some chunks need a non-zero first sample offset, others have no sample.
    for dt, minutes, output in [(1, 10, 15), (0.7, 14, 21)]:
        cfg = dict(dt=dt, minutes=minutes, output=output)
        a = run(root / f"phase{dt}", (6,), **cfg)
        b = run(root / f"phase-split{dt}", (1, 5), chunk=1, **cfg)
        for x, y in zip(a, b):
            np.testing.assert_array_equal(x, y)
    run(root / "invalid", dt=2, minutes=5, invalid=True)
    run(root / "zero", dt=0, invalid=True)

    # The filename identifies the chunk start. Its snapshot belongs to the end.
    first = run(root / "first", (5,), ranks=2 if mpi else 1)
    path = root / "first/snap_2021-01-01_00_00_00.nc"
    last = run(root / "last", (7,), start=5, restart=path)
    np.testing.assert_array_equal(first[2][1:], last[0][:, 0])
    np.testing.assert_allclose(last[0], whole[0][:, 5:], rtol=2e-7)
    np.testing.assert_allclose(last[2], whole[2], rtol=2e-7)
    if mpi:
        distributed = run(root / "mpi", (5, 7), chunk=3, ranks=2)
        # One reach per rank forces direct sends. The third file grows the first buffer.
        growing = run(root / "growing", (2, 3, 7), ranks=4)
        for actual in (distributed, growing):
            for x, y in zip(whole, actual):
                np.testing.assert_array_equal(x, y)
    print("Chunk, file, peak, solver step and restart checks passed", "(including MPI)" if mpi else "")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mpi", action="store_true", help="also run on two and four ranks and restart on one")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp), args.mpi)
