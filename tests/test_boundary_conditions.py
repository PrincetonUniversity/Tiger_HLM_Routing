"""Run with python3 tests/test_boundary_conditions.py after make.

Requires ncgen and ncdump. Set TEST_MPI=1 to run with two MPI ranks.
"""
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
MPI = os.getenv("TEST_MPI") == "1"


def forcing(path, name, links, resolution, values):
    count = len(values) // len(links)
    times = [i * resolution for i in range(count)]
    cdl = f"""netcdf input {{
dimensions: LinkID = {len(links)}; Time = {count};
variables: int LinkID(LinkID); int Time(Time); float {name}(LinkID, Time);
data:
    LinkID = {', '.join(map(str, links))};
    Time = {', '.join(map(str, times))};
    {name} = {', '.join(map(str, values))};
}}"""
    subprocess.run(["ncgen", "-o", path], input=cdl, text=True, check=True)


class BoundaryConditions(unittest.TestCase):
    def simulate(self, values, resolution, *, dt=1, runoff=15, chunk=0, traversal="counter",
                 rk4_level=0, link=108, upstream=1, enabled=True, duration=60, output=None,
                 linear=False):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "input").mkdir()
            link_params = "3600000;1200;0;0.5" if linear else "150000;1100;0.3;0.4"
            (root / "params.csv").write_text(
                "index,node,level,parents,params\n"
                "0,104,0,,250000;1200;0.2;0.5\n"
                f"1,108,1,0,{link_params}\n"
                "2,112,2,1,180000;1080;0.28;0.55\n"
                "3,116,3,2,220000;1500;0.35;0.65\n")
            n = duration // runoff
            rain = [factor * (2 + i) for factor in (upstream, 2, 3, 4) for i in range(n)]
            if linear:
                rain = [0] * len(rain)
            forcing(root / "input/runoff.nc", "ro", [104, 108, 112, 116], runoff, rain)
            forcing(root / "bc.nc", "bc", [link], resolution, values)
            (root / "config.yaml").write_text(f"""time:
  start_date: 2019-01-01 00:00:00
  calendar: julian
solver:
  rk4_level: {rk4_level}
  traversal: {traversal}
  dt: {dt}
  rtol: {'1E-10' if linear else '1E-4'}
  atol: {'1E-10' if linear else '1E-6'}
parameters:
  filename: params.csv
initial_conditions:
  flag: 0
  initial_value: 1
boundary_conditions:
  flag: {int(enabled)}
  filename: bc.nc
  varname: bc
  id_varname: LinkID
  resolution: {resolution}
runoff:
  folder: input
  varname: ro
  id_varname: LinkID
  resolution: {runoff}
  chunk_size: {chunk}
output:
  flag: 1
  level: 1
  resolution: {output or max(dt, 1)}
  series_filepath: q
  snapshot_filepath: snap
  max_output: 1
  max_output_filepath: peak
""")
            command = [ROOT / "bin/routing", "config.yaml"]
            if MPI:
                subprocess.run(["python3", ROOT / "tools/partition.py", "build",
                                "params.csv", "2", "table.part"], cwd=root,
                               stdout=subprocess.DEVNULL, check=True)
                with (root / "config.yaml").open("a") as config:
                    config.write("mpi:\n  partition_file: table.part\n")
                command = ["mpiexec", "-n", "2"] + command
            result = subprocess.run(command, cwd=root, text=True,
                                    capture_output=True, timeout=30)
            if enabled and resolution <= 0:
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("boundary_conditions.resolution", result.stderr)
                return
            self.assertEqual(result.returncode, 0, result.stderr)
            outputs = {}
            for prefix in ("q", "snap", "peak"):
                paths = sorted(root.glob(f"{prefix}_*.nc"))
                chunks = (n + chunk - 1) // chunk if chunk else 1
                self.assertEqual(len(paths), chunks * (2 if MPI else 1))
                # Nine significant digits round-trip every stored float.
                outputs[prefix] = [subprocess.check_output(["ncdump", "-p", "9", f]) for f in paths]
            return outputs

    def test_step_change(self):
        coarse = self.simulate([1, 10, 10, 10], 15)
        expanded = self.simulate([1] * 15 + [10] * 45, 1)
        flat = self.simulate([1] * 4, 15)
        self.assertTrue(coarse["q"] != flat["q"], "The step change had no effect on discharge")
        self.assertEqual(coarse, expanded)

    def test_headwater_inflow(self):
        for traversal in ("level", "counter"):
            with self.subTest(traversal=traversal):
                options = dict(link=104, traversal=traversal, chunk=1)
                flat = self.simulate([1] * 4, 15, **options)
                coarse = self.simulate([1, 10, 10, 10], 15, **options)
                fine = self.simulate([1] * 15 + [10] * 45, 1, **options)
                self.assertNotEqual(coarse["q"], flat["q"])
                self.assertEqual(coarse, fine)

    def test_chunk_phase_and_short_record(self):
        # Ten-minute chunks start inside 15-minute intervals. After minute 45
        # the boundary must remain zero even though link 108 has a parent.
        for dt in (0.5, 1, 2):
            with self.subTest(dt=dt):
                options = dict(dt=dt, runoff=10, chunk=1, traversal="level", rk4_level=1)
                coarse = self.simulate([1, 6, 3], 15, **options)
                expanded = self.simulate([1] * 15 + [6] * 15 + [3] * 15 + [0] * 15, 1, **options)
                self.assertEqual(coarse, expanded)
                # Independently locate the change in the second ten-minute chunk.
                flat = self.simulate([1], 60, **options)
                ranks = 2 if MPI else 1
                self.assertEqual(coarse["q"][:ranks], flat["q"][:ranks])
                self.assertNotEqual(coarse["q"][ranks:2*ranks], flat["q"][ranks:2*ranks])

    def test_parent_override(self):
        usual = self.simulate([2], 60)
        changed = self.simulate([2], 60, upstream=10)
        self.assertNotEqual(usual["snap"], changed["snap"])  # Includes the parent.
        self.assertEqual(usual["q"], changed["q"])          # Starts at level 1.

    def test_decimal_step(self):
        # At step 90 the inflow changes from 1 to 11. Multiplying by 0.7
        # in binary floating point gives 62.99999999999999 instead of 63.
        values = [1] * 9 + [11] * 3
        options = dict(dt=0.7, runoff=7, output=7, duration=84, linear=True)
        result = self.simulate(values, 7, **options)
        # After the change, dQ/dt = (11 - Q) / 40 with Q(63) = 1.
        expected = 11 - 10 * math.exp(-(84 - 63) / 40)
        split = self.simulate(values, 7, chunk=1, **options)
        self.assertAlmostEqual(self.final_discharge(result), expected, delta=1e-6)
        self.assertEqual(self.final_discharge(result), self.final_discharge(split))

    def final_discharge(self, result):
        for dump in reversed(result["snap"]):
            data = dump.decode().split("data:")[1]
            ids = [int(value) for value in re.search(r"LinkID\s*=\s*([^;]+);", data).group(1).split(",")]
            if 108 in ids:
                values = re.search(r"snapshot\s*=\s*([^;]+);", data).group(1).split(",")
                return float(values[ids.index(108)])
        self.fail("Missing snapshot for link 108")

    def test_resolution(self):
        for value in (-1, 0):
            self.simulate([2], value)
        self.assertEqual(self.simulate([2], 0, enabled=False), self.simulate([2], 60, link=999))


if __name__ == "__main__":
    unittest.main()
