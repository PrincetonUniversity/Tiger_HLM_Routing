// Run from the repository root:
// c++ -std=c++17 tests/test_time_netcdf.cpp src/utils/time.cpp src/I_O/output_series.cpp -lnetcdf -o test_time_netcdf && ./test_time_netcdf
#include "../src/I_O/output_series.hpp"
#include "../src/utils/time.hpp"
#include <cstdio>
#include <cstdlib>
#include <unistd.h>

static bool matches(int file, int time, const char* name, const std::string& expected) {
    size_t length;
    if (nc_inq_attlen(file, time, name, &length) != NC_NOERR) return false;
    std::string value(length, '\0');
    if (nc_get_att_text(file, time, name, value.data()) != NC_NOERR) return false;
    if (value == expected) return true;
    std::cerr << "time:" << name << " expected " << expected << ", got " << value << '\n';
    return false;
}

static bool checkTime(const std::string& calendar, const char* expected, const char* units) {
    const auto start = addTimeDelta("2020-02-28 23:59:17", calendar, 1);
    char path[] = "test_time_XXXXXX";
    int fd = mkstemp(path);
    if (fd == -1) return false;
    close(fd);

    const float flow = 1.0f;
    const int minute = 0, link = 1;
    write_timeseries_netcdf(path, &flow, &minute, &link, 1, 1, calendar, start);
    int file, time;
    bool ok = nc_open(path, NC_NOWRITE, &file) == NC_NOERR;
    if (ok) {
        ok = nc_inq_varid(file, "time", &time) == NC_NOERR &&
             matches(file, time, "calendar", expected) && matches(file, time, "units", units);
        nc_close(file);
    }
    std::remove(path);
    return ok;
}

int main() {
    if (!checkTime("no_leap", "noleap", "minutes since 2020-03-01 00:00:17")) return 1;
    if (!checkTime("julian", "julian", "minutes since 2020-02-29 00:00:17")) return 1;
    return 0;
}
