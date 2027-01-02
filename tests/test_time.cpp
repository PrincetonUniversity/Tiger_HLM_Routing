// Run from the repository root:
// c++ -std=c++17 tests/test_time.cpp src/utils/time.cpp -o test_time && ./test_time
#include "../src/utils/time.hpp"
#include <iostream>
#include <stdexcept>

int main() {
    constexpr int year = 365 * 24 * 60;
    const struct {
        const char* start;
        const char* calendar;
        int minutes;
        const char* expected;
    } cases[] = {
        // Chunk names must remain distinct even a whole model year apart.
        {"2018-12-31 21:00:00", "no_leap", 180, "2019-01-01_00_00_00"},
        {"2018-12-31 21:00:00", "no_leap", year, "2019-12-31_21_00_00"},
        {"2018-12-31 21:00:00", "no_leap", 2 * year + 180, "2021-01-01_00_00_00"},
        {"2020-03-01 12:00:00", "no_leap", 0, "2020-03-01_12_00_00"},
        {"2020-02-28 23:59:00", "no_leap", 1, "2020-03-01_00_00_00"},
        {"2020-02-28 23:59:00", "julian", 1, "2020-02-29_00_00_00"},
        {"2020-04-30 23:45:12", "no_leap", 30, "2020-05-01_00_15_12"},
        {"2021-01-01 00:00:00", "no_leap", -1, "2020-12-31_23_59_00"},
        {"0001-01-01 00:00:00", "no_leap", 0, "0001-01-01_00_00_00"},
        {"1000-01-01 00:00:00", "no_leap", -1, "0999-12-31_23_59_00"},
        {"9999-12-31 23:30:15", "no_leap", 29, "9999-12-31_23_59_15"},
    };

    int failures = 0;
    for (const auto& test : cases) {
        const auto actual = addTimeDelta(test.start, test.calendar, test.minutes);
        if (actual != test.expected) {
            std::cerr << test.calendar << " " << test.start << " + " << test.minutes
                      << " min: expected " << test.expected << ", got " << actual << '\n';
            ++failures;
        }
    }
    const struct {
        const char* start;
        int minutes;
    } invalid[] = {
        {"2020-02-29 00:00:00", 0},
        {"2020-02-28 24:00:12", 0},
        {"2016-12-31 23:59:60", 0},
        {"0000-01-01 00:00:00", year},
        {"0001-01-01 00:00:00", -1},
        {"9999-12-31 23:30:15", 30},
        {"10000-01-01 00:00:00", -1},
    };
    for (const auto& test : invalid) {
        try {
            addTimeDelta(test.start, "no_leap", test.minutes);
            std::cerr << "no_leap accepted " << test.start << " + " << test.minutes << " min\n";
            ++failures;
        } catch (const std::invalid_argument&) {
            // Expected rejection before writing any files for this chunk.
        }
    }
    return failures != 0;
}
