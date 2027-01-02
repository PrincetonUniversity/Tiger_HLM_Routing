#include "time.hpp"
#include <ctime>
#include <stdexcept>
#include <string>

static constexpr char inputFormat[] = "%Y-%m-%d %H:%M:%S";

std::tm parseTime(const std::string& datetime) {
    std::tm tm = {};
    strptime(datetime.c_str(), inputFormat, &tm);
    tm.tm_isdst = -1;
    return tm;
}

std::string formatTime(const std::tm& tm) {
    char buffer[30];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H_%M_%S", &tm);
    return std::string(buffer);
}

std::string addTimeDelta(const std::string& start, const std::string& calendar, int deltaMinutes) {
    std::tm tm = {};

    if (calendar == "julian") {
        tm = parseTime(start);
        std::time_t t = timegm(&tm);  // use UTC-safe conversion
        t += deltaMinutes * 60;
        tm = *std::gmtime(&t);
    } else if (calendar == "no_leap") {
        static const int monthDays[12] = { 31,28,31,30,31,30,31,31,30,31,30,31 };
        constexpr int minutesPerDay = 24 * 60;
        constexpr int minutesPerYear = 365 * minutesPerDay;
        const char* end = strptime(start.c_str(), inputFormat, &tm);
        int year = tm.tm_year + 1900;
        if (!end || *end || year < 1 || year > 9999 || tm.tm_sec >= 60 ||
            tm.tm_mon < 0 || tm.tm_mon >= 12 || tm.tm_mday < 1 || tm.tm_mday > monthDays[tm.tm_mon]) {
            throw std::invalid_argument("Invalid no_leap start date: " + start);
        }

        // tm_yday can include February 29 even when the simulation calendar does not.
        int day = tm.tm_mday - 1;
        for (int month = 0; month < tm.tm_mon; ++month) {
            day += monthDays[month];
        }
        const long long totalMinutes = static_cast<long long>(deltaMinutes)
                                     + day * minutesPerDay + tm.tm_hour * 60 + tm.tm_min;
        year += totalMinutes / minutesPerYear;
        int minuteOfYear = totalMinutes % minutesPerYear;
        if (minuteOfYear < 0) {
            minuteOfYear += minutesPerYear;
            --year;
        }

        // NetCDF time units and chunk filenames require a four-digit year.
        if (year < 1 || year > 9999) {
            throw std::invalid_argument("no_leap output year outside 0001-9999: " + std::to_string(year));
        }
        tm.tm_year = year - 1900;
        tm.tm_hour = (minuteOfYear % minutesPerDay) / 60;
        tm.tm_min = minuteOfYear % 60;

        int month = 0;
        day = minuteOfYear / minutesPerDay;
        while (day >= monthDays[month]) {
            day -= monthDays[month];
            month++;
        }
        tm.tm_mon = month;
        tm.tm_mday = day + 1;
    } else {
        return "Invalid calendar type!";
    }

    std::string stamp = formatTime(tm);
    // strftime's %Y can omit leading zeros for years before 1000.
    if (calendar == "no_leap" && stamp.size() < 19) {
        stamp.insert(0, 19 - stamp.size(), '0');
    }
    return stamp;
}
