#include "time.hpp"
#include <ctime>
#include <stdexcept>
#include <string>

std::tm parseTime(const std::string& datetime) {
    std::tm tm = {};
    strptime(datetime.c_str(), "%Y-%m-%d %H:%M:%S", &tm);
    tm.tm_isdst = -1;
    return tm;
}

std::string formatTime(const std::tm& tm) {
    char buffer[30];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H_%M_%S", &tm);
    return std::string(buffer);
}

std::string addTimeDelta(const std::string& start, const std::string& calendar, int deltaMinutes) {
    std::tm tm = parseTime(start);

    if (calendar == "julian") {
        std::time_t t = timegm(&tm);  // use UTC-safe conversion
        t += deltaMinutes * 60;
        tm = *std::gmtime(&t);
    } else if (calendar == "no_leap") {
        // Simple no-leap workaround (single-year)
        int minutesPerDay = 1440;
        int totalMinutes = tm.tm_yday * minutesPerDay + tm.tm_hour * 60 + tm.tm_min + deltaMinutes;

        static const int monthDays[12] = { 31,28,31,30,31,30,31,31,30,31,30,31 };

        int newDayOfYear = totalMinutes / minutesPerDay % 365;
        int newMinuteOfDay = totalMinutes % minutesPerDay;

        tm.tm_hour = newMinuteOfDay / 60;
        tm.tm_min = newMinuteOfDay % 60;
        tm.tm_sec = 0;

        int month = 0;
        int day = newDayOfYear;
        while (day >= monthDays[month]) {
            day -= monthDays[month];
            month++;
        }
        tm.tm_mon = month;
        tm.tm_mday = day + 1;
    } else {
        return "Invalid calendar type!";
    }

    return formatTime(tm);
}

namespace {
// Days before each month in a 365-day year
constexpr int DAYS_BEFORE_MONTH[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334};
}

long long calendarMinutes(const std::string& datetime, const std::string& calendar) {
    const std::string full = datetime.size() == 10 ? datetime + " 00:00:00" : datetime;
    std::tm tm = {};
    const char* end = strptime(full.c_str(), "%Y-%m-%d %H:%M:%S", &tm);
    if (end == nullptr || *end != '\0') {
        throw std::runtime_error("Cannot read date '" + datetime
                                 + "'; expected YYYY-MM-DD or YYYY-MM-DD HH:MM:SS");
    }

    if (calendar == "no_leap") {
        const long long days = 365LL * (tm.tm_year + 1900) + DAYS_BEFORE_MONTH[tm.tm_mon] + tm.tm_mday - 1;
        const long long minutes = days * 1440 + tm.tm_hour * 60 + tm.tm_min;
        // strptime accepts any day up to 31, so a date that does not exist comes back changed
        if (formatCalendarMinutes(minutes, calendar).substr(0, 10) != full.substr(0, 10)) {
            throw std::runtime_error("Date '" + datetime + "' does not exist on the no_leap calendar");
        }
        return minutes;
    }
    if (calendar == "julian") {
        const int day = tm.tm_mday;
        const std::time_t t = timegm(&tm);  // normalizes tm, moving a date that does not exist
        if (tm.tm_mday != day) {
            throw std::runtime_error("Date '" + datetime + "' does not exist");
        }
        return static_cast<long long>(t) / 60;
    }
    throw std::runtime_error("Unknown calendar '" + calendar + "'; expected julian or no_leap");
}

std::string formatCalendarMinutes(long long minutes, const std::string& calendar) {
    std::tm tm = {};
    if (calendar == "no_leap") {
        const long long days = minutes / 1440;
        const int day_of_year = static_cast<int>(days % 365);
        int month = 11;
        while (DAYS_BEFORE_MONTH[month] > day_of_year) --month;
        tm.tm_year = static_cast<int>(days / 365) - 1900;
        tm.tm_mon = month;
        tm.tm_mday = day_of_year - DAYS_BEFORE_MONTH[month] + 1;
        tm.tm_hour = static_cast<int>(minutes % 1440) / 60;
        tm.tm_min = static_cast<int>(minutes % 60);
    } else {
        const std::time_t t = static_cast<std::time_t>(minutes) * 60;
        gmtime_r(&t, &tm);
    }
    return formatTime(tm);
}
