#pragma once

#include <string>
#include <ctime>

// Parses a datetime string "YYYY-MM-DD HH:MM:SS" into a std::tm struct
std::tm parseTime(const std::string& datetime);

// Formats a std::tm as "YYYY-MM-DD HH:MM:SS"
std::string formatTime(const std::tm& tm);

// Adds a delta in minutes to the start time using "julian" or "no_leap" calendar
std::string addTimeDelta(const std::string& start, const std::string& calendar, int deltaMinutes);

// Minutes from a fixed origin to a "YYYY-MM-DD" or "YYYY-MM-DD HH:MM:SS" date, counted on
// the "julian" or "no_leap" calendar. Only differences between two values are meaningful.
// Throws std::runtime_error for a date that cannot be read or is not on the calendar.
long long calendarMinutes(const std::string& datetime, const std::string& calendar);

// Inverse of calendarMinutes, formatted as "YYYY-MM-DD_HH_MM_SS"
std::string formatCalendarMinutes(long long minutes, const std::string& calendar);