#pragma once
#include <cctype>
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>
#include "customExceptions.h"

// Calendar dates in the inputs (INPUTS.md, "Dates"). PanSim itself counts time steps from the start of the run; every date is turned
// into a day of the run (0 = first day) when the inputs are read, so that a file with dates and the same file with days
// give the same run.
namespace calendar {

    // Days since 1 January 1970 in the Gregorian calendar.
    inline long fromCivil(long y, unsigned m, unsigned d) {
        y -= m <= 2;
        const long era = (y >= 0 ? y : y - 399) / 400;
        const unsigned yoe = static_cast<unsigned>(y - era * 400);
        const unsigned doy = (153 * (m > 2 ? m - 3 : m + 9) + 2) / 5 + d - 1;
        const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
        return era * 146097 + static_cast<long>(doe) - 719468;
    }

    struct Civil {
        long year;
        unsigned month, day;
    };
    inline Civil toCivil(long z) {
        z += 719468;
        const long era = (z >= 0 ? z : z - 146096) / 146097;
        const unsigned doe = static_cast<unsigned>(z - era * 146097);
        const unsigned yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        const unsigned doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        const unsigned mp = (5 * doy + 2) / 153;
        const unsigned month = mp < 10 ? mp + 3 : mp - 9;
        return { static_cast<long>(yoe) + era * 400 + (month <= 2), month, doy - (153 * mp + 2) / 5 + 1 };
    }

    inline std::string text(long date) {
        const Civil c = toCivil(date);
        char b[40];
        std::snprintf(b, sizeof b, "%04ld-%02u-%02u", c.year, c.month, c.day);
        return b;
    }
    inline unsigned weekday(long date) { return static_cast<unsigned>(((date + 3) % 7 + 7) % 7); }// Monday = 0
    inline unsigned dayOfYear(long date) { return static_cast<unsigned>(date - fromCivil(toCivil(date).year, 1, 1)); }// 1 January = 0

    // A number of days, digits only
    inline bool isNumber(const std::string& s) {
        return !s.empty() && s.size() < 10 && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
    }

    // "YYYY-MM-DD"; anything else, and days that do not exist, are errors. 'what' names the input in the message.
    inline long parse(const std::string& s, const std::string& what) {
        bool ok = s.size() == 10;
        for (std::size_t i = 0; ok && i < 10; i++) ok = (i == 4 || i == 7) ? s[i] == '-' : std::isdigit(static_cast<unsigned char>(s[i])) != 0;
        if (ok) {
            const long date = fromCivil(std::stol(s.substr(0, 4)), static_cast<unsigned>(std::stoi(s.substr(5, 2))), static_cast<unsigned>(std::stoi(s.substr(8, 2))));
            const int m = std::stoi(s.substr(5, 2)), d = std::stoi(s.substr(8, 2));
            if (m >= 1 && m <= 12 && d >= 1 && d <= 31 && text(date) == s) return date;
        }
        throw CustomErrors(what + ": expected a date YYYY-MM-DD, got '" + s + "'");
    }

    inline std::string trim(const std::string& s) {
        const std::size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
        return a == std::string::npos ? "" : s.substr(a, b - a + 1);
    }
    inline std::vector<std::string> split(const std::string& s, char sep) {
        std::vector<std::string> out;
        std::size_t from = 0;
        while (true) {
            const std::size_t to = s.find(sep, from);
            const std::string part = trim(s.substr(from, to == std::string::npos ? to : to - from));
            if (!part.empty()) out.push_back(part);
            if (to == std::string::npos) return out;
            from = to + 1;
        }
    }

    // One line of "date:number,date:number,...". Files with dates are recognised by the ':'.
    struct Dated {
        long date;
        std::string number;
    };
    inline bool hasDates(const std::string& line) { return line.find(':') != std::string::npos; }
    inline std::vector<Dated> parseDatedLine(const std::string& line, const std::string& what) {
        std::vector<Dated> out;
        for (const std::string& part : split(line, ',')) {
            const std::size_t colon = part.find(':');
            if (colon == std::string::npos)
                throw CustomErrors(what + ": '" + part + "' has no date; a file has either a date for every number (YYYY-MM-DD:number) or none");
            const std::string number = trim(part.substr(colon + 1));
            char* end = nullptr;
            const double value = std::strtod(number.c_str(), &end);
            if (number.empty() || *end != '\0' || !std::isfinite(value) || value < 0.0)
                throw CustomErrors(what + ": expected a number that is not negative after '" + part.substr(0, colon) + ":', got '" + number + "'");
            out.push_back({ parse(trim(part.substr(0, colon)), what), number });
        }
        return out;
    }
    // Every date must follow the one before after exactly 'step' days
    inline void checkSteps(const std::vector<Dated>& v, long step, const std::string& what) {
        for (std::size_t i = 1; i < v.size(); i++)
            if (v[i].date != v[i - 1].date + step)
                throw CustomErrors(what + ": " + text(v[i].date) + " must be " + std::to_string(step) + (step == 1 ? " day" : " days") + " after "
                                   + text(v[i - 1].date) + "; no day or week may be left out or given twice");
    }

    // First day and length of the run, from --startDate, --startDay, --weeks and --endDate
    struct Run {
        bool dated = false;     // the start is a date
        long start = 0;         // its number of days since 1 January 1970
        unsigned startDate = 0; // day of the year, 1 January = 0
        unsigned startDay = 0;  // weekday, Monday = 0
        unsigned days = 0;      // length of the run

        static Run read(const std::string& startDate, unsigned startDay, bool startDayGiven, unsigned weeks, bool weeksGiven, const std::string& endDate) {
            Run r;
            r.startDay = startDay;
            r.days = weeks * 7;
            if (isNumber(startDate)) {
                r.startDate = static_cast<unsigned>(std::stoul(startDate));
            } else {
                r.dated = true;
                r.start = parse(startDate, "--startDate");
                r.startDate = dayOfYear(r.start);
                r.startDay = weekday(r.start);
                static const char* names[] = { "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday" };
                if (startDayGiven && startDay != r.startDay)
                    throw CustomErrors("--startDay " + std::to_string(startDay) + " does not fit --startDate " + startDate + ", which is a " + names[r.startDay]
                                       + " (" + std::to_string(r.startDay) + "); leave --startDay out when the start is a date");
            }
            if (!endDate.empty()) {
                const long end = parse(endDate, "--endDate");
                r.need("--endDate");
                if (end < r.start) throw CustomErrors("--endDate " + endDate + " is before --startDate " + startDate);
                const unsigned length = static_cast<unsigned>(end - r.start + 1);
                if (weeksGiven && length != r.days)
                    throw CustomErrors("--weeks " + std::to_string(weeks) + " and --endDate " + endDate + " give different lengths (" + std::to_string(r.days) + " and "
                                       + std::to_string(length) + " days); give one of them");
                r.days = length;
            }
            return r;
        }
        // An input has dates: the start of the run must be one too
        void need(const std::string& what) const {
            if (!dated)
                throw CustomErrors(what + " has dates, but the start of the run is a number (--startDate counts days of the year). Give the start as a date: --startDate YYYY-MM-DD");
        }
        [[nodiscard]] long day(long date) const { return date - start; }// day of the run, negative before the start
    };

    // Seasonal factor of the infection probability in the mode 'date' (--seasonality date): a cosine over the year that is 1 at the peak and
    // 1 - strength half a year away, never below 'lowest'. It depends on the date alone. The distance to the peak is in days, to the nearest
    // peak before or after.
    struct Season {
        unsigned peakMonth = 1, peakDay = 1;
        double strength = 0.0, lowest = 0.0;
        [[nodiscard]] double factor(long date) const {
            const long year = toCivil(date).year;
            long distance = 366;
            for (long y = year - 1; y <= year + 1; y++) distance = std::min(distance, std::labs(date - fromCivil(y, peakMonth, peakDay)));
            const double x = 1.0 - 0.5 * strength * (1.0 - std::cos(2.0 * 3.14159265358979323846 * static_cast<double>(distance) / 365.25));
            return std::max(x, lowest);
        }
        static Season read(const std::string& peak, double strength, double lowest) {
            const long d = parse("2001-" + peak, "--seasonPeak (MM-DD)");// a year without 29 February: the peak must exist every year
            if (!(strength >= 0.0)) throw CustomErrors("--seasonStrength must not be negative");
            if (!(lowest >= 0.0 && lowest <= 1.0)) throw CustomErrors("--seasonLowest must be between 0 and 1");
            const Civil c = toCivil(d);
            return Season{ c.month, c.day, strength, lowest };
        }
    };

    // The old mode (--seasonality legacy, the default), fitted to runs from September 2020: apart from the day of the year (1 January = 0) it depends
    // on the day of the run, with special cases for days 251 to 449 (--d_offset first value, --d_peak_offset, --c0) and after day 600
    // (--d_offset second value, --trunc).
    inline double legacySeason(unsigned startDate, unsigned simDay, const std::vector<int>& d_offset, int d_peak_offset, double c0_offset, double trunc) {
        int d = startDate + simDay; //267 sept 23
        int d_peak = 59+22; //assuming origin = mar 22
        d += 6; //offset by 6 //10 better?
        double c0 = 3.08; //0.8;
        double trunc_val = 0.5;
        if (simDay > 250 && simDay < 450) {
            if (!d_offset.empty()) d += d_offset[0];
            d_peak += d_peak_offset;
            c0 = c0_offset;
        } else if (simDay > 600) {
            trunc_val = trunc;
            if (d_offset.size() > 1)
                d += d_offset[1];
        }
        int d_mod = d % 366;
        if (d_mod > 366 / 2)
            d_mod = 366 - d_mod;
        double normed_value =
            (0.5 * c0 * cos (2.0 * M_PI * (double)(d_mod - d_peak)/366.0) + (1.0 - 0.5 * c0))/
            (0.5 * c0 * cos (2.0 * M_PI * (double)(d_peak - d_peak)/366.0) + (1.0 - 0.5 * c0));
        double calc_val = std::min(std::max(normed_value, trunc_val), 1.0);
        if (d_mod < d_peak)
            return 1.0;
        else
            return calc_val;
    }
}// namespace calendar
