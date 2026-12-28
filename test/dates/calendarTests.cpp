// Unit tests for include/tools/calendar.h. "calendarTests --legacy-curve YYYY-MM-DD DAYS" prints the old seasonal curve by date.
#include "calendar.h"
#include <cstdlib>
#include <functional>
#include <iostream>

static int failures = 0, checks = 0;
#define CHECK(c) do { checks++; if (!(c)) { failures++; std::cerr << "FAILED line " << __LINE__ << ": " #c "\n"; } } while (0)
static bool throws(const std::function<void()>& f, const std::string& part) {
    try { f(); } catch (const CustomErrors& e) { return std::string(e.what()).find(part) != std::string::npos; }
    return false;
}

int main(int argc, char** argv) {
    using namespace calendar;
    if (argc == 4 && std::string(argv[1]) == "--legacy-curve") {
        const long start = parse(argv[2], "start");
        std::cout << "date,day,factor\n";
        for (long d = 0; d < std::atol(argv[3]); d++) std::cout << text(start + d) << ',' << d << ',' << legacySeason(dayOfYear(start), d, { -5 }, 0, 3.08, 0.58) << '\n';
        return 0;
    }
    auto D = [](const char* s) { return parse(s, "test"); };
    // the calendar, day by day, over 400 years
    CHECK(D("1970-01-01") == 0);
    CHECK(D("2020-09-01") == 18506);
    unsigned wd = weekday(D("1900-01-01"));
    CHECK(wd == 0);// a Monday
    long year = 1900, bad = 0;
    unsigned month = 1, day = 1;
    static const unsigned len[] = { 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 };
    for (long z = D("1900-01-01"); year < 2300; z++) {
        const Civil c = toCivil(z);
        bad += c.year != year || c.month != month || c.day != day || fromCivil(year, month, day) != z || weekday(z) != wd || D(text(z).c_str()) != z;
        wd = (wd + 1) % 7;
        const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
        if (++day > len[month - 1] + (month == 2 && leap)) { day = 1; if (++month > 12) { month = 1; year++; } }
    }
    CHECK(bad == 0);
    CHECK(dayOfYear(D("2020-09-01")) == 244 && weekday(D("2020-09-01")) == 1);// a Tuesday, as in the Hungarian rules
    CHECK(dayOfYear(D("2020-09-24")) == 267 && weekday(D("2020-09-24")) == 3);// the defaults 267 and Wednesday do not fit each other
    CHECK(dayOfYear(D("2021-09-01")) == 243 && dayOfYear(D("2020-12-31")) == 365 && dayOfYear(D("2021-12-31")) == 364);
    CHECK(D("2020-03-01") - D("2020-02-28") == 2 && D("2021-03-01") - D("2021-02-28") == 1 && D("2021-01-01") - D("2020-12-31") == 1);
    for (const char* s : { "2021-02-29", "2020-13-01", "2020-00-10", "2020-01-00", "2020-04-31", "2020-9-1", "20200901", "2020-09-01 ", "01-09-2020", "", "abc" })
        CHECK(throws([&] { D(s); }, "YYYY-MM-DD"));
    // start and length of the run
    Run r = Run::read("2020-09-01", 2, false, 12, false, "");
    CHECK(r.dated && r.startDate == 244 && r.startDay == 1 && r.days == 84 && r.day(D("2020-08-31")) == -1);
    r = Run::read("267", 2, false, 12, false, "");
    CHECK(!r.dated && r.startDate == 267 && r.startDay == 2 && r.days == 84);
    CHECK(Run::read("2020-09-01", 1, true, 12, false, "2021-01-31").days == 153);
    CHECK(Run::read("2020-09-01", 1, true, 12, false, "2020-09-01").days == 1);
    CHECK(Run::read("2020-09-01", 1, true, 2, true, "2020-09-14").days == 14);
    CHECK(throws([] { Run::read("2020-09-01", 2, true, 12, false, ""); }, "Tuesday"));
    CHECK(throws([] { Run::read("2020-09-01", 1, true, 12, true, "2020-09-14"); }, "different lengths"));
    CHECK(throws([] { Run::read("2020-09-01", 1, true, 12, false, "2020-08-31"); }, "before"));
    CHECK(throws([] { Run::read("244", 1, true, 12, false, "2020-12-31"); }, "is a number"));
    CHECK(throws([] { Run::read("-3", 1, true, 12, false, ""); }, "YYYY-MM-DD"));
    // files
    const auto v = parseDatedLine("2020-12-28:7, 2021-01-04:14.5 ,", "file");
    CHECK(v.size() == 2 && v[1].date == D("2021-01-04") && v[1].number == "14.5");
    checkSteps(v, 7, "file");
    CHECK(throws([&] { checkSteps(v, 1, "file"); }, "2021-01-04"));
    for (const char* s : { "2020-12-28:7,14", "2020-12-28:x", "2020-12-28:", "2020-12-28:-1", "2020-12-32:1" }) CHECK(throws([&] { parseDatedLine(s, "file"); }, "file"));
    // season: 1 at the peak, symmetric, 1 - strength half a year away, never below the lowest value, the same for every start
    const Season s = Season::read("02-01", 0.4, 0.0);
    CHECK(s.factor(D("2021-02-01")) == 1.0 && s.factor(D("2024-02-01")) == 1.0);
    CHECK(std::fabs(s.factor(D("2021-08-02")) - 0.6) < 1e-4);
    CHECK(s.factor(D("2021-01-22")) == s.factor(D("2021-02-11")) && s.factor(D("2020-12-31")) < s.factor(D("2021-01-01")));
    CHECK(Season::read("02-01", 0.4, 0.75).factor(D("2021-08-02")) == 0.75 && Season::read("12-31", 0.0, 0.0).factor(D("2020-06-01")) == 1.0);
    CHECK(throws([] { Season::read("02-29", 0.1, 0.5); }, "--seasonPeak") && throws([] { Season::read("02-01", 0.1, 1.5); }, "--seasonLowest"));
    std::cout << checks << " checks, " << failures << " failed\n";
    return failures != 0;
}
