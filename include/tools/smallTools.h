#pragma once
#include <string>
#include <random>
#include <omp.h>
#include <array>
#include <stdexcept>
#include <vector>
#include <string>
#include <sstream>
#include "calendar.h"

std::string separator();

template<typename lambda>
auto SecantMethod(lambda&& func, double x0, double x1, double precision) {
    unsigned iterations = 0;
    double x_k = x1, x_prev = x0;
    while (precision < std::abs(func(x_k))) {
        auto temp = x_k;
        auto diff = func(x_k) - func(x_prev);
        if (diff != 0.0) {
            x_k -= func(x_k) * (x_k - x_prev) / diff;
        } else {
            throw std::runtime_error("\tSecant stucked\n");
        }
        x_prev = temp;
        ++iterations;
    }
    return x_k;
}

std::vector<double> splitStringDouble(std::string probsString, char sep);
std::vector<float> splitStringFloat(std::string probsString, char sep);
std::vector<int> splitStringInt(std::string probsString, char sep);
std::vector<std::string> splitStringString(std::string header, char sep);
std::vector<float> readWeeklyRatesFile(const std::string& path);
// Doses per week with the date of each week's first day (YYYY-MM-DD:number,...)
struct DatedWeeks {
    long first = 0;// days since 1 January 1970
    std::vector<float> perWeek;
};
// Line of the first round, or of each round, of a vaccination file; true if the file has dates
bool weeklyFileHasDates(const std::string& path);
DatedWeeks parseDatedWeeks(const std::string& line, const std::string& what);
// Weeks without doses before the start of the run are left out; doses before the start are an error. Returns the day of the run of the first week.
unsigned weeksFromStart(DatedWeeks& weeks, const calendar::Run& run, const std::string& what);
void readDatedBoosterFile(const std::string& path, std::vector<DatedWeeks>& rounds, std::vector<std::vector<float>>& boosterAgePercent);
void readBoosterScheduleFile(const std::string& path,
    unsigned boosterRounds,
    std::vector<std::vector<float>>& boosterPerWeek,
    std::vector<std::vector<float>>& boosterAgePercent);