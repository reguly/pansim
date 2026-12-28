#include "smallTools.h"
#include "customExceptions.h"

#include <algorithm>
#include <fstream>

std::string separator() {
#ifdef _WIN32
    return std::string("\\");
#else
    return std::string("/");
#endif
}

std::vector<double> splitStringDouble(std::string probsString, char sep) {
    std::stringstream ss(probsString);
    std::string arg;
    std::vector<double> params;
    for (char i; ss >> i;) {
        arg.push_back(i);
        if (ss.peek() == sep) {
            if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
                params.push_back(atof(arg.c_str()));
                arg.clear();
            }
            ss.ignore();
        }
    }
    if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
        params.push_back(atof(arg.c_str()));
        arg.clear();
    }
    return params;
}


std::vector<float> splitStringFloat(std::string probsString, char sep) {
    std::stringstream ss(probsString);
    std::string arg;
    std::vector<float> params;
    for (char i; ss >> i;) {
        arg.push_back(i);
        if (ss.peek() == sep || ss.peek() == '\n') {
            if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
                params.push_back(atof(arg.c_str()));
                arg.clear();
            }
            ss.ignore();
            if (ss.peek() == '\n') break;
        }
    }
    if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
        params.push_back(atof(arg.c_str()));
        arg.clear();
    }
    return params;
}

std::vector<int> splitStringInt(std::string probsString, char sep) {
    std::stringstream ss(probsString);
    std::string arg;
    std::vector<int> params;
    for (char i; ss >> i;) {
        arg.push_back(i);
        if (ss.peek() == sep || ss.peek() == '\n') {
            if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
                params.push_back(atoi(arg.c_str()));
                arg.clear();
            }
            ss.ignore();
            if (ss.peek() == '\n') break;
        }
    }
    if (arg.length() > 0 && (isdigit(arg[0]) || arg[0] == '-')) {
        params.push_back(atoi(arg.c_str()));
        arg.clear();
    }
    return params;
}

std::vector<std::string> splitStringString(std::string header, char sep) {
    std::stringstream ss(header);
    std::string arg;
    std::vector<std::string> params;
    for (char i; ss >> i;) {
        arg.push_back(i);
        if (ss.peek() == sep || ss.peek() == '\n') {
            if (arg.length() > 0) {
                params.push_back(arg);
                arg.clear();
            }
            ss.ignore();
            if (ss.peek() == '\n') break;
        }
    }
    if (arg.length() > 0) {
        params.push_back(arg);
        arg.clear();
    }
    return params;
}

namespace {
void stripTrailingCR(std::string& line) {
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
}
} // namespace

std::vector<float> readWeeklyRatesFile(const std::string& path) {
    std::ifstream t(path);
    if (!t.is_open()) {
        throw CustomErrors("Cannot open weekly rates file: " + path);
    }
    std::string line;
    while (std::getline(t, line)) {
        stripTrailingCR(line);
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::vector<float> values = splitStringFloat(line, ',');
        if (values.empty()) {
            throw CustomErrors("No numeric values found in weekly rates file: " + path);
        }
        return values;
    }
    throw CustomErrors("Weekly rates file contains no data: " + path);
}

bool weeklyFileHasDates(const std::string& path) {
    std::ifstream t(path);
    std::string line;
    while (std::getline(t, line)) {
        if (line.empty() || line[0] == '#' || line == "\r") continue;
        return calendar::hasDates(line);
    }
    return false;
}

DatedWeeks parseDatedWeeks(const std::string& line, const std::string& what) {
    const auto dated = calendar::parseDatedLine(line, what);
    if (dated.empty()) throw CustomErrors(what + ": no weeks found");
    calendar::checkSteps(dated, 7, what);
    DatedWeeks w;
    w.first = dated.front().date;
    for (const auto& d : dated) w.perWeek.push_back(atof(d.number.c_str()));
    return w;
}

unsigned weeksFromStart(DatedWeeks& weeks, const calendar::Run& run, const std::string& what) {
    run.need(what);
    std::size_t before = 0;
    while (before < weeks.perWeek.size() && run.day(weeks.first + 7 * static_cast<long>(before)) < 0) {
        if (weeks.perWeek[before] > 0.0f)
            throw CustomErrors(what + ": doses in the week from " + calendar::text(weeks.first + 7 * static_cast<long>(before)) + ", before the run starts on "
                               + calendar::text(run.start) + ". PanSim cannot give them; start the run earlier or take these weeks out");
        before++;
    }
    weeks.first += 7 * static_cast<long>(before);
    weeks.perWeek.erase(weeks.perWeek.begin(), weeks.perWeek.begin() + static_cast<long>(before));
    if (weeks.perWeek.empty()) weeks.perWeek.push_back(0.0f);
    return static_cast<unsigned>(std::max(0L, run.day(weeks.first)));// before the start only if no week with doses is left
}

void readDatedBoosterFile(const std::string& path, std::vector<DatedWeeks>& rounds, std::vector<std::vector<float>>& boosterAgePercent) {
    std::ifstream t(path);
    std::string line;
    const std::string what = "booster schedule file '" + path + "'";
    while (std::getline(t, line)) {
        stripTrailingCR(line);
        if (line.empty() || line[0] == '#') continue;
        rounds.push_back(parseDatedWeeks(line, what));
        if (!std::getline(t, line)) throw CustomErrors(what + ": the line with the shares by age is missing for round " + std::to_string(rounds.size()));
        stripTrailingCR(line);
        if (calendar::hasDates(line)) throw CustomErrors(what + ": expected the shares by age of round " + std::to_string(rounds.size()) + ", got dates");
        boosterAgePercent.push_back(splitStringFloat(line, ','));
    }
}

void readBoosterScheduleFile(const std::string& path,
    unsigned boosterRounds,
    std::vector<std::vector<float>>& boosterPerWeek,
    std::vector<std::vector<float>>& boosterAgePercent) {
    std::ifstream t(path);
    if (!t.is_open()) {
        throw CustomErrors("Cannot open booster schedule file: " + path);
    }
    std::string buffer;
    unsigned localBoosterRounds = 0;
    while (std::getline(t, buffer)) {
        stripTrailingCR(buffer);
        if (buffer.empty() || buffer[0] == '#') {
            continue;
        }
        boosterPerWeek[localBoosterRounds] = splitStringFloat(buffer, ',');
        if (std::getline(t, buffer)) {
            stripTrailingCR(buffer);
            boosterAgePercent[localBoosterRounds] = splitStringFloat(buffer, ',');
        }
        localBoosterRounds++;
        if (localBoosterRounds == boosterRounds) {
            break;
        }
    }
    if (boosterRounds != localBoosterRounds) {
        throw CustomErrors("booster rounds size mismatch");
    }
}