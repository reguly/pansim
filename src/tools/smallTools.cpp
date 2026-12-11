#include "smallTools.h"
#include "customExceptions.h"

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