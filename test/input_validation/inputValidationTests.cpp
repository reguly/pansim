// Standalone input-validation unit tests (no GoogleTest; style of test/npi/readerTests.cpp).
#include "agentsFormat.h"
#include "agentStats.h"
#include "agentType.h"
#include "customExceptions.h"
#include "globalStates.h"
#include "locationsFormat.h"
#include "randomGenerator.h"
#include "smallTools.h"
#include "timing.h"
#include "util.h"
#include "movementPolicies.h"

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

int g_pass = 0;
int g_fail = 0;

void check(bool cond, const std::string& label) {
    if (cond) {
        ++g_pass;
    } else {
        ++g_fail;
        std::cerr << "FAIL: " << label << "\n";
    }
}

void testItemAExceptionsCatchable() {
    bool caughtAsCustom = false;
    bool caughtAsStd = false;
    std::string msg;
    try {
        throw IOAgentTypes::InvalidDayInSchedule("MONDAYS");
    } catch (const CustomErrors& e) {
        caughtAsCustom = true;
        msg = e.what();
    } catch (...) {
    }
    check(caughtAsCustom, "item A: InvalidDayInSchedule catchable as CustomErrors");
    check(msg.find("Agent types input file error:") != std::string::npos,
          "item A: AgentTypesInputError base message names agent types");
    check(msg.find("MONDAYS is not a valid day.") != std::string::npos,
          "item A: InvalidDayInSchedule message includes day");

    try {
        throw IOAgentTypes::RepetitiveEventType(3, "OverlapType", "W", "MONDAY");
    } catch (const std::exception& e) {
        caughtAsStd = true;
        msg = e.what();
    } catch (...) {
    }
    check(caughtAsStd, "item A: RepetitiveEventType catchable as std::exception");
    check(msg.find("Repetittive") == std::string::npos, "item A: Repetittive typo fixed");
    check(msg.find("agent type 3 (OverlapType): two schedules cover WB state W on MONDAY") != std::string::npos,
          "item 1: RepetitiveEventType message names agent type, WB state, and day");

    bool caughtBadId = false;
    try {
        throw IOAgentTypes::BadIDCommonSchedules(2);
    } catch (const CustomErrors&) {
        caughtBadId = true;
    }
    check(caughtBadId, "item A: BadIDCommonSchedules catchable as CustomErrors");

    bool caughtBadWb = false;
    try {
        throw IOAgentTypes::InvalidWBStateInSchedule("Z");
    } catch (const CustomErrors&) {
        caughtBadWb = true;
    }
    check(caughtBadWb, "item A: InvalidWBStateInSchedule catchable as CustomErrors");
}

void writeCrlfCopy(const std::string& srcPath, const std::string& dstPath, bool prependBlankLine = false) {
    std::ifstream in(srcPath);
    std::ofstream out(dstPath, std::ios::binary);
    if (prependBlankLine) {
        out << "\r\n";
    }
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        out << line << "\r\n";
    }
}

void testItem2WeeklyAndBoosterFiles(const std::string& repoRoot) {
    const std::string vaccLf = repoRoot + "/inputConfigFiles/vaccPerWeek.txt";
    const std::string vaccCrlf = "/tmp/pansim_test_vacc_crlf.txt";
    writeCrlfCopy(vaccLf, vaccCrlf);

    std::vector<float> lfVals = readWeeklyRatesFile(vaccLf);
    std::vector<float> crlfVals = readWeeklyRatesFile(vaccCrlf);
    std::remove(vaccCrlf.c_str());

    check(lfVals.size() == 51, "item 2: shipped vaccPerWeek.txt has 51 values");
    check(lfVals == crlfVals, "item 2: CRLF copy of vaccPerWeek.txt matches LF values");

    bool missingThrown = false;
    try {
        (void)readWeeklyRatesFile(repoRoot + "/inputConfigFiles/does_not_exist_vacc.txt");
    } catch (const CustomErrors&) {
        missingThrown = true;
    }
    check(missingThrown, "item 2: missing vaccPerWeek file throws CustomErrors");

    const std::string emptyFile = "/tmp/pansim_test_vacc_empty.txt";
    {
        std::ofstream out(emptyFile);
        out << "# only comment\r\n\r\n";
    }
    bool emptyThrown = false;
    try {
        (void)readWeeklyRatesFile(emptyFile);
    } catch (const CustomErrors&) {
        emptyThrown = true;
    }
    std::remove(emptyFile.c_str());
    check(emptyThrown, "item 2: comment-only weekly rates file throws CustomErrors");

    const std::string boostLf = repoRoot + "/inputConfigFiles/boosterPerWeek.txt";
    const std::string boostCrlf = "/tmp/pansim_test_booster_crlf.txt";
    writeCrlfCopy(boostLf, boostCrlf, /*prependBlankLine=*/true);

    std::vector<std::vector<float>> bpwLf(2), bapLf(2);
    std::vector<std::vector<float>> bpwCrlf(2), bapCrlf(2);
    readBoosterScheduleFile(boostLf, 2, bpwLf, bapLf);
    readBoosterScheduleFile(boostCrlf, 2, bpwCrlf, bapCrlf);
    std::remove(boostCrlf.c_str());

    check(bpwLf == bpwCrlf && bapLf == bapCrlf, "item 2: CRLF booster file with blank line matches LF file");

    bool missingBoosterThrown = false;
    try {
        std::vector<std::vector<float>> bpw(1), bap(1);
        readBoosterScheduleFile(repoRoot + "/inputConfigFiles/does_not_exist_booster.txt", 1, bpw, bap);
    } catch (const CustomErrors&) {
        missingBoosterThrown = true;
    }
    check(missingBoosterThrown, "item 2: missing booster file throws CustomErrors");
}

void testItem5AgentDiagnosedInit() {
    std::string json = R"({"people":[{"age":30,"sex":"M","preCond":"0","state":"S","typeID":1,"locations":[]}]})";
    parser::Agents agents = parser::Agents::Decode(std::move(json));
    check(agents.people.size() == 1, "item 5: decoded one agent");
    check(agents.people[0].diagnosed == false, "item 5: decoded Person::diagnosed defaults to false");
}

void testItem7FindActualLocationForType() {
    RandomGenerator::init(1, 42);
    // Agent 0 has 1 home (100), 2 workplaces (200, 201), 2 classrooms (300, 301).
    constexpr unsigned kHome = 2, kSchool = 3, kWork = 4, kClassroom = 33;
    unsigned long offsets[2] = { 0, 5 };
    unsigned locs[5] = { 100, 200, 201, 300, 301 };
    uint8_t types[5] = { kHome, kWork, kWork, kClassroom, kClassroom };

    // With workType = kWork, looking up kWork always returns the first workplace (200).
    bool workAlwaysFirst = true;
    for (int iter = 0; iter < 32; ++iter) {
        unsigned w = RealMovementOps::findActualLocationForType(0, kWork, offsets, locs, types, kHome, kSchool, kWork, 0, nullptr);
        if (w != 200) {
            workAlwaysFirst = false;
        }
    }
    check(workAlwaysFirst, "item 7: work lookup with workType=work returns first workplace");

    // With workType = kWork, looking up kClassroom picks randomly from the two classrooms (300 or 301).
    bool saw300 = false, saw301 = false, onlyValid = true;
    for (int iter = 0; iter < 64; ++iter) {
        unsigned c = RealMovementOps::findActualLocationForType(0, kClassroom, offsets, locs, types, kHome, kSchool, kWork, 0, nullptr);
        if (c == 300) saw300 = true;
        else if (c == 301) saw301 = true;
        else onlyValid = false;
    }
    check(onlyValid && saw300 && saw301, "item 7: classroom lookup with workType=work selects among both classrooms");
}

void testItem15NumericIdsInStringFields() {
    std::string json = R"({"places":[
        {"ID":1234567,"type":2,"essential":1,"coordinates":[0.0,0.0],"infectious":0.1,"area":10,"state":"OPEN","capacity":10,"ageInter":[0,100]},
        {"ID":1234568,"type":2,"essential":1,"coordinates":[0.0,0.0],"infectious":0.1,"area":10,"state":"OPEN","capacity":10,"ageInter":[0,100]}
    ]})";
    parser::Locations locs = parser::Locations::Decode(std::move(json));
    check(locs.places.size() == 2, "item 15: decoded two places with numeric IDs");
    check(locs.places[0].ID == "1234567", "item 15: numeric ID 1234567 decodes exactly");
    check(locs.places[1].ID == "1234568", "item 15: numeric ID 1234568 decodes exactly");
}

// Weeks without doses before the start of the run are left out; if no other week follows, the start is day 0, not a negative day.
void testDatedWeeksBeforeTheStart() {
    calendar::Run run = calendar::Run::read("2020-09-01", 1, false, 22, true, "");
    DatedWeeks none{ run.start - 28, { 0.0f, 0.0f } };
    check(weeksFromStart(none, run, "test") == 0 && none.perWeek == std::vector<float>{ 0.0f }, "only weeks without doses before the start: day 0");
    DatedWeeks later{ run.start - 14, { 0.0f, 0.0f, 0.0f, 5.0f } };
    check(weeksFromStart(later, run, "test") == 0 && later.perWeek == std::vector<float>{ 0.0f, 5.0f }, "weeks without doses before the start are left out");
}

} // namespace

int main(int argc, char** argv) {
    const std::string repoRoot = (argc > 1) ? argv[1] : ".";
    testItemAExceptionsCatchable();
    testItem2WeeklyAndBoosterFiles(repoRoot);
    testItem5AgentDiagnosedInit();
    testItem7FindActualLocationForType();
    testItem15NumericIdsInStringFields();
    testDatedWeeksBeforeTheStart();
    std::cout << "inputValidationTests: " << g_pass << " passed, " << g_fail << " failed\n";
    return g_fail == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
