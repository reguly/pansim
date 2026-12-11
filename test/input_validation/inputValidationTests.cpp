// Standalone input-validation unit tests (no GoogleTest; style of test/npi/readerTests.cpp).
#include "customExceptions.h"

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>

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

} // namespace

int main(int argc, char** argv) {
    (void)argc;
    (void)argv;
    testItemAExceptionsCatchable();
    std::cout << "inputValidationTests: " << g_pass << " passed, " << g_fail << " failed\n";
    return g_fail == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
