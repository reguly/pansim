#pragma once
#include "calendar.h"
#include "closuresFormat.h"
#include <string>

namespace parser {
    // Reads a closure-rule file (see INPUTS.md, section 8).
    //
    // Legacy members are converted exactly as the generic JSON decoder converted them, so existing files
    // give identical results:
    //   - a string member given as a JSON number is formatted with default stream precision
    //     (6 significant digits): "parameter": 10e-5 becomes "0.0001";
    //   - a string member given as a boolean becomes "true" or "false";
    //   - a numeric member given as a boolean becomes 0 or 1; an int member truncates a fractional value.
    // Differences from the generic decoder, which had undefined behaviour in these cases:
    //   - a missing "threshold2" is read as 0 and reported once on stderr;
    //   - a missing "parameter" is read as "" and a missing "locationTypesToClose" as an empty list;
    //   - any other missing member, or a value of the wrong JSON type, throws CustomErrors naming the rule and member.
    // A JSON syntax error prints the position and exits with EXIT_FAILURE, as before.
    ClosureRules readClosureRulesFile(const std::string& fileName);

    // Same as readClosureRulesFile, for JSON text; sourceName is used in messages.
    ClosureRules readClosureRulesString(const std::string& json, const std::string& sourceName);

    // Turns the dates of dateRange triggers into days of the run. An error if the start of the run is not a date.
    void resolveDates(ClosureRules& rules, const calendar::Run& run, const std::string& sourceName);
}// namespace parser
