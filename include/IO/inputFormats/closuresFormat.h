#pragma once
#include "interventionSpec.h"
#include <vector>

// In-memory form of a closure-rule (intervention) file: one InterventionSpec per rule, in file order.
// The file is read by readClosureRulesFile() in closureRulesReader.h, not by the generic JSON decoder:
// the generic decoder cannot express optional members (a missing member is undefined behaviour in
// release builds), and closure files written before threshold2 existed omit it.
namespace parser {
    struct ClosureRules {
        std::vector<npi::InterventionSpec> rules;
    };
}// namespace parser
