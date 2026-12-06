#pragma once
#include <string>
#include <vector>

// Internal, format-independent description of one closure rule (intervention).
// Both rule formats are read into this structure by closureRulesReader:
//   - legacy rules (no "type" member), dispatched by their "name" exactly as before;
//   - typed rules ("type" member), see docs/INTERVENTIONS.md.
// ClosurePolicy (closurePolicies.h) builds the simulation rules from it.
namespace npi {

    enum class Kind {
        CloseLocations,      // legacy: any name not listed below
        MasksLegacy,         // legacy: Masks
        Curfew,              // legacy: Curfew
        HolidayMode,         // legacy: HolidayMode
        QuarantineImmune,    // legacy: QuarantineImmune
        LockdownNonImmune,   // legacy: LockdownNonvacc
        QuarantinePolicy,    // legacy: QuarantinePolicy
        SchoolAgeLimit,      // legacy: SchoolAgeRestriction
        SeedVariant,         // legacy: ExposeToMutation
        ReduceMovement,      // legacy: ReduceMovement
        TestingProbabilities // legacy: TestingProb
    };

    enum class TriggerType { AfterDays, HospitalizedFraction, NewDeadFraction };

    // Numeric members keep the meaning of the legacy members:
    //   AfterDays: active on days [threshold, threshold + openAfter); closeAfter must be -1.
    //   *Fraction: switches on after closeAfter days above threshold, off after openAfter days at or below threshold2.
    struct TriggerSpec {
        TriggerType type = TriggerType::AfterDays;
        double threshold = 0.0;
        double threshold2 = 0.0;
        int closeAfter = -1;
        int openAfter = 0;
    };

    struct InterventionSpec {
        Kind kind = Kind::CloseLocations;
        bool legacy = true;          // read from a rule without a "type" member
        std::string name;            // legacy: the dispatch name; typed: a free label
        std::string conditionType;   // legacy conditionType string, kept for messages
        TriggerSpec trigger;
        std::vector<int> locationTypes;
        // Legacy "parameter" string exactly as read (numbers formatted with 6 significant digits).
        // Legacy rules are built from this string by the same code as before.
        // (Legacy ExposeToMutation takes its variant index from trigger.threshold2.)
        std::string parameter;
    };

    // Kind of a legacy rule, from its name. The list is frozen: new interventions are only reachable
    // through the "type" member, so that no existing file changes meaning.
    inline Kind legacyKindFromName(const std::string& name) {
        if (name == "Masks") return Kind::MasksLegacy;
        if (name == "Curfew") return Kind::Curfew;
        if (name == "HolidayMode") return Kind::HolidayMode;
        if (name == "QuarantineImmune") return Kind::QuarantineImmune;
        if (name == "LockdownNonvacc") return Kind::LockdownNonImmune;
        if (name == "QuarantinePolicy") return Kind::QuarantinePolicy;
        if (name == "SchoolAgeRestriction") return Kind::SchoolAgeLimit;
        if (name == "ExposeToMutation") return Kind::SeedVariant;
        if (name == "ReduceMovement") return Kind::ReduceMovement;
        if (name == "TestingProb") return Kind::TestingProbabilities;
        return Kind::CloseLocations;
    }

}// namespace npi
