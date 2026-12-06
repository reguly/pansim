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

        // Typed parameters, set for typed rules only (see docs/INTERVENTIONS.md).
        double multiplier = 1.0;                   // masksLegacy
        unsigned curfewFrom = 0;                   // curfew: minutes after midnight
        unsigned curfewUntil = 0;                  // curfew: minutes after midnight
        int level = 0;                             // quarantinePolicy
        unsigned minAgeExcluded = 99;              // schoolAgeLimit
        double fraction = 0.0;                     // seedVariant, reduceMovement
        int variant = 0;                           // seedVariant
        std::vector<double> testingProbabilities;  // testingProbabilities: random, home, work, school, hospital, nursingHome
        bool revertOnEnd = true;                   // quarantinePolicy, testingProbabilities
        bool enforceForWorkers = true;             // closeLocations
    };

    // Value of the "type" member for each kind.
    inline const char* typeName(Kind k) {
        switch (k) {
        case Kind::CloseLocations: return "closeLocations";
        case Kind::MasksLegacy: return "masksLegacy";
        case Kind::Curfew: return "curfew";
        case Kind::HolidayMode: return "holidayMode";
        case Kind::QuarantineImmune: return "quarantineImmune";
        case Kind::LockdownNonImmune: return "lockdownNonImmune";
        case Kind::QuarantinePolicy: return "quarantinePolicy";
        case Kind::SchoolAgeLimit: return "schoolAgeLimit";
        case Kind::SeedVariant: return "seedVariant";
        case Kind::ReduceMovement: return "reduceMovement";
        case Kind::TestingProbabilities: return "testingProbabilities";
        }
        return "unknown";
    }

    constexpr Kind allKinds[] = { Kind::CloseLocations,
        Kind::MasksLegacy,
        Kind::Curfew,
        Kind::HolidayMode,
        Kind::QuarantineImmune,
        Kind::LockdownNonImmune,
        Kind::QuarantinePolicy,
        Kind::SchoolAgeLimit,
        Kind::SeedVariant,
        Kind::ReduceMovement,
        Kind::TestingProbabilities };

    // Location type ids used by typed rules must be below this bound (they index fixed-size arrays on the device).
    constexpr int maxLocationTypeId = 63;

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
