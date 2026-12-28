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
        TestingProbabilities,// legacy: TestingProb
        // Typed rules only:
        Masks,               // infectiousness multiplier on chosen location types
        Teleworking,         // share of workers who stay home
        StayHome,            // targeted agents only make allowed trips
        AccessCertificate,   // only vaccinated (or recovered) agents may enter chosen location types
        CapacityLimit,       // per-visit thinning to a share of normal occupancy
        OpeningHours,        // chosen location types closed in a daily time window
        WorkContacts         // how many contacts at work of a case are quarantined, and for how long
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
        // Typed dateRange written with dates: resolveDates() (closureRulesReader.h) turns them into the days above.
        // Days since 1 January 1970, both included; noEnd: until the end of the run.
        bool always = false;
        bool dated = false;
        bool noEnd = false;
        long from = 0;
        long to = 0;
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
        std::vector<int> exemptAgentTypes{ 7 };    // curfew: agent type IDs exempt while at work (7: afternoon shift)
        double share = 1.0;                        // teleworking: share staying home; capacityLimit: share admitted
        bool includeEssential = false;             // teleworking, accessCertificate, capacityLimit: also act on essential locations
        bool acceptRecovered = false;              // accessCertificate: recovered agents may enter too
        // stayHome target (all given selectors must match) and the location types still allowed
        unsigned targetAgeMin = 0;
        unsigned targetAgeMax = 255;
        std::vector<int> targetPreconditions;      // empty: any
        std::vector<int> targetAgentTypes;         // empty: any (agent type IDs)
        int targetVaccinated = -1;                 // -1: any, 0: never vaccinated, 1: vaccinated at least once
        std::vector<int> allowLocationTypes;
        unsigned closedFrom = 0;                   // openingHours: minutes after midnight
        unsigned closedUntil = 0;                  // openingHours: minutes after midnight
        double contactsPerCase = 5.0;              // workContacts
        double tracedShare = 1.0;                  // workContacts
        unsigned contactDays = 10;                 // workContacts
        bool otherWorkplaces = false;              // workContacts: also shops, shift work, GPs, hospitals, wards
        std::vector<std::string> scopeRegions;     // empty: everywhere; otherwise region codes (--regions file)
        double adherence = 1.0;                    // share of targeted agents who comply (fixed per agent and rule)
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
        case Kind::Masks: return "masks";
        case Kind::Teleworking: return "teleworking";
        case Kind::StayHome: return "stayHome";
        case Kind::AccessCertificate: return "accessCertificate";
        case Kind::CapacityLimit: return "capacityLimit";
        case Kind::OpeningHours: return "openingHours";
        case Kind::WorkContacts: return "workContacts";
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
        Kind::TestingProbabilities,
        Kind::Masks,
        Kind::Teleworking,
        Kind::StayHome,
        Kind::AccessCertificate,
        Kind::CapacityLimit,
        Kind::OpeningHours,
        Kind::WorkContacts };

    // Distinct region codes in "scope" members per file (a location's region membership is a 64-bit mask).
    constexpr int maxScopeCodes = 64;

    // Kinds that accept "scope" and "adherence".
    inline bool acceptsScope(Kind k) {
        return k == Kind::CloseLocations || k == Kind::Masks || k == Kind::AccessCertificate || k == Kind::CapacityLimit
               || k == Kind::OpeningHours || k == Kind::StayHome || k == Kind::Teleworking || k == Kind::Curfew;
    }
    inline bool acceptsAdherence(Kind k) { return k == Kind::StayHome || k == Kind::Curfew || k == Kind::AccessCertificate; }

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
