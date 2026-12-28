#pragma once
#include <cstdint>
#include <vector>
#include "datatypes.h"
#include "interventionSpec.h"

// Movement-side state of the typed interventions (docs/INTERVENTIONS.md), rebuilt by RuleClosure::applyTypedRules
// whenever the set of active rules changes, and read by the movement kernel. It is a list of the active rules of
// each kind, so that each rule can carry its own location types, region scope and adherence.
//
// With no typed intervention of these kinds active, anyActive is false and the kernel takes exactly the code path it
// took before these interventions existed (no extra checks, no random numbers).
//
// Rules of one kind that apply to the same visit use the same hash draw, so their combination is the most restrictive
// one: a capacity limit admits the visit if the draw is below the lowest applicable share, teleworking keeps the agent
// home if the draw is below the highest applicable share.
namespace npi {

    constexpr int maxLocationTypes = maxLocationTypeId + 1;

    // scope: bit k set = region code k of the rule file (see RuleClosure); 0 = everywhere.
    inline HD bool inScope(uint64_t memberOf, uint64_t scope) { return scope == 0 || (memberOf & scope) != 0; }

    // Counter-based hash of three integers to [0,1): the same arguments always give the same value, on CPU and GPU,
    // and evaluating it consumes no random numbers.
    inline HD float unitHash(uint32_t a, uint32_t b, uint32_t c) {
        uint32_t h = a * 0x9E3779B1u;
        h ^= b + 0x85EBCA77u + (h << 6) + (h >> 2);
        h ^= c + 0xC2B2AE3Du + (h << 6) + (h >> 2);
        h ^= h >> 16;
        h *= 0x7FEB352Du;
        h ^= h >> 15;
        h *= 0x846CA68Bu;
        h ^= h >> 16;
        return static_cast<float>(h >> 8) * (1.0f / 16777216.0f);
    }

    // Salts that separate the independent draws.
    constexpr uint32_t teleworkSalt = 0x7E1E0001u;
    constexpr uint32_t capacitySalt = 0xCA9AC17Eu;
    constexpr uint32_t adherenceSalt = 0x0AD4E5E5u;
    constexpr uint32_t workContactSalt = 0xC047AC75u;

    // Quarantine of contacts at work (--workContacts, rule workContacts).
    struct WorkContacts {
        float perCase = 5.0f;    // contacts of one case who are traced and stay at home, on average
        unsigned days = 10;      // length of their quarantine
        bool everywhere = false; // also at workplaces that are not of the work type (shops, shift work, GPs, hospitals, wards)
    };

    // Whether a worker of a site with this many workers goes into quarantine today because of 'cases' new cases among the
    // others: chance 1 - (1 - min(1, perCase / (workers - 1)))^cases, decided by a hash of (agent, site, day).
    inline HD bool isWorkContact(uint32_t agent, uint32_t site, uint32_t day, unsigned workers, unsigned cases, float perCase) {
        if (cases == 0 || workers < 2) return false;
        const float notPerCase = 1.0f - MIN(1.0f, perCase / static_cast<float>(workers - 1));
        float notAtAll = 1.0f;
        for (unsigned k = 0; k < cases && notAtAll > 0.0f; k++) notAtAll *= notPerCase;// no pow(): the same on CPU and GPU
        return unitHash(agent, site ^ workContactSalt, day) < 1.0f - notAtAll;
    }

    // Whether agent i follows a rule with this adherence; fixed per agent and rule (salt = rule's position in the file).
    inline HD bool complies(uint32_t agent, uint32_t ruleSalt, float adherence) {
        return adherence >= 1.0f || unitHash(agent, ruleSalt, adherenceSalt) < adherence;
    }

    // Whether 'now' (time step of the day) lies in [from, until), the window possibly running over midnight.
    inline HD bool inDailyWindow(unsigned now, unsigned from, unsigned until) {
        if (from == until) return false;
        return from < until ? (from <= now && now < until) : (now >= from || now < until);
    }

    struct StayHomeTarget {
        unsigned ageMin = 0;
        unsigned ageMax = 255;
        uint32_t preconditionMask = 0;// 0: any precondition
        uint64_t agentTypeMask = 0;   // bit = agent type index; 0: any agent type
        int vaccinated = -1;          // -1: any; 0: never vaccinated; 1: vaccinated at least once
        uint64_t allowedTypes = 0;    // location types the targeted agents may still visit (home always)
        uint64_t scope = 0;           // agents whose home is in these regions
        float adherence = 1.0f;
        uint32_t salt = 0;
    };

    struct TeleworkRule {
        float share = 0.0f;
        bool includeEssential = false;
        uint64_t scope = 0;// agents whose home is in these regions
    };

    enum LocationRuleKind : uint8_t { CertificateRule = 0, CapacityRule = 1, OpeningHoursRule = 2 };

    struct LocationRule {
        uint8_t kind = CertificateRule;
        uint64_t types = 0;          // location types the rule acts on
        bool includeEssential = false;
        uint64_t scope = 0;          // locations in these regions
        float share = 1.0f;          // capacity: probability of admitting a visit
        bool acceptRecovered = false;// certificate: recovered agents may enter
        float adherence = 1.0f;      // certificate: share of agents who comply
        uint32_t salt = 0;
        unsigned closedFrom = 0;     // opening hours, in time steps of the day
        unsigned closedUntil = 0;
    };

    // A typed curfew, times in time steps of the day. Several may be active (e.g. in different regions): each agent
    // follows the last listed active curfew whose scope contains its home.
    struct CurfewRule {
        unsigned begin = 0;
        unsigned end = 0;
        uint64_t exemptAgentTypes = 0;// agent type indices that may stay at or go to their open workplace
        uint64_t scope = 0;
        float adherence = 1.0f;
        uint32_t salt = 0;
    };

    // Index of the curfew that applies to agent i (-1: none): the last listed one whose scope contains the agent's home,
    // if the agent complies with it.
    inline HD int typedCurfewFor(unsigned i, const CurfewRule* curfews, unsigned numCurfews, uint64_t agentScope) {
        for (unsigned k = numCurfews; k-- > 0;) {
            if (inScope(agentScope, curfews[k].scope)) return complies(i, curfews[k].salt, curfews[k].adherence) ? static_cast<int>(k) : -1;
        }
        return -1;
    }

    struct WorkClosureRule {
        uint64_t types = 0;// actual location types whose closed venues keep workers home
        uint64_t scope = 0;// locations in these regions
    };

    // The rule lists live in device memory (RealMovement owns them), so there is no fixed limit on the number of active
    // rules and the struct stays small enough to be passed to the movement kernel by value.
    struct MovementState {
        bool anyActive = false;
        bool anyOpeningHours = false;// agents present when a window starts are sent home
        unsigned numWorkClosures = 0;
        const WorkClosureRule* workClosures = nullptr;
        unsigned numTelework = 0;
        const TeleworkRule* telework = nullptr;
        unsigned numStayHome = 0;
        const StayHomeTarget* stayHome = nullptr;
        unsigned numLocationRules = 0;
        const LocationRule* locationRules = nullptr;
        unsigned numCurfews = 0;// typed curfews (legacy curfews use the movement policy's global curfew)
        const CurfewRule* curfews = nullptr;
        unsigned day = 0;// day index, varies the capacity draws from day to day
    };

    // Host-side lists from which the device lists are built.
    struct MovementRules {
        bool anyOpeningHours = false;
        std::vector<WorkClosureRule> workClosures;
        std::vector<TeleworkRule> telework;
        std::vector<StayHomeTarget> stayHome;
        std::vector<LocationRule> locationRules;
        std::vector<CurfewRule> curfews;
    };

}// namespace npi
