#pragma once
#include <cstdint>
#include "datatypes.h"
#include "interventionSpec.h"

// Movement-side state of the typed interventions (docs/INTERVENTIONS.md), computed at midnight by
// RuleClosure::applyTypedRules and read by the movement kernel. With no typed intervention of these kinds
// active, anyActive is false and the kernel takes exactly the code path it took before these interventions
// existed (no extra checks, no random numbers).
namespace npi {

    constexpr int maxLocationTypes = maxLocationTypeId + 1;

    struct StayHomeTarget {
        unsigned ageMin = 0;
        unsigned ageMax = 255;
        uint32_t preconditionMask = 0;// 0: any precondition
        uint64_t agentTypeMask = 0;   // bit = agent type index; 0: any agent type
        uint64_t allowedTypes = 0;    // location types the targeted agents may still visit (home always)
    };

    struct MovementState {
        bool anyActive = false;
        uint64_t enforceWorkClosureTypes = 0;// closed locations of these actual types keep their workers home
        float teleworkShare = 0.0f;          // share of non-essential workers who stay home
        float teleworkEssentialShare = 0.0f; // share of essential workers who stay home
        uint64_t certificateTypes = 0;          // non-essential: at least vaccinatedOrRecovered
        uint64_t certificateVaccOnly = 0;       // non-essential: requires vaccinated (recovered not enough)
        uint64_t certificateEssentialTypes = 0; // essential: at least vaccinatedOrRecovered
        uint64_t certificateEssentialVaccOnly = 0;// essential: requires vaccinated
        uint64_t capacityTypes = 0;         // location types with a capacity limit
        uint64_t capacityEssentialToo = 0;
        float capacityShare[maxLocationTypes];
        float capacityEssentialShare[maxLocationTypes];
        unsigned numStayHome = 0;
        StayHomeTarget stayHome[maxStayHomeRules];
        unsigned day = 0;                   // day index, varies the capacity draws from day to day

        MovementState() {
            for (int t = 0; t < maxLocationTypes; t++) {
                capacityShare[t] = 1.0f;
                capacityEssentialShare[t] = 1.0f;
            }
        }
        bool operator==(const MovementState& o) const {
            if (anyActive != o.anyActive || enforceWorkClosureTypes != o.enforceWorkClosureTypes
                || teleworkShare != o.teleworkShare || teleworkEssentialShare != o.teleworkEssentialShare
                || certificateTypes != o.certificateTypes || certificateVaccOnly != o.certificateVaccOnly
                || certificateEssentialTypes != o.certificateEssentialTypes
                || certificateEssentialVaccOnly != o.certificateEssentialVaccOnly
                || capacityTypes != o.capacityTypes || capacityEssentialToo != o.capacityEssentialToo
                || numStayHome != o.numStayHome)
                return false;
            for (int t = 0; t < maxLocationTypes; t++)
                if (capacityShare[t] != o.capacityShare[t] || capacityEssentialShare[t] != o.capacityEssentialShare[t]) return false;
            for (unsigned k = 0; k < numStayHome; k++) {
                const StayHomeTarget &a = stayHome[k], &b = o.stayHome[k];
                if (a.ageMin != b.ageMin || a.ageMax != b.ageMax || a.preconditionMask != b.preconditionMask
                    || a.agentTypeMask != b.agentTypeMask || a.allowedTypes != b.allowedTypes)
                    return false;
            }
            return true;
        }
        bool operator!=(const MovementState& o) const { return !(*this == o); }
    };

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

}// namespace npi
