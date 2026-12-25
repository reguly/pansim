#pragma once
#include "JSONDecoder.h"
#include <vector>
#include "string"

namespace parser {
    struct ProgressionDirectory : public jsond::JSONDecodable<ProgressionDirectory> {
        struct StateInformation : public jsond::JSONDecodable<StateInformation> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::vector<std::string>, stateNames);
            DECODABLE_MEMBER(std::string, firstInfectedState);
            DECODABLE_MEMBER(std::string, nonCOVIDDeadState);
            DECODABLE_MEMBER(std::vector<std::string>, susceptibleStates);
            DECODABLE_MEMBER(std::vector<std::string>, infectedStates);
            END_MEMBER_DECLARATIONS();
        };

        struct ProgressionFile : public jsond::JSONDecodable<ProgressionFile> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::string, fileName);
            DECODABLE_MEMBER(std::vector<int>, age);
            DECODABLE_MEMBER(std::string, preCond);
            END_MEMBER_DECLARATIONS();
        };

        // Written by scripts/generate_grounded_transitions.py: the population the healthy
        // baselines were solved against. Optional, so hand-written and legacy configs still load.
        struct PopulationBand : public jsond::JSONDecodable<PopulationBand> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::string, band);
            DECODABLE_MEMBER(std::vector<int>, age);
            DECODABLE_MEMBER(int, residents);
            DECODABLE_MEMBER(float, maleShare);
            DECODABLE_MEMBER(std::vector<float>, classShares);
            // Expected IHR/IFR per infected agent for the recorded population, and per
            // (comorbidity class, sex) cell, so the burden of another population can be
            // worked out without re-deriving the severity model here.
            DECODABLE_OPTIONAL_MEMBER(float, expectedIhr, -1.0f);
            DECODABLE_OPTIONAL_MEMBER(float, expectedIfr, -1.0f);
            DECODABLE_OPTIONAL_MEMBER(std::vector<float>, cellIhrM, {});
            DECODABLE_OPTIONAL_MEMBER(std::vector<float>, cellIhrF, {});
            DECODABLE_OPTIONAL_MEMBER(std::vector<float>, cellIfrM, {});
            DECODABLE_OPTIONAL_MEMBER(std::vector<float>, cellIfrF, {});
            END_MEMBER_DECLARATIONS();
        };

        struct PopulationProvenance : public jsond::JSONDecodable<PopulationProvenance> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_OPTIONAL_MEMBER(std::string, source, "");
            DECODABLE_OPTIONAL_MEMBER(std::string, sha256, "");
            DECODABLE_OPTIONAL_MEMBER(int, residents, 0);
            DECODABLE_OPTIONAL_MEMBER(std::vector<PopulationBand>, bands, {});
            END_MEMBER_DECLARATIONS();
        };

        struct SingleState : public jsond::JSONDecodable<SingleState> {
            BEGIN_MEMBER_DECLARATIONS();
            DECODABLE_MEMBER(std::string, stateName);
            DECODABLE_MEMBER(std::string, WB);
            DECODABLE_MEMBER(float, infectious);
            DECODABLE_MEMBER(float, accuracyPCR);
            DECODABLE_MEMBER(float, accuracyAntigen);
            END_MEMBER_DECLARATIONS();
        };

        BEGIN_MEMBER_DECLARATIONS();
        DECODABLE_MEMBER(StateInformation, stateInformation);
        DECODABLE_OPTIONAL_MEMBER(PopulationProvenance, populationProvenance, {});
        DECODABLE_MEMBER(std::vector<ProgressionFile>, transitionMatrices);
        DECODABLE_MEMBER(std::vector<SingleState>, states);
        END_MEMBER_DECLARATIONS();
    };

}// namespace parser