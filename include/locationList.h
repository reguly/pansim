#pragma once
#include <vector>
#include "globalStates.h"
#include "agent.h"
#include <cmath>
#include <algorithm>
#include <iterator>
#include <random>
#include "randomGenerator.h"
#include "statistics.h"
#include "datatypes.h"
#include "timing.h"
#include "util.h"
#include <string>
#include "locationTypesFormat.h"
#include <map>
#include "IO/population/population.h"
#include "customExceptions.h"
#include "timeHandler.h"
#include <cxxopts.hpp>

template<typename SimulationType>
class LocationsList {
    using AgentType = Agent<typename SimulationType::AgentListType>;

    using PositionType = typename SimulationType::PositionType_t;
    using TypeOfLocation = typename SimulationType::TypeOfLocation_t;

    Statistic<typename SimulationType::PPState_t, AgentType> globalStats;

    LocationsList() = default;

    void reserve(std::size_t s) {
        position.reserve(s);
        locType.reserve(s);
        areas.reserve(s);
        capacity.reserve(s);
        states.reserve(s);
        quarantineUntil.reserve(s);
        closedUntil.reserve(s);
        essential.reserve(s);
    }

public:
    // the following vectors are the input data for locations in separated
    // vectors
    thrust::device_vector<TypeOfLocation> locType;
    thrust::device_vector<PositionType> position;
    thrust::device_vector<float> infectiousness;
    thrust::device_vector<unsigned> areas;
    thrust::device_vector<unsigned> capacity;
    thrust::device_vector<bool> states;// Closed/open or ON/OFF
    thrust::device_vector<unsigned> quarantineUntil;
    thrust::device_vector<unsigned> closedUntil;

    thrust::device_vector<unsigned> schools;
    thrust::device_vector<unsigned> classrooms;
    thrust::device_vector<unsigned> classroomOffsets;
    thrust::device_vector<uint8_t> essential;


    // indices of agents sorted by location, and sorted by agent index
    thrust::device_vector<unsigned> locationAgentList;
    // indices of locations of the agents sorted
    // by location, and sorted by agent index
    thrust::device_vector<unsigned> locationIdsOfAgents;
    // into locationAgentList
    thrust::device_vector<unsigned> locationListOffsets;

    std::map<unsigned, std::string> generalLocationTypes;

    unsigned tracked;

    [[nodiscard]] static LocationsList* getInstance() {
        static LocationsList instance;
        return &instance;
    }

    void initLocationTypes(const parser::LocationTypes& inputData);

    void initializeArgs(const cxxopts::ParseResult& result);

    // returns the index of the cemetery
    [[nodiscard]] unsigned initLocations(const population::Locations& inputData, const parser::LocationTypes& locTypes);

    void initialize();

    // TODO optimise randoms for performance
    static void infectAgents(thrust::device_vector<float>& infectionRatioAtLocations,
        thrust::device_vector<unsigned>& agentLocations,
        thrust::device_vector<bool>& infectionAtLocation,
        thrust::device_vector<unsigned>& newlyInfectedAgents,
        bool flagInfectionsAtLocation,
        Timehandler& simTime,
        uint8_t variant,
        double sheddingShape = 0.0,
        const float* traitInfectiousness = nullptr,
        const float* traitSusceptibility = nullptr,
        const uint8_t* isGuest = nullptr,         // --homeGuestWeight: agents who are guests at a home in this step
        const float* guestInfectionRatio = nullptr) {// and the chance of infection for guests, per location
        auto& ppstates = SimulationType::AgentListType::getInstance()->PPValues;
        auto& agentStats = SimulationType::AgentListType::getInstance()->agentStats;
        auto& agentMeta = SimulationType::AgentListType::getInstance()->agentMetaData;
        unsigned timestamp = simTime.getTimestamp();
        unsigned tracked2 = getInstance()->tracked;
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(ppstates.begin(),
                             thrust::make_permutation_iterator(infectionRatioAtLocations.begin(), agentLocations.begin()),
                             thrust::make_permutation_iterator(getInstance()->locType.begin(), agentLocations.begin()),
                             agentStats.begin(),
                             agentMeta.begin(),
                             agentLocations.begin(),
                             thrust::make_counting_iterator<unsigned>(0),
                             thrust::make_permutation_iterator(infectionAtLocation.begin(), agentLocations.begin()),
                             newlyInfectedAgents.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(ppstates.end(),
                thrust::make_permutation_iterator(infectionRatioAtLocations.begin(), agentLocations.end()),
                thrust::make_permutation_iterator(getInstance()->locType.begin(), agentLocations.end()),
                agentStats.end(),
                agentMeta.end(),
                agentLocations.end(),
                thrust::make_counting_iterator<unsigned>(0) + ppstates.size(),
                thrust::make_permutation_iterator(infectionAtLocation.begin(), agentLocations.end()),
                newlyInfectedAgents.begin() + ppstates.size())),
            [timestamp, tracked2, flagInfectionsAtLocation, variant, sheddingShape, traitInfectiousness, traitSusceptibility, isGuest, guestInfectionRatio] HD(
                thrust::tuple<typename SimulationType::PPState_t&,
                float&,
                TypeOfLocation&,
                AgentStats&,
                typename SimulationType::AgentMeta_t&,
                unsigned&,
                unsigned,
                bool&,
                unsigned&> tuple) {
                auto& ppstate = thrust::get<0>(tuple);
                float infectionRatio = thrust::get<1>(tuple);
                TypeOfLocation& locType = thrust::get<2>(tuple);
                auto& agentStat = thrust::get<3>(tuple);
                auto& meta = thrust::get<4>(tuple);
                unsigned& agentLocation = thrust::get<5>(tuple);
                unsigned agentID = thrust::get<6>(tuple);
                bool& infectionAtLocation = thrust::get<7>(tuple);
                unsigned& newlyInfectedAgent = thrust::get<8>(tuple);
                if (isGuest != nullptr && isGuest[agentID] != 0) infectionRatio = guestInfectionRatio[agentLocation];
                float susc = ppstate.getSusceptible(variant);
                if (susc > 0.0f) {
                    float prob = infectionRatio * susc;
                    if (traitSusceptibility != nullptr && prob > 0.0f && prob < 1.0f) {
                        float w = traitSusceptibility[agentID];
                        prob = -expm1f(w * log1pf(-prob));
                    }
                    if (RandomGenerator::randomUnit() < prob) {
                        float btMult = meta.getBreakthroughInfScaling(variant);
                        ppstate.gotInfected(variant);
                        ppstate.setBreakthroughInfMultiplier(btMult);
                        float shed = 1.0f;
                        if (traitInfectiousness != nullptr) {
                            shed = traitInfectiousness[agentID];
                        } else if (sheddingShape > 0.0) {
                            shed = static_cast<float>(RandomGenerator::gammaMeanOne(sheddingShape));
                        }
                        ppstate.setShedMultiplier(shed);
                        agentStat.shedMultiplier = shed;
                        agentStat.breakthroughInfMultiplier = btMult;
                        agentStat.symptomOnsetTimestamp = 0xffffffffu;
                        agentStat.infectedTimestamp = timestamp;
                        agentStat.infectedCount++;
                        agentStat.infectedLocation = agentLocation;
                        agentStat.worstState = ppstate.getStateIdx();
                        agentStat.worstStateTimestamp = timestamp;
                        agentStat.variant |= 1u << variant;
                        if (flagInfectionsAtLocation) {
                            infectionAtLocation = true;
                            newlyInfectedAgent = 1;
                        }
                        if (agentID == tracked2) {
                            printf("Agent %d got infected with variant %d at location %d of type %d at timestamp %d\n",
                                agentID,
                                variant,
                                agentLocation,
                                locType,
                                timestamp);
                        }
                    }
                }
            });
    }

    const std::vector<unsigned>& refreshAndGetStatistic();
};
