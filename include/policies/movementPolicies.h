#pragma once
#include "npiMovement.h"
#include <iostream>
#include "timeHandler.h"
#include "datatypes.h"
#include "cxxopts.hpp"
#include "operators.h"
#include "locationTypesFormat.h"
#include "hospitalStays.h"

template<typename SimulationType>
class NoMovement {
public:
    thrust::device_vector<uint64_t> npiLocationScope;
    thrust::device_vector<uint64_t> npiAgentScope;
    void setNpiMovementRules(const npi::MovementRules&) {}
    // add program parameters if we need any, this function got called already
    // from Simulation
    static void addProgramParameters(cxxopts::Options& options) {}
    void initializeArgs(const cxxopts::ParseResult& result) {}
    void init(const parser::LocationTypes& data, unsigned cemeteryID) {}

    void planLocations(Timehandler simTime, unsigned timeStep) {}
    void movement(Timehandler simTime, unsigned timeStep) {}
};

template<typename SimulationType>
class DummyMovement {
protected:
    thrust::device_vector<unsigned> stepsUntilMove;

public:
    thrust::device_vector<uint64_t> npiLocationScope;
    thrust::device_vector<uint64_t> npiAgentScope;
    void setNpiMovementRules(const npi::MovementRules&) {}
    // add program parameters if we need any, this function got called already
    // from Simulation
    static void addProgramParameters(cxxopts::Options& options) {}
    void initializeArgs(const cxxopts::ParseResult& result) {}
    void init(const parser::LocationTypes& data, unsigned cemeteryID) {}

    void planLocations(Timehandler simTime, unsigned timeStep) {
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;
        unsigned numberOfAgents = agentLocations.size();

        if (stepsUntilMove.size() == 0) stepsUntilMove.resize(numberOfAgents);
        thrust::fill(stepsUntilMove.begin(), stepsUntilMove.end(), 0u);
    }

    void movement(Timehandler simTime, unsigned timeStep) {
        PROFILE_FUNCTION();
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& locationAgentList = realThis->locs->locationAgentList;
        thrust::device_vector<unsigned>& locationListOffsets = realThis->locs->locationListOffsets;
        thrust::device_vector<unsigned>& locationIdsOfAgents = realThis->locs->locationIdsOfAgents;
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;
        unsigned numberOfAgents = agentLocations.size();
        unsigned numberOfLocations = locationListOffsets.size() - 1;

        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(agentLocations.begin(), stepsUntilMove.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(agentLocations.end(), stepsUntilMove.end())),
            [numberOfLocations] HD(thrust::tuple<unsigned&, unsigned&> tuple) {
                auto& location = thrust::get<0>(tuple);
                auto& stepsUntilMove = thrust::get<1>(tuple);
                if (stepsUntilMove == 0) {
                    location = RandomGenerator::randomUnsigned(numberOfLocations);
                    stepsUntilMove = RandomGenerator::randomUnsigned(144 / 4);// Move 4 times per day on average
                }
                stepsUntilMove--;
            });
        Util::updatePerLocationAgentLists(agentLocations, locationIdsOfAgents, locationAgentList, locationListOffsets);
    }
};

namespace RealMovementOps {
    constexpr unsigned noWorkNoRequest = std::numeric_limits<unsigned>::max();
    constexpr unsigned noWorkNeedsSelection = std::numeric_limits<unsigned>::max() - 1;

    [[nodiscard]] inline HD unsigned findActualLocationForType(unsigned agent,
        unsigned locType,
        unsigned long* locationOffsetPtr,
        unsigned* possibleLocationsPtr,
        uint8_t* possibleTypesPtr,
        unsigned homeType,
        unsigned schoolType,
        unsigned workType,
        int retry,
        bool* locationStatesPtr) {
        if (locType == homeType || locType == schoolType || locType == workType) {
            for (unsigned long i = locationOffsetPtr[agent]; i < locationOffsetPtr[agent + 1]; i++) {
                if (locType == possibleTypesPtr[i]) return possibleLocationsPtr[i];
            }
            return std::numeric_limits<unsigned>::max();
        }
        // count number of possible locations
        unsigned counter = 0;
        unsigned long pos = 0;
        for (unsigned long i = locationOffsetPtr[agent]; i < locationOffsetPtr[agent + 1]; i++) {
            if (locType == possibleTypesPtr[i]) {
                if (counter == 0) pos = i;
                counter++;
            }
        }
        if (counter == 1)
            return possibleLocationsPtr[pos];
        else if (counter > 1) {
            // Pick one at random
            unsigned counter2 = counter;
            unsigned randIdx = counter2;
            while (true) {
                while (randIdx == counter2) randIdx = RandomGenerator::randomUnsigned(counter);
                counter2 = 0;
                for (unsigned long i = pos; i < locationOffsetPtr[agent + 1]; i++) {
                    if (locType == possibleTypesPtr[i]) {
                        if (counter2 == randIdx) {
                            if (retry && locationStatesPtr[possibleLocationsPtr[i]] == false) {
                                retry = 0;
                                break;
                            } else
                                return possibleLocationsPtr[i];
                        }
                        counter2++;
                    }
                }
            }
        }
        return std::numeric_limits<unsigned>::max();

        // printf("locType %d not found for agent %d - locationOffsets:
        // %d-%d\n", locType, agent, locationOffsetPtr[agent],
        // locationOffsetPtr[agent+1]);
    }

    // The home, school or (main) workplace of an agent; max: none
    struct PlaceOfRole {
        unsigned role;
        unsigned long* locationOffsetPtr;
        unsigned* possibleLocationsPtr;
        uint8_t* possibleTypesPtr;
        unsigned homeType, schoolType, workType;
        HD unsigned operator()(unsigned i) const {
            return findActualLocationForType(i, role, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, homeType, schoolType, workType, 0, nullptr);
        }
    };

    template<typename PPState, typename AgentMeta, typename LocationType>
    struct MovementArguments {
        MovementArguments() : simTime(0u) {}
        unsigned* stepsUntilMovePtr;
        PPState* agentStatesPtr;
        AgentMeta* agentMetaDataPtr;
        unsigned* agentTypesPtr;
        bool* diagnosedPtr;
        bool* quarantinedPtr;
        AgentStats* agentStatsPtr;
        unsigned* eventOffsetPtr;
        AgentTypeList::Event* eventsPtr;
        unsigned* agentLocationsPtr;
        unsigned long* locationOffsetPtr;
        unsigned* possibleLocationsPtr;
        uint8_t* possibleTypesPtr;
        bool* locationStatesPtr;
        bool* stayedHomePtr;
        unsigned* closedUntilPtr;
        unsigned* locationCapacitiesPtr;
        unsigned* locationQuarantineUntilPtr;      // written during the step (raiseQuarantineUntil only)
        const unsigned* locationQuarantineStartPtr;// the same values at the start of the step: read these
        unsigned quarantinePolicy;
        unsigned quarantineLength;
        unsigned* workCasesPtr;                // per location: new cases among its workers since midnight (--workQuarantine contacts)
        const unsigned* homeQuarantineLiftedPtr;// see AgentList; nullptr: nobody
        bool residentsApart;// --workQuarantine contacts: a case among the residents of a care home or prison confines the residents, not the staff
        Days day;
        unsigned hospitalType;
        unsigned hospitalKindType[HospitalStays::MAX_KINDS];// list entry of the ward for a short and a long stay
        unsigned hospitalCovidType;                         // list entry of the ward for COVID patients; the same as hospitalType if they have none of their own
        unsigned homeType;
        unsigned publicPlaceType;
        unsigned doctorType;
        TimeDay simTime;
        unsigned timeStep;
        unsigned timestamp;
        unsigned tracked;
        unsigned cemeteryLoc;
        unsigned schoolType;
        unsigned classroomType;
        unsigned workType;
        LocationType* locationTypePtr;
        uint8_t* noWorkAgentPtr;
        uint8_t* essentialLocPtr;
        unsigned curfewBegin;
        unsigned curfewEnd;
        bool enableCurfew;
        unsigned schoolAgeRestriction;
        bool quarantineImmuneActive;
        bool lockdownNonvaccActive;
        npi::MovementState npi;// typed interventions acting on movement (docs/INTERVENTIONS.md)
        const uint64_t* locationScopePtr = nullptr;// region codes of each location (bits), when rules have a scope
        const uint64_t* agentScopePtr = nullptr;   // region codes of each agent's home
    };

    // The place of a person's list for this kind of stay; without one, the ordinary hospital
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD unsigned findHospital(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a, unsigned type) {
        unsigned found = findActualLocationForType(i, type, a.locationOffsetPtr, a.possibleLocationsPtr, a.possibleTypesPtr,
            a.homeType, a.schoolType, a.workType, 0, nullptr);
        if (found == std::numeric_limits<unsigned>::max() && type != a.hospitalType)
            found = findActualLocationForType(i, a.hospitalType, a.locationOffsetPtr, a.possibleLocationsPtr, a.possibleTypesPtr,
                a.homeType, a.schoolType, a.workType, 0, nullptr);
        return found;
    }

    // People with several workplaces (several entries of the work type, the first one is the main one): one of them at random for
    // each time at work. Who is already at one of them stays there.
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD unsigned pickWorkplace(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a, unsigned first) {
        unsigned count = 0;
        for (unsigned long k = a.locationOffsetPtr[i]; k < a.locationOffsetPtr[i + 1]; k++) {
            if (a.possibleTypesPtr[k] != a.workType) continue;
            if (a.possibleLocationsPtr[k] == a.agentLocationsPtr[i]) return a.agentLocationsPtr[i];
            count++;
        }
        if (count < 2) return first;
        unsigned pick = RandomGenerator::randomUnsigned(count);
        if (pick >= count) pick = count - 1;
        for (unsigned long k = a.locationOffsetPtr[i]; k < a.locationOffsetPtr[i + 1]; k++)
            if (a.possibleTypesPtr[k] == a.workType && pick-- == 0) return a.possibleLocationsPtr[k];
        return first;
    }

    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD uint64_t agentScope(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        return a.agentScopePtr != nullptr ? a.agentScopePtr[i] : 0;
    }
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD uint64_t locationScope(unsigned l, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        return a.locationScopePtr != nullptr ? a.locationScopePtr[l] : 0;
    }

    // The curfew that applies to agent i: a typed curfew (the last listed active one whose scope contains the agent's
    // home, if the agent complies), or else the global curfew of legacy rules and control flags. The legacy curfew's
    // windows are evening-to-morning, and agent type index 6 (ID 7, afternoon shift) may stay at work.
    struct CurfewView {
        bool active = false;
        unsigned begin = 0, end = 0;// time steps of the day
        bool sameDayWindow = false; // a window inside one day (begin < end) is honoured (typed curfews)
        uint64_t exemptAgentTypes = 0;
    };
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD CurfewView agentCurfew(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        CurfewView v;
        if (a.npi.numCurfews > 0) {
            int k = npi::typedCurfewFor(i, a.npi.curfews, a.npi.numCurfews, agentScope(i, a));
            if (k >= 0) {
                const npi::CurfewRule& c = a.npi.curfews[k];
                v.active = true;
                v.begin = c.begin;
                v.end = c.end;
                v.sameDayWindow = true;
                v.exemptAgentTypes = c.exemptAgentTypes;
            }
        } else if (a.enableCurfew) {
            v.active = true;
            v.begin = a.curfewBegin;
            v.end = a.curfewEnd;
            v.exemptAgentTypes = uint64_t(1) << 6;
        }
        return v;
    }

    // Whether agent i is at a workplace of its own; some have several (several entries of the work type).
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD bool atOneOfItsWorkplaces(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        for (unsigned long j = a.locationOffsetPtr[i]; j < a.locationOffsetPtr[i + 1]; j++)
            if (a.possibleTypesPtr[j] == a.workType && a.possibleLocationsPtr[j] == a.agentLocationsPtr[i]) return true;
        return false;
    }

    // Steps an agent sent home at the start of a curfew stays there.
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD unsigned curfewHoldSteps(const CurfewView& c, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        if (c.sameDayWindow && c.begin <= c.end) return c.end - c.begin;
        return a.simTime.getStepsUntilMidnight(a.timeStep);
    }

    // Whether time step 'now' (steps since midnight) lies inside the curfew window.
    inline HD bool inCurfewWindow(const CurfewView& c, unsigned now) {
        if (c.sameDayWindow && c.begin == c.end) return false;
        if (c.sameDayWindow && c.begin < c.end) return c.begin <= now && now < c.end;
        return c.begin <= now || c.end > now;
    }

    inline HD bool isCurfewExempt(const CurfewView& c, unsigned agentType) {
        return agentType < 64 && ((c.exemptAgentTypes >> agentType) & 1u);
    }

    // True if a typed intervention (teleworking, closed workplace for workers, stay-home, access certificate,
    // capacity limit, opening hours) keeps agent i from visiting newLocation. Called only when a.npi.anyActive.
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD bool npiBlocksVisit(unsigned i, unsigned newLocation, unsigned newLocationType,
        MovementArguments<PPState, AgentMeta, LocationType>& a) {
        if (newLocationType == a.homeType || newLocation == std::numeric_limits<unsigned>::max()) return false;
        const npi::MovementState& n = a.npi;
        const bool essential = a.essentialLocPtr[newLocation] != 0;
        const uint64_t myScope = agentScope(i, a);
        if (newLocationType == a.workType) {
            if (n.numWorkClosures > 0 && a.locationStatesPtr[newLocation] == false) {
                const unsigned actualType = a.locationTypePtr[newLocation];
                const uint64_t actualTypeBit = actualType < 64 ? (uint64_t(1) << actualType) : 0;
                const uint64_t where = locationScope(newLocation, a);
                for (unsigned k = 0; k < n.numWorkClosures; k++)
                    if ((n.workClosures[k].types & actualTypeBit) && npi::inScope(where, n.workClosures[k].scope)) return true;
            }
            if (n.numTelework > 0) {
                float draw = npi::unitHash(i, npi::teleworkSalt, 0u);
                for (unsigned k = 0; k < n.numTelework; k++) {
                    const npi::TeleworkRule& t = n.telework[k];
                    if ((!essential || t.includeEssential) && npi::inScope(myScope, t.scope) && draw < t.share) return true;
                }
            }
        }
        const uint64_t typeBit = newLocationType < 64 ? (uint64_t(1) << newLocationType) : 0;
        for (unsigned k = 0; k < n.numStayHome; k++) {
            const npi::StayHomeTarget& t = n.stayHome[k];
            unsigned age = a.agentMetaDataPtr[i].getAge();
            unsigned agentType = a.agentTypesPtr[i];
            bool vaccinated = a.agentStatsPtr[i].immunizationTimestamp != 0;
            bool targeted = age >= t.ageMin && age <= t.ageMax
                            && (t.preconditionMask == 0 || ((t.preconditionMask >> a.agentMetaDataPtr[i].getPrecondIdx()) & 1u))
                            && (t.agentTypeMask == 0 || (agentType < 64 && ((t.agentTypeMask >> agentType) & 1u)))
                            && (t.vaccinated < 0 || vaccinated == (t.vaccinated == 1)) && npi::inScope(myScope, t.scope)
                            && npi::complies(i, t.salt, t.adherence);
            if (targeted && (t.allowedTypes & typeBit) == 0) return true;
        }
        if (n.numLocationRules > 0) {
            const uint64_t where = locationScope(newLocation, a);
            const unsigned now = a.simTime.getMinutes() / a.timeStep;
            const unsigned actualType = a.locationTypePtr[newLocation];
            const uint64_t actualTypeBit = actualType < 64 ? (uint64_t(1) << actualType) : 0;
            float capacityDraw = -1.0f;
            for (unsigned k = 0; k < n.numLocationRules; k++) {
                const npi::LocationRule& r = n.locationRules[k];
                const uint64_t ruleTypeBit = r.kind == npi::OpeningHoursRule ? actualTypeBit : typeBit;
                if ((r.types & ruleTypeBit) == 0 || (essential && !r.includeEssential) || !npi::inScope(where, r.scope)) continue;
                switch (r.kind) {
                case npi::CertificateRule:
                    if (a.agentStatsPtr[i].immunizationTimestamp == 0// never vaccinated
                        && !(r.acceptRecovered && a.agentStatsPtr[i].recoveredTimestamp <= a.timestamp)
                        && npi::complies(i, r.salt, r.adherence))
                        return true;
                    break;
                case npi::CapacityRule:
                    if (capacityDraw < 0.0f) capacityDraw = npi::unitHash(i, newLocation ^ npi::capacitySalt, n.day);
                    if (capacityDraw >= r.share) return true;
                    break;
                case npi::OpeningHoursRule:
                    if (npi::inDailyWindow(now, r.closedFrom, r.closedUntil)) return true;
                    break;
                }
            }
        }
        return false;
    }

    // At the step an opening-hours window starts, agents at a location it closes go home (and choose their next
    // activity at the next step). Skips dead, hospitalized, and quarantined agents, and agents already at their home.
    // Called only when a.npi.anyOpeningHours.
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD bool npiClosingTime(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a, unsigned& homeOut) {
        if (a.quarantinedPtr[i]) return false;
        states::WBStates wBState = a.agentStatesPtr[i].getWBState();
        if (wBState == states::WBStates::D || wBState == states::WBStates::S) return false;
        if (a.agentStatsPtr[i].hospitalizedTimestamp <= a.timestamp && a.agentStatsPtr[i].hospitalizedUntilTimestamp > a.timestamp)
            return false;
        const unsigned loc = a.agentLocationsPtr[i];
        const unsigned type = a.locationTypePtr[loc];
        if (type == a.homeType || type >= 64) return false;
        const bool essential = a.essentialLocPtr[loc] != 0;
        const unsigned now = a.simTime.getMinutes() / a.timeStep;
        bool closing = false;
        for (unsigned k = 0; k < a.npi.numLocationRules; k++) {
            const npi::LocationRule& r = a.npi.locationRules[k];
            if (r.kind == npi::OpeningHoursRule && r.closedFrom != r.closedUntil && now == r.closedFrom
                && ((r.types >> type) & 1u) && (!essential || r.includeEssential)
                && npi::inScope(locationScope(loc, a), r.scope)) {
                closing = true;
                break;
            }
        }
        if (!closing) return false;
        homeOut = RealMovementOps::findActualLocationForType(i,
            a.homeType,
            a.locationOffsetPtr,
            a.possibleLocationsPtr,
            a.possibleTypesPtr,
            a.homeType,
            a.schoolType,
            a.workType,
            0,
            nullptr);
        return loc != homeOut;
    }

    // Agents of one step may flag the same location for quarantine. Writes only ever extend the quarantine (max),
    // atomically, and reads use the values from the start of the step, so the result does not depend on the order
    // in which agents are processed (GPU threads, OpenMP threads).
    inline HD void raiseQuarantineUntil(unsigned* location, unsigned until) {
#ifdef __CUDA_ARCH__
        atomicMax(location, until);
#else
        unsigned current = __atomic_load_n(location, __ATOMIC_RELAXED);
        while (current < until
               && !__atomic_compare_exchange_n(location, &current, until, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
#endif
    }

    inline HD void addCase(unsigned* counter) {
#ifdef __CUDA_ARCH__
        atomicAdd(counter, 1u);
#else
        __atomic_fetch_add(counter, 1u, __ATOMIC_RELAXED);
#endif
    }

    // Whether the quarantine of its own home does not hold agent i, because tests let it out
    template<typename PPState, typename AgentMeta, typename LocationType>
    inline HD bool homeQuarantineLifted(unsigned i, unsigned location, unsigned home, const MovementArguments<PPState, AgentMeta, LocationType>& a) {
        return a.homeQuarantineLiftedPtr != nullptr && location == home && a.locationQuarantineStartPtr[location] <= a.homeQuarantineLiftedPtr[i];
    }

    template<typename PPState, typename AgentMeta, typename LocationType>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        quarantineAgent(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a, unsigned until, bool quarantineImmuneActive) {
        //No quarantining
        if (a.quarantinePolicy == 0) return;
        //No quarantine: If "immune" due to previous diagnosis, and we are not quarantining immune
        if (a.agentStatsPtr[i].diagnosedTimestamp > 0 && a.agentStatesPtr[i].isInfected() == false && quarantineImmuneActive == false) return;
        //No quarantine: If "immune" due to vaccination, not currently diagnosed, and we are not quarantining immune
        if (!a.diagnosedPtr[i] && a.agentStatsPtr[i].immunizationTimestamp > 0 && quarantineImmuneActive == false) return;
        a.quarantinedPtr[i] = true;
        a.agentStatsPtr[i].quarantinedTimestamp = a.timestamp;
        unsigned previousQuarantineUntil = a.agentStatsPtr[i].quarantinedUntilTimestamp;
        a.agentStatsPtr[i].quarantinedUntilTimestamp = until;
        a.agentStatsPtr[i].daysInQuarantine += (until - a.timestamp) / (24 * 60 / a.timeStep);

        // If agent was also diagnosed (is sick with COVID)
        if (a.diagnosedPtr[i]) {
            // Place home under quarantine
            unsigned myHome = RealMovementOps::findActualLocationForType(i,
                a.homeType,
                a.locationOffsetPtr,
                a.possibleLocationsPtr,
                a.possibleTypesPtr,
                a.homeType,
                a.schoolType,
                a.workType,
                0,
                nullptr);
            if (a.quarantinePolicy > 1) {// Home under quarantine for 2 weeks from now
                RealMovementOps::raiseQuarantineUntil(&a.locationQuarantineUntilPtr[myHome], until);// TODO: quarantine period
                if (i == a.tracked) printf("\tFlagging home as quarantined: %d\n", myHome);
                // if (myHome==2149) printf("LOCATION 2149 quarantined until %d
                // because agent %d got
                // hospitalized\n",a.locationQuarantineUntilPtr[myHome],i);
            }// Place work/classroom under quarantine
            if (a.quarantinePolicy > 2 && previousQuarantineUntil < a.timestamp) {
                unsigned classroom = RealMovementOps::findActualLocationForType(i,
                    a.classroomType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                unsigned work = RealMovementOps::findActualLocationForType(i,
                    a.workType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                unsigned toClose[2] = { classroom, work };
                for (unsigned loc : toClose) {
                    // At work the contacts of the case are quarantined next midnight, not the whole site. A case counts once:
                    // an illness may outlast the first quarantine.
                    if (a.residentsApart && loc == work && loc != std::numeric_limits<unsigned>::max() && a.locationTypePtr[loc] != a.classroomType
                        && a.locationTypePtr[loc] != a.schoolType) {
                        if (a.locationStatesPtr[loc] == true && a.closedUntilPtr[loc] < a.timestamp
                            && a.agentStatsPtr[i].diagnosedTimestamp + 24 * 60 / a.timeStep >= a.timestamp)
                            RealMovementOps::addCase(&a.workCasesPtr[loc]);
                        continue;
                    }
                    if (loc != std::numeric_limits<unsigned>::max()
                        && (a.locationTypePtr[loc] == a.workType || a.locationTypePtr[loc] == a.classroomType)
                        // only quarantining work & classrooms
                        //&& a.locationTypePtr[loc] != a.doctorType
                        //&& a.locationTypePtr[loc] != a.hospitalType
                        && a.locationQuarantineStartPtr[loc] < a.timestamp && a.locationStatesPtr[loc] == true
                        && a.closedUntilPtr[loc] < a.timestamp) {
                        if (i == a.tracked) printf("\tFlagging work/classroom as quarantined: %d\n", loc);
                        RealMovementOps::raiseQuarantineUntil(&a.locationQuarantineUntilPtr[loc], until);// TODO: quarantine period
                    }
                }
            }
        }
    }

    template<typename PPState, typename AgentMeta, typename LocationType>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        checkLarger(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        /*      if (a.stepsUntilMovePtr[i] >  a.simTime.getStepsUntilMidnight(a.timeStep)) {
            printf("WARN LARGER %d > %d\n", a.stepsUntilMovePtr[i],  a.simTime.getStepsUntilMidnight(a.timeStep));
        }*/
    }

    template<typename PPState, typename AgentMeta, typename LocationType>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        doMovement(unsigned i, MovementArguments<PPState, AgentMeta, LocationType>& a) {
        unsigned& agentType = a.agentTypesPtr[i];

        // if not dead or not in hospital (covid or non-covid) go home at curfew
        const RealMovementOps::CurfewView curfew = RealMovementOps::agentCurfew(i, a);
        if (curfew.active && curfew.begin == a.simTime.getMinutes() / a.timeStep) {
            states::WBStates wBState = a.agentStatesPtr[i].getWBState();
            bool deadOrHospitalized = (wBState == states::WBStates::D || wBState == states::WBStates::S);
            bool hospitalizedWithNonCOVID = (a.agentStatsPtr[i].hospitalizedTimestamp <= a.timestamp
                                             && a.agentStatsPtr[i].hospitalizedUntilTimestamp > a.timestamp);
            if (!deadOrHospitalized && !hospitalizedWithNonCOVID) {
                if (RealMovementOps::isCurfewExempt(curfew, agentType)) {// afternoon shift worker (legacy: agent type 7)
                    // if currently at work, do nothing
                    unsigned workplace = RealMovementOps::findActualLocationForType(i,
                        a.workType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                    // if not at workplace, or no open workplace, move home (and hold if no open workplace)
                    const bool noOpenWorkplace =
                        workplace == std::numeric_limits<unsigned>::max() || a.locationStatesPtr[workplace] == false;
                    if (!RealMovementOps::atOneOfItsWorkplaces(i, a) || noOpenWorkplace) {
                        a.agentLocationsPtr[i] = RealMovementOps::findActualLocationForType(i,
                            a.homeType,
                            a.locationOffsetPtr,
                            a.possibleLocationsPtr,
                            a.possibleTypesPtr,
                            a.homeType,
                            a.schoolType,
                            a.workType,
                            0,
                            nullptr);
                        if (noOpenWorkplace) {
                            a.stepsUntilMovePtr[i] = RealMovementOps::curfewHoldSteps(curfew, a);
                            return;        
                        } 
                    }

                } else {
                    a.stepsUntilMovePtr[i] = RealMovementOps::curfewHoldSteps(curfew, a);
                    a.agentLocationsPtr[i] = RealMovementOps::findActualLocationForType(i,
                        a.homeType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                    if (a.tracked == i)
                        printf("Agent %d day %d at %d:%d WBState %d moved to home %d due to curfew\n",
                            i,
                            (int)a.day,
                            a.simTime.getMinutes() / 60,
                            a.simTime.getMinutes() % 60,
                            (int)wBState,
                            a.agentLocationsPtr[i]);
                    return;
                }
            }
        }

        // Closing time of an opening-hours rule: leave the venue, choose the next activity at the next step
        // (preserving any active curfew hold so openingHours at midnight cannot release a curfewed agent).
        if (a.npi.anyOpeningHours) {
            unsigned closingHome = 0;
            if (RealMovementOps::npiClosingTime(i, a, closingHome)) {
                a.agentLocationsPtr[i] = closingHome;
                bool underCurfewHold = curfew.active && !RealMovementOps::isCurfewExempt(curfew, agentType)
                                       && RealMovementOps::inCurfewWindow(curfew, a.simTime.getMinutes() / a.timeStep)
                                       && a.stepsUntilMovePtr[i] > 0;
                if (underCurfewHold)
                    a.stepsUntilMovePtr[i]--;
                else
                    a.stepsUntilMovePtr[i] = 0;
                return;
            }
        }

        if (a.stepsUntilMovePtr[i] > 0) {
            a.stepsUntilMovePtr[i]--;
            return;
        }

        //Check if quarantine is over
        if (a.agentStatsPtr[i].quarantinedUntilTimestamp <= a.timestamp) { a.quarantinedPtr[i] = false; }

        states::WBStates wBState = a.agentStatesPtr[i].getWBState();
        if (wBState == states::WBStates::D) {// If dead, do not go anywhere
            a.stepsUntilMovePtr[i] = std::numeric_limits<unsigned>::max();
            a.agentLocationsPtr[i] = a.cemeteryLoc;
            return;
        }

        unsigned agentHome = RealMovementOps::findActualLocationForType(i,
            a.homeType,
            a.locationOffsetPtr,
            a.possibleLocationsPtr,
            a.possibleTypesPtr,
            a.homeType,
            a.schoolType,
            a.workType,
            0,
            nullptr);

        // if non-COVID hospitalization, go to hospital
        if (a.agentStatsPtr[i].hospitalizedTimestamp <= a.timestamp
            && a.agentStatsPtr[i].hospitalizedUntilTimestamp > a.timestamp && wBState != states::WBStates::S
            && wBState != states::WBStates::D) {

            a.stepsUntilMovePtr[i] = MIN(
                a.agentStatsPtr[i].hospitalizedUntilTimestamp - a.timestamp - 1, a.simTime.getStepsUntilMidnight(a.timeStep));
            // the same ward for the whole stay
            if (a.agentStatsPtr[i].hospitalLocation == std::numeric_limits<unsigned>::max())
                a.agentStatsPtr[i].hospitalLocation =
                    RealMovementOps::findHospital(i, a, a.hospitalKindType[a.agentStatsPtr[i].hospitalStayKind]);
            a.agentLocationsPtr[i] = a.agentStatsPtr[i].hospitalLocation;
            //Diagnose with COVID if infected
            if (!a.diagnosedPtr[i] && a.agentStatesPtr[i].isInfectious()) {
                a.diagnosedPtr[i] = true;
                a.agentStatsPtr[i].diagnosedTimestamp = a.timestamp;
                if (a.simTime.getStepsUntilMidnight(a.timeStep) == 24 * 60 / a.timeStep)// is it midnight
                    a.agentStatsPtr[i].diagnosedTimestamp++;// shift timestamp by 1 to avoid
                                                            // being counted as random test in
                                                            // TestingPolicy

                if (i == a.tracked) printf("\tDiagnosed at location %d\n", a.agentLocationsPtr[i]);

                RealMovementOps::quarantineAgent(i,
                    a,
                    a.timestamp + a.quarantineLength * 24 * 60 / a.timeStep, a.quarantineImmuneActive);
            }

            if (i == a.tracked) {
                printf(
                    "Agent %d of type %d day %d at %d:%d WBState %d in hospital %d due to non-COVID hospitalization between "
                    "%d-%d\n",
                    i,
                    agentType + 1,
                    (int)a.day,
                    a.simTime.getMinutes() / 60,
                    a.simTime.getMinutes() % 60,
                    (int)wBState,
                    a.agentLocationsPtr[i],
                    a.agentStatsPtr[i].hospitalizedTimestamp,
                    a.agentStatsPtr[i].hospitalizedUntilTimestamp);
            }
            checkLarger(i, a);
            return;
        }

        if (wBState == states::WBStates::S) {// go to hospital if in serious condition
            a.stepsUntilMovePtr[i] = a.simTime.getStepsUntilMidnight(a.timeStep);
            // the same ward for the whole stay; patients of another ward move if COVID patients have wards of their own, or from a long stay
            const bool ownWards = a.hospitalCovidType != a.hospitalType;
            if (a.agentStatsPtr[i].hospitalLocation == std::numeric_limits<unsigned>::max() || a.agentStatsPtr[i].hospitalStayKind != 0
                || (ownWards && !a.agentStatsPtr[i].hospitalForCovid)) {
                a.agentStatsPtr[i].hospitalStayKind = 0;
                a.agentStatsPtr[i].hospitalForCovid = true;
                a.agentStatsPtr[i].hospitalLocation = RealMovementOps::findHospital(i, a, a.hospitalCovidType);
            }
            a.agentLocationsPtr[i] = a.agentStatsPtr[i].hospitalLocation;
            if (i == a.tracked) {
                printf(
                    "Agent %d of type %d day %d at %d:%d WBState %d in "
                    "hospital %d\n",
                    i,
                    agentType + 1,
                    (int)a.day,
                    a.simTime.getMinutes() / 60,
                    a.simTime.getMinutes() % 60,
                    (int)wBState,
                    a.agentLocationsPtr[i]);
            }
            // If not diagnosed before, diagnose & quarantine
            if (!a.diagnosedPtr[i] && a.agentStatesPtr[i].isInfectious()) {
                a.diagnosedPtr[i] = true;
                a.agentStatsPtr[i].diagnosedTimestamp = a.timestamp;
                if (a.simTime.getStepsUntilMidnight(a.timeStep) == 24 * 60 / a.timeStep)// is it midnight, and agent got S
                                                                                        // due to disease progression?
                    a.agentStatsPtr[i].diagnosedTimestamp++;// shift timestamp by 1 to avoid
                                                            // being counted as random test in
                                                            // TestingPolicy

                RealMovementOps::quarantineAgent(i, a, a.timestamp + a.quarantineLength * 24 * 60 / a.timeStep, a.quarantineImmuneActive);
            }
            checkLarger(i, a);
            return;
        }

        // Out of hospital: the next stay may be in another ward
        if (a.agentStatsPtr[i].hospitalLocation != std::numeric_limits<unsigned>::max())
            a.agentStatsPtr[i].hospitalLocation = std::numeric_limits<unsigned>::max();
        a.agentStatsPtr[i].hospitalForCovid = false;

        // Found ill by a test while in quarantine as a contact: from the day of the test a quarantine for the own disease holds, with the
        // household, as for everybody else who is found ill. Whoever is found ill by a doctor at midnight is quarantined one step
        // before the time of the diagnosis (see below) and is not meant here.
        if (a.quarantinePolicy > 0 && a.quarantinedPtr[i] && a.diagnosedPtr[i] && a.agentStatesPtr[i].isInfected()) {
            AgentStats& stat = a.agentStatsPtr[i];
            const unsigned stepsPerDay = 24 * 60 / a.timeStep;
            const unsigned until = stat.diagnosedTimestamp + a.quarantineLength * stepsPerDay;
            const bool byDoctor = stat.diagnosedTimestamp % stepsPerDay == 1 && stat.quarantinedTimestamp + 1 == stat.diagnosedTimestamp;
            if (stat.quarantinedTimestamp < stat.diagnosedTimestamp && !byDoctor && until > a.timestamp) {
                // the rest of the quarantine as a contact is not counted twice
                if (stat.quarantinedUntilTimestamp > a.timestamp)
                    stat.daysInQuarantine -= MIN(stat.daysInQuarantine, (stat.quarantinedUntilTimestamp - a.timestamp) / stepsPerDay);
                RealMovementOps::quarantineAgent(i, a, until, a.quarantineImmuneActive);
            }
        }

        // Is agent currently in a place under quarantine
        if (a.quarantinePolicy > 1 && a.timestamp < a.locationQuarantineStartPtr[a.agentLocationsPtr[i]]
            && !RealMovementOps::homeQuarantineLifted(i, a.agentLocationsPtr[i], agentHome, a)
            && (a.locationTypePtr[a.agentLocationsPtr[i]] == a.homeType
                || (a.residentsApart && a.agentLocationsPtr[i] == agentHome)// residents of care homes and prisons
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.schoolType// Only send agent to quarantine if this
                                                                            // is home, work or school
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.classroomType
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.workType)) {
            if (a.quarantinedPtr[i] == false) {
                if (i == a.tracked)
                    printf(
                        "Agent %d of type %d day %d at %d:%d location %d is "
                        "quarantined, staying at home until %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        a.agentLocationsPtr[i],
                        a.locationQuarantineStartPtr[a.agentLocationsPtr[i]]);
                RealMovementOps::quarantineAgent(i, a, a.locationQuarantineStartPtr[a.agentLocationsPtr[i]], a.quarantineImmuneActive);
            }
            // if now quarantined
            if (a.quarantinedPtr[i] == true) {
                a.stepsUntilMovePtr[i] = MIN(a.locationQuarantineStartPtr[a.agentLocationsPtr[i]] - a.timestamp - 1,
                    a.simTime.getStepsUntilMidnight(a.timeStep));

                if (i == a.tracked) {
                    printf(
                        "Agent %d of type %d day %d at %d:%d WBState %d at "
                        "location %d under quarantine (1), quarantined %d-%d "
                        "locationQuarantineUntil %d timestamp %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        (int)wBState,
                        a.agentLocationsPtr[i],
                        a.agentStatsPtr[i].quarantinedTimestamp,
                        a.agentStatsPtr[i].quarantinedUntilTimestamp,
                        a.locationQuarantineStartPtr[a.agentLocationsPtr[i]],
                        a.timestamp);
                }

                // If not home, send home
                unsigned homeLocation = RealMovementOps::findActualLocationForType(i,
                    a.homeType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                if (homeLocation != a.agentLocationsPtr[i]) {
                    a.agentLocationsPtr[i] = homeLocation;
                    // TODO: quarantine whole home??
                    // unsigned until =
                    // a.locationQuarantineUntilPtr[a.agentLocationsPtr[i]];
                    // a.locationQuarantineUntilPtr[a.agentLocationsPtr[i]] = until;
                }
                checkLarger(i, a);
                if (agentHome != std::numeric_limits<unsigned>::max() && a.agentLocationsPtr[i] != agentHome
                    && a.stepsUntilMovePtr[i] > 60 / a.timeStep)
                    a.stayedHomePtr[i] = false;
                return;
            }
        }

        // Should agent still be quarantined due to recent diagnosis
        if ((a.quarantinePolicy > 0
                && (a.diagnosedPtr[i]
                    || (a.agentStatsPtr[i].diagnosedTimestamp > 0
                        && (a.timestamp - a.agentStatsPtr[i].diagnosedTimestamp)
                               < a.quarantineLength * 24 * 60 / a.timeStep)))// stay home if diagnosed or
                                                                             // quarantine has not
                                                                             // expired
            || (a.quarantinePolicy > 0 && a.quarantinedPtr[i])) {

            // Diagnosed, but not yet quarantined
            if (a.quarantinePolicy > 0 && !a.quarantinedPtr[i]) {
                RealMovementOps::quarantineAgent(i, a, a.timestamp + a.quarantineLength * 24 * 60 / a.timeStep, a.quarantineImmuneActive);
                if (i == a.tracked && a.quarantinedPtr[i]) {
                    printf(
                        "Agent %d of type %d day %d at %d:%d WBState %d was "
                        "recently diagnosed, enforcing quarantine: diagnosed "
                        "%d diagnosedTimestamp %d, current timestamp %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        (int)wBState,
                        a.diagnosedPtr[i],
                        a.agentStatsPtr[i].diagnosedTimestamp,
                        a.timestamp);
                }
            }

            if (a.quarantinedPtr[i]) {
                // Stay in quarantine at home
                a.agentLocationsPtr[i] = RealMovementOps::findActualLocationForType(i,
                    a.homeType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);

                // if less than 2 weeks since diagnosis/quarantine, stay where agent
                // already is
                a.stepsUntilMovePtr[i] = a.simTime.getStepsUntilMidnight(a.timeStep);
                if (i == a.tracked) {
                    printf(
                        "Agent %d of type %d day %d at %d:%d WBState %d still "
                        "quarantined (2): diagnosed %d diagnosedTimestamp %d, "
                        "personal quarantine until %d, current timestamp %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        (int)wBState,
                        a.diagnosedPtr[i],
                        a.agentStatsPtr[i].diagnosedTimestamp,
                        a.agentStatsPtr[i].quarantinedUntilTimestamp,
                        a.timestamp);
                }
                checkLarger(i, a);
                if (agentHome != std::numeric_limits<unsigned>::max() && a.agentLocationsPtr[i] != agentHome
                    && a.stepsUntilMovePtr[i] > 60 / a.timeStep)
                    a.stayedHomePtr[i] = false;
                return;
            }
        }

        unsigned agentTypeOffset = AgentTypeList::getOffsetIndex(agentType, wBState, a.day);
        unsigned eventsBegin = a.eventOffsetPtr[agentTypeOffset];
        unsigned eventsEnd = a.eventOffsetPtr[agentTypeOffset + 1];

        int activeEventsBegin = -1;
        int activeEventsEnd = -1;

        // Here we assume if multiple events are given for the same timeslot,
        // they all start & end at the same time
        for (unsigned j = eventsBegin; j < eventsEnd; j++) {
            if (a.simTime >= a.eventsPtr[j].start && a.simTime < a.eventsPtr[j].end && activeEventsBegin == -1)
                activeEventsBegin = j;
            if (a.simTime < a.eventsPtr[j].start) {
                activeEventsEnd = j;
                break;
            }
            if (j == eventsEnd - 1) {
                if (a.simTime >= a.eventsPtr[j].start && a.simTime < a.eventsPtr[j].end) activeEventsEnd = eventsEnd;
            }
        }
        if (i == a.tracked)
            printf(
                "Agent %d of type %d day %d at %d:%d WBState %d activeEvents: "
                "%d-%d\n",
                i,
                agentType + 1,
                (int)a.day,
                a.simTime.getMinutes() / 60,
                a.simTime.getMinutes() % 60,
                (int)wBState,
                activeEventsBegin,
                activeEventsEnd);

        // Possibilities:
        // 1 both are -1 -> no more events for that day. Should be home if
        // wBState != S, or at hospital if S
        // 2 Begin != -1, End == -1 -> last event for the day. Move there (if needed pick randomly)
        // 3 Begin == -1, End != -1 -> no events right now, but there will be some later
        //      3a if less than 30 mins until next possible event, then stay
        //      here 3b if 30-60 to next possible event, should go to public
        //      place (type 0) 3c more than 60 mins, then go home
        // 4 neither -1, then pick randomly between one of the events

        // ISSUES:
        // do we forcibly finish at midnight?? What if the duration goes beyond
        // that?
        unsigned newLocationType = std::numeric_limits<unsigned>::max();

        // Case 1
        if (activeEventsBegin == -1 && activeEventsEnd == -1) {
            newLocationType = wBState == states::WBStates::S ? a.hospitalType : a.homeType;// Hostpital if sick, home otherwise
            unsigned myHome = RealMovementOps::findActualLocationForType(i,
                newLocationType,
                a.locationOffsetPtr,
                a.possibleLocationsPtr,
                a.possibleTypesPtr,
                a.homeType,
                a.schoolType,
                a.workType,
                0,
                nullptr);
            a.agentLocationsPtr[i] = myHome;
            a.stepsUntilMovePtr[i] = a.simTime.getStepsUntilMidnight(a.timeStep);
            checkLarger(i, a);
            if (i == a.tracked)
                printf(
                    "\tCase 1- moving to locType %d location %d until midnight "
                    "(for %d steps)\n",
                    newLocationType,
                    myHome,
                    a.stepsUntilMovePtr[i] - 1);
        }
        // Case 2 and 4
        if (activeEventsBegin != -1) {
            unsigned numPotentialEvents = (activeEventsEnd == -1 ? activeEventsBegin + 1 : activeEventsEnd) - activeEventsBegin;
            unsigned pickedEventIdx = 0;
            TimeDayDuration basicDuration(0.0);
            if (numPotentialEvents == 1) {
                newLocationType = a.eventsPtr[activeEventsBegin].locationType;
                basicDuration = a.eventsPtr[activeEventsBegin].duration;
            } else {
                double rand = RandomGenerator::randomReal(1.0);
                double threshhold = a.eventsPtr[activeEventsBegin].chance;
                unsigned idx = 0;
                while (rand > threshhold && idx < numPotentialEvents) {
                    idx++;
                    threshhold += a.eventsPtr[activeEventsBegin + idx].chance;
                }
                if (idx == numPotentialEvents) {
                    /*printf("Error, overrun1: %g, agentType %d WB %d, day %d, time %d:%d\n",rand, agentType + 1, wBState,
                (int)a.day,
                a.simTime.getMinutes() / 60,
                a.simTime.getMinutes() % 60);*/
                    idx--;
                }
                pickedEventIdx = idx;
                newLocationType = a.eventsPtr[activeEventsBegin + idx].locationType;
                basicDuration = a.eventsPtr[activeEventsBegin + idx].duration;
            }

            // if agent has to stay home with children, then check to see if is work, and set it to home
            if (a.noWorkAgentPtr[i] != 0 && newLocationType == a.workType) {
                newLocationType = a.homeType;
                numPotentialEvents = 1;
                if (a.quarantinedPtr[i] == false) a.agentStatsPtr[i].daysInQuarantine++;
                if (i == a.tracked) printf("Agent %d not going to work because child at home\n", i);
            }

            unsigned newLocation = RealMovementOps::findActualLocationForType(i,
                newLocationType,
                a.locationOffsetPtr,
                a.possibleLocationsPtr,
                a.possibleTypesPtr,
                a.homeType,
                a.schoolType,
                a.workType,
                numPotentialEvents == 1,
                a.locationStatesPtr);
            if (newLocationType == a.workType) newLocation = RealMovementOps::pickWorkplace(i, a, newLocation);
            // Check if location is open/closed. If closed, go home instead
            unsigned wasClosed = std::numeric_limits<unsigned>::max();
            bool schoolAndTooOld = (newLocationType == a.schoolType || newLocationType == a.classroomType)
                                   && a.agentMetaDataPtr[i].getAge() >= a.schoolAgeRestriction;
            if (schoolAndTooOld //school is closed for student
                || ((a.locationStatesPtr[newLocation] == false || a.closedUntilPtr[newLocation] > a.timestamp)
                    && newLocationType != a.workType) //or destination is closed and it's not agent's workplace
                || (a.lockdownNonvaccActive && a.agentStatsPtr[i].immunizationTimestamp==0) //or non-immune should be locked down, and this is nonessential
                || (a.npi.anyActive && RealMovementOps::npiBlocksVisit(i, newLocation, newLocationType, a))) //or a typed intervention blocks the visit
                {
                // If closed, but there is another option to go to different type location, try that
                if (numPotentialEvents > 1) {
                    double rand = RandomGenerator::randomReal(1.0);
                    double threshhold = (pickedEventIdx == 0)
                                            ? 0.0
                                            : a.eventsPtr[activeEventsBegin].chance
                                                  / (1.0 - a.eventsPtr[activeEventsBegin + pickedEventIdx].chance);
                    unsigned idx = 0;
                    while (rand > threshhold && idx < numPotentialEvents) {
                        idx++;
                        threshhold += (pickedEventIdx == idx)
                                          ? 0.0
                                          : a.eventsPtr[activeEventsBegin + idx].chance
                                                / (1.0 - a.eventsPtr[activeEventsBegin + pickedEventIdx].chance);
                    }
                    if (idx == numPotentialEvents) { idx--; }
                    newLocationType = a.eventsPtr[activeEventsBegin + idx].locationType;
                    basicDuration = a.eventsPtr[activeEventsBegin + idx].duration;
                    newLocation = RealMovementOps::findActualLocationForType(i,
                        newLocationType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                    wasClosed = std::numeric_limits<unsigned>::max();
                    bool schoolAndTooOld2 = (newLocationType == a.schoolType || newLocationType == a.classroomType)
                                            && a.agentMetaDataPtr[i].getAge() >= a.schoolAgeRestriction;
                    // is that closed too? (checks the new pick: schoolAndTooOld2, not the first pick's schoolAndTooOld)
                    if (schoolAndTooOld2
                        || ((a.locationStatesPtr[newLocation] == false || a.closedUntilPtr[newLocation] > a.timestamp)
                               && newLocationType != a.workType)
                        || (a.lockdownNonvaccActive && a.agentStatsPtr[i].immunizationTimestamp==0)
                        || (a.npi.anyActive && RealMovementOps::npiBlocksVisit(i, newLocation, newLocationType, a))) {
                        wasClosed = newLocation;
                        newLocation = RealMovementOps::findActualLocationForType(i,
                            a.homeType,
                            a.locationOffsetPtr,
                            a.possibleLocationsPtr,
                            a.possibleTypesPtr,
                            a.homeType,
                            a.schoolType,
                            a.workType,
                            0,
                            nullptr);
                    }
                } else {
                    wasClosed = newLocation;
                    newLocation = RealMovementOps::findActualLocationForType(i,
                        a.homeType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                }
            } else if (newLocationType == a.schoolType) {
                // if classroom closed, don't go to school either
                unsigned myClassroom = RealMovementOps::findActualLocationForType(i,
                    a.classroomType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                if (myClassroom != std::numeric_limits<unsigned>::max() && a.closedUntilPtr[myClassroom] > a.timestamp) {
                    wasClosed = newLocation;
                    newLocation = RealMovementOps::findActualLocationForType(i,
                        a.homeType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                }
            }

            a.agentLocationsPtr[i] = newLocation;
            if (basicDuration.getHours() > 24) {
                a.stepsUntilMovePtr[i] = a.simTime.getStepsUntilMidnight(a.timeStep);
            } else if (activeEventsEnd == -1) {
                if ((a.simTime + basicDuration).isOverMidnight()) {
                    a.stepsUntilMovePtr[i] = a.simTime.getStepsUntilMidnight(a.timeStep);
                } else {
                    // does not last till midnight, but no events afterwards -
                    // spend full duration there
                    a.stepsUntilMovePtr[i] = basicDuration.steps(a.timeStep);
                }
            } else {
                // If duration is less then the beginning of the next move
                // window, then spend full duration here
                if (a.simTime + basicDuration < a.eventsPtr[activeEventsEnd].start) {
                    a.stepsUntilMovePtr[i] = basicDuration.steps(a.timeStep);
                    checkLarger(i, a);
                } else if (a.simTime + basicDuration > a.eventsPtr[activeEventsEnd].end) {
                    a.stepsUntilMovePtr[i] = (a.eventsPtr[activeEventsEnd].end - a.simTime).steps(a.timeStep) - 1;
                    checkLarger(i, a);
                } else {
                    // Otherwise I need to move again randomly between the end
                    // of this duration and the end of next movement window
                    TimeDayDuration window = a.eventsPtr[activeEventsEnd].end - (a.simTime + basicDuration);
                    unsigned st = window.steps(a.timeStep);
                    unsigned randExtra = RandomGenerator::randomUnsigned(st);
                    a.stepsUntilMovePtr[i] = basicDuration.steps(a.timeStep) + randExtra;
                    checkLarger(i, a);
                }
            }
            if (RealMovementOps::isCurfewExempt(curfew, agentType) && curfew.active
                && RealMovementOps::inCurfewWindow(curfew, a.simTime.getMinutes() / a.timeStep)) {
                bool workButClosed =
                    (newLocationType == a.workType
                        && (newLocation == std::numeric_limits<unsigned>::max()
                            || a.locationStatesPtr[newLocation] == false
                            || a.closedUntilPtr[newLocation] > a.timestamp));
                if (workButClosed || (newLocationType != a.workType && newLocationType != a.homeType)) {
                    a.agentLocationsPtr[i] = agentHome;
                    if (i == a.tracked) {
                        printf(
                            "\tCase 2&4- Night shift worker tried moving to locType %d location %d, "
                            "but it's curfew, moving home to %d for %d steps\n",
                            newLocationType,
                            newLocation,
                            agentHome,
                            a.stepsUntilMovePtr[i] - 1);
                    }
                }
            }

            if (i == a.tracked) {
                if (wasClosed == std::numeric_limits<unsigned>::max())
                    printf(
                        "\tCase 2&4- moving to locType %d location %d for %d "
                        "steps\n",
                        newLocationType,
                        newLocation,
                        a.stepsUntilMovePtr[i] - 1);
                else
                    printf(
                        "\tCase 2&4- tried moving to locType %d location %d, "
                        "but was closed, moving home to %d for %d steps\n",
                        newLocationType,
                        wasClosed,
                        newLocation,
                        a.stepsUntilMovePtr[i] - 1);
            }
        }

        // Case 3
        if (activeEventsBegin == -1 && activeEventsEnd != -1) {
            // Randomly decide when the move will occur in the next window:
            TimeDayDuration length = a.eventsPtr[activeEventsEnd].end - a.eventsPtr[activeEventsEnd].start;
            unsigned length_steps = length.steps(a.timeStep);
            unsigned randDelay = RandomGenerator::randomUnsigned(length_steps);
            a.stepsUntilMovePtr[i] = (a.eventsPtr[activeEventsEnd].start - a.simTime).steps(a.timeStep) + randDelay;
            unsigned timeLeft = a.stepsUntilMovePtr[i];
            // Case 3.a -- less than 30 mins -> stay here
            if (timeLeft < TimeDayDuration(0.3).steps(a.timeStep)) {
                if (i == a.tracked) printf("\tCase 3a- staying in place for %d steps\n", a.stepsUntilMovePtr[i] - 1);
                // Do nothing - location stays the same
            } else if (timeLeft < TimeDayDuration(1.0).steps(a.timeStep)) {
                newLocationType = a.publicPlaceType;
                unsigned myPublicPlace = RealMovementOps::findActualLocationForType(i,
                    a.publicPlaceType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                // A closed public space (closure rule on the public space type), or a typed intervention (stay-home)
                // that keeps the agent from it: wait at home instead. Before L19 was fixed, closures of public
                // space had no effect because this move did not check them.
                bool publicClosed = myPublicPlace != std::numeric_limits<unsigned>::max()
                                    && (a.locationStatesPtr[myPublicPlace] == false || a.closedUntilPtr[myPublicPlace] > a.timestamp);
                if (publicClosed || (a.npi.anyActive && RealMovementOps::npiBlocksVisit(i, myPublicPlace, a.publicPlaceType, a))) {
                    myPublicPlace = RealMovementOps::findActualLocationForType(i,
                        a.homeType,
                        a.locationOffsetPtr,
                        a.possibleLocationsPtr,
                        a.possibleTypesPtr,
                        a.homeType,
                        a.schoolType,
                        a.workType,
                        0,
                        nullptr);
                }
                a.agentLocationsPtr[i] = myPublicPlace;
                if (i == a.tracked)
                    printf(
                        "\tCase 3b- moving to public Place type 1 location %d "
                        "for %d steps\n",
                        myPublicPlace,
                        a.stepsUntilMovePtr[i] - 1);
            } else {
                newLocationType = a.homeType;
                unsigned myHome = RealMovementOps::findActualLocationForType(i,
                    a.homeType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                a.agentLocationsPtr[i] = myHome;
                if (i == a.tracked)
                    printf(
                        "\tCase 3c- moving to home type 2 location %d for %d "
                        "steps\n",
                        myHome,
                        a.stepsUntilMovePtr[i] - 1);
            }
        }

        // Has agent just gone someplace currently under quarantine
        if (a.quarantinePolicy > 1 && a.timestamp < a.locationQuarantineStartPtr[a.agentLocationsPtr[i]]
            && !RealMovementOps::homeQuarantineLifted(i, a.agentLocationsPtr[i], agentHome, a)
            && (a.locationTypePtr[a.agentLocationsPtr[i]] == a.homeType
                || (a.residentsApart && a.agentLocationsPtr[i] == agentHome)// residents of care homes and prisons
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.schoolType// Only send agent to quarantine if this
                                                                            // is home, work or school
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.classroomType
                || a.locationTypePtr[a.agentLocationsPtr[i]] == a.workType)) {
            // if not currently under quarantine
            if (!a.quarantinedPtr[i]) {
                RealMovementOps::quarantineAgent(i, a, a.locationQuarantineStartPtr[a.agentLocationsPtr[i]], a.quarantineImmuneActive);

                if (i == a.tracked && a.quarantinedPtr[i])
                    printf(
                        "Agent %d of type %d day %d at %d:%d location %d is "
                        "quarantined, staying at home until %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        a.agentLocationsPtr[i],
                        a.locationQuarantineStartPtr[a.agentLocationsPtr[i]]);
            }
            if (a.quarantinedPtr[i]) {
                a.stepsUntilMovePtr[i] = MIN(a.locationQuarantineStartPtr[a.agentLocationsPtr[i]] - a.timestamp - 1,
                    a.simTime.getStepsUntilMidnight(a.timeStep));
                checkLarger(i, a);

                if (i == a.tracked) {
                    printf(
                        "Agent %d of type %d day %d at %d:%d WBState %d at "
                        "location %d under quarantine (1), quarantined %d-%d "
                        "locationQuarantineUntil %d timestamp %d\n",
                        i,
                        agentType + 1,
                        (int)a.day,
                        a.simTime.getMinutes() / 60,
                        a.simTime.getMinutes() % 60,
                        (int)wBState,
                        a.agentLocationsPtr[i],
                        a.agentStatsPtr[i].quarantinedTimestamp,
                        a.agentStatsPtr[i].quarantinedUntilTimestamp,
                        a.locationQuarantineStartPtr[a.agentLocationsPtr[i]],
                        a.timestamp);
                }

                // If not home, send home
                unsigned homeLocation = RealMovementOps::findActualLocationForType(i,
                    a.homeType,
                    a.locationOffsetPtr,
                    a.possibleLocationsPtr,
                    a.possibleTypesPtr,
                    a.homeType,
                    a.schoolType,
                    a.workType,
                    0,
                    nullptr);
                if (homeLocation != a.agentLocationsPtr[i]) {
                    // unsigned until =
                    // a.locationQuarantineUntilPtr[a.agentLocationsPtr[i]];
                    a.agentLocationsPtr[i] = homeLocation;
                    // TODO: quarantine whole home??
                    // a.locationQuarantineUntilPtr[a.agentLocationsPtr[i]] = until;
                }
                checkLarger(i, a);
                if (agentHome != std::numeric_limits<unsigned>::max() && a.agentLocationsPtr[i] != agentHome
                    && a.stepsUntilMovePtr[i] > 60 / a.timeStep)
                    a.stayedHomePtr[i] = false;
                return;
            }
        }

        // if (a.locationTypePtr[a.agentLocationsPtr[i]] == a.workType) {
        //     printf("Agent %d  of type %d moved to work type location %d at day %d %d:%d\n",
        //             i, agentType+1, a.agentLocationsPtr[i],
        //             (int)a.day,
        //             a.simTime.getMinutes() / 60,
        //             a.simTime.getMinutes() % 60);
        // }76030
        // if (a.agentLocationsPtr[i] == 76030) {
        //      printf("Agent %d  of type %d moved to location %d type %d at day %d %d:%d\n",
        //             i, agentType+1, a.agentLocationsPtr[i],
        //             a.locationTypePtr[a.agentLocationsPtr[i]],
        //             (int)a.day,
        //             a.simTime.getMinutes() / 60,
        //             a.simTime.getMinutes() % 60);
        // }


        // Diagnosis-related operations
        if (newLocationType == a.hospitalType || (newLocationType == a.doctorType && RandomGenerator::randomReal(1.0)<0.7)) {
            // If previously undiagnosed and
            if (!a.diagnosedPtr[i] && a.agentStatesPtr[i].isInfectious()) {
                a.diagnosedPtr[i] = true;
                a.agentStatsPtr[i].diagnosedTimestamp = a.timestamp;
                if (a.simTime.getStepsUntilMidnight(a.timeStep) == 24 * 60 / a.timeStep)// is it midnight, and agent got S
                                                                                        // due to disease progression?
                    a.agentStatsPtr[i].diagnosedTimestamp++;// shift timestamp by 1 to avoid
                                                            // being counted as random test in
                                                            // TestingPolicy

                if (i == a.tracked) printf("\tDiagnosed at location %d\n", a.agentLocationsPtr[i]);

                RealMovementOps::quarantineAgent(i,
                    a,
                    a.timestamp + a.quarantineLength * 24 * 60 / a.timeStep, a.quarantineImmuneActive);// TODO: quarantine period

                // We are not moving the agent - stay here for full duration,
                // potentially infect others when moving next, he will go into
                // quarantine anyway (if enabled)
            }
        }
        checkLarger(i, a);
        if (agentHome != std::numeric_limits<unsigned>::max() && a.agentLocationsPtr[i] != agentHome
            && a.stepsUntilMovePtr[i] > 60 / a.timeStep) {
            a.stayedHomePtr[i] = false;
            if (i == a.tracked) printf("\tdid not stay home %d %d\n", a.agentLocationsPtr[i], agentHome);
        }
        a.stepsUntilMovePtr[i]--;
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    template<typename PPState, typename AgentMeta, typename LocationType>
    __global__ void doMovementDriver(unsigned numberOfAgents, MovementArguments<PPState, AgentMeta, LocationType> a) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numberOfAgents) { RealMovementOps::doMovement(i, a); }
    }
#endif

    template<typename AgentMeta>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        checkUnderageAtHome(unsigned i,
            unsigned* noWorkPtr,
            AgentMeta* agentMetaDataPtr,
            bool* quarantinedPtr,
            bool* locationStatesPtr,
            unsigned* closedUntilPtr,
            unsigned long* locationOffsetPtr,
            unsigned* possibleLocationsPtr,
            uint8_t* possibleTypesPtr,
            unsigned home,
            unsigned school,
            unsigned work,
            unsigned classroom,
            unsigned timestamp,
            unsigned schoolAgeRestriction) {
        if (agentMetaDataPtr[i].getAge() > 14) return;// Only underage
        if (quarantinedPtr[i]) {
            // If quarantined
            unsigned homeLocation = RealMovementOps::findActualLocationForType(
                i, home, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
            if (homeLocation != std::numeric_limits<unsigned>::max()) noWorkPtr[homeLocation] = noWorkNeedsSelection;
        } else {
            // Check if school open/closed
            unsigned schoolLocation = RealMovementOps::findActualLocationForType(
                i, school, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
            unsigned classroomLocation = RealMovementOps::findActualLocationForType(
                i, classroom, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
            bool schoolAndTooOld = agentMetaDataPtr[i].getAge() >= schoolAgeRestriction;
            if (schoolAndTooOld
                || (schoolLocation != std::numeric_limits<unsigned>::max()
                    && (locationStatesPtr[schoolLocation] == false || closedUntilPtr[schoolLocation] > timestamp))
                || (classroomLocation != std::numeric_limits<unsigned>::max()
                    && (locationStatesPtr[classroomLocation] == false
                        || closedUntilPtr[classroomLocation] > timestamp))) {// School closed
                unsigned homeLocation = RealMovementOps::findActualLocationForType(
                    i, home, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
                if (homeLocation != std::numeric_limits<unsigned>::max()) noWorkPtr[homeLocation] = noWorkNeedsSelection;
            }
        }
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    template<typename AgentMeta>
    __global__ void checkUnderageAtHomeDriver(unsigned numberOfAgents,
        unsigned* noWorkPtr,
        AgentMeta* agentMetaDataPtr,
        bool* quarantinedPtr,
        bool* locationStatesPtr,
        unsigned* closedUntilPtr,
        unsigned long* locationOffsetPtr,
        unsigned* possibleLocationsPtr,
        uint8_t* possibleTypesPtr,
        unsigned home,
        unsigned school,
        unsigned work,
        unsigned classroom,
        unsigned timestamp,
        unsigned schoolAgeRestriction) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numberOfAgents) {
            RealMovementOps::checkUnderageAtHome(i,
                noWorkPtr,
                agentMetaDataPtr,
                quarantinedPtr,
                locationStatesPtr,
                closedUntilPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home,
                school,
                work,
                classroom,
                timestamp,
                schoolAgeRestriction);
        }
    }
#endif

    template<typename AgentMeta>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        setNoWorkToday(unsigned i,
            unsigned* noWorkLocPtr,
            AgentMeta* agentMetaDataPtr,
            unsigned long* locationOffsetPtr,
            unsigned* possibleLocationsPtr,
            uint8_t* possibleTypesPtr,
            unsigned home) {
        if (agentMetaDataPtr[i].getAge() > 26 && agentMetaDataPtr[i].getAge() < 65) {
            unsigned homeLocation = RealMovementOps::findActualLocationForType(
                i, home, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, home, home, 0, nullptr);
            if (homeLocation != std::numeric_limits<unsigned>::max()) {
                const unsigned currentSelection = noWorkLocPtr[homeLocation];
                if (currentSelection != noWorkNoRequest) {
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
                    atomicMin(&noWorkLocPtr[homeLocation], i);
#else
                    // Atomic minimum, as on the GPU: with several OpenMP threads a plain compare-and-write could lose the
                    // smaller agent index. (noWorkNeedsSelection is larger than any agent index.)
                    unsigned current = currentSelection;
                    while (i < current
                           && !__atomic_compare_exchange_n(&noWorkLocPtr[homeLocation], &current, i, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
#endif
                }
            }
        }
    }

    __host__
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
    inline bool isSelectedNoWorkAgent(unsigned selectedAgent, unsigned numberOfAgents) {
        return selectedAgent != noWorkNoRequest && selectedAgent != noWorkNeedsSelection && selectedAgent < numberOfAgents;
    }

    __host__
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        inline void
        finalizeNoWorkToday(unsigned locationIdx, unsigned numberOfAgents, const unsigned* noWorkLocPtr, uint8_t* noWorkAgentPtr) {
        const unsigned selectedAgent = noWorkLocPtr[locationIdx];
        if (isSelectedNoWorkAgent(selectedAgent, numberOfAgents)) noWorkAgentPtr[selectedAgent] = 1;
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    template<typename AgentMeta>
    __global__ void setNoWorkTodayDriver(unsigned numberOfAgents,
        unsigned* noWorkLocPtr,
        AgentMeta* agentMetaDataPtr,
        unsigned long* locationOffsetPtr,
        unsigned* possibleLocationsPtr,
        uint8_t* possibleTypesPtr,
        unsigned home) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numberOfAgents) {
            RealMovementOps::setNoWorkToday(i,
                noWorkLocPtr,
                agentMetaDataPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home);
        }
    }

    static __global__ void finalizeNoWorkTodayDriver(
        unsigned numberOfLocations, unsigned numberOfAgents, const unsigned* noWorkLocPtr, uint8_t* noWorkAgentPtr) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numberOfLocations) { RealMovementOps::finalizeNoWorkToday(i, numberOfAgents, noWorkLocPtr, noWorkAgentPtr); }
    }
#endif
    template<typename PPValues, typename LocationType>
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        void
        checkSchoolWorkQuarantine(unsigned i,
            AgentStats* agentStatsPtr,
            PPValues* agentStatesPtr,
            bool* quarantinedPtr,
            unsigned* locationQuarantineUntilPtr,
            unsigned long* locationOffsetPtr,
            unsigned* possibleLocationsPtr,
            uint8_t* possibleTypesPtr,
            unsigned home,
            unsigned work,
            unsigned school,
            unsigned classroom,
            const LocationType* locationTypePtr,
            bool residentsApart,
            unsigned timestamp,
            unsigned timeStep,
            unsigned tracked) {
        // If already quarantined, do nothing
        if (quarantinedPtr[i]) return;
        // If immune, do nothing
        if (agentStatsPtr[i].diagnosedTimestamp > 0 && agentStatesPtr[i].isInfected() == false) return;
        // Get work/school/classroom ID
        unsigned workLocation = RealMovementOps::findActualLocationForType(
            i, work, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
        unsigned schoolLocation = RealMovementOps::findActualLocationForType(
            i, school, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);
        unsigned classroomLocation = RealMovementOps::findActualLocationForType(
            i, classroom, locationOffsetPtr, possibleLocationsPtr, possibleTypesPtr, home, school, work, 0, nullptr);

        // Check if school/classroom/work quarantined
        unsigned until = 0;
        if (schoolLocation != std::numeric_limits<unsigned>::max() && locationQuarantineUntilPtr[schoolLocation] > timestamp)
            until = locationQuarantineUntilPtr[schoolLocation];
        else if (classroomLocation != std::numeric_limits<unsigned>::max()
                 && locationQuarantineUntilPtr[classroomLocation] > timestamp)
            until = locationQuarantineUntilPtr[classroomLocation];
        else if (workLocation != std::numeric_limits<unsigned>::max() && locationQuarantineUntilPtr[workLocation] > timestamp
                 // Another type of place is flagged only as the home of a diagnosed resident (care home, prison): the staff go on working
                 && (!residentsApart || locationTypePtr[workLocation] == work || locationTypePtr[workLocation] == school
                     || locationTypePtr[workLocation] == classroom))
            until = locationQuarantineUntilPtr[workLocation];

        // If so, quarantine agent
        if (until > 0) {
            quarantinedPtr[i] = true;
            agentStatsPtr[i].quarantinedTimestamp = timestamp;
            agentStatsPtr[i].quarantinedUntilTimestamp = until;
            agentStatsPtr[i].daysInQuarantine += (until - timestamp) / (24 * 60 / timeStep);
            if (i == tracked) {
                printf(
                    "Agent %d at %d: "
                    "school/class/work under quarantine, going to quarantine until %d ",
                    i,
                    timestamp,
                    agentStatsPtr[i].quarantinedUntilTimestamp);
            }
        }
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    template<typename PPValues, typename LocationType>
    __global__ void checkSchoolWorkQuarantineDriver(unsigned numberOfAgents,
        AgentStats* agentStatsPtr,
        PPValues* agentStatesPtr,
        bool* quarantinedPtr,
        unsigned* locationQuarantineUntilPtr,
        unsigned long* locationOffsetPtr,
        unsigned* possibleLocationsPtr,
        uint8_t* possibleTypesPtr,
        unsigned home,
        unsigned work,
        unsigned school,
        unsigned classroom,
        const LocationType* locationTypePtr,
        bool residentsApart,
        unsigned timestamp,
        unsigned timeStep,
        unsigned tracked) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numberOfAgents) {
            RealMovementOps::checkSchoolWorkQuarantine(i,
                agentStatsPtr,
                agentStatesPtr,
                quarantinedPtr,
                locationQuarantineUntilPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home,
                work,
                school,
                classroom,
                locationTypePtr,
                residentsApart,
                timestamp,
                timeStep,
                tracked);
        }
    }
#endif


#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    __device__
#endif
        inline void
        checkSchoolQuarantine(unsigned i,
            unsigned* schoolsPtr,
            unsigned* classroomsPtr,
            unsigned* classroomOffsetsPtr,
            unsigned* locationQuarantineUntilPtr,
            const unsigned* closedUntilPtr,
            unsigned timestamp) {
        unsigned schoolIdx = schoolsPtr[i];
        // The flags of earlier days have moved to closedUntil: a school that is closed already needs nothing, and classrooms
        // still closed because of earlier cases count together with those of the last day.
        if (MAX(locationQuarantineUntilPtr[schoolIdx], closedUntilPtr[schoolIdx]) > timestamp) return;
        unsigned counter = 0;
        unsigned max = 0;
        for (unsigned classOffset = classroomOffsetsPtr[i]; classOffset < classroomOffsetsPtr[i + 1]; classOffset++) {
            unsigned classIdx = classroomsPtr[classOffset];
            const unsigned until = MAX(locationQuarantineUntilPtr[classIdx], closedUntilPtr[classIdx]);
            if (until > timestamp) {
                counter++;
                max = MAX(max, until);
            }
        }
        if (counter > 1) {
            // printf("School %d has %d quarantined classes, quarantining entire school until %d\n", schoolIdx, counter, max);
            locationQuarantineUntilPtr[schoolIdx] = max;
            for (unsigned classOffset = classroomOffsetsPtr[i]; classOffset < classroomOffsetsPtr[i + 1]; classOffset++) {
                unsigned classIdx = classroomsPtr[classOffset];
                locationQuarantineUntilPtr[classIdx] = max;
            }
        }
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    static __global__ void checkSchoolQuarantineDriver(unsigned numSchools,
        unsigned* schoolsPtr,
        unsigned* classroomsPtr,
        unsigned* classroomOffsetsPtr,
        unsigned* locationQuarantineUntilPtr,
        const unsigned* closedUntilPtr,
        unsigned timestamp) {
        unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
        if (i < numSchools) {
            RealMovementOps::checkSchoolQuarantine(
                i, schoolsPtr, classroomsPtr, classroomOffsetsPtr, locationQuarantineUntilPtr, closedUntilPtr, timestamp);
        }
    }
#endif
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    template<typename T>
    __global__ void countByType(unsigned total, unsigned typeCount, T* types, unsigned *offsets, unsigned *counter) {
            unsigned position = threadIdx.x + blockIdx.x * blockDim.x;
            if (position < total) {
                unsigned count = offsets[position+1]-offsets[position];
                if (types[position] == 17) printf("in cemetery %d\n", count);
                if (count) atomicAdd(&counter[types[position]], count); 
            }
        }
#endif
}// namespace RealMovementOps

template<typename SimulationType>
class RealMovement {
    thrust::device_vector<unsigned> stepsUntilMove;
    thrust::device_vector<unsigned> noWorkLoc;// indicating children at home
    thrust::device_vector<uint8_t> noWorkAgent;// indicating agent staying home because children at home
    thrust::device_vector<unsigned> locationQuarantineStart;// location quarantine at the start of the movement step
    thrust::device_vector<unsigned> locationTypeCounter;
    unsigned publicSpace;
    unsigned home;
    unsigned hospital;
    unsigned cemeteryLoc;
    unsigned doctor;
    unsigned tracked;
    unsigned quarantineLength;
    unsigned covidHospitalType = 0;
    bool residentsApart = true;
    npi::WorkContacts workContacts, workContactsFromOptions;
    thrust::device_vector<unsigned> workCases;  // per location: new cases among its workers since midnight
    thrust::device_vector<unsigned> siteWorkers;// per location: its workers; 0 for schools, classrooms and places where people live
    unsigned school;
    unsigned classroom;
    unsigned work;
    std::string dumpLocationAgentList;
    std::string dumpLoctypeStat;

public:
    bool enableCurfew = false;
    unsigned curfewBegin = 0;
    unsigned curfewEnd = 0;
    bool curfewTimeConverted = false;
    unsigned schoolAgeRestriction = 99;
    bool holidayModeActive = false;
    bool quarantineImmuneActive = false;
    bool lockdownNonvaccActive = false;
    npi::MovementState npiMovement;
    thrust::device_vector<npi::WorkClosureRule> npiWorkClosures;
    thrust::device_vector<npi::CurfewRule> npiCurfews;
    thrust::device_vector<npi::TeleworkRule> npiTelework;
    thrust::device_vector<npi::StayHomeTarget> npiStayHome;
    thrust::device_vector<npi::LocationRule> npiLocationRules;
    void setNpiMovementRules(const npi::MovementRules& r) {
        npiWorkClosures = r.workClosures;
        npiTelework = r.telework;
        npiStayHome = r.stayHome;
        npiLocationRules = r.locationRules;
        npiCurfews = r.curfews;
        npiMovement = npi::MovementState{};
        npiMovement.numWorkClosures = static_cast<unsigned>(r.workClosures.size());
        npiMovement.numCurfews = static_cast<unsigned>(r.curfews.size());
        npiMovement.anyOpeningHours = r.anyOpeningHours;
        npiMovement.numTelework = static_cast<unsigned>(r.telework.size());
        npiMovement.numStayHome = static_cast<unsigned>(r.stayHome.size());
        npiMovement.numLocationRules = static_cast<unsigned>(r.locationRules.size());
        npiMovement.anyActive = !r.workClosures.empty() || !r.telework.empty() || !r.stayHome.empty() || !r.locationRules.empty();
    }
    thrust::device_vector<uint64_t> npiLocationScope;// region codes of each location (empty: no rule has a scope)
    thrust::device_vector<uint64_t> npiAgentScope;   // region codes of each agent's home
    unsigned quarantinePolicy;
    void setWorkContacts(const npi::WorkContacts* w) { workContacts = w != nullptr ? *w : workContactsFromOptions; }
    // add program parameters if we need any, this function got called already
    // from Simulation
    static void addProgramParameters(cxxopts::Options& options) {
        options.add_options()("trace",
            "Trace movements of agent",
            cxxopts::value<unsigned>()->default_value(std::to_string(std::numeric_limits<unsigned>::max())))("quarantinePolicy",
            "Quarantine policy: 0 - None, 1 - Agent only, 2 - Agent and "
            "household, 3 - + classroom/work, 4 - + school",
            cxxopts::value<unsigned>()->default_value(std::to_string(unsigned(3))))("quarantineLength",
            "Length of quarantine in days",
            cxxopts::value<unsigned>()->default_value(std::to_string(unsigned(10))))
            ("workQuarantine",
            "contacts: a case at work sends its contacts home (see --workContacts), and a diagnosed resident of a care home or prison "
            "confines the residents, not the staff; site: as before December 2026, everybody who works at the place is sent home, and "
            "the other residents are not confined",
            cxxopts::value<std::string>()->default_value("contacts"))
            ("workContacts",
            "Close contacts at work per case, for --workQuarantine contacts from level 3",
            cxxopts::value<double>()->default_value("5"))
            ("workContactsTraced",
            "Share of these contacts who are traced and stay at home, 0-1",
            cxxopts::value<double>()->default_value("1"))
            ("workContactsDays",
            "Length of their quarantine in days",
            cxxopts::value<unsigned>()->default_value("10"))
            ("workContactsEverywhere",
            "1: also at workplaces that are not of the work type: shops, shift work, GPs, hospitals and wards",
            cxxopts::value<unsigned>()->default_value("0"))
            ("covidHospitalType",
            "Type of the list entry with the ward for COVID patients (0: they go to the ordinary hospital)",
            cxxopts::value<unsigned>()->default_value("0"))
            ("dumpLocationAgentList",
            "Dump per-location list of agents at each iteration (directory)",
            cxxopts::value<std::string>()->default_value(""))
            ("dumpLoctypeStat",
            "Dump per-location type daily occupancy stats (filename)",
            cxxopts::value<std::string>()->default_value(""));
            
    }
    void initializeArgs(const cxxopts::ParseResult& result) {
        tracked = result["trace"].as<unsigned>();
        quarantinePolicy = result["quarantinePolicy"].as<unsigned>();
        quarantineLength = result["quarantineLength"].as<unsigned>();
        covidHospitalType = result["covidHospitalType"].as<unsigned>();
        const std::string workQuarantine = result["workQuarantine"].as<std::string>();
        if (workQuarantine != "contacts" && workQuarantine != "site") throw CustomErrors("--workQuarantine must be contacts or site");
        residentsApart = workQuarantine == "contacts";
        const double contacts = result["workContacts"].as<double>(), traced = result["workContactsTraced"].as<double>();
        if (!(contacts >= 0.0)) throw CustomErrors("--workContacts must not be negative");
        if (!(traced >= 0.0 && traced <= 1.0)) throw CustomErrors("--workContactsTraced must be between 0 and 1");
        workContactsFromOptions.perCase = static_cast<float>(contacts * traced);
        workContactsFromOptions.days = result["workContactsDays"].as<unsigned>();
        if (workContactsFromOptions.days == 0) throw CustomErrors("--workContactsDays must be at least 1");
        workContactsFromOptions.everywhere = result["workContactsEverywhere"].as<unsigned>() != 0;
        workContacts = workContactsFromOptions;
        dumpLocationAgentList = result["dumpLocationAgentList"].as<std::string>();
        dumpLoctypeStat = result["dumpLoctypeStat"].as<std::string>();
        if (dumpLocationAgentList.length()>0) Util::needAgentsSortedByLocation = 1;
    }
    void init(const parser::LocationTypes& data, unsigned cemeteryID) {
        publicSpace = data.publicSpace;
        home = data.home;
        hospital = data.hospital;
        cemeteryLoc = cemeteryID;
        doctor = data.doctor;
        school = data.school;
        work = data.work;
        classroom = data.classroom;
    }

    void dumpLoctypeStatNow(unsigned timestamp) {
        auto realThis = static_cast<SimulationType*>(this);
        if (dumpLoctypeStat.length()>0) {
            if (locationTypeCounter.size()==0) {
                locationTypeCounter.resize(realThis->locs->generalLocationTypes.rbegin()->first + 1);
                std::ofstream file;
                file.open(dumpLoctypeStat); //open for write
                thrust::copy(locationTypeCounter.begin(), locationTypeCounter.end(), std::ostream_iterator<unsigned>(file, " "));
                file << "\n";
                file.close();
            }
            if (timestamp>0) {
                std::ofstream file;
                file.open(dumpLoctypeStat, std::ios_base::app); //just append
                thrust::copy(locationTypeCounter.begin(), locationTypeCounter.end(), std::ostream_iterator<unsigned>(file, " "));
                file << "\n";
                file.close();
            }
            thrust::fill(locationTypeCounter.begin(),locationTypeCounter.end(),(unsigned)0);
        }
    }

    // Counts the workers of every site once, on the host. Everybody belongs to their main workplace.
    void countSiteWorkers() {
        auto realThis = static_cast<SimulationType*>(this);
        const unsigned none = std::numeric_limits<unsigned>::max();
        const unsigned numberOfAgents = realThis->agents->location.size();
        unsigned long* offsetPtr = thrust::raw_pointer_cast(realThis->agents->locationOffset.data());
        unsigned* locationsPtr = thrust::raw_pointer_cast(realThis->agents->possibleLocations.data());
        uint8_t* typesPtr = thrust::raw_pointer_cast(realThis->agents->possibleTypes.data());
        const unsigned homeType = home, schoolType = school, workType = work, classroomType = classroom;
        auto placeOf = [&](unsigned role) {
            thrust::device_vector<unsigned> place(numberOfAgents);
            thrust::transform(thrust::make_counting_iterator<unsigned>(0), thrust::make_counting_iterator<unsigned>(numberOfAgents), place.begin(),
                RealMovementOps::PlaceOfRole{ role, offsetPtr, locationsPtr, typesPtr, homeType, schoolType, workType });
            return thrust::host_vector<unsigned>(place);
        };
        const thrust::host_vector<unsigned> workplaces = placeOf(workType), homes = placeOf(homeType);
        const thrust::host_vector<typename SimulationType::TypeOfLocation_t> types(realThis->locs->locType);
        thrust::host_vector<unsigned> workers(types.size(), 0u);
        for (unsigned site : workplaces)
            if (site != none && types[site] != schoolType && types[site] != classroomType) workers[site]++;
        for (unsigned site : homes)
            if (site != none && types[site] != workType) workers[site] = 0;
        siteWorkers = workers;
    }

    // Sends the contacts at work of the cases found since last midnight into quarantine, and starts a new count.
    void quarantineWorkContacts(unsigned timestamp, unsigned timeStep) {
        auto realThis = static_cast<SimulationType*>(this);
        if (quarantinePolicy > 2 && workContacts.perCase > 0.0f && thrust::reduce(workCases.begin(), workCases.end(), 0u) > 0) {
            if (siteWorkers.size() == 0) countSiteWorkers();
            AgentStats* agentStatsPtr = thrust::raw_pointer_cast(realThis->agents->agentStats.data());
            auto* agentStatesPtr = thrust::raw_pointer_cast(realThis->agents->PPValues.data());
            bool* quarantinedPtr = thrust::raw_pointer_cast(realThis->agents->quarantined.data());
            const bool* diagnosedPtr = thrust::raw_pointer_cast(realThis->agents->diagnosed.data());
            const unsigned* casesPtr = thrust::raw_pointer_cast(workCases.data());
            const unsigned* workersPtr = thrust::raw_pointer_cast(siteWorkers.data());
            const auto* locationTypePtr = thrust::raw_pointer_cast(realThis->locs->locType.data());
            const RealMovementOps::PlaceOfRole workplace{ work,
                thrust::raw_pointer_cast(realThis->agents->locationOffset.data()),
                thrust::raw_pointer_cast(realThis->agents->possibleLocations.data()),
                thrust::raw_pointer_cast(realThis->agents->possibleTypes.data()),
                home,
                school,
                work };
            const npi::WorkContacts rule = workContacts;
            const unsigned workType = work, stepsPerDay = 24 * 60 / timeStep;
            const bool immuneToo = quarantineImmuneActive;
            thrust::for_each(thrust::make_counting_iterator<unsigned>(0),
                thrust::make_counting_iterator<unsigned>(realThis->agents->location.size()),
                [=] HD(unsigned i) {
                    const unsigned site = workplace(i);
                    if (site == std::numeric_limits<unsigned>::max() || casesPtr[site] == 0) return;
                    if (locationTypePtr[site] != workType && !rule.everywhere) return;
                    AgentStats& stat = agentStatsPtr[i];
                    if (diagnosedPtr[i] || (quarantinedPtr[i] && stat.quarantinedUntilTimestamp > timestamp)) return;
                    if (agentStatesPtr[i].getWBState() == states::WBStates::D) return;
                    // The same people are exempt as in a household: earlier diagnosis, or vaccinated
                    if (!immuneToo && ((stat.diagnosedTimestamp > 0 && !agentStatesPtr[i].isInfected()) || stat.immunizationTimestamp > 0)) return;
                    if (!npi::isWorkContact(i, site, timestamp / stepsPerDay, workersPtr[site], casesPtr[site], rule.perCase)) return;
                    quarantinedPtr[i] = true;
                    stat.quarantinedTimestamp = timestamp;
                    stat.quarantinedUntilTimestamp = timestamp + rule.days * stepsPerDay;
                    stat.daysInQuarantine += rule.days;
                });
        }
        thrust::fill(workCases.begin(), workCases.end(), 0u);
    }

    void planLocations(Timehandler simTime, unsigned timeStep) {
        PROFILE_FUNCTION();
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;
        unsigned numberOfAgents = agentLocations.size();
        unsigned numberOfLocations = realThis->locs->locationListOffsets.size() - 1;
        unsigned timestamp = simTime.getTimestamp();
        if (stepsUntilMove.size() == 0) {
            stepsUntilMove.resize(numberOfAgents);
            noWorkLoc.resize(numberOfLocations);
            noWorkAgent.resize(numberOfAgents);
        }
        if (curfewTimeConverted == false) {
            curfewBegin = curfewBegin / timeStep;
            curfewEnd = curfewEnd / timeStep;
            curfewTimeConverted = true;
        }
        // If curfew, noone moves before curfew ends. Only while a curfew is active: a curfew that has ended must
        // not keep holding agents until its old end time every morning. A (typed) curfew window inside one day is
        // not held here at all: the step at its start (00:00 included) sends agents home, and agents the curfew
        // exempts (hospital admissions, the dead) keep moving. (The midnight hold of evening curfews also holds
        // agents whose non-COVID hospital stay starts at midnight until the curfew ends; legacy quirk L17.)
        if (npiMovement.numCurfews > 0) {
            // Typed curfews: each agent is held until the end of the curfew that applies to it, if that curfew runs
            // over midnight.
            const uint64_t* agentScopePtr = npiAgentScope.empty() ? nullptr : thrust::raw_pointer_cast(npiAgentScope.data());
            const npi::CurfewRule* curfews = thrust::raw_pointer_cast(npiCurfews.data());
            unsigned numCurfews = npiMovement.numCurfews;
            // Agents whom the curfew exempts are not held: they keep their ordinary night and morning, and a trip to
            // anything but their work before the end of the curfew is refused where the destination is chosen.
            const unsigned* agentTypesPtr = thrust::raw_pointer_cast(realThis->agents->types.data());
            thrust::transform(thrust::make_counting_iterator<unsigned>(0),
                thrust::make_counting_iterator<unsigned>(numberOfAgents),
                stepsUntilMove.begin(),
                [agentScopePtr, agentTypesPtr, curfews, numCurfews] HD(unsigned i) {
                    int k = npi::typedCurfewFor(i, curfews, numCurfews, agentScopePtr != nullptr ? agentScopePtr[i] : 0);
                    if (k < 0 || curfews[k].begin <= curfews[k].end) return 0u;
                    if (agentTypesPtr[i] < 64 && ((curfews[k].exemptAgentTypes >> agentTypesPtr[i]) & 1u)) return 0u;
                    return curfews[k].end;
                });
        } else {
            // the old form of the rule: agent type 7 (index 6) is exempt
            const unsigned* agentTypesPtr = thrust::raw_pointer_cast(realThis->agents->types.data());
            const unsigned hold = enableCurfew ? curfewEnd : 0u;
            thrust::transform(thrust::make_counting_iterator<unsigned>(0),
                thrust::make_counting_iterator<unsigned>(numberOfAgents),
                stepsUntilMove.begin(),
                [agentTypesPtr, hold] HD(unsigned i) { return agentTypesPtr[i] == 6u ? 0u : hold; });
        }
        thrust::fill(realThis->agents->stayedHome.begin(), realThis->agents->stayedHome.end(), true);

        // For each agent that is under 14 years, check if quarantined or school closed, if so flag home as noWork
        thrust::fill(noWorkLoc.begin(), noWorkLoc.end(), RealMovementOps::noWorkNoRequest);
        thrust::fill(noWorkAgent.begin(), noWorkAgent.end(), (uint8_t)0u);
        unsigned* noWorkLocPtr = thrust::raw_pointer_cast(noWorkLoc.data());
        uint8_t* noWorkAgentPtr = thrust::raw_pointer_cast(noWorkAgent.data());
        thrust::device_vector<typename SimulationType::AgentMeta_t>& agentMetaData = realThis->agents->agentMetaData;
        typename SimulationType::AgentMeta_t* agentMetaDataPtr = thrust::raw_pointer_cast(agentMetaData.data());
        thrust::device_vector<bool>& quarantined = realThis->agents->quarantined;
        bool* quarantinedPtr = thrust::raw_pointer_cast(quarantined.data());
        thrust::device_vector<bool>& locationStates = realThis->locs->states;
        bool* locationStatesPtr = thrust::raw_pointer_cast(locationStates.data());
        thrust::device_vector<unsigned>& closedUntil = realThis->locs->closedUntil;
        unsigned* closedUntilPtr = thrust::raw_pointer_cast(closedUntil.data());
        thrust::device_vector<unsigned long>& locationOffset = realThis->agents->locationOffset;
        unsigned long* locationOffsetPtr = thrust::raw_pointer_cast(locationOffset.data());
        thrust::device_vector<unsigned>& possibleLocations = realThis->agents->possibleLocations;
        unsigned* possibleLocationsPtr = thrust::raw_pointer_cast(possibleLocations.data());
        thrust::device_vector<uint8_t>& possibleTypes = realThis->agents->possibleTypes;
        uint8_t* possibleTypesPtr = thrust::raw_pointer_cast(possibleTypes.data());
        thrust::device_vector<typename SimulationType::PPState_t>& agentStates = realThis->agents->PPValues;
        typename SimulationType::PPState_t* agentStatesPtr = thrust::raw_pointer_cast(agentStates.data());
        thrust::device_vector<AgentStats>& agentStats = realThis->agents->agentStats;
        AgentStats* agentStatsPtr = thrust::raw_pointer_cast(agentStats.data());
        thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locationTypes = realThis->locs->locType;
        thrust::device_vector<unsigned>& locationQuarantineUntil = realThis->locs->quarantineUntil;
        unsigned* locationQuarantineUntilPtr = thrust::raw_pointer_cast(locationQuarantineUntil.data());

        // if quarantinePolicy >3, check if more than 1 classroom in a school is quarantined (new or still closed), if so,
        // quarantine the school and all classrooms
        if (quarantinePolicy > 3) {
            thrust::device_vector<unsigned>& schools = realThis->locs->schools;
            unsigned* schoolsPtr = thrust::raw_pointer_cast(schools.data());
            thrust::device_vector<unsigned>& classrooms = realThis->locs->classrooms;
            unsigned* classroomsPtr = thrust::raw_pointer_cast(classrooms.data());
            thrust::device_vector<unsigned>& classroomOffsets = realThis->locs->classroomOffsets;
            unsigned* classroomOffsetsPtr = thrust::raw_pointer_cast(classroomOffsets.data());
            unsigned numSchools = schools.size();

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
            for (unsigned i = 0; i < numSchools; i++) {
                RealMovementOps::checkSchoolQuarantine(
                    i, schoolsPtr, classroomsPtr, classroomOffsetsPtr, locationQuarantineUntilPtr, closedUntilPtr, timestamp);
            }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
            RealMovementOps::checkSchoolQuarantineDriver<<<(numSchools - 1) / 256 + 1, 256>>>(
                numSchools, schoolsPtr, classroomsPtr, classroomOffsetsPtr, locationQuarantineUntilPtr, closedUntilPtr, timestamp);
            cudaDeviceSynchronize();
#endif
        }

        // put all workers of quarantined workpalces into quarantine, and clear workplace quarantine
        // put all attendees of quarantined classroom into quarantine, clear classroom quarantine, close classroom
        if (quarantinePolicy > 2) {
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
            for (unsigned i = 0; i < numberOfAgents; i++) {
                RealMovementOps::checkSchoolWorkQuarantine(i,
                    agentStatsPtr,
                    agentStatesPtr,
                    quarantinedPtr,
                    locationQuarantineUntilPtr,
                    locationOffsetPtr,
                    possibleLocationsPtr,
                    possibleTypesPtr,
                    home,
                    work,
                    school,
                    classroom,
                    thrust::raw_pointer_cast(locationTypes.data()),
                    residentsApart,
                    timestamp,
                    timeStep,
                    tracked);
            }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
            RealMovementOps::checkSchoolWorkQuarantineDriver<<<(numberOfAgents - 1) / 256 + 1, 256>>>(numberOfAgents,
                agentStatsPtr,
                agentStatesPtr,
                quarantinedPtr,
                locationQuarantineUntilPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home,
                work,
                school,
                classroom,
                thrust::raw_pointer_cast(locationTypes.data()),
                residentsApart,
                timestamp,
                timeStep,
                tracked);
            cudaDeviceSynchronize();
#endif
            unsigned schoolType = school;
            unsigned classroomType = classroom;
            unsigned workType = work;
            // Clear quarantine flags, set closedUntil instead for schools/classrooms
            thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(
                                 closedUntil.begin(), locationQuarantineUntil.begin(), locationTypes.begin())),
                thrust::make_zip_iterator(
                    thrust::make_tuple(closedUntil.end(), locationQuarantineUntil.end(), locationTypes.end())),
                [schoolType, classroomType, workType, timestamp] HD(
                    thrust::tuple<unsigned&, unsigned&, typename SimulationType::TypeOfLocation_t&> tup) {
                    if (thrust::get<1>(tup) > timestamp
                        && (thrust::get<2>(tup) == schoolType || thrust::get<2>(tup) == classroomType)) {
                        thrust::get<0>(tup) = thrust::get<1>(tup);
                        thrust::get<1>(tup) = 0;
                    } else if (thrust::get<1>(tup) > timestamp && thrust::get<2>(tup) == workType) {
                        thrust::get<1>(tup) = 0;
                    }
                });
        }

        if (residentsApart) {
            if (workCases.size() == 0)
                workCases.resize(numberOfLocations, 0u);
            else
                quarantineWorkContacts(timestamp, timeStep);
        }

        // Check if minors are alone at home, flag home
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
        for (unsigned i = 0; i < numberOfAgents; i++) {
            RealMovementOps::checkUnderageAtHome(i,
                noWorkLocPtr,
                agentMetaDataPtr,
                quarantinedPtr,
                locationStatesPtr,
                closedUntilPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home,
                school,
                work,
                classroom,
                timestamp,
                schoolAgeRestriction);
        }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
        RealMovementOps::checkUnderageAtHomeDriver<<<(numberOfAgents - 1) / 256 + 1, 256>>>(numberOfAgents,
            noWorkLocPtr,
            agentMetaDataPtr,
            quarantinedPtr,
            locationStatesPtr,
            closedUntilPtr,
            locationOffsetPtr,
            possibleLocationsPtr,
            possibleTypesPtr,
            home,
            school,
            work,
            classroom,
            timestamp,
            schoolAgeRestriction);
        cudaDeviceSynchronize();
#endif

        // For each adult working agent (25-65), if home is flagged, at least one adult is flagged as not working that day
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
        for (unsigned i = 0; i < numberOfAgents; i++) {
            RealMovementOps::setNoWorkToday(i,
                noWorkLocPtr,
                agentMetaDataPtr,
                locationOffsetPtr,
                possibleLocationsPtr,
                possibleTypesPtr,
                home);
        }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
        RealMovementOps::setNoWorkTodayDriver<<<(numberOfAgents - 1) / 256 + 1, 256>>>(numberOfAgents,
            noWorkLocPtr,
            agentMetaDataPtr,
            locationOffsetPtr,
            possibleLocationsPtr,
            possibleTypesPtr,
            home);
        cudaDeviceSynchronize();
#endif
        // Commit the deterministic selection for one stay-at-home adult per flagged household.
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
        for (unsigned i = 0; i < numberOfLocations; i++) {
            RealMovementOps::finalizeNoWorkToday(i, numberOfAgents, noWorkLocPtr, noWorkAgentPtr);
        }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
        RealMovementOps::finalizeNoWorkTodayDriver<<<(numberOfLocations - 1) / 256 + 1, 256>>>(
            numberOfLocations, numberOfAgents, noWorkLocPtr, noWorkAgentPtr);
        cudaDeviceSynchronize();
#endif
        //dumpLoctypeStatNow(timestamp);
    }


    void movement(Timehandler simTime, unsigned timeStep) {
        PROFILE_FUNCTION();
        auto realThis = static_cast<SimulationType*>(this);

        RealMovementOps::MovementArguments<typename SimulationType::PPState_t,
            typename SimulationType::AgentMeta_t,
            typename SimulationType::TypeOfLocation_t>
            a;

        a.quarantinePolicy = quarantinePolicy;
        a.quarantineLength = quarantineLength;
        a.tracked = this->tracked;
        a.hospitalType = hospital;
        a.residentsApart = residentsApart;
        a.workCasesPtr = workCases.empty() ? nullptr : thrust::raw_pointer_cast(workCases.data());
        a.homeQuarantineLiftedPtr = realThis->agents->homeQuarantineLifted.empty() ? nullptr : thrust::raw_pointer_cast(realThis->agents->homeQuarantineLifted.data());
        a.hospitalCovidType = covidHospitalType == 0 ? hospital : covidHospitalType;
        for (unsigned k = 0; k < HospitalStays::MAX_KINDS; k++)
            a.hospitalKindType[k] = k < realThis->hospitalStays.kinds ? realThis->hospitalStays.locationType[k] : hospital;
        a.homeType = home;
        a.publicPlaceType = publicSpace;
        a.doctorType = doctor;
        a.timeStep = timeStep;
        a.simTime = TimeDay(simTime);
        a.cemeteryLoc = cemeteryLoc;
        a.schoolType = school;
        a.classroomType = classroom;
        a.workType = work;
        a.enableCurfew = enableCurfew;
        a.curfewBegin = curfewBegin;
        a.curfewEnd = curfewEnd;
        a.schoolAgeRestriction = schoolAgeRestriction;
        a.quarantineImmuneActive = quarantineImmuneActive;
        a.lockdownNonvaccActive = lockdownNonvaccActive;
        a.locationScopePtr = npiLocationScope.empty() ? nullptr : thrust::raw_pointer_cast(npiLocationScope.data());
        a.agentScopePtr = npiAgentScope.empty() ? nullptr : thrust::raw_pointer_cast(npiAgentScope.data());
        a.npi = npiMovement;
        a.npi.workClosures = npiWorkClosures.empty() ? nullptr : thrust::raw_pointer_cast(npiWorkClosures.data());
        a.npi.telework = npiTelework.empty() ? nullptr : thrust::raw_pointer_cast(npiTelework.data());
        a.npi.stayHome = npiStayHome.empty() ? nullptr : thrust::raw_pointer_cast(npiStayHome.data());
        a.npi.locationRules = npiLocationRules.empty() ? nullptr : thrust::raw_pointer_cast(npiLocationRules.data());
        a.npi.curfews = npiCurfews.empty() ? nullptr : thrust::raw_pointer_cast(npiCurfews.data());
        a.npi.day = simTime.getTimestamp() / (24 * 60 / timeStep);

        // Location-based data
        thrust::device_vector<unsigned>& locationAgentList = realThis->locs->locationAgentList;
        unsigned* locationAgentListPtr = thrust::raw_pointer_cast(locationAgentList.data());
        thrust::device_vector<unsigned>& locationListOffsets = realThis->locs->locationListOffsets;
        unsigned* locationListOffsetsPtr = thrust::raw_pointer_cast(locationListOffsets.data());
        thrust::device_vector<unsigned>& locationIdsOfAgents = realThis->locs->locationIdsOfAgents;
        unsigned* locationIdsOfAgentsPtr = thrust::raw_pointer_cast(locationIdsOfAgents.data());
        thrust::device_vector<bool>& locationStates = realThis->locs->states;
        a.locationStatesPtr = thrust::raw_pointer_cast(locationStates.data());
        thrust::device_vector<unsigned>& closedUntil = realThis->locs->closedUntil;
        a.closedUntilPtr = thrust::raw_pointer_cast(closedUntil.data());
        thrust::device_vector<unsigned>& locationCapacities = realThis->locs->capacity;
        a.locationCapacitiesPtr = thrust::raw_pointer_cast(locationCapacities.data());
        thrust::device_vector<unsigned>& locationQuarantineUntil = realThis->locs->quarantineUntil;
        a.locationQuarantineUntilPtr = thrust::raw_pointer_cast(locationQuarantineUntil.data());
        locationQuarantineStart = locationQuarantineUntil;// snapshot read by the agents of this step
        a.locationQuarantineStartPtr = thrust::raw_pointer_cast(locationQuarantineStart.data());
        thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locationTypes = realThis->locs->locType;
        a.locationTypePtr = thrust::raw_pointer_cast(locationTypes.data());
        a.essentialLocPtr = thrust::raw_pointer_cast(realThis->locs->essential.data());

        // Agent-based data
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;
        a.agentLocationsPtr = thrust::raw_pointer_cast(agentLocations.data());
        thrust::device_vector<unsigned>& agentTypes = realThis->agents->types;
        a.agentTypesPtr = thrust::raw_pointer_cast(agentTypes.data());
        thrust::device_vector<typename SimulationType::PPState_t>& agentStates = realThis->agents->PPValues;
        a.agentStatesPtr = thrust::raw_pointer_cast(agentStates.data());
        thrust::device_vector<typename SimulationType::AgentMeta_t>& agentMetaData = realThis->agents->agentMetaData;
        a.agentMetaDataPtr = thrust::raw_pointer_cast(agentMetaData.data());
        thrust::device_vector<bool>& diagnosed = realThis->agents->diagnosed;
        a.diagnosedPtr = thrust::raw_pointer_cast(diagnosed.data());
        thrust::device_vector<bool>& stayedHome = realThis->agents->stayedHome;
        a.stayedHomePtr = thrust::raw_pointer_cast(stayedHome.data());
        thrust::device_vector<bool>& quarantined = realThis->agents->quarantined;
        a.quarantinedPtr = thrust::raw_pointer_cast(quarantined.data());
        thrust::device_vector<AgentStats>& agentStats = realThis->agents->agentStats;
        a.agentStatsPtr = thrust::raw_pointer_cast(agentStats.data());
        a.stepsUntilMovePtr = thrust::raw_pointer_cast(this->stepsUntilMove.data());
        a.noWorkAgentPtr = thrust::raw_pointer_cast(noWorkAgent.data());

        // Arrays storing actual location IDs for each agent, for each location
        // type
        thrust::device_vector<unsigned long>& locationOffset = realThis->agents->locationOffset;
        a.locationOffsetPtr = thrust::raw_pointer_cast(locationOffset.data());
        thrust::device_vector<unsigned>& possibleLocations = realThis->agents->possibleLocations;
        a.possibleLocationsPtr = thrust::raw_pointer_cast(possibleLocations.data());
        thrust::device_vector<uint8_t>& possibleTypes = realThis->agents->possibleTypes;
        a.possibleTypesPtr = thrust::raw_pointer_cast(possibleTypes.data());

        // Arrays storing movement behaviour with general locationTypes - for
        // each agent type, WB state, and day
        thrust::device_vector<unsigned>& eventOffset = realThis->agents->agentTypes.eventOffset;
        a.eventOffsetPtr = thrust::raw_pointer_cast(eventOffset.data());
        thrust::device_vector<AgentTypeList::Event>& events = realThis->agents->agentTypes.events;
        a.eventsPtr = thrust::raw_pointer_cast(events.data());


        unsigned numberOfAgents = agentLocations.size();
        unsigned numberOfLocations = locationListOffsets.size() - 1;

        a.day = simTime.getDay();
        if (holidayModeActive) { a.day = Days::SUNDAY; }
        a.timestamp = simTime.getTimestamp();

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
#pragma omp parallel for
        for (unsigned i = 0; i < numberOfAgents; i++) { RealMovementOps::doMovement(i, a); }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
        RealMovementOps::doMovementDriver<<<(numberOfAgents - 1) / 256 + 1, 256>>>(numberOfAgents, a);
        cudaDeviceSynchronize();
#endif
        Util::updatePerLocationAgentLists(agentLocations, locationIdsOfAgents, locationAgentList, locationListOffsets);

        if (dumpLocationAgentList.length()>0) {
            std::ofstream file;
            file.open(dumpLocationAgentList + "/locationList"+std::to_string(a.timestamp)+".txt");
            file << locationListOffsets.size()-1 << "\n";
            thrust::copy(locationListOffsets.begin(), locationListOffsets.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(locationAgentList.begin(), locationAgentList.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            file.close();
        }

        if (dumpLoctypeStat.length()>0) {
            dumpLoctypeStatNow(simTime.getTimestamp());
            typename SimulationType::TypeOfLocation_t *locationTypePtr = thrust::raw_pointer_cast(locationTypes.data());
            unsigned* locationListOffsetsPtr = thrust::raw_pointer_cast(locationListOffsets.data());
            unsigned numLocTypes = realThis->locs->generalLocationTypes.rbegin()->first + 1;
            unsigned* locationTypeCounterPtr = thrust::raw_pointer_cast(locationTypeCounter.data());
            #if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
            std::cout << "Error, dumpLoctypeStat not implemented for CPU\n";
            exit(1);
            #elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
            RealMovementOps::countByType<<<(numberOfLocations-1)/256+1,256>>>(numberOfLocations, numLocTypes, locationTypePtr, locationListOffsetsPtr, locationTypeCounterPtr);
            cudaDeviceSynchronize();
            #endif
        }
    }
};
