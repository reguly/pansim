#include "agentsList.h"

#include "simulation.h"
#include "configTypes.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <tuple>

namespace {
const char* dayToName(Days day) {
    static const char* kNames[7] = { "MONDAY", "TUESDAY", "WEDNESDAY", "THURSDAY", "FRIDAY", "SATURDAY", "SUNDAY" };
    const int idx = static_cast<int>(day);
    return (idx >= 0 && idx < 7) ? kNames[idx] : "UNKNOWN";
}

void validateScheduleTime(unsigned typeID, const std::string& typeName, const char* field, double value) {
    if (value == -1.0) {
        return;
    }
    if (value < 0.0 || std::round((value - std::floor(value)) * 100.0) >= 60.0) {
        throw IOAgentTypes::InvalidScheduleTime(typeID, typeName, field, value);
    }
}
} // namespace

template<typename PPState, typename AgentMeta, typename Location>
std::map<unsigned, unsigned> AgentList<PPState, AgentMeta, Location>::initAgentTypes(const parser::AgentTypes& inputData) {
    std::map<unsigned, unsigned> agentTypeIDMapping;
    agentTypes = AgentTypeList(inputData.types.size());
    std::set<std::tuple<unsigned, int, int>> filledSlots;
    unsigned idx = 0;
    for (auto& type : inputData.types) {
        agentTypeIDMapping.emplace(type.ID, idx);
        for (const auto& sch : type.schedulesUnique) {
            auto wb = states::parseWBState(sch.WB);
            auto days = Timehandler::parseDays(sch.dayType);

            std::vector<AgentTypeList::Event> events;
            events.reserve(sch.schedule.size());
            for (const auto& e : sch.schedule) {
                validateScheduleTime(static_cast<unsigned>(type.ID), type.name, "start", e.start);
                validateScheduleTime(static_cast<unsigned>(type.ID), type.name, "end", e.end);
                validateScheduleTime(static_cast<unsigned>(type.ID), type.name, "duration", e.duration);
                events.emplace_back(e);
            }
            for (auto day : days) {
                if (!filledSlots.emplace(idx, static_cast<int>(wb), static_cast<int>(day)).second) {
                    throw IOAgentTypes::RepetitiveEventType(
                        static_cast<unsigned>(type.ID), type.name, sch.WB, dayToName(day));
                }
                agentTypes.addSchedule(idx, std::make_pair(wb, day), events);
            }
        }
        ++idx;
    }

    return agentTypeIDMapping;
}

template<typename PPState, typename AgentMeta, typename Location>
void AgentList<PPState, AgentMeta, Location>::initializeArgs(const cxxopts::ParseResult& result) {
    disableTourists = result["disableTourists"].as<unsigned>();
    diagnosticLevel = result["diags"].as<unsigned>();
    try {
        quarantinePolicy = result["quarantinePolicy"].as<unsigned>();
        quarantineLength = result["quarantineLength"].as<unsigned>();
    } catch (std::exception&) {
    }
    timeStep = result["deltat"].as<unsigned>();
}

template<typename PPState, typename AgentMeta, typename Location>
void AgentList<PPState, AgentMeta, Location>::initAgents(
    population::Agents& in,
    const std::map<unsigned, unsigned>& typeMap,
    const std::map<unsigned, std::vector<unsigned>>& agentTypeLocType,
    const std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>>& progressionMatrices,
    const parser::LocationTypes& locationTypes) {
    if (disableTourists) {
        population::removeType(in, population::kTouristType);
    } else if (!in.unknownLocationOfTourist.empty()) {
        throw IOAgents::InvalidLocationID(in.unknownLocationOfTourist);
    }
    if (!in.unknownLocation.empty()) {
        throw IOAgents::InvalidLocationID(in.unknownLocation);
    }
    const auto n = in.size();
    reserve(n);

    // People with the same age, sex, condition and state start with the same values: work them out once for each combination.
    // Only states of random length differ: these people get their own, one after the other, as each draws a random number.
    struct Start {
        PPState ppState;
        AgentStats stat;
        AgentMeta meta;
        unsigned progression;
        bool random;
    };
    std::vector<std::pair<std::size_t, PPState>> own;
    auto makeState = [](const std::string& state, unsigned progression, const AgentMeta& meta) {
        PPState p(state, progression);
        p.setAgeTransmissionMultiplier(meta.getAgeTransmission());
        if (p.getStateIdx() == 0) {
            float ageSusc = meta.getAgeSusceptibility();
            for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
                p.setSusceptible(ageSusc, v);
            }
        }
        return p;
    };
    std::vector<Start> starts;
    const std::size_t nCond = in.preCondNames.size(), nState = in.stateNames.size();
    constexpr unsigned kAges = 256;
    std::vector<int> startOf(kAges * 2 * nCond * nState, -1);
    auto slot = [&in, nCond, nState](std::size_t i) {
        return ((std::size_t(in.age[i]) * 2 + (in.sex[i] == 'M')) * nCond + in.preCond[i]) * nState + in.state[i];
    };
    for (std::size_t i = 0; i < n; ++i) {
        if (in.age[i] >= kAges) { throw IOAgents::NotDefinedAge(in.age[i]); }
        if (in.sex[i] != 'M' && in.sex[i] != 'F') { throw IOAgents::InvalidGender(std::string(1, in.sex[i])); }
        int& s = startOf[slot(i)];
        if (s >= 0) {
            if (starts[s].random) {
                own.emplace_back(i, makeState(in.stateNames[in.state[i]], starts[s].progression, starts[s].meta));
            }
            continue;
        }
        s = static_cast<int>(starts.size());
        const std::string& preCond = in.preCondNames[in.preCond[i]];
        auto it = progressionMatrices.find(std::make_pair(static_cast<unsigned>(in.age[i]), preCond));
        if (it == progressionMatrices.end()) {
            throw IOAgents::NotDefinedCondition(preCond);
        }
        const std::string& state = in.stateNames[in.state[i]];
        const unsigned progression = it->second.second;
        const AgentMeta meta(in.sex[i], in.age[i], preCond);
        Start x{ makeState(state, progression, meta), AgentStats(), meta, progression, PPState::isStartRandom(state, progression) };
        if (x.ppState.isInfected() > 0) {
            x.stat.infectedTimestamp = 0;
            x.stat.infectedCount = 1;
            x.stat.worstState = x.ppState.getStateIdx();
            x.stat.worstStateTimestamp = 0;
        }
        starts.push_back(x);
        if (x.random) { own.emplace_back(i, x.ppState); }
    }
    const Start any = starts.empty() ? Start{ PPState(), AgentStats(), AgentMeta(), 0, false } : starts.front();

    // agent types, and the types of location that each needs
    struct Type {
        unsigned index = 0;
        bool known = false;
        std::vector<unsigned> needs;
    };
    std::vector<Type> typeOf(65536);
    for (const auto& t : typeMap) {
        if (t.first < typeOf.size()) { typeOf[t.first] = Type{ t.second, true, agentTypeLocType.find(t.first)->second }; }
    }
    thrust::host_vector<unsigned> types_h(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Type& t = typeOf[in.typeID[i]];
        if (!t.known) { throw IOAgents::InvalidAgentType(in.typeID[i]); }
        types_h[i] = t.index;
    }

    // the lists: where each starts, the home, and what is missing
    thrust::host_vector<unsigned long> locationOffset_h(n + 1);
    locationOffset_h[0] = 0;
    for (std::size_t i = 0; i < n; ++i) { locationOffset_h[i + 1] = locationOffset_h[i] + in.places[i]; }
    std::vector<std::size_t> firstPerson{ 0 };
    for (const auto& c : in.lists) { firstPerson.push_back(firstPerson.back() + c.people); }
    thrust::host_vector<unsigned> location_h(n);
    // An agent whose schedule sends it to a location type it has no location for cannot be simulated: the movement code
    // later looks that type up among the agent's locations and finds nothing. The first such agent is reported.
    std::vector<std::pair<std::size_t, std::string>> missing(in.lists.size());
    const unsigned homeType = locationTypes.home;
#pragma omp parallel for schedule(dynamic)
    for (long k = 0; k < static_cast<long>(in.lists.size()); ++k) {
        const population::ListChunk& c = in.lists[k];
        std::size_t e = 0;
        for (std::size_t i = firstPerson[k]; i < firstPerson[k + 1]; ++i) {
            const std::size_t end = e + in.places[i];
            const uint8_t *from = c.type.data() + e, *to = c.type.data() + end;
            const uint8_t* home = std::find(from, to, homeType);
            location_h[i] = home == to ? 0 : c.location[e + (home - from)];
            std::string missingTypes;
            for (unsigned t : typeOf[in.typeID[i]].needs) {
                if (std::find(from, to, t) == to) { missingTypes += (missingTypes.empty() ? "" : ", ") + std::to_string(t); }
            }
            if (!missingTypes.empty()) {
                missing[k] = { i, std::move(missingTypes) };
                break;
            }
            e = end;
        }
    }
    for (auto& m : missing) {
        if (!m.second.empty()) { throw IOAgents::MissingLocationType(m.first, types_h[m.first] + 1, std::move(m.second)); }
    }

    // people, in pieces, so that the host never holds the whole state
    PPValues.resize(n, any.ppState);
    agentStats.resize(n, any.stat);
    agentMetaData.resize(n, any.meta);
    diagnosed.resize(n);
    quarantined.resize(n);
    const std::size_t piece = std::min<std::size_t>(n, std::size_t(1) << 20);
    {
        thrust::host_vector<PPState> PPValues_h(piece, any.ppState);
        thrust::host_vector<AgentStats> agentStats_h(piece, any.stat);
        thrust::host_vector<AgentMeta> agentMetaData_h(piece, any.meta);
        auto nextOwn = own.begin();
        thrust::host_vector<bool> diagnosed_h(piece);
        thrust::host_vector<bool> quarantined_h(piece);
        for (std::size_t b = 0; b < n; b += piece) {
            const std::size_t m = std::min(piece, n - b);
#pragma omp parallel for
            for (long k = 0; k < static_cast<long>(m); ++k) {
                const std::size_t i = b + k;
                const Start& x = starts[startOf[slot(i)]];
                PPValues_h[k] = x.ppState;
                agentMetaData_h[k] = x.meta;
                AgentStats stat = x.stat;
                const bool d = in.diagnosed[i] != 0;
                if (d) {
                    stat.diagnosedTimestamp = 1;
                    if (quarantinePolicy > 0) {
                        stat.quarantinedTimestamp = 0;
                        stat.quarantinedUntilTimestamp = quarantineLength * 24 * 60 / timeStep;
                        stat.daysInQuarantine = quarantineLength;
                    }
                }
                agentStats_h[k] = stat;
                diagnosed_h[k] = d;
                quarantined_h[k] = d && quarantinePolicy > 0;
            }
            for (; nextOwn != own.end() && nextOwn->first < b + m; ++nextOwn) { PPValues_h[nextOwn->first - b] = nextOwn->second; }
            thrust::copy(PPValues_h.begin(), PPValues_h.begin() + m, PPValues.begin() + b);
            thrust::copy(agentStats_h.begin(), agentStats_h.begin() + m, agentStats.begin() + b);
            thrust::copy(agentMetaData_h.begin(), agentMetaData_h.begin() + m, agentMetaData.begin() + b);
            thrust::copy(diagnosed_h.begin(), diagnosed_h.begin() + m, diagnosed.begin() + b);
            thrust::copy(quarantined_h.begin(), quarantined_h.begin() + m, quarantined.begin() + b);
        }
    }
    stayedHome.resize(n);
    thrust::fill(stayedHome.begin(), stayedHome.end(), true);
    agents.resize(n, Agent<AgentList>(0));
    location = location_h;
    types = types_h;
    locationOffset = locationOffset_h;
    // the lists, each piece freed as soon as it is on the device
    possibleLocations.resize(locationOffset_h[n]);
    possibleTypes.resize(locationOffset_h[n]);
    std::size_t e = 0;
    for (auto& c : in.lists) {
        thrust::copy(c.location.begin(), c.location.end(), possibleLocations.begin() + e);
        thrust::host_vector<unsigned> t(c.type.begin(), c.type.end());
        thrust::copy(t.begin(), t.end(), possibleTypes.begin() + e);
        e += c.location.size();
        c = population::ListChunk();
    }
}

template<typename PPState, typename AgentMeta, typename Location>
void AgentList<PPState, AgentMeta, Location>::printAgentStatJSON(const std::string& fileName) {
    if (!fileName.empty()) { AgentStatOutput::write(fileName, agentStats); }
    if (diagnosticLevel > 0) {
        unsigned days = thrust::transform_reduce(
            thrust::make_zip_iterator(thrust::make_tuple(agentStats.begin(), agentMetaData.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(agentStats.end(), agentMetaData.end())),
            [] HD(thrust::tuple<AgentStats, AgentMeta> tup) {
                auto& stat = thrust::get<0>(tup);
                auto& meta = thrust::get<1>(tup);
                return unsigned(stat.daysInQuarantine * (meta.getAge() > 20 && meta.getAge() <= 65));
            },
            unsigned(0),
            thrust::plus<unsigned>());
        std::cout << "Total number of days in quarantine for agents 20<age<=65" << std::endl;
        std::cout << days << std::endl;

        unsigned cemeteryLocation = Location::getInstance()->locType.size() - 1;
        auto lambda = [cemeteryLocation] HD(AgentStats s) {
            return s.infectedTimestamp == std::numeric_limits<unsigned>::max() ? cemeteryLocation : s.infectedLocation;
        };
        thrust::device_vector<unsigned> agentInfectedLocType(agentStats.size());
        thrust::copy(
            thrust::make_permutation_iterator(
                Location::getInstance()->locType.begin(), thrust::make_transform_iterator(agentStats.begin(), lambda)),
            thrust::make_permutation_iterator(
                Location::getInstance()->locType.begin(), thrust::make_transform_iterator(agentStats.end(), lambda)),
            agentInfectedLocType.begin());
        thrust::sort(agentInfectedLocType.begin(), agentInfectedLocType.end());
        thrust::device_vector<unsigned> infectionsByLocTypeIDs(Location::getInstance()->generalLocationTypes.size() + 2, 0u);
        thrust::device_vector<unsigned> infectionsByLocTypeCount(Location::getInstance()->generalLocationTypes.size() + 2, 0u);
        thrust::reduce_by_key(
            agentInfectedLocType.begin(),
            agentInfectedLocType.end(),
            thrust::make_constant_iterator<unsigned>(1u),
            infectionsByLocTypeIDs.begin(),
            infectionsByLocTypeCount.begin());
        thrust::copy(
            infectionsByLocTypeIDs.begin(), infectionsByLocTypeIDs.end(), std::ostream_iterator<unsigned>(std::cout, " "));
        std::cout << std::endl;
        thrust::copy(
            infectionsByLocTypeCount.begin(),
            infectionsByLocTypeCount.end(),
            std::ostream_iterator<unsigned>(std::cout, " "));
        std::cout << std::endl;
    }
}

using SimulationT = config::Simulation_t;
template class AgentList<typename SimulationT::PPState_t, typename SimulationT::AgentMeta_t, typename SimulationT::LocationType>;
