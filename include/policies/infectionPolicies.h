#pragma once
#include "calendar.h"
#include "locationList.h"
#include "util.h"
#include "timeHandler.h"
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <string>

template<class SimulationType>
class BasicInfection {
private:
    double k;
    unsigned dumpToFile = 0;
    double c0_offset, trunc;
    std::vector<int> d_offset;
    int d_peak_offset;
    bool seasonByDate = false;
    calendar::Season season;
    bool flagInfectionAtLocations = false;
    bool traceInfections = false;
    std::string dumpDirectory = "";
    std::string infectionTracePath = "";
    std::string episodeTracePath = "";
    std::ofstream episodeTraceStream;
    double sheddingShape = 0.0;
    double traitShape = 0.0;
    std::string traitDist = "gamma";
    double traitSusceptibilityExp = 0.0;
    bool traitsInitialised = false;
    bool initialSheddingDone = false;
    thrust::device_vector<float> traitInfectiousness;
    thrust::device_vector<float> traitSusceptibility;
    thrust::device_vector<unsigned> newInfectionsAtLocationsAccumulator;
    thrust::device_vector<bool> infectionFlagAtLocations;
    thrust::device_vector<unsigned> newlyInfectedAgents;
    std::ofstream file;
    thrust::device_vector<unsigned> susceptible1;

    thrust::device_vector<float> infectionRatios;
    thrust::device_vector<float> fullInfectedCounts;

    // Homes (--homeGuestWeight, --homeNightWeight); negative: off
    float homeGuestWeight = -1.0f;
    unsigned homeGuestRole = 23;
    float homeNightWeight = -1.0f;
    unsigned homeNightFrom = 22 * 60, homeNightUntil = 7 * 60;// minutes after midnight
    thrust::device_vector<unsigned> homeOfAgent;
    thrust::device_vector<uint8_t> guestNow;     // per agent: at another household's home as a guest in this step
    thrust::device_vector<float> guestShedding;  // per agent: infectiousness if a guest, otherwise 0
    thrust::device_vector<float> guestsInfectious;// per location: sum of guestShedding
    thrust::device_vector<float> guestRatios;    // per location: chance of infection of a guest

    static unsigned minutesOfDay(const std::string& text, std::size_t at) {
        auto digit = [&](std::size_t i) { return i < text.size() && text[i] >= '0' && text[i] <= '9'; };
        if (!(digit(at) && digit(at + 1) && at + 2 < text.size() && text[at + 2] == ':' && digit(at + 3) && digit(at + 4)))
            throw CustomErrors("--homeNight must be HH:MM-HH:MM, not " + text);
        const unsigned h = (text[at] - '0') * 10 + (text[at + 1] - '0'), m = (text[at + 3] - '0') * 10 + (text[at + 4] - '0');
        if (h > 23 || m > 59) throw CustomErrors("--homeNight: no such time of day in " + text);
        return h * 60 + m;
    }

    static HD std::uint64_t mixBits(std::uint64_t x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    class DumpStore {
        std::vector<unsigned> timestamp;
        std::vector<unsigned> variant;
        std::vector<unsigned> locationIds;
        std::vector<unsigned> locationOffsets; //For the nth timeStampVariant
        std::vector<unsigned> infectedAgentsAtLocation;
        std::vector<unsigned> infectedAgentOffsets; //For the nth locationId
        std::vector<unsigned> infectiousAgentsAtLocation;
        std::vector<unsigned> infectiousAgentOffsets; //For the nth locationId
        std::vector<float>    infectiousnessOfAgents;
        public:
        DumpStore() {
            locationOffsets.push_back(0);
            infectedAgentOffsets.push_back(0);
            infectiousAgentOffsets.push_back(0);
        }
        void insert(unsigned _timestamp, unsigned _variant, thrust::host_vector<unsigned> _locationIds,
                    thrust::host_vector<unsigned> _infectedAgentsAtLocation, thrust::host_vector<unsigned> _peopleOffsetsByLocation,
                    thrust::host_vector<unsigned> _infectiousAgents,
                    thrust::host_vector<float> _infectiousnessOfAgents) {
                        timestamp.push_back(_timestamp);
                        variant.push_back(_variant);
                        locationIds.insert(locationIds.end(), _locationIds.begin(), _locationIds.end());
                        locationOffsets.push_back(locationIds.size());
                        infectedAgentsAtLocation.insert(infectedAgentsAtLocation.end(), _infectedAgentsAtLocation.begin(), _infectedAgentsAtLocation.end());
                        infectedAgentOffsets.push_back(infectedAgentsAtLocation.size());
                        unsigned prevsize = infectiousAgentsAtLocation.size();
                        thrust::transform(_peopleOffsetsByLocation.begin(), _peopleOffsetsByLocation.end(), _peopleOffsetsByLocation.begin(), [prevsize](unsigned in){return in+prevsize;});
                        infectiousAgentOffsets.insert(infectiousAgentOffsets.end(),_peopleOffsetsByLocation.begin()+1, _peopleOffsetsByLocation.end());
                        infectiousAgentsAtLocation.insert(infectiousAgentsAtLocation.end(), _infectiousAgents.begin(), _infectiousAgents.end());
                        infectiousnessOfAgents.insert(infectiousnessOfAgents.end(), _infectiousnessOfAgents.begin(), _infectiousnessOfAgents.end());
        }
        void write(std::string fname) {
            std::ofstream file;
            file.open(fname);
            file << timestamp.size() << "\n";
            thrust::copy(timestamp.begin(), timestamp.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(variant.begin(), variant.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(locationOffsets.begin(),
                locationOffsets.end(),
                std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(locationIds.begin(), locationIds.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(infectedAgentOffsets.begin(), infectedAgentOffsets.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(infectedAgentsAtLocation.begin(), infectedAgentsAtLocation.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(infectiousAgentOffsets.begin(), infectiousAgentOffsets.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(infectiousAgentsAtLocation.begin(), infectiousAgentsAtLocation.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            thrust::copy(infectiousnessOfAgents.begin(), infectiousnessOfAgents.end(), std::ostream_iterator<float>(file, " "));
            file << "\n";
            file.close();
        }
    };
    DumpStore *dumpstore = nullptr;

public:
    static void addProgramParameters(cxxopts::Options& options) {
        options.add_options()("k,infectionCoefficient",
            "Infection: >0 :infectiousness coefficient ",
            cxxopts::value<double>()->default_value("0.000347"))("dumpLocationInfections",// 291642
            "Dump per-location statistics every N timestep ",
            cxxopts::value<unsigned>()->default_value("0"))("dumpLocationInfectiousList",
            "Dump per-location list of infectious people ",
            cxxopts::value<std::string>()->default_value(""))
            ("d_offset",
            "seasonality day offset ",
            cxxopts::value<std::string>()->default_value("-5"))
            ("d_peak_offset",
            "seasonality peak day offset ",
            cxxopts::value<int>()->default_value("0"))
            ("trunc",
            "seasonality truncation value for Omicron ",
            cxxopts::value<double>()->default_value("0.58"))
            ("c0",
            "seasonality c0 value ",
            cxxopts::value<double>()->default_value("3.08"))
            ("seasonality",
            "legacy: the old curve with its special cases for days 251-449 and after day 600 of the run (--d_offset, --d_peak_offset, --trunc, --c0); "
            "date: depends on the date only (--seasonPeak, --seasonStrength, --seasonLowest, all three needed)",
            cxxopts::value<std::string>()->default_value("legacy"))
            ("seasonPeak",
            "--seasonality date: day of the year with the highest transmission, MM-DD",
            cxxopts::value<std::string>()->default_value(""))
            ("seasonStrength",
            "--seasonality date: relative fall from the peak to half a year away (0: no season), before --seasonLowest applies",
            cxxopts::value<double>()->default_value("0"))
            ("seasonLowest",
            "--seasonality date: lowest value of the factor",
            cxxopts::value<double>()->default_value("0"))
            ("sheddingShape",
            "Gamma shape of a per-infection shedding multiplier with mean 1 (CV^2 = 1/shape). <=0 disables it",
            cxxopts::value<double>()->default_value("0.3"))
            ("traitShape",
            "Shape of a persistent per-agent infectiousness trait with mean 1 (CV^2 = 1/shape). <=0 disables it",
            cxxopts::value<double>()->default_value("0.0"))
            ("traitDist",
            "Distribution family for persistent trait: gamma or lognormal",
            cxxopts::value<std::string>()->default_value("gamma"))
            ("traitSusceptibilityExp",
            "Exponent rho coupling persistent trait to susceptibility on hazard scale (trait^rho / mean). 0 disables it",
            cxxopts::value<double>()->default_value("0.0"))
            ("homeGuestWeight",
            "Weight of the contact between two people at a home of whom at least one is a guest (present in the role --homeGuestRole "
            "and not living there). Replaces, for these pairs only, the infectiousness of the home with its masks rules. Default: no difference is made",
            cxxopts::value<double>())
            ("homeGuestRole",
            "--homeGuestWeight: the location type under which agents list the homes they visit",
            cxxopts::value<unsigned>()->default_value("23"))
            ("homeNightWeight",
            "Weight of the contact between people at a home during --homeNight. Replaces the infectiousness of the home with its masks rules "
            "in these hours; guests keep --homeGuestWeight if that is given. Default: no difference is made",
            cxxopts::value<double>())
            ("homeNight",
            "--homeNightWeight: the hours, HH:MM-HH:MM, the first included, the second not; may run over midnight",
            cxxopts::value<std::string>()->default_value("22:00-07:00"))
            ("infectionTrace",
            "Write per-agent infection trace TSV (infector, state, timing, shedding, outcomes) to this path",
            cxxopts::value<std::string>()->default_value(""))
            ("episodeTrace",
            "Stream one row per infection episode at infection time to this TSV path",
            cxxopts::value<std::string>()->default_value(""));
    }

    [[nodiscard]] double getSheddingShape() const { return sheddingShape; }
    [[nodiscard]] const float* getTraitInfectiousnessPtr() const {
        return traitInfectiousness.empty() ? nullptr : thrust::raw_pointer_cast(traitInfectiousness.data());
    }
    [[nodiscard]] const float* getTraitSusceptibilityPtr() const {
        return traitSusceptibility.empty() ? nullptr : thrust::raw_pointer_cast(traitSusceptibility.data());
    }

    void finalize() {
        writeInfectionTrace();
        if (episodeTraceStream.is_open()) episodeTraceStream.close();
        if (flagInfectionAtLocations)
            dumpstore->write(dumpDirectory);
        delete dumpstore;
    }

protected:
    void initializeArgs(const cxxopts::ParseResult& result) {
        this->k = result["infectionCoefficient"].as<double>();
        dumpToFile = result["dumpLocationInfections"].as<unsigned>();
        dumpDirectory = result["dumpLocationInfectiousList"].as<std::string>();
        d_offset = splitStringInt(result["d_offset"].as<std::string>(), ',');
        d_peak_offset = result["d_peak_offset"].as<int>();
        c0_offset = result["c0"].as<double>();
        trunc = result["trunc"].as<double>();
        const std::string mode = result["seasonality"].as<std::string>();
        const auto given = result.count("seasonPeak") + result.count("seasonStrength") + result.count("seasonLowest");
        if (mode == "date") {
            if (result.count("seasonPeak") == 0 || result.count("seasonStrength") == 0 || result.count("seasonLowest") == 0)
                throw CustomErrors("--seasonality date needs --seasonPeak, --seasonStrength and --seasonLowest");
            for (const char* old : { "d_offset", "d_peak_offset", "trunc", "c0" })
                if (result.count(old) != 0) throw CustomErrors(std::string("--") + old + " belongs to --seasonality legacy");
            static_cast<SimulationType*>(this)->run.need("--seasonality date");
            season = calendar::Season::read(result["seasonPeak"].as<std::string>(), result["seasonStrength"].as<double>(), result["seasonLowest"].as<double>());
            seasonByDate = true;
        } else if (mode != "legacy") {
            throw CustomErrors("--seasonality must be legacy or date");
        } else if (given != 0) {
            throw CustomErrors("--seasonPeak, --seasonStrength and --seasonLowest need --seasonality date");
        }
        sheddingShape = result["sheddingShape"].as<double>();
        traitShape = result["traitShape"].as<double>();
        traitDist = result["traitDist"].as<std::string>();
        traitSusceptibilityExp = result["traitSusceptibilityExp"].as<double>();
        infectionTracePath = result["infectionTrace"].as<std::string>();
        episodeTracePath = result["episodeTrace"].as<std::string>();
        if (traitShape > 0.0 && sheddingShape > 0.0) {
            throw CustomErrors("--sheddingShape and --traitShape are mutually exclusive");
        }
        if (traitDist != "gamma" && traitDist != "lognormal") {
            throw CustomErrors("--traitDist must be gamma or lognormal");
        }
        if (traitSusceptibilityExp != 0.0 && !(traitShape > 0.0)) {
            throw CustomErrors("--traitSusceptibilityExp requires --traitShape > 0");
        }
        if (traitSusceptibilityExp < 0.0) {
            throw CustomErrors("--traitSusceptibilityExp must not be negative");
        }
        for (const char* name : { "homeGuestWeight", "homeNightWeight" })
            if (result.count(name) != 0) {
                const double w = result[name].as<double>();
                if (!(w >= 0.0) || !std::isfinite(w)) throw CustomErrors(std::string("--") + name + " must be a number of at least 0");
            }
        if (result.count("homeGuestWeight") != 0) homeGuestWeight = static_cast<float>(result["homeGuestWeight"].as<double>());
        if (result.count("homeNightWeight") != 0) homeNightWeight = static_cast<float>(result["homeNightWeight"].as<double>());
        if (result.count("homeGuestRole") != 0 && result.count("homeGuestWeight") == 0) throw CustomErrors("--homeGuestRole needs --homeGuestWeight");
        if (result.count("homeNight") != 0 && result.count("homeNightWeight") == 0) throw CustomErrors("--homeNight needs --homeNightWeight");
        homeGuestRole = result["homeGuestRole"].as<unsigned>();
        const std::string night = result["homeNight"].as<std::string>();
        homeNightFrom = minutesOfDay(night, 0);
        homeNightUntil = minutesOfDay(night, 6);
        if (night.size() != 11 || night[5] != '-' || homeNightFrom == homeNightUntil) throw CustomErrors("--homeNight must be HH:MM-HH:MM with two different times, not " + night);
        flagInfectionAtLocations = !dumpDirectory.empty();
        traceInfections = !infectionTracePath.empty() || !episodeTracePath.empty();
        if (flagInfectionAtLocations) dumpstore = new DumpStore();
        if (dumpToFile || flagInfectionAtLocations || traceInfections) Util::needAgentsSortedByLocation = 1;
    }

    void initialiseTraits() {
        if (traitsInitialised) return;
        traitsInitialised = true;
        if (!(traitShape > 0.0)) return;
        auto realThis = static_cast<SimulationType*>(this);
        const std::size_t n = realThis->agents->PPValues.size();
        std::vector<float> trait(n, 1.0f);
        const std::uint64_t base = RandomGenerator::getBaseSeed();
        const double cv2 = 1.0 / traitShape;
        const double sigma2 = std::log(1.0 + cv2);
        const double sigma = std::sqrt(sigma2);
        const double mu = -0.5 * sigma2;
        for (std::size_t i = 0; i < n; ++i) {
            std::mt19937_64 rng(mixBits(base ^ 0x7472616974ULL) + mixBits(static_cast<std::uint64_t>(i) + 1ULL));
            double val = 1.0;
            if (traitDist == "gamma") {
                std::gamma_distribution<double> gdist(traitShape, 1.0 / traitShape);
                val = gdist(rng);
            } else {
                std::lognormal_distribution<double> ldist(mu, sigma);
                val = ldist(rng);
            }
            if (!(val >= 0.0)) val = 0.0;
            if (val > 1e4) val = 1e4;
            trait[i] = static_cast<float>(val);
        }
        traitInfectiousness = trait;
        if (traitSusceptibilityExp > 0.0) {
            std::vector<float> weight(n, 1.0f);
            double sumW = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                double w = std::pow(static_cast<double>(trait[i]), traitSusceptibilityExp);
                weight[i] = static_cast<float>(w);
                sumW += w;
            }
            double meanW = (n > 0 && sumW > 0.0) ? (sumW / static_cast<double>(n)) : 1.0;
            for (std::size_t i = 0; i < n; ++i) {
                weight[i] = static_cast<float>(static_cast<double>(weight[i]) / meanW);
            }
            traitSusceptibility = weight;
        }
    }

public:
    void ensureInitialShedding() {
        if (initialSheddingDone) return;
        initialSheddingDone = true;
        initialiseTraits();
        auto realThis = static_cast<SimulationType*>(this);
        double shape = sheddingShape;
        const float* traitPtr = getTraitInfectiousnessPtr();
        const unsigned unknownTime = 0xffffffffu;
        thrust::for_each(
            thrust::make_zip_iterator(thrust::make_tuple(
                realThis->agents->PPValues.begin(),
                realThis->agents->agentStats.begin(),
                realThis->agents->location.begin(),
                thrust::make_counting_iterator<unsigned>(0))),
            thrust::make_zip_iterator(thrust::make_tuple(
                realThis->agents->PPValues.end(),
                realThis->agents->agentStats.end(),
                realThis->agents->location.end(),
                thrust::make_counting_iterator<unsigned>(0) + realThis->agents->PPValues.size())),
            [shape, unknownTime, traitPtr] HD(
                thrust::tuple<typename SimulationType::PPState_t&, AgentStats&, unsigned&, unsigned> tup) {
                auto& state = thrust::get<0>(tup);
                auto& stat = thrust::get<1>(tup);
                unsigned place = thrust::get<2>(tup);
                unsigned agentID = thrust::get<3>(tup);
                if (!state.isInfected()) return;
                if (stat.infectedTimestamp == unknownTime) {
                    stat.infectedTimestamp = 0;
                    stat.infectedLocation = place;
                }
                float multiplier = 1.0f;
                if (traitPtr != nullptr) {
                    multiplier = traitPtr[agentID];
                } else if (shape > 0.0) {
                    multiplier = static_cast<float>(RandomGenerator::gammaMeanOne(shape));
                } else {
                    return;
                }
                state.setShedMultiplier(multiplier);
                stat.shedMultiplier = multiplier;
            });
    }

    [[nodiscard]] bool isHomeNight(const Timehandler& simTime) const {
        if (homeNightWeight < 0.0f) return false;
        const unsigned now = simTime.getMinutes();
        return homeNightFrom < homeNightUntil ? (now >= homeNightFrom && now < homeNightUntil) : (now >= homeNightFrom || now < homeNightUntil);
    }

    // Who is a guest at a home in this step, and how infectious the guests of every home are together
    void findGuests(uint8_t variant) {
        auto realThis = static_cast<SimulationType*>(this);
        auto& agents = *realThis->agents;
        const unsigned nAgents = static_cast<unsigned>(agents.PPValues.size());
        const unsigned homeType = realThis->homeType;
        const unsigned role = homeGuestRole;
        unsigned long* listOffsets = thrust::raw_pointer_cast(agents.locationOffset.data());
        unsigned* listPlaces = thrust::raw_pointer_cast(agents.possibleLocations.data());
        uint8_t* listRoles = thrust::raw_pointer_cast(agents.possibleTypes.data());
        if (homeOfAgent.size() != nAgents) {
            homeOfAgent.resize(nAgents);
            guestNow.resize(nAgents);
            guestShedding.resize(nAgents);
            unsigned* homes = thrust::raw_pointer_cast(homeOfAgent.data());
            thrust::for_each(thrust::make_counting_iterator<unsigned>(0), thrust::make_counting_iterator<unsigned>(nAgents), [=] HD(unsigned agent) {
                homes[agent] = 0xffffffffu;
                for (unsigned long j = listOffsets[agent]; j < listOffsets[agent + 1]; ++j)
                    if (listRoles[j] == homeType) {
                        homes[agent] = listPlaces[j];
                        break;
                    }
            });
        }
        unsigned* homes = thrust::raw_pointer_cast(homeOfAgent.data());
        unsigned* places = thrust::raw_pointer_cast(agents.location.data());
        auto* types = thrust::raw_pointer_cast(realThis->locs->locType.data());
        typename SimulationType::PPState_t* states = thrust::raw_pointer_cast(agents.PPValues.data());
        uint8_t* guest = thrust::raw_pointer_cast(guestNow.data());
        float* shedding = thrust::raw_pointer_cast(guestShedding.data());
        thrust::for_each(thrust::make_counting_iterator<unsigned>(0), thrust::make_counting_iterator<unsigned>(nAgents), [=] HD(unsigned agent) {
            const unsigned place = places[agent];
            bool visits = false;
            if (types[place] == homeType && place != homes[agent]) {
                // A second place to sleep or a place of work in a home is listed under another role: no guest there
                bool belongs = false;
                for (unsigned long j = listOffsets[agent]; j < listOffsets[agent + 1]; ++j)
                    if (listPlaces[j] == place) {
                        if (listRoles[j] == role) visits = true;
                        else belongs = true;
                    }
                visits = visits && !belongs;
            }
            guest[agent] = visits ? 1 : 0;
            shedding[agent] = visits ? static_cast<float>(states[agent].isInfectious(variant)) : 0.0f;
        });
        guestsInfectious.resize(fullInfectedCounts.size());
        thrust::fill(guestsInfectious.begin(), guestsInfectious.end(), 0.0f);
        Util::reduce_by_location(realThis->locs->locationListOffsets,
            realThis->locs->locationAgentList,
            guestsInfectious,
            guestShedding,
            agents.location,
            realThis->locs->locationIdsOfAgents,
            [] HD(const float& x) -> float { return x; });
    }

    // Step 2 with weights of their own for guests or for the night at homes. Everywhere else, and at homes without an
    // infectious guest by day, the formula is the one of infectionsAtLocations, operation by operation.
    void ratiosWithHomeWeights(float tmpK, float seasonality, unsigned timeStep, bool night) {
        auto realThis = static_cast<SimulationType*>(this);
        const bool guests = homeGuestWeight >= 0.0f;
        guestRatios.resize(infectionRatios.size());
        float* ratios = thrust::raw_pointer_cast(infectionRatios.data());
        float* ofGuests = thrust::raw_pointer_cast(guestRatios.data());
        const float* counts = thrust::raw_pointer_cast(fullInfectedCounts.data());
        const float* guestCounts = guests ? thrust::raw_pointer_cast(guestsInfectious.data()) : nullptr;
        const unsigned* offsets = thrust::raw_pointer_cast(realThis->locs->locationListOffsets.data());
        const float* weights = thrust::raw_pointer_cast(realThis->locs->infectiousness.data());
        const auto* types = thrust::raw_pointer_cast(realThis->locs->locType.data());
        const unsigned homeType = realThis->homeType;
        const float guestWeight = homeGuestWeight, nightWeight = homeNightWeight;
        thrust::for_each(thrust::make_counting_iterator<unsigned>(0),
            thrust::make_counting_iterator<unsigned>(static_cast<unsigned>(infectionRatios.size())),
            [=] HD(unsigned place) {
                const float present = counts[place];
                ratios[place] = 0.0f;
                ofGuests[place] = 0.0f;
                if (present == 0.0f) return;
                const unsigned people = offsets[place + 1] - offsets[place];
                const bool home = types[place] == homeType;
                const float weight = home && night ? nightWeight : weights[place];
                const float density = present / people;
                const float visiting = home && guestCounts != nullptr ? guestCounts[place] : 0.0f;
                if (visiting == 0.0f) {
                    ratios[place] = 1.0f - expf(-tmpK * density * weight * seasonality * static_cast<float>(timeStep));
                } else {
                    const float living = present > visiting ? present - visiting : 0.0f;
                    ratios[place] = 1.0f - expf(-tmpK * ((living * weight + visiting * guestWeight) / people) * seasonality * static_cast<float>(timeStep));
                }
                if (home && guestCounts != nullptr)
                    ofGuests[place] = 1.0f - expf(-tmpK * density * guestWeight * seasonality * static_cast<float>(timeStep));
            });
    }

    void attributeInfectors(uint8_t variant, unsigned timestamp, bool night = false) {
        auto realThis = static_cast<SimulationType*>(this);
        unsigned* offsets = thrust::raw_pointer_cast(realThis->locs->locationListOffsets.data());
        unsigned* people = thrust::raw_pointer_cast(realThis->locs->locationAgentList.data());
        typename SimulationType::PPState_t* states = thrust::raw_pointer_cast(realThis->agents->PPValues.data());
        AgentStats* stats = thrust::raw_pointer_cast(realThis->agents->agentStats.data());
        unsigned* places = thrust::raw_pointer_cast(realThis->agents->location.data());
        unsigned* newly = thrust::raw_pointer_cast(newlyInfectedAgents.data());
        unsigned nAgents = static_cast<unsigned>(realThis->agents->PPValues.size());
        const unsigned unknown = 0xffffffffu;
        // --homeGuestWeight: at homes the infector is drawn by infectiousness times the weight of the pair
        const uint8_t* guest = homeGuestWeight >= 0.0f ? thrust::raw_pointer_cast(guestNow.data()) : nullptr;
        const float guestWeight = homeGuestWeight, nightWeight = homeNightWeight;
        const float* weights = thrust::raw_pointer_cast(realThis->locs->infectiousness.data());
        const auto* types = thrust::raw_pointer_cast(realThis->locs->locType.data());
        const unsigned homeType = realThis->homeType;
        const std::uint64_t seedBase = RandomGenerator::getBaseSeed() ^ 0x617474726962ULL;
        thrust::for_each(thrust::make_counting_iterator<unsigned>(0),
            thrust::make_counting_iterator<unsigned>(nAgents),
            [=] HD(unsigned agent) {
                if (newly[agent] == 0u) return;
                unsigned place = places[agent];
                const bool weighted = guest != nullptr && types[place] == homeType;
                const float living = night ? nightWeight : weights[place];
                auto pair = [&](unsigned other) -> float {
                    float shed = states[other].isInfectious(variant);
                    if (weighted) shed *= (guest[agent] != 0 || guest[other] != 0) ? guestWeight : living;
                    return shed;
                };
                float total = 0.0f, present = 0.0f;
                for (unsigned j = offsets[place]; j < offsets[place + 1]; ++j) {
                    unsigned other = people[j];
                    if (other == agent) continue;
                    total += pair(other);
                    present += states[other].isInfectious(variant);
                }
                unsigned infector = unknown;
                if (total > 0.0f) {
                    // Stateless hash-based draw so enabling --infectionTrace/--episodeTrace
                    // never consumes or perturbs the simulation's shared RNG stream.
                    std::uint64_t key = seedBase
                        ^ (static_cast<std::uint64_t>(agent) * 0x9e3779b97f4a7c15ULL)
                        ^ (static_cast<std::uint64_t>(timestamp) * 0xbf58476d1ce4e5b9ULL)
                        ^ (static_cast<std::uint64_t>(variant) * 0x94d049bb133111ebULL);
                    std::uint64_t h = BasicInfection::mixBits(key);
                    double u = static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0);
                    float draw = static_cast<float>(u) * total;
                    float cumulative = 0.0f;
                    for (unsigned j = offsets[place]; j < offsets[place + 1]; ++j) {
                        unsigned other = people[j];
                        if (other == agent) continue;
                        cumulative += pair(other);
                        if (cumulative >= draw) {
                            infector = other;
                            break;
                        }
                    }
                    if (infector == unknown) {
                        // Guard against float rounding when draw ~= total
                        for (unsigned j = offsets[place + 1]; j > offsets[place]; --j) {
                            unsigned other = people[j - 1];
                            if (other != agent && pair(other) > 0.0f) {
                                infector = other;
                                break;
                            }
                        }
                    }
                }
                stats[agent].infectorId = infector;
                stats[agent].infectorState = (infector != unknown) ? static_cast<int8_t>(states[infector].getStateIdx()) : -1;
                stats[agent].infectorShed = (infector != unknown) ? stats[infector].shedMultiplier : 1.0f;
                stats[agent].infectorInfectedTimestamp = (infector != unknown) ? stats[infector].infectedTimestamp : unknown;
                stats[agent].infectedOccupancy = offsets[place + 1] - offsets[place];
                stats[agent].infectiousPresent = present;
            });
    }

    void writeEpisodes(uint8_t variant) {
        if (episodeTracePath.empty()) return;
        auto realThis = static_cast<SimulationType*>(this);
        const unsigned nAgents = static_cast<unsigned>(realThis->agents->PPValues.size());
        thrust::device_vector<unsigned> ids(nAgents);
        auto last = thrust::copy_if(thrust::make_counting_iterator<unsigned>(0),
            thrust::make_counting_iterator<unsigned>(nAgents),
            newlyInfectedAgents.begin(),
            ids.begin(),
            [] HD(unsigned flag) { return flag != 0u; });
        const unsigned count = static_cast<unsigned>(last - ids.begin());
        if (count == 0) return;
        if (!episodeTraceStream.is_open()) {
            episodeTraceStream.open(episodeTracePath.c_str());
            episodeTraceStream << "agent\tepisode\tvariant\tinfector\tinfectorState\tinfectorTimestamp\tlocation\tlocType\t"
                                  "timestamp\tshed\tbreakthroughInfMult\tinfectorShed\toccupancy\tinfectiousPresent\n";
        }
        thrust::host_vector<unsigned> hostIds(ids.begin(), ids.begin() + count);
        for (unsigned i = 0; i < count; ++i) {
            const unsigned agent = hostIds[i];
            AgentStats stat = realThis->agents->agentStats[agent];
            const unsigned place = stat.infectedLocation;
            unsigned locType = 0u;
            if (place < realThis->locs->locType.size()) locType = static_cast<unsigned>(realThis->locs->locType[place]);
            episodeTraceStream << agent << '\t' << static_cast<unsigned>(stat.infectedCount) << '\t'
                               << static_cast<unsigned>(variant) << '\t' << stat.infectorId << '\t'
                               << static_cast<int>(stat.infectorState) << '\t' << stat.infectorInfectedTimestamp << '\t'
                               << place << '\t' << locType << '\t' << stat.infectedTimestamp << '\t'
                               << stat.shedMultiplier << '\t' << stat.breakthroughInfMultiplier << '\t'
                               << stat.infectorShed << '\t' << stat.infectedOccupancy << '\t'
                               << stat.infectiousPresent << '\n';
        }
    }

    void writeInfectionTrace() {
        if (infectionTracePath.empty()) return;
        auto realThis = static_cast<SimulationType*>(this);
        thrust::host_vector<AgentStats> stats = realThis->agents->agentStats;
        thrust::host_vector<typename SimulationType::PPState_t> ppstates = realThis->agents->PPValues;
        thrust::host_vector<typename SimulationType::AgentMeta_t> metas = realThis->agents->agentMetaData;
        thrust::host_vector<typename SimulationType::TypeOfLocation_t> types = realThis->locs->locType;
        std::ofstream out(infectionTracePath.c_str());
        if (!out) {
            std::cerr << "Could not write infection trace " << infectionTracePath << "\n";
            return;
        }
        out << "agent\tinfector\tlocation\tlocType\ttimestamp\tvariant\tvariantMask\tshed\tdiagnosed\t"
               "hospitalized\tinfectedCount\tworstState\toccupancy\tinfectiousPresent\tinfectorShed\tinfectorTimestamp\t"
               "symptomOnset\tquarantinedFrom\tquarantinedUntil\tinfectorState\tbreakthroughInfMult\t"
               "age\tsex\tpreCond\tworstStateTimestamp\tworstStateEndTimestamp\trecoveredTimestamp\t"
               "otherDeathTimestamp\n";
        const unsigned unknownTime = std::numeric_limits<unsigned>::max();
        for (unsigned agent = 0; agent < stats.size(); ++agent) {
            const AgentStats& stat = stats[agent];
            if (stat.infectedCount == 0 && stat.infectedTimestamp == unknownTime) continue;
            unsigned place = stat.infectedLocation;
            unsigned locType = place < types.size() ? static_cast<unsigned>(types[place]) : 0u;
            const auto& m = metas[agent];
            out << agent << '\t' << stat.infectorId << '\t' << place << '\t' << locType << '\t'
                << stat.infectedTimestamp << '\t' << static_cast<unsigned>(ppstates[agent].getVariant()) << '\t'
                << stat.variant << '\t' << stat.shedMultiplier << '\t'
                << stat.diagnosedTimestamp << '\t' << stat.hospitalizedTimestamp << '\t'
                << static_cast<unsigned>(stat.infectedCount) << '\t' << static_cast<int>(stat.worstState) << '\t'
                << stat.infectedOccupancy << '\t' << stat.infectiousPresent << '\t' << stat.infectorShed << '\t'
                << stat.infectorInfectedTimestamp << '\t' << stat.symptomOnsetTimestamp << '\t'
                << stat.quarantinedTimestamp << '\t' << stat.quarantinedUntilTimestamp << '\t'
                << static_cast<int>(stat.infectorState) << '\t' << stat.breakthroughInfMultiplier << '\t'
                << static_cast<unsigned>(m.getAge()) << '\t' << (m.getSex() ? 'M' : 'F') << '\t'
                << static_cast<unsigned>(m.getPrecondIdx()) << '\t' << stat.worstStateTimestamp << '\t'
                << stat.worstStateEndTimestamp << '\t' << stat.recoveredTimestamp << '\t';
            if (stat.otherDeathTimestamp == unknownTime) out << "none\n";
            else out << stat.otherDeathTimestamp << '\n';
        }
    }

public:
    template<typename PPState_t>
    void dumpToFileStep1(thrust::device_vector<unsigned>& locationListOffsets,
        thrust::device_vector<unsigned>& locationAgentList,
        thrust::device_vector<PPState_t>& ppstates,
        thrust::device_vector<float>& fullInfectedCounts,
        thrust::device_vector<unsigned>& agentLocations,
        Timehandler& simTime,
        uint8_t variant) {
        auto realThis = static_cast<SimulationType*>(this);
        if (susceptible1.size() == 0) {
            susceptible1.resize(locationListOffsets.size() - 1, 0);
        } else {
            thrust::fill(susceptible1.begin(), susceptible1.end(), 0u);
        }

        if (newInfectionsAtLocationsAccumulator.size() == 0) {
            newInfectionsAtLocationsAccumulator.resize(locationListOffsets.size() - 1);
            thrust::fill(newInfectionsAtLocationsAccumulator.begin(), newInfectionsAtLocationsAccumulator.end(), (unsigned)0);
        }
        if (dumpToFile > 0) {// Aggregate new infected counts
            Util::reduce_by_location(locationListOffsets,
                locationAgentList,
                susceptible1,
                ppstates,
                agentLocations,
                realThis->locs->locationIdsOfAgents,
                [variant] HD(const typename SimulationType::PPState_t& ppstate) -> unsigned { return ppstate.getSusceptible(variant) > 0; });
        }
        if (dumpToFile > 0 && simTime.getTimestamp() % dumpToFile == 0) {
            file.open("locationStats_v" + std::to_string(variant) + "_" + std::to_string(simTime.getTimestamp()) + ".txt");
            // Count number of people at each location
            thrust::device_vector<unsigned> location(locationListOffsets.size() - 1);
            thrust::transform(locationListOffsets.begin() + 1,
                locationListOffsets.end(),
                locationListOffsets.begin(),
                location.begin(),
                thrust::minus<unsigned>());
            // Count number of infected people at each locaiton
            thrust::device_vector<unsigned> infectedCount(locationListOffsets.size() - 1, 0);
            Util::reduce_by_location(locationListOffsets,
                locationAgentList,
                infectedCount,
                ppstates,
                agentLocations,
                realThis->locs->locationIdsOfAgents,
                [] HD(const typename SimulationType::PPState_t& ppstate) -> unsigned { return ppstate.isInfectious() > 0; });
            // Print people/location
            thrust::copy(location.begin(), location.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            // Print infected/location
            thrust::copy(infectedCount.begin(), infectedCount.end(), std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            // Print weighted infected counts too
            thrust::copy(fullInfectedCounts.begin(), fullInfectedCounts.end(), std::ostream_iterator<float>(file, " "));
            file << "\n";
        }
    }

    template<typename PPState_t>
    void dumpToFileStep2(thrust::device_vector<unsigned>& locationListOffsets,
        thrust::device_vector<unsigned>& locationAgentList,
        thrust::device_vector<PPState_t>& ppstates,
        thrust::device_vector<unsigned>& agentLocations,
        Timehandler& simTime,
        uint8_t variant) {
        if (dumpToFile > 0) {// Finish aggregating number of new infections
            thrust::device_vector<unsigned> susceptible2(locationListOffsets.size() - 1, 0);
            auto realThis = static_cast<SimulationType*>(this);
            Util::reduce_by_location(locationListOffsets,
                locationAgentList,
                susceptible2,
                ppstates,
                agentLocations,
                realThis->locs->locationIdsOfAgents,
                [variant] HD(const typename SimulationType::PPState_t& ppstate) -> unsigned { return ppstate.getSusceptible(variant) > 0; });
            thrust::transform(susceptible1.begin(),
                susceptible1.end(),
                susceptible2.begin(),
                susceptible1.begin(),
                thrust::minus<unsigned>());
            thrust::transform(susceptible1.begin(),
                susceptible1.end(),
                newInfectionsAtLocationsAccumulator.begin(),
                newInfectionsAtLocationsAccumulator.begin(),
                thrust::plus<unsigned>());
        }
        if (dumpToFile > 0 && simTime.getTimestamp() % dumpToFile == 0) {
            // Print new infections at location since last timestep
            thrust::copy(newInfectionsAtLocationsAccumulator.begin(),
                newInfectionsAtLocationsAccumulator.end(),
                std::ostream_iterator<unsigned>(file, " "));
            file << "\n";
            file.close();
            thrust::fill(newInfectionsAtLocationsAccumulator.begin(), newInfectionsAtLocationsAccumulator.end(), (unsigned)0);
        }
    }

    template<typename PPState_t>
    void dumpLocationInfectiousList(thrust::device_vector<PPState_t>& ppstates,
        thrust::device_vector<unsigned>& agentLocations,
        thrust::device_vector<unsigned>& fullInfectedCounts,
        thrust::device_vector<unsigned>& newlyInfectedAgents,
        thrust::device_vector<unsigned>& numberOfNewInfectionsAtLocations,
        Timehandler& simTime,
        uint8_t variant) {

        thrust::device_vector<unsigned> outLocationIdOffsets(infectionFlagAtLocations.size());
        auto b2u = [] HD(bool flag) -> unsigned { return flag ? 1u : 0u; };
        thrust::exclusive_scan(thrust::make_transform_iterator(infectionFlagAtLocations.begin(), b2u),
            thrust::make_transform_iterator(infectionFlagAtLocations.end(), b2u),
            outLocationIdOffsets.begin());
        unsigned numberOfLocsWithInfections = outLocationIdOffsets[outLocationIdOffsets.size() - 1]
                                              + infectionFlagAtLocations[infectionFlagAtLocations.size() - 1];
        // no new infections inthis timestep, early exit
        if (numberOfLocsWithInfections == 0) return;

        //
        // List of location IDs
        //
        thrust::device_vector<unsigned> outLocationIds(numberOfLocsWithInfections);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.begin(),
                             thrust::make_permutation_iterator(outLocationIds.begin(), outLocationIdOffsets.begin()),
                             thrust::make_counting_iterator<unsigned>(0))),
            thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.end(),
                thrust::make_permutation_iterator(outLocationIds.begin(), outLocationIdOffsets.end()),
                thrust::make_counting_iterator<unsigned>(0) + infectionFlagAtLocations.size())),
            [] HD(thrust::tuple<bool&, unsigned&, unsigned> tup) {
                if (thrust::get<0>(tup))// if infection at this loc
                    thrust::get<1>(tup) = thrust::get<2>(tup);// then save loc ID
            });
        // std::cout << "list of locs ";
        // thrust::copy(outLocationIds.begin(), outLocationIds.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n";

        //
        // List of people infected
        //
        // counts
        unsigned totalNewInfections = numberOfNewInfectionsAtLocations[numberOfNewInfectionsAtLocations.size() - 1];
        thrust::exclusive_scan(numberOfNewInfectionsAtLocations.begin(),
            numberOfNewInfectionsAtLocations.end(),
            numberOfNewInfectionsAtLocations.begin());
        totalNewInfections += numberOfNewInfectionsAtLocations[numberOfNewInfectionsAtLocations.size() - 1];
        thrust::device_vector<unsigned> outNumberOfNewInfectionsAtLocations(numberOfLocsWithInfections);
        thrust::for_each(
            thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.begin(),
                thrust::make_permutation_iterator(outNumberOfNewInfectionsAtLocations.begin(), outLocationIdOffsets.begin()),
                numberOfNewInfectionsAtLocations.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.end(),
                thrust::make_permutation_iterator(outNumberOfNewInfectionsAtLocations.begin(), outLocationIdOffsets.end()),
                numberOfNewInfectionsAtLocations.end())),
            [] HD(thrust::tuple<bool&, unsigned&, unsigned> tup) {
                if (thrust::get<0>(tup))// if infection at this loc
                    thrust::get<1>(tup) = thrust::get<2>(tup);// then save loc ID
            });
        // std::cout << "new infection counts  by loc";
        // thrust::copy(outNumberOfNewInfectionsAtLocations.begin(),
        // outNumberOfNewInfectionsAtLocations.end(), std::ostream_iterator<unsigned>(std::cout, "
        // ")); std::cout << totalNewInfections << "\n";
        // indexes
        thrust::device_vector<unsigned> newlyInfectedAgentsByLocation(ppstates.size());
        thrust::device_vector<unsigned> newlyInfectedAgentOffsetsByLocation(ppstates.size());
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& locationAgentList = realThis->locs->locationAgentList;
        thrust::copy(thrust::make_permutation_iterator(newlyInfectedAgents.begin(), locationAgentList.begin()),
            thrust::make_permutation_iterator(newlyInfectedAgents.begin(), locationAgentList.end()),
            newlyInfectedAgentsByLocation.begin());
        thrust::exclusive_scan(newlyInfectedAgentsByLocation.begin(),
            newlyInfectedAgentsByLocation.end(),
            newlyInfectedAgentOffsetsByLocation.begin());
        // std::cout << "newlyInfectedAgentOffsetsByLocation ";
        // thrust::copy(newlyInfectedAgentOffsetsByLocation.begin(),
        // newlyInfectedAgentOffsetsByLocation.end(), std::ostream_iterator<unsigned>(std::cout, "
        // ")); std::cout << "\n";
        unsigned totalNewInfections2 = newlyInfectedAgentOffsetsByLocation[newlyInfectedAgentOffsetsByLocation.size() - 1]
                                       + newlyInfectedAgentsByLocation[newlyInfectedAgentsByLocation.size() - 1];
        if (totalNewInfections != totalNewInfections2) {
            throw CustomErrors("dumpLocationInfectiousList: mismatch between number of new infected calculations");
        }
        thrust::device_vector<unsigned> newlyInfectedPeopleIds(totalNewInfections);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(newlyInfectedAgentsByLocation.begin(),
                             locationAgentList.begin(),
                             thrust::make_permutation_iterator(
                                 newlyInfectedPeopleIds.begin(), newlyInfectedAgentOffsetsByLocation.begin()))),
            thrust::make_zip_iterator(thrust::make_tuple(newlyInfectedAgentsByLocation.end(),
                locationAgentList.end(),
                thrust::make_permutation_iterator(newlyInfectedPeopleIds.begin(), newlyInfectedAgentOffsetsByLocation.end()))),
            [] HD(thrust::tuple<unsigned&, unsigned&, unsigned&> tup) {
                if (thrust::get<0>(tup))// if person should be written
                    thrust::get<2>(tup) = thrust::get<1>(tup);// then write ID there
            });


        //
        // Length of list at each location, scanned
        //
        // std::cout << "infected counts  ";
        // thrust::copy(fullInfectedCounts.begin(), fullInfectedCounts.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n"; std::cout << "masks
        // "; thrust::copy(infectionFlagAtLocations.begin(), infectionFlagAtLocations.end(),
        // std::ostream_iterator<bool>(std::cout, " ")); std::cout << "\n";
        thrust::for_each(
            thrust::make_zip_iterator(thrust::make_tuple(fullInfectedCounts.begin(), infectionFlagAtLocations.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(fullInfectedCounts.end(), infectionFlagAtLocations.end())),
            [] HD(thrust::tuple<unsigned&, bool&> tup) {
                if (thrust::get<1>(tup) == false) thrust::get<0>(tup) = 0;
            });

        // std::cout << "infected counts masked with flag ";
        // thrust::copy(fullInfectedCounts.begin(), fullInfectedCounts.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n";
        thrust::device_vector<unsigned> locationLengthAll(fullInfectedCounts.size(), 0);
        thrust::exclusive_scan(fullInfectedCounts.begin(), fullInfectedCounts.end(), locationLengthAll.begin());
        thrust::device_vector<unsigned> locationLength(numberOfLocsWithInfections + 1, 0);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.begin(),
                             thrust::make_permutation_iterator(locationLength.begin(), outLocationIdOffsets.begin()),
                             locationLengthAll.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(infectionFlagAtLocations.end(),
                thrust::make_permutation_iterator(locationLength.begin(), outLocationIdOffsets.end()),
                locationLengthAll.end())),
            [] HD(thrust::tuple<bool&, unsigned&, unsigned> tup) {
                if (thrust::get<0>(tup))// if infection at this loc
                    thrust::get<1>(tup) = thrust::get<2>(tup);// then offset
            });
        locationLength[locationLength.size() - 1] =
            locationLengthAll[locationLengthAll.size() - 1] + fullInfectedCounts[fullInfectedCounts.size() - 1];
        // std::cout << "scanned location lengths ";
        // thrust::copy(locationLength.begin(), locationLength.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n";
        //
        // indexes of people
        //
        thrust::device_vector<unsigned> peopleFlags(ppstates.size(), 0u);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(ppstates.begin(),
                             peopleFlags.begin(),
                             thrust::make_permutation_iterator(infectionFlagAtLocations.begin(), agentLocations.begin()))),
            thrust::make_zip_iterator(thrust::make_tuple(ppstates.end(),
                peopleFlags.end(),
                thrust::make_permutation_iterator(infectionFlagAtLocations.begin(), agentLocations.end()))),
            [] HD(thrust::tuple<PPState_t&, unsigned&, bool&> tup) {
                PPState_t& state = thrust::get<0>(tup);
                unsigned& personFlag = thrust::get<1>(tup);
                bool& locationFlag = thrust::get<2>(tup);
                if (locationFlag && state.isInfectious()) personFlag = 1;
            });
        // std::cout << "peopleFlags ";
        // thrust::copy(peopleFlags.begin(), peopleFlags.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n";
        // rearrange people flags
        thrust::device_vector<unsigned> peopleFlagsByLocation(peopleFlags.size());
        thrust::device_vector<unsigned> peopleOffsetsByLocation(peopleFlags.size());
        thrust::copy(thrust::make_permutation_iterator(peopleFlags.begin(), locationAgentList.begin()),
            thrust::make_permutation_iterator(peopleFlags.begin(), locationAgentList.end()),
            peopleFlagsByLocation.begin());
        // std::cout << "peopleFlagsByLocation ";
        // thrust::copy(peopleFlagsByLocation.begin(), peopleFlagsByLocation.end(),
        // std::ostream_iterator<unsigned>(std::cout, " ")); std::cout << "\n";
        thrust::exclusive_scan(peopleFlagsByLocation.begin(), peopleFlagsByLocation.end(), peopleOffsetsByLocation.begin());
        unsigned numberOfPeople = peopleOffsetsByLocation[peopleOffsetsByLocation.size() - 1]
                                  + peopleFlagsByLocation[peopleFlagsByLocation.size() - 1];
        if (numberOfPeople != locationLength[locationLength.size() - 1]) {
            throw CustomErrors("dumpLocationInfectiousList: mismatch between number of people calculations");
        }
        //save infectious people's IDs
        thrust::device_vector<unsigned> peopleIds(numberOfPeople);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(peopleFlagsByLocation.begin(),
                             locationAgentList.begin(),
                             thrust::make_permutation_iterator(peopleIds.begin(), peopleOffsetsByLocation.begin()))),
            thrust::make_zip_iterator(thrust::make_tuple(peopleFlagsByLocation.end(),
                locationAgentList.end(),
                thrust::make_permutation_iterator(peopleIds.begin(), peopleOffsetsByLocation.end()))),
            [] HD(thrust::tuple<unsigned&, unsigned&, unsigned&> tup) {
                if (thrust::get<0>(tup))// if person should be written
                    thrust::get<2>(tup) = thrust::get<1>(tup);// then write ID there
            });

        //save infectious people's infectiousness
        thrust::device_vector<float> infectiousness(numberOfPeople);
        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(peopleFlagsByLocation.begin(),
                             thrust::make_permutation_iterator(ppstates.begin(),locationAgentList.begin()),
                             thrust::make_permutation_iterator(infectiousness.begin(), peopleOffsetsByLocation.begin()))),
            thrust::make_zip_iterator(thrust::make_tuple(peopleFlagsByLocation.end(),
                thrust::make_permutation_iterator(ppstates.begin(),locationAgentList.end()),
                thrust::make_permutation_iterator(infectiousness.begin(), peopleOffsetsByLocation.end()))),
            [] HD(thrust::tuple<unsigned&, PPState_t&, float&> tup) {
                if (thrust::get<0>(tup))// if person should be written
                    thrust::get<2>(tup) = thrust::get<1>(tup).isInfectious();// then infectiousness
            });

        /*std::ofstream file;
        file.open(dumpDirectory + "infectiousList_v" + std::to_string(variant) + "_" + std::to_string(simTime.getTimestamp())
                  + ".txt");
        file << numberOfLocsWithInfections << "\n";
        thrust::copy(outLocationIds.begin(), outLocationIds.end(), std::ostream_iterator<unsigned>(file, " "));
        file << "\n";
        thrust::copy(outNumberOfNewInfectionsAtLocations.begin(),
            outNumberOfNewInfectionsAtLocations.end(),
            std::ostream_iterator<unsigned>(file, " "));
        file << totalNewInfections << "\n";
        thrust::copy(newlyInfectedPeopleIds.begin(), newlyInfectedPeopleIds.end(), std::ostream_iterator<unsigned>(file, " "));
        file << "\n";
        thrust::copy(locationLength.begin(), locationLength.end(), std::ostream_iterator<unsigned>(file, " "));
        file << "\n";
        thrust::copy(peopleIds.begin(), peopleIds.end(), std::ostream_iterator<unsigned>(file, " "));
        file << "\n";
        file.close();*/
        dumpstore->insert(simTime.getTimestamp(), variant, outLocationIds,
                    newlyInfectedPeopleIds, locationLength, peopleIds,
                    infectiousness);
    }

    double seasonalityMultiplier(Timehandler& simTime) {
        const unsigned simDay = simTime.getTimestamp()/simTime.getStepsPerDay();
        if (seasonByDate) return season.factor(static_cast<SimulationType*>(this)->run.start + simDay);
        return calendar::legacySeason(simTime.getStartDate(), simDay, d_offset, d_peak_offset, c0_offset, trunc);
    }


    void infectionsAtLocations(Timehandler& simTime, unsigned timeStep, uint8_t variant) {
        PROFILE_FUNCTION();
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& locationListOffsets =
            realThis->locs->locationListOffsets;// offsets into locationAgentList and locationIdsOfAgents
        thrust::device_vector<unsigned>& locationAgentList = realThis->locs->locationAgentList;
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;

        auto& ppstates = realThis->agents->PPValues;
        auto& infectiousness = realThis->locs->infectiousness;

        infectionRatios.resize(locationListOffsets.size() - 1);
        fullInfectedCounts.resize(locationListOffsets.size() - 1);
        thrust::fill(infectionRatios.begin(), infectionRatios.end(), 0.0);
        thrust::fill(fullInfectedCounts.begin(), fullInfectedCounts.end(), 0.0f);

        ensureInitialShedding();
        const bool trackNew = flagInfectionAtLocations || traceInfections;
        if (trackNew) {
            if (infectionFlagAtLocations.size() == 0) infectionFlagAtLocations.resize(infectiousness.size());
            thrust::fill(infectionFlagAtLocations.begin(), infectionFlagAtLocations.end(), false);
            if (newlyInfectedAgents.size() == 0) newlyInfectedAgents.resize(ppstates.size());
            thrust::fill(newlyInfectedAgents.begin(), newlyInfectedAgents.end(), 0u);
        }

        //
        // Step 1 - Count up infectious people - those who are Infectious
        //
        Util::reduce_by_location(locationListOffsets,
            locationAgentList,
            fullInfectedCounts,
            ppstates,
            agentLocations,
            realThis->locs->locationIdsOfAgents,
            [variant] HD(const typename SimulationType::PPState_t& ppstate) -> float { return ppstate.isInfectious(variant); });

        dumpToFileStep1(locationListOffsets, locationAgentList, ppstates, fullInfectedCounts, agentLocations, simTime, variant);

        //
        // Step 2 - calculate infection ratios, based on density of infected people
        //
        float tmpK = this->k;
        float seasonality = seasonalityMultiplier(simTime);
        //if (simTime.getStepsUntilMidnight()==1) printf("%g\n", seasonality);
        const bool guests = homeGuestWeight >= 0.0f;
        const bool night = isHomeNight(simTime);
        if (guests) findGuests(variant);
        if (guests || night) ratiosWithHomeWeights(tmpK, seasonality, timeStep, night);
        else
        thrust::transform(thrust::make_zip_iterator(thrust::make_tuple(fullInfectedCounts.begin(),
                              locationListOffsets.begin(),
                              locationListOffsets.begin() + 1,
                              infectiousness.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(
                fullInfectedCounts.end(), locationListOffsets.end() - 1, locationListOffsets.end(), infectiousness.end())),
            infectionRatios.begin(),
            [=] HD(thrust::tuple<float&, unsigned&, unsigned&, float&> tuple) {
                float numInfectedAgentsPresent = thrust::get<0>(tuple);
                unsigned offset0 = thrust::get<1>(tuple);
                unsigned offset1 = thrust::get<2>(tuple);
                unsigned num_agents = offset1 - offset0;
                if (numInfectedAgentsPresent == 0.0f) { return 0.0f; }
                float densityOfInfected = numInfectedAgentsPresent / num_agents;
                /*float y =
                    1.0
                    / (1.0
                        + parTMP.v
                              * std::exp(-parTMP.s * 2 * (densityOfInfected - parTMP.h - 0.5)));
                y = parTMP.a * y + parTMP.b;
                y *= thrust::get<3>(tuple);// Weighted by infectiousness
                return y / (60.0 * 24.0 / static_cast<float>(timeStep));*/
                return 1.0f - expf(-tmpK * densityOfInfected * thrust::get<3>(tuple) * seasonality * static_cast<float>(timeStep));
            });

        //
        // Step 3 - randomly infect susceptible people
        //

        LocationsList<SimulationType>::infectAgents(infectionRatios,
            agentLocations,
            infectionFlagAtLocations,
            newlyInfectedAgents,
            trackNew,
            simTime,
            variant,
            sheddingShape,
            getTraitInfectiousnessPtr(),
            getTraitSusceptibilityPtr(),
            guests ? thrust::raw_pointer_cast(guestNow.data()) : nullptr,
            guests ? thrust::raw_pointer_cast(guestRatios.data()) : nullptr);
        if (traceInfections) {
            attributeInfectors(variant, simTime.getTimestamp(), night);
            writeEpisodes(variant);
        }
        if (flagInfectionAtLocations) {
            thrust::device_vector<unsigned> fullInfectedCounts2(fullInfectedCounts.size(), 0);
            Util::reduce_by_location(locationListOffsets,
                locationAgentList,
                fullInfectedCounts2,
                ppstates,
                agentLocations,
                realThis->locs->locationIdsOfAgents,
                [] HD(const typename SimulationType::PPState_t& ppstate) -> unsigned {
                    return unsigned(ppstate.isInfectious() > 0);
                });
            thrust::device_vector<unsigned> numberOfNewInfectionsAtLocations(fullInfectedCounts.size(), 0);
            Util::reduce_by_location(locationListOffsets,
                locationAgentList,
                numberOfNewInfectionsAtLocations,
                newlyInfectedAgents,
                agentLocations,
                realThis->locs->locationIdsOfAgents,
                [] HD(const unsigned& flag) -> unsigned { return flag; });
            dumpLocationInfectiousList(ppstates,
                agentLocations,
                fullInfectedCounts2,
                newlyInfectedAgents,
                numberOfNewInfectionsAtLocations,
                simTime,
                variant);
        }

        dumpToFileStep2(locationListOffsets, locationAgentList, ppstates, agentLocations, simTime, variant);
    }
};
