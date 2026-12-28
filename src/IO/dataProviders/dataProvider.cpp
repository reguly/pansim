#include "dataProvider.h"
#include "JSONDecoder.h"
#include "closureRulesReader.h"
#include <set>
#include <algorithm>
#include "smallTools.h"
#include "customExceptions.h"
#include <list>

void DataProvider::readParameters(const std::string& fileName) {
    parameters = DECODE_JSON_FILE(fileName, decltype(parameters));
}

void DataProvider::readClosureRules(const std::string& fileName) { rules = parser::readClosureRulesFile(fileName); }

std::map<ProgressionType, std::string> DataProvider::readProgressionConfig(const std::string& fileName) {
    progressionConfig = DECODE_JSON_FILE(fileName, parser::ProgressionDirectory);
    std::map<ProgressionType, std::string> progressions;
    auto pos = fileName.find_last_of(separator());
    auto path = (pos == std::string::npos) ? std::string(".") : fileName.substr(0, pos);
    for (const auto& f : progressionConfig.transitionMatrices) {
        progressions.emplace(std::make_pair(f, path + separator() + f.fileName));
    }
    return progressions;
}

void DataProvider::readProgressionMatrices(const std::string& fileName) {
    auto rawProgressions = readProgressionConfig(fileName);
    unsigned index = 0;
    for (const auto& kv : rawProgressions) {
        progressionDirectory.emplace(
            std::make_pair(kv.first, std::make_pair(DECODE_JSON_FILE(kv.second, parser::TransitionFormat), index++)));
    }
}

void DataProvider::readConfigRandom(const std::string& fileName) {
    configRandom = DECODE_JSON_FILE(fileName, decltype(configRandom));
    for (const auto& chance : configRandom.irregularLocationChance.detailsOfChances) {
        typesIrregularChancesMap[chance.value] = chance;
    }
}

void DataProvider::readAgentTypes(const std::string& fileName) {
    agentTypes = DECODE_JSON_FILE(fileName, decltype(agentTypes));
    for (const auto& aType : agentTypes.types) {
        std::set<unsigned> locs{
            locationTypes.hospital, locationTypes.publicSpace, locationTypes.home, locationTypes.doctor
        };//, locationTypes.school, locationTypes.work };
        for (const auto& sch : aType.schedulesUnique) {
            for (const auto& event : sch.schedule) { locs.insert(event.type); }
        }
        aTypeToLocationTypes.emplace(
            std::piecewise_construct, std::forward_as_tuple(aType.ID), std::forward_as_tuple(locs.begin(), locs.end()));
    }
}

void DataProvider::readLocationTypes(const std::string& fileName) {
    locationTypes = DECODE_JSON_FILE(fileName, decltype(locationTypes));
}

std::pair<std::string, double> DataProvider::calculateSingleRandomState(unsigned age) const {
    auto it = std::find_if(configRandom.stateDistribution.begin(), configRandom.stateDistribution.end(), [age](const auto& e) {
        return (e.ageStart <= age) && (age < e.ageEnd);
    });
    return randomSelectPair(it->distribution.begin(), it->distribution.end());
}


void DataProvider::randomLocations(unsigned N) {
    locations.places.reserve(N);
    auto locTypes = static_cast<unsigned>(locationTypes.types.size());
    for (unsigned i = 0; i < N; ++i) {
        parser::Locations::Place current{};
        current.ID = std::to_string(i);
        current.type = std::stoi(randomSelect(configRandom.locationTypeDistribution.begin(), configRandom.locationTypeDistribution.end()));
        if (current.type == 33) {
            if (typeToLocationMapping.find(3) != typeToLocationMapping.end()) {
                auto& schools = typeToLocationMapping[3];
                auto schoolName = schools[RandomGenerator::randomUnsigned(schools.size())];
                current.ID += "_" + schoolName;
            } else {
                current.type = 3;
            }
        }
        typeToLocationMapping[current.type].push_back(current.ID);
        current.coordinates = std::vector<double>{ 0.0, 0.0 };
        current.area = 1;
        current.state = "ON";
        current.capacity = 100;
        current.ageInter = std::vector<int>{ 0, 100 };
        current.infectious = 1.0;
        if (current.type == 4 || current.type == 7 || current.type == 8)
            current.essential = RandomGenerator::randomUnit() < 0.1;
        else if (current.type == 12 || current.type == 14)
            current.essential = 1;
        else
            current.essential = 0;
        locations.places.emplace_back(std::move(current));
    }
}

void DataProvider::randomAgents(unsigned N) {
    agents.people.reserve(N);
    for (unsigned i = 0; i < N; ++i) {
        parser::Agents::Person current{};
        current.age = RandomGenerator::randomUnsigned(90);
        current.sex = (RandomGenerator::randomUnit() < 0.5) ? "M" : "F";
        current.preCond = randomSelect(configRandom.preCondDistribution.begin(), configRandom.preCondDistribution.end());
        auto statediag = calculateSingleRandomState(current.age);
        current.state = statediag.first;
        current.diagnosed = RandomGenerator::randomUnit() < statediag.second;
        current.typeID = std::stoi(randomSelect(configRandom.agentTypeDistribution.begin(),configRandom.agentTypeDistribution.end()));
        const auto& requestedLocations = aTypeToLocationTypes[current.typeID];
        current.locations.reserve(requestedLocations.size());
        for (const auto& l : requestedLocations) {
            parser::Agents::Person::Location currentLoc{};
            currentLoc.typeID = l;
            const auto& irregularLocationChance = typesIrregularChancesMap[std::to_string(currentLoc.typeID)];
            bool foundLocation = false;
            if (RandomGenerator::randomUnit() < irregularLocationChance.chanceForType) {
                auto irregularTypeID = randomSelect(irregularLocationChance.switchedToWhat.begin(), irregularLocationChance.switchedToWhat.end());
                auto& newPossibleLocations = typeToLocationMapping[std::stoi(irregularTypeID)];
                if (newPossibleLocations.empty()) {
                    for (const auto& switcher : irregularLocationChance.switchedToWhat) {
                        newPossibleLocations = typeToLocationMapping[std::stoi(switcher.value)];
                        if (!newPossibleLocations.empty()) {
                            foundLocation = true;
                            break;
                        }
                    }
                }
                if (foundLocation) {
                    auto r = RandomGenerator::randomUnsigned(newPossibleLocations.size());
                    currentLoc.locID = newPossibleLocations[r];
                }
            } else {
                const auto& possibleLocations = typeToLocationMapping[currentLoc.typeID];
                if (!possibleLocations.empty()) {
                    auto r = RandomGenerator::randomUnsigned(possibleLocations.size());
                    currentLoc.locID = possibleLocations[r];
                    foundLocation = true;
                }
            }
            if (!foundLocation) {
                currentLoc.locID = locations.places[RandomGenerator::randomUnsigned(locations.places.size())].ID;
            }
            current.locations.push_back(currentLoc);
        }
        agents.people.emplace_back(std::move(current));
    }
}

void DataProvider::randomStates() {
    std::vector<std::string>& names = flatAgents.stateNames;
    for (std::size_t i = 0; i < flatAgents.size(); ++i) {
        auto statediag = calculateSingleRandomState(flatAgents.age[i]);
        auto it = std::find(names.begin(), names.end(), statediag.first);
        if (it == names.end()) { it = names.insert(names.end(), statediag.first); }
        flatAgents.state[i] = static_cast<uint8_t>(it - names.begin());
        flatAgents.diagnosed[i] = RandomGenerator::randomUnit() < statediag.second;
    }
}

DataProvider::DataProvider(const cxxopts::ParseResult& result, const calendar::Run& run) {
    //    PROFILE_FUNCTION();
    readParameters(result["parameters"].as<std::string>());
    readProgressionMatrices(result["progression"].as<std::string>());
    readClosureRules(result["closures"].as<std::string>());
    parser::resolveDates(rules, run, result["closures"].as<std::string>());
    int numberOfAgents = result["numagents"].as<int>();
    int numberOfLocations = result["numlocs"].as<int>();
    if ((numberOfAgents != -1) || (numberOfLocations != -1) || result["randomStates"].as<bool>()) {
        readConfigRandom(result["configRandom"].as<std::string>());
    }
    readLocationTypes(result["locationTypes"].as<std::string>());
    readAgentTypes(result["agentTypes"].as<std::string>());
    const auto populationFile = result["population"].as<std::string>();
    if (!populationFile.empty()) {
        if (numberOfAgents != -1 || numberOfLocations != -1) { throw CustomErrors("--population cannot be combined with --numagents or --numlocs\n"); }
        population::load(populationFile, flatLocations, flatAgents);
    } else {
        if (numberOfLocations != -1) {
            randomLocations(numberOfLocations);
            flatLocations = population::flatten(locations);
        } else if (numberOfAgents != -1) {// random agents choose among the locations by name
            locations = DECODE_JSON_FILE(result["locations"].as<std::string>(), decltype(locations));
            flatLocations = population::flatten(locations);
        } else {
            flatLocations = population::readLocations(result["locations"].as<std::string>());
        }
        if (numberOfAgents != -1) {
            randomAgents(numberOfAgents);
            flatAgents = population::flatten(agents, flatLocations.names);
        } else {
            flatAgents = population::readAgents(result["agents"].as<std::string>(), flatLocations.names);
        }
        agents = parser::Agents();
        locations = parser::Locations();
        typeToLocationMapping.clear();
    }
    const auto saveTo = result["savePopulation"].as<std::string>();
    if (!saveTo.empty()) { population::save(saveTo, flatLocations, flatAgents); }
    if (numberOfAgents == -1 && result["randomStates"].as<bool>()) { randomStates(); }
}

[[nodiscard]] population::Agents& DataProvider::acquireAgents() { return flatAgents; }
[[nodiscard]] parser::AgentTypes& DataProvider::acquireAgentTypes() { return agentTypes; }

[[nodiscard]] population::Locations& DataProvider::acquireLocations() { return flatLocations; }

[[nodiscard]] parser::LocationTypes& DataProvider::acquireLocationTypes() { return locationTypes; }

[[nodiscard]] parser::ClosureRules& DataProvider::acquireClosureRules() { return rules; }

[[nodiscard]] parser::Parameters& DataProvider::acquireParameters() { return parameters; }

[[nodiscard]] std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>>&
    DataProvider::acquireProgressionMatrices() {
    return progressionDirectory;
}

[[nodiscard]] parser::ProgressionDirectory& DataProvider::acquireProgressionConfig() { return progressionConfig; }

[[nodiscard]] const std::map<unsigned, std::vector<unsigned>>& DataProvider::getAgentTypeLocTypes() const {
    return aTypeToLocationTypes;
}
