#pragma once
#include "agentsFormat.h"
#include "agentTypesFormat.h"
#include "locationsFormat.h"
#include "locationTypesFormat.h"
#include "parametersFormat.h"
#include "progressionConfigFormat.h"
#include "calendar.h"
#include "closuresFormat.h"
#include "progressionMatrixFormat.h"
#include "configRandomFormat.h"
#include "progressionType.h"
#include "cxxopts.hpp"
#include "IO/population/population.h"

#include "randomGenerator.h"
#include <map>
#include <vector>
#include "timing.h"
#include <utility>

class DataProvider {
    parser::Agents agents;// only while a random population is made
    population::Agents flatAgents;
    parser::AgentTypes agentTypes;
    parser::Locations locations;// as agents
    population::Locations flatLocations;
    parser::LocationTypes locationTypes;
    parser::Parameters parameters;
    parser::ClosureRules rules;
    std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>> progressionDirectory;
    parser::ProgressionDirectory progressionConfig;

    // only for random generations and checking
    parser::ConfigRandom configRandom;
    std::map<unsigned, std::vector<unsigned>> aTypeToLocationTypes;
    std::map<unsigned, std::vector<std::string>> typeToLocationMapping;
    std::map<std::string, parser::ConfigRandom::IrregularChances::Detail> typesIrregularChancesMap;

    void readParameters(const std::string& fileName);
    std::map<ProgressionType, std::string> readProgressionConfig(const std::string& fileName);
    void readProgressionMatrices(const std::string& fileName);
    void readConfigRandom(const std::string& fileName);
    void readLocationTypes(const std::string& fileName);
    void readAgentTypes(const std::string& fileName);
    void readClosureRules(const std::string& fileName);

    template<typename Iter>
    [[nodiscard]] auto randomSelect(Iter it, Iter end) const {
        auto itFirst = it;
        double r = RandomGenerator::randomUnit();
        long double preSum = it->chance;
        while (preSum < r && it != end) {
            ++it;
            preSum += it->chance;
        }
        if (it == end) return itFirst->value;
        return it->value;
    }

    template<typename Iter>
    [[nodiscard]] auto randomSelectPair(Iter it, Iter end) const {
        auto itFirst = it;
        double r = RandomGenerator::randomUnit();
        long double preSum = it->chance;
        while (preSum < r && it != end) {
            ++it;
            preSum += it->chance;
        }
        if (it == end) return std::make_pair(itFirst->value, itFirst->diagnosedChance);;
        return std::make_pair(it->value, it->diagnosedChance);
    }

    [[nodiscard]] std::pair<std::string, double> calculateSingleRandomState(unsigned age) const;

    void randomLocations(unsigned N);
    void randomAgents(unsigned N);
    void randomStates();

public:
    DataProvider(const cxxopts::ParseResult& result, const calendar::Run& run);

    [[nodiscard]] population::Agents& acquireAgents();
    [[nodiscard]] parser::AgentTypes& acquireAgentTypes();
    [[nodiscard]] population::Locations& acquireLocations();
    [[nodiscard]] parser::LocationTypes& acquireLocationTypes();
    [[nodiscard]] parser::Parameters& acquireParameters();
    [[nodiscard]] parser::ClosureRules& acquireClosureRules();
    [[nodiscard]] std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>>&
        acquireProgressionMatrices();
    [[nodiscard]] parser::ProgressionDirectory& acquireProgressionConfig();

    [[nodiscard]] const std::map<unsigned, std::vector<unsigned>>& getAgentTypeLocTypes() const;
};