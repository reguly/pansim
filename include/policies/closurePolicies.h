#pragma once
#include <iostream>
#include <fstream>
#include <sstream>
#include <array>
#include <algorithm>
#include "timeHandler.h"
#include "datatypes.h"
#include "cxxopts.hpp"
#include "operators.h"
#include "locationTypesFormat.h"
#include "closuresFormat.h"
#include "npiMovement.h"
namespace ClosureHelpers {
    inline std::vector<std::string> splitHeader(std::string& header) {
        std::stringstream ss(header);
        std::string arg;
        std::vector<std::string> params;
        for (char i; ss >> i;) {
            arg.push_back(i);
            if (ss.peek() == '\t') {
                if (arg.length() > 0) {
                    params.push_back(arg);
                    arg.clear();
                }
                ss.ignore();
            }
        }
        if (arg.length() > 0) {
            params.push_back(arg);
            arg.clear();
        }
        return params;
    }
    inline int mod(int a, int b) {
        int r = a % b;
        return r < 0 ? r + b : r;
    }
}// namespace ClosureHelpers

template<typename SimulationType>
class NoClosure {
public:
    // add program parameters if we need any, this function got called already from Simulation
    static void addProgramParameters(cxxopts::Options& options) {}
    void initializeArgs(const cxxopts::ParseResult& result) {}
    void init(const parser::LocationTypes& data, const parser::ClosureRules& rules, std::string header) {}


    void midnight(Timehandler simTime, unsigned timeStep, std::vector<unsigned>& stats) {}
    void step(Timehandler simTime, unsigned timeStep) {}
};

template<typename SimulationType>
class RuleClosure {
public:
    std::vector<std::string> header;
    class GlobalCondition {
    public:
        std::vector<unsigned> headerPos;
        std::vector<double> history;
        int pos;
        bool active;
        std::function<bool(GlobalCondition*, std::vector<unsigned>&)> condition;
        GlobalCondition(std::vector<unsigned> h, bool a, std::function<bool(GlobalCondition*, std::vector<unsigned>&)> r)
            : headerPos(h), active(a), condition(r), pos(0) {}
    };
    std::vector<GlobalCondition> globalConditions;
    class Rule {
    public:
        std::string name;
        std::vector<GlobalCondition*> conditions;
        std::function<void(Rule*)> rule;
        bool previousOpenState;
        Rule(std::string n, std::vector<GlobalCondition*> c, std::function<void(Rule*)> r)
            : name(n), conditions(c), rule(r), previousOpenState(true) {}
    };
    std::vector<Rule> rules;
    // add program parameters if we need any, this function got called already from Simulation
    static void addProgramParameters(cxxopts::Options& options) {
        options.add_options()("enableClosures",
            "Enable(1)/disable(0) closure rules defined in closureRules.json",
            cxxopts::value<unsigned>()->default_value("1"))("regions",
            "Regions of locations, for closure rules with a scope: CSV lines locationID,code[;code...]",
            cxxopts::value<std::string>()->default_value(""));
    }
    unsigned enableClosures;
    unsigned diagnosticLevel = 0;
    unsigned timeStepMinutes = 10;
    // Values from the command line, restored when typed quarantinePolicy / testingProbabilities rules end
    unsigned baselineQuarantinePolicy = 0;
    std::string baselineTestingProbabilities;
    void initializeArgs(const cxxopts::ParseResult& result) {
        enableClosures = result["enableClosures"].as<unsigned>();
        regionsFile = result["regions"].as<std::string>();
        diagnosticLevel = result["diags"].as<unsigned>();
        try {
            timeStepMinutes = result["deltat"].as<unsigned>();
        } catch (const std::exception&) {}
        // Options of the movement and testing policies; absent with other policy choices.
        try {
            baselineQuarantinePolicy = result["quarantinePolicy"].as<unsigned>();
        } catch (const std::exception&) {}
        try {
            baselineTestingProbabilities = result["testingProbabilities"].as<std::string>();
        } catch (const std::exception&) {}
    }

    // ---- Typed rules (docs/INTERVENTIONS.md) ----
    // Every typed rule has a Rule entry (in file order) that only reports its own switching. The state of each kind
    // is then rebuilt from all active typed rules of that kind in applyTypedRules(), after all rules have run, whenever
    // the set of active rules of that kind has changed.
    struct TypedRule {
        npi::InterventionSpec spec;
        GlobalCondition* condition;
        uint64_t agentTypeMask = 0;   // curfew: exempt agent types; stayHome: targeted agent types (internal indices)
        bool closesWorkplaces = false;// closeLocations listing the work type with enforceForWorkers
        uint64_t scope = 0;           // region codes of the rule's "scope" (bit k = scopeCodes[k]); 0: everywhere
        uint32_t salt = 0;            // from the position of the rule in the file: separates the adherence draws of rules
    };
    std::vector<TypedRule> typedRules;
    struct TypedState {
        bool holiday = false, quarantineImmune = false, lockdownNonImmune = false;
        int quarantineLevel = -1;// -1: not set by a typed rule
        unsigned schoolAgeLimit = 99;
        double reduceMovement = 0.0;
        int testingRule = -1;// index into typedRules, -1: not set by a typed rule
        int workContactsRule = -1;// the same
    };
    TypedState appliedTyped;
    std::vector<char> appliedActive;// activity of each typed rule when the location and movement states were last built
    std::array<bool, npi::maxLocationTypeId + 1> typedManagedTypes{};// location types closed by any typed closeLocations rule
    bool anyTypedClosure = false;
    bool anyTypedMasks = false;
    thrust::device_vector<float> baselineInfectiousness;// location infectiousness before any typed masks rule acted
    bool baselineCaptured = false;
    int lastQuarantineRule = -1, lastTestingRule = -1;// typed rule applied last, for revertOnEnd
    std::vector<std::string> scopeCodes;// region codes used in "scope" members; code k is bit k
    std::string regionsFile;            // --regions

    struct CloseRuleDev {
        uint64_t types = 0;
        uint64_t scope = 0;
    };
    struct MasksRuleDev {
        uint64_t types = 0;
        uint64_t scope = 0;
        float multiplier = 1.0f;
    };

    // Reads --regions (lines "locationID,code[;code...]") and sets the region codes of every location and of every
    // agent's home, restricted to the codes used in rule scopes.
    void buildScopes(const parser::LocationTypes& data) {
        auto realThis = static_cast<SimulationType*>(this);
        std::ifstream in(regionsFile);
        if (!in.is_open()) throw CustomErrors("Cannot open regions file '" + regionsFile + "' (--regions)");
        const std::size_t numLocations = realThis->locs->locType.size();
        thrust::host_vector<uint64_t> locationScope(numLocations, 0);
        std::vector<char> codeUsed(scopeCodes.size(), 0);
        std::string line;
        unsigned lineNo = 0, unknownIds = 0;
        bool seenData = false;
        std::string firstUnknown;
        while (std::getline(in, line)) {
            lineNo++;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty() || line[0] == '#') continue;
            std::size_t comma = line.find(',');
            if (comma == std::string::npos)
                throw CustomErrors("Regions file '" + regionsFile + "', line " + std::to_string(lineNo) + ": expected 'locationID,code[;code...]'");
            std::string id = line.substr(0, comma);
            if (!seenData && id == "locationID") {// optional header: the first line that is not a comment
                seenData = true;
                continue;
            }
            seenData = true;
            const unsigned location = realThis->locationIdToIndex.find(id);
            if (location == population::kNone) {
                if (unknownIds++ == 0) firstUnknown = id;
                continue;
            }
            std::stringstream codes(line.substr(comma + 1));
            std::string code;
            while (std::getline(codes, code, ';')) {
                for (std::size_t k = 0; k < scopeCodes.size(); k++)
                    if (scopeCodes[k] == code) {
                        locationScope[location] |= uint64_t(1) << k;
                        codeUsed[k] = 1;
                    }
            }
        }
        if (unknownIds > 0)
            std::cerr << "Warning: regions file '" << regionsFile << "': " << unknownIds << " location ID(s) not in the locations (first: '"
                      << firstUnknown << "'); ignored\n";
        for (std::size_t k = 0; k < scopeCodes.size(); k++)
            if (!codeUsed[k])
                throw CustomErrors("Region code '" + scopeCodes[k] + "' is used in a rule scope but given for no location in the regions file '"
                                   + regionsFile + "'");
        // each agent's home
        thrust::host_vector<unsigned long> offsets(realThis->agents->locationOffset);
        thrust::host_vector<unsigned> possible(realThis->agents->possibleLocations);
        thrust::host_vector<uint8_t> types(realThis->agents->possibleTypes);
        const std::size_t numAgents = realThis->agents->location.size();
        thrust::host_vector<uint64_t> agentScope(numAgents, 0);
        for (std::size_t a = 0; a < numAgents; a++)
            for (unsigned long k = offsets[a]; k < offsets[a + 1]; k++)
                if (types[k] == data.home) {
                    agentScope[a] = locationScope[possible[k]];
                    break;
                }
        realThis->setNpiScopes(locationScope, agentScope);
    }
    void init(const parser::LocationTypes& data, const parser::ClosureRules& rules, std::string header) {
        this->header = ClosureHelpers::splitHeader(header);

        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<unsigned>& agentLocations = realThis->agents->location;
        unsigned numberOfAgents = agentLocations.size();
        unsigned diags = diagnosticLevel;

        std::vector<unsigned> hospitalStates;
        for (unsigned i = 0; i < this->header.size(); i++)
            if (this->header[i].find("_h") != std::string::npos) hospitalStates.push_back(i);

        globalConditions.reserve(rules.rules.size());
        this->rules.reserve(rules.rules.size());

        int variantIdx = 0;

        for (const npi::InterventionSpec& rule : rules.rules)
            for (const std::string& code : rule.scopeRegions)
                if (std::find(scopeCodes.begin(), scopeCodes.end(), code) == scopeCodes.end()) scopeCodes.push_back(code);
        if (!scopeCodes.empty()) {
            if (regionsFile.empty()) throw CustomErrors("Closure rules use 'scope', but no regions file was given (--regions)");
            buildScopes(data);
        }

        for (const npi::InterventionSpec& rule : rules.rules) {

            // --enableClosures 0 disables location closures only; every other intervention still runs
            if (!enableClosures && rule.kind == npi::Kind::CloseLocations) continue;

            // Create condition

            int closeAfter = rule.trigger.closeAfter;
            int openAfter = rule.trigger.openAfter;
            double threshold = rule.trigger.threshold;
            double threshold2 = rule.trigger.threshold2;
            if (rule.trigger.type == npi::TriggerType::AfterDays) {
                std::vector<unsigned> none;
                if (closeAfter >= 0 || openAfter <= 0)
                    throw CustomErrors("For closure rule 'afterDays', closeAfter must be -1, openAfter must be >0");
                globalConditions.emplace_back(
                    none, false, [openAfter, threshold](GlobalCondition* c, std::vector<unsigned>& stats) {
                        int day = c->history[0]++;
                        return (day >= threshold && day < threshold + openAfter);
                    });
                globalConditions.back().history.resize(1, 0.0);
            } else if (rule.trigger.type == npi::TriggerType::HospitalizedFraction) {
                if (closeAfter <= 0 || openAfter <= 0)
                    throw CustomErrors("For closure rule 'hospitalizedFraction', closeAfter and openAfter must be >0");
                globalConditions.emplace_back(hospitalStates,
                    0,
                    [threshold, threshold2, openAfter, closeAfter, numberOfAgents](GlobalCondition* c, std::vector<unsigned>& stats) {
                        // calculate fraction
                        double accum = 0.0;
                        for (unsigned i = 0; i < c->headerPos.size(); i++) accum += stats[c->headerPos[i]];
                        double value = accum / (double)numberOfAgents;
                        // insert into history
                        c->history[c->pos] = value;
                        c->pos = (c->pos + 1) % (c->history.size());
                        // check if above threshold, and if so has it been for the last closeAfter days
                        if (c->active == false && value > threshold) {
                            bool wasBelow = false;
                            for (unsigned i = ClosureHelpers::mod(c->pos - closeAfter, c->history.size()); i != c->pos;
                                 i = (i + 1) % c->history.size()) {
                                wasBelow |= c->history[i] < threshold;
                            }
                            if (!wasBelow)
                                return true;
                            else
                                return c->active;
                        } else if (c->active == true && value <= threshold2) {
                            // below threshold for openAfter days
                            bool wasAbove = false;
                            for (unsigned i = ClosureHelpers::mod(c->pos - openAfter, c->history.size()); i != c->pos;
                                 i = (i + 1) % c->history.size()) {
                                wasAbove |= c->history[i] >= threshold2;
                            }
                            if (!wasAbove) {
                                printf("Value %g Below %g for %d days\n", value, threshold2, openAfter);
                                return false;
                            }
                            else
                                return c->active;
                        }
                        else return c->active;
                    });
                globalConditions.back().history.resize(std::max(closeAfter, openAfter) + 2, 0.0);
            } else if (rule.trigger.type == npi::TriggerType::NewDeadFraction) {
                if (closeAfter <= 0 || openAfter <= 0)
                    throw CustomErrors("For closure rule 'newDeadFraction', closeAfter and openAfter must be >0");
                std::vector<unsigned> deadState;
                for (unsigned i = 0; i < this->header.size(); i++)
                    if (this->header[i].compare("D1") == 0) deadState.push_back(i);
                deadState.push_back(0);
                globalConditions.emplace_back(deadState,
                    0,
                    [threshold, threshold2, openAfter, closeAfter, numberOfAgents](GlobalCondition* c, std::vector<unsigned>& stats) {
                        double value = (stats[c->headerPos[0]] - c->headerPos[1])
                                       / (double)numberOfAgents;// new dead is number of dead - last time
                        c->headerPos[1] = stats[c->headerPos[0]];// save previous value
                        // insert into history
                        c->history[c->pos] = value;
                        c->pos = (c->pos + 1) % (c->history.size());
                        // check if above threshold, and if so has it been for the last closeAfter days
                        if (c->active == false && value > threshold) {
                            bool wasBelow = false;
                            for (unsigned i = ClosureHelpers::mod(c->pos - closeAfter, c->history.size()); i != c->pos;
                                 i = (i + 1) % c->history.size()) {
                                wasBelow |= c->history[i] < threshold;
                            }
                            if (!wasBelow)
                                return true;
                            else
                                return c->active;
                        } else if (c->active == true && value <= threshold2) {
                            // below threshold for openAfter days
                            bool wasAbove = false;
                            for (unsigned i = ClosureHelpers::mod(c->pos - openAfter, c->history.size()); i != c->pos;
                                 i = (i + 1) % c->history.size()) {
                                wasAbove |= c->history[i] >= threshold2;
                            }
                            if (!wasAbove)
                                return false;
                            else
                                return c->active;
                        }
                        else return c->active;
                    });
                globalConditions.back().history.resize(std::max(closeAfter, openAfter) + 2, 0.0);
            } else {
                throw CustomErrors("Unknown closure type " + rule.conditionType);
            }

            if (!rule.legacy) {
                addTypedRule(rule, static_cast<uint32_t>(&rule - &rules.rules[0]), data, diags);
                continue;
            }

            if (rule.kind == npi::Kind::MasksLegacy) {
                addMasksLegacyRule(rule.name, std::stod(rule.parameter), data.home, diags);
            } else if (rule.kind == npi::Kind::Curfew) {
                unsigned curfewBegin = 0;
                unsigned curfewEnd = 0;
                const std::string& p = rule.parameter;
                auto isDigit = [](char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };
                if (p.size() != 9 || p[4] != '-'
                    || !isDigit(p[0]) || !isDigit(p[1]) || !isDigit(p[2]) || !isDigit(p[3])
                    || !isDigit(p[5]) || !isDigit(p[6]) || !isDigit(p[7]) || !isDigit(p[8])) {
                    throw CustomErrors("Curfew parameter must be HHMM-HHMM, got '" + p + "'");
                }
                unsigned bhours = static_cast<unsigned>((p[0] - '0') * 10 + (p[1] - '0'));
                unsigned bminutes = static_cast<unsigned>((p[2] - '0') * 10 + (p[3] - '0'));
                unsigned ehours = static_cast<unsigned>((p[5] - '0') * 10 + (p[6] - '0'));
                unsigned eminutes = static_cast<unsigned>((p[7] - '0') * 10 + (p[8] - '0'));
                if (bhours >= 24 || bminutes >= 60 || ehours >= 24 || eminutes >= 60) {
                    throw CustomErrors("Curfew parameter must be HHMM-HHMM, got '" + p + "'");
                }
                curfewBegin = bhours * 60 + bminutes;
                curfewEnd = ehours * 60 + eminutes;

                // Curfew
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags, curfewBegin, curfewEnd](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        realThis->toggleCurfew(close, curfewBegin, curfewEnd);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0) printf("Curfew %s\n", (int)shouldBeOpen ? "disabled" : "enabled");
                    }
                });
            } else if (rule.kind == npi::Kind::HolidayMode) {
                // Curfew
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        realThis->toggleHolidayMode(close);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0) printf("Holiday mode %s\n", (int)shouldBeOpen ? "disabled" : "enabled");
                    }
                });
            } else if (rule.kind == npi::Kind::QuarantineImmune) {
                // Curfew
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        realThis->toggleQuarantineImmune(close);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0) printf("Quaratining those \"immune\" %s\n", (int)shouldBeOpen ? "disabled" : "enabled");
                    }
                });
            } else if (rule.kind == npi::Kind::LockdownNonImmune) {
                // Curfew
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        realThis->toggleLockdownNonvacc(close);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0) printf("Locking down those \"non-immune\" %s\n", (int)shouldBeOpen ? "disabled" : "enabled");
                    }
                });
            } else if (rule.kind == npi::Kind::QuarantinePolicy) {
                //Curfew
                std::vector<GlobalCondition*> conds = {&globalConditions[globalConditions.size()-1]};
                auto realThis = static_cast<SimulationType*>(this);
                int newQP = std::stoi(rule.parameter);
                this->rules.emplace_back(rule.name, conds, [&, realThis,diags,newQP](Rule *r) {
                    bool close = true;
                    for (GlobalCondition *c : r->conditions) {close = close && c->active;}
                    if (close) {
                        realThis->quarantinePolicy(newQP);
                        r->previousOpenState = close;
                        if (diags>0) printf("Quarantine policy level: %d\n", newQP);
                    }
                });
            } else if (rule.kind == npi::Kind::SchoolAgeLimit) {
                // Restrict school going age
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                unsigned ageLimit = std::stoi(rule.parameter);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags, ageLimit](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        realThis->setSchoolAgeRestriction(close ? ageLimit : 99);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0)
                            printf("School age restriction %s - only under %d years go to school\n",
                                (int)shouldBeOpen ? "disabled" : "enabled",
                                ageLimit);
                    }
                });
            } else if (rule.kind == npi::Kind::SeedVariant) {
                double fraction = std::stod(rule.parameter);
                variantIdx = threshold2;
                addSeedVariantRule(rule.name, fraction, variantIdx, diags);
            } else if (rule.kind == npi::Kind::ReduceMovement) {
                // Masks
                unsigned homeType = data.home;
                AgentTypeList& agentTypes = realThis->agents->agentTypes;
                double fraction = std::stod(rule.parameter);
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                this->rules.emplace_back(rule.name, conds, [homeType, fraction, diags, &agentTypes](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) { close = close && c->active; }
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        if (shouldBeOpen)
                            agentTypes.unsetStayHome(fraction, homeType);
                        else
                            agentTypes.setStayHome(fraction, homeType);
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0)
                            printf("Reduced movement %s with %g multiplier\n", (int)shouldBeOpen ? "off" : "on", fraction);
                    }
                });
            } else if (rule.kind == npi::Kind::TestingProbabilities) {
                // Curfew
                std::string testingProbs(rule.parameter);
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                auto realThis = static_cast<SimulationType*>(this);
                this->rules.emplace_back(rule.name, conds, [&, realThis, diags, testingProbs](Rule* r) {
                    bool change = true;
                    for (GlobalCondition* c : r->conditions) { change = change && c->active; }
                    if (change) {
                        realThis->updateTestingProbs(testingProbs);
                        if (diags > 0) printf("Changing testing rates to %s\n", testingProbs.c_str());
                    }
                });
            } else {// npi::Kind::CloseLocations
                // Create rule
                thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
                thrust::device_vector<bool>& locationOpenState = realThis->locs->states;
                thrust::device_vector<uint8_t>& locationEssential = realThis->locs->essential;
                const std::vector<int>& locationTypesToClose = rule.locationTypes;

                // Create small fixed size array for listing types to close that can be captured properly
                // typename SimulationType::TypeOfLocation_t fixListArr[10];
                std::array<unsigned, 10> fixListArr;
                if (locationTypesToClose.size() >= 10)
                    throw CustomErrors("Error, Closure Rule " + rule.name
                                       + " has over 10 location types to close, please increase implementation limit");
                for (unsigned i = 0; i < locationTypesToClose.size(); i++) { fixListArr[i] = locationTypesToClose[i]; }
                for (unsigned i = locationTypesToClose.size(); i < 10; i++)
                    fixListArr[i] = (typename SimulationType::TypeOfLocation_t) - 1;

                // printf("cond %p\n",&globalConditions[globalConditions.size()-1]);
                std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
                this->rules.emplace_back(rule.name, conds, [&, fixListArr, diags](Rule* r) {
                    bool close = true;
                    for (GlobalCondition* c : r->conditions) {
                        close = close && c->active; /*printf("rule %s cond %p\n", r->name.c_str(), c);*/
                    }
                    // printf("Rule %s %d\n", r->name.c_str(), close ? 1 : 0);
                    bool shouldBeOpen = !close;
                    if (r->previousOpenState != shouldBeOpen) {
                        thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(
                                             locTypes.begin(), locationOpenState.begin(), locationEssential.begin())),
                            thrust::make_zip_iterator(
                                thrust::make_tuple(locTypes.end(), locationOpenState.end(), locationEssential.end())),
                            [fixListArr, shouldBeOpen] HD(
                                thrust::tuple<typename SimulationType::TypeOfLocation_t&, bool&, uint8_t&> tup) {
                                auto& type = thrust::get<0>(tup);
                                auto& isOpen = thrust::get<1>(tup);
                                auto& isEssential = thrust::get<2>(tup);
                                if (isEssential == 1) return;
                                for (unsigned i = 0; i < 10; i++)
                                    if (type == fixListArr[i])
                                        isOpen = shouldBeOpen;
                                    else if ((typename SimulationType::TypeOfLocation_t) - 1 == fixListArr[i])
                                        break;
                            });
                        r->previousOpenState = shouldBeOpen;
                        if (diags > 0) printf("Rule %s %s\n", r->name.c_str(), (int)shouldBeOpen ? "disabled" : "enabled");
                    }
                });
            }
        }
    }

    // Legacy Masks and typed masksLegacy: multiply the infectiousness of every non-home location while active.
    void addMasksLegacyRule(const std::string& name, double maskCoefficient2, unsigned homeType, unsigned diags) {
        auto realThis = static_cast<SimulationType*>(this);
        thrust::device_vector<float>& locInfectiousness = realThis->locs->infectiousness;
        thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
        const std::string& ruleName = name;
        std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
        this->rules.emplace_back(ruleName, conds, [&, homeType, maskCoefficient2, diags, realThis](Rule* r) {
            bool close = true;
            for (GlobalCondition* c : r->conditions) { close = close && c->active; }
            bool shouldBeOpen = !close;
            if (r->previousOpenState != shouldBeOpen) {
                realThis->currentMaskValue = shouldBeOpen ? 1.0 : maskCoefficient2;
                thrust::for_each(
                    thrust::make_zip_iterator(thrust::make_tuple(locTypes.begin(), locInfectiousness.begin())),
                    thrust::make_zip_iterator(thrust::make_tuple(locTypes.end(), locInfectiousness.end())),
                    [maskCoefficient2, homeType, shouldBeOpen] HD(
                        thrust::tuple<typename SimulationType::TypeOfLocation_t&, float&> tup) {
                        auto& type = thrust::get<0>(tup);
                        auto& infectiousness = thrust::get<1>(tup);
                        if (type != homeType) {
                            if (shouldBeOpen)
                                infectiousness = infectiousness / maskCoefficient2;
                            else
                                infectiousness = infectiousness * maskCoefficient2;
                        }
                    });
                r->previousOpenState = shouldBeOpen;
                if (diags > 0)
                    printf("Masks %s with %g multiplier\n", (int)shouldBeOpen ? "off" : "on", maskCoefficient2);
            }
        });
    }

    // Legacy ExposeToMutation and typed seedVariant: infect a fraction of susceptibles with a variant every day while active.
    void addSeedVariantRule(const std::string& name, double fraction, int variantIdx, unsigned diags) {
        std::vector<GlobalCondition*> conds = { &globalConditions[globalConditions.size() - 1] };
        auto realThis = static_cast<SimulationType*>(this);
        if (variantIdx >= realThis->infectiousnessMultiplier.size()) {
            throw CustomErrors("More ExposeToMutation events defined than infectiousnessMultiplier specified on the command line");
        }
        const std::string& ruleName = name;
        this->rules.emplace_back(ruleName, conds, [&, realThis, diags, fraction, variantIdx](Rule* r) {
            bool expose = true;
            for (GlobalCondition* c : r->conditions) { expose = expose && c->active; }
            if (expose) {
                thrust::device_vector<unsigned> exposed(realThis->agents->PPValues.size(), 0);
                unsigned timestamp = realThis->getSimTime().getTimestamp();
                double sheddingShape = realThis->getSheddingShape();
                const float* traitPtr = realThis->getTraitInfectiousnessPtr();
                thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(realThis->agents->PPValues.begin(),
                                     realThis->agents->location.begin(),
                                     exposed.begin(),
                                     realThis->agents->agentStats.begin(),
                                     realThis->agents->agentMetaData.begin(),
                                     thrust::make_counting_iterator<unsigned>(0))),
                    thrust::make_zip_iterator(thrust::make_tuple(realThis->agents->PPValues.end(),
                        realThis->agents->location.end(),
                        exposed.end(),
                        realThis->agents->agentStats.end(),
                        realThis->agents->agentMetaData.end(),
                        thrust::make_counting_iterator<unsigned>(0) + realThis->agents->PPValues.size())),
                    [fraction, timestamp, variantIdx, sheddingShape, traitPtr] HD(
                        thrust::tuple<typename SimulationType::PPState_t&,
                            unsigned&,
                            unsigned&,
                            AgentStats&,
                            typename SimulationType::AgentMeta_t&,
                            unsigned> tup) {
                        auto& state = thrust::get<0>(tup);
                        auto& agentLocation = thrust::get<1>(tup);
                        auto& exposed = thrust::get<2>(tup);
                        auto& agentStat = thrust::get<3>(tup);
                        auto& meta = thrust::get<4>(tup);
                        unsigned agentID = thrust::get<5>(tup);
                        if (state.getSusceptible(variantIdx) > 0.0f
                            && RandomGenerator::randomUnit() < fraction * state.getSusceptible(variantIdx)) {
                            float btMult = meta.getBreakthroughInfScaling(variantIdx);
                            state.gotInfected(variantIdx);
                            state.setBreakthroughInfMultiplier(btMult);
                            float shed = 1.0f;
                            if (traitPtr != nullptr) {
                                shed = traitPtr[agentID];
                            } else if (sheddingShape > 0.0) {
                                shed = static_cast<float>(RandomGenerator::gammaMeanOne(sheddingShape));
                            }
                            state.setShedMultiplier(shed);
                            agentStat.shedMultiplier = shed;
                            agentStat.breakthroughInfMultiplier = btMult;
                            agentStat.symptomOnsetTimestamp = 0xffffffffu;
                            agentStat.infectorId = 0xffffffffu;
                            agentStat.infectorState = -1;
                            agentStat.infectedTimestamp = timestamp;
                            agentStat.infectedLocation = agentLocation;
                            agentStat.infectedCount++;
                            agentStat.worstState = state.getStateIdx();
                            agentStat.worstStateTimestamp = timestamp;
                            agentStat.variant |= 1u << variantIdx;
                            exposed = 1;
                        }
                    });
                unsigned count = thrust::count(exposed.begin(), exposed.end(), unsigned(1));
                if (diags > 0) printf("Exposed %d people to mutation to variant %d\n", count, variantIdx);
            }
        });
    }

    // %.17g passes the values to updateTestingProbs exactly; %g is for messages.
    static std::string formatTestingProbabilities(const std::vector<double>& p, const char* fmt = "%.17g") {
        std::string out;
        char buf[64];
        for (std::size_t i = 0; i < p.size(); i++) {
            snprintf(buf, sizeof(buf), fmt, p[i]);
            out += (i == 0 ? "" : ",") + std::string(buf);
        }
        return out;
    }

    // Registers a typed rule; its condition is the last one created.
    void addTypedRule(const npi::InterventionSpec& spec, uint32_t fileIndex, const parser::LocationTypes& data, unsigned diags) {
        GlobalCondition* cond = &globalConditions[globalConditions.size() - 1];
        std::vector<GlobalCondition*> conds = { cond };
        auto realThis = static_cast<SimulationType*>(this);
        switch (spec.kind) {
        case npi::Kind::MasksLegacy: addMasksLegacyRule(spec.name, spec.multiplier, data.home, diags); return;
        case npi::Kind::SeedVariant: addSeedVariantRule(spec.name, spec.fraction, spec.variant, diags); return;
        default: break;
        }
        TypedRule tr{ spec, cond };
        tr.salt = 0x5A170000u + fileIndex;
        for (const std::string& code : spec.scopeRegions)
            tr.scope |= uint64_t(1) << (std::find(scopeCodes.begin(), scopeCodes.end(), code) - scopeCodes.begin());
        auto agentTypeIndices = [&](const std::vector<int>& ids, const char* member) {
            uint64_t mask = 0;
            for (int id : ids) {
                auto it = realThis->agentTypeIdToIndex.find(static_cast<unsigned>(id));
                if (it == realThis->agentTypeIdToIndex.end())
                    throw CustomErrors("Closure rule '" + spec.name + "': " + member + " lists agent type " + std::to_string(id)
                                       + ", which is not in the agent types file");
                if (it->second >= 64) throw CustomErrors("Closure rule '" + spec.name + "': agent type index above 63");
                mask |= uint64_t(1) << it->second;
            }
            return mask;
        };
        switch (spec.kind) {
        case npi::Kind::CloseLocations: {
            bool closesWork = false;
            for (int t : spec.locationTypes) {
                typedManagedTypes[t] = true;
                closesWork = closesWork || t == static_cast<int>(data.work);
            }
            tr.closesWorkplaces = closesWork && spec.enforceForWorkers;
            anyTypedClosure = true;
            if (tr.closesWorkplaces) {
                auto& types = realThis->locs->locType;
                auto& essential = realThis->locs->essential;
                unsigned work = data.work;
                unsigned essentialWork = thrust::count_if(thrust::make_zip_iterator(thrust::make_tuple(types.begin(), essential.begin())),
                    thrust::make_zip_iterator(thrust::make_tuple(types.end(), essential.end())),
                    [work] HD(thrust::tuple<typename SimulationType::TypeOfLocation_t, uint8_t> t) {
                        return thrust::get<0>(t) == work && thrust::get<1>(t) == 1;
                    });
                if (essentialWork == 0)
                    std::cerr << "Warning: closure rule '" << spec.name << "' closes workplaces for their workers, but no workplace is "
                              << "flagged essential: every worker stays home while it is active\n";
            }
            break;
        }
        case npi::Kind::Curfew:
            if (timeStepMinutes > 0 && spec.curfewFrom / timeStepMinutes == spec.curfewUntil / timeStepMinutes)
                throw CustomErrors("Closure rule '" + spec.name + "': curfew 'from' and 'until' fall in the same "
                                   + std::to_string(timeStepMinutes) + "-minute time step");
            tr.agentTypeMask = agentTypeIndices(spec.exemptAgentTypes, "exemptAgentTypes");
            break;
        case npi::Kind::StayHome: tr.agentTypeMask = agentTypeIndices(spec.targetAgentTypes, "target.agentTypes"); break;
        case npi::Kind::OpeningHours:
            if (timeStepMinutes > 0 && spec.closedFrom / timeStepMinutes == spec.closedUntil / timeStepMinutes)
                throw CustomErrors("Closure rule '" + spec.name + "': openingHours 'closedFrom' and 'closedUntil' fall in the same "
                                   + std::to_string(timeStepMinutes) + "-minute time step");
            break;
        case npi::Kind::Masks: anyTypedMasks = true; break;
        default: break;
        }
        typedRules.push_back(tr);
        // Report switching in the same words as the legacy rules, in file order.
        npi::InterventionSpec s = spec;
        this->rules.emplace_back(spec.name, conds, [s, diags](Rule* r) {
            bool active = true;
            for (GlobalCondition* c : r->conditions) { active = active && c->active; }
            bool changed = r->previousOpenState != !active;
            r->previousOpenState = !active;
            if (diags == 0) return;
            const char* onOff = active ? "enabled" : "disabled";
            switch (s.kind) {
            case npi::Kind::CloseLocations:
                if (changed) printf("Rule %s %s\n", s.name.c_str(), onOff);
                break;
            case npi::Kind::Curfew:
                if (changed) printf("Curfew %s\n", onOff);
                break;
            case npi::Kind::HolidayMode:
                if (changed) printf("Holiday mode %s\n", onOff);
                break;
            case npi::Kind::QuarantineImmune:
                if (changed) printf("Quaratining those \"immune\" %s\n", onOff);
                break;
            case npi::Kind::LockdownNonImmune:
                if (changed) printf("Locking down those \"non-immune\" %s\n", onOff);
                break;
            case npi::Kind::QuarantinePolicy:
                if (active) printf("Quarantine policy level: %d\n", s.level);
                break;
            case npi::Kind::SchoolAgeLimit:
                if (changed) printf("School age restriction %s - only under %d years go to school\n", onOff, s.minAgeExcluded);
                break;
            case npi::Kind::ReduceMovement:
                if (changed) printf("Reduced movement %s with %g multiplier\n", active ? "on" : "off", s.fraction);
                break;
            case npi::Kind::TestingProbabilities:
                if (active) printf("Changing testing rates to %s\n", formatTestingProbabilities(s.testingProbabilities, "%g").c_str());
                break;
            default:// kinds that exist only as typed rules
                if (changed) printf("Rule %s (%s) %s\n", s.name.c_str(), npi::typeName(s.kind), onOff);
                break;
            }
        });
        (void)realThis;
    }

    // Recomputes the state of every kind driven by typed rules from the rules active today and applies what changed.
    // Combination: closures union; masks lowest multiplier; curfews: per agent, the active curfew listed last whose
    // scope contains the agent's home; testing probabilities: the active rule listed last; holiday mode, quarantine of immune and lockdown of non-immune: any; quarantine level: highest; school age
    // limit: lowest; reduced movement: largest fraction; teleworking, stay-home, certificates, capacity limits and
    // opening hours: every active rule acts, which gives the most restrictive combination (npiMovement.h).
    void applyTypedRules(unsigned timeStep) {
        auto realThis = static_cast<SimulationType*>(this);
        const std::size_t n = typedRules.size();
        std::vector<char> active(n);
        for (std::size_t i = 0; i < n; i++) active[i] = typedRules[i].condition->active ? 1 : 0;
        if (appliedActive.size() != n) appliedActive.assign(n, 0);
        auto changed = [&](std::initializer_list<npi::Kind> kinds) {
            for (std::size_t i = 0; i < n; i++)
                for (npi::Kind k : kinds)
                    if (typedRules[i].spec.kind == k && active[i] != appliedActive[i]) return true;
            return false;
        };
        const uint64_t* locationScopePtr =
            realThis->npiLocationScope.empty() ? nullptr : thrust::raw_pointer_cast(realThis->npiLocationScope.data());

        // Location closures
        if (anyTypedClosure && changed({ npi::Kind::CloseLocations })) {
            std::vector<CloseRuleDev> closeHost;
            for (std::size_t i = 0; i < n; i++) {
                if (!active[i] || typedRules[i].spec.kind != npi::Kind::CloseLocations) continue;
                CloseRuleDev c;
                for (int t : typedRules[i].spec.locationTypes) c.types |= uint64_t(1) << t;
                c.scope = typedRules[i].scope;
                closeHost.push_back(c);
            }
            thrust::device_vector<CloseRuleDev> closeDev(closeHost.begin(), closeHost.end());
            const CloseRuleDev* closeRules = closeHost.empty() ? nullptr : thrust::raw_pointer_cast(closeDev.data());
            unsigned numClose = static_cast<unsigned>(closeHost.size());
            thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
            thrust::device_vector<bool>& locationOpenState = realThis->locs->states;
            thrust::device_vector<uint8_t>& locationEssential = realThis->locs->essential;
            auto managed = typedManagedTypes;
            thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(
                                 locTypes.begin(), locationOpenState.begin(), locationEssential.begin(), thrust::make_counting_iterator<unsigned>(0))),
                thrust::make_zip_iterator(thrust::make_tuple(locTypes.end(), locationOpenState.end(), locationEssential.end(),
                    thrust::make_counting_iterator<unsigned>(0) + locTypes.size())),
                [managed, closeRules, numClose, locationScopePtr] HD(
                    thrust::tuple<typename SimulationType::TypeOfLocation_t&, bool&, uint8_t&, unsigned> tup) {
                    auto type = thrust::get<0>(tup);
                    if (thrust::get<2>(tup) == 1) return;// essential locations stay open
                    if (type > npi::maxLocationTypeId || !managed[type]) return;
                    uint64_t where = locationScopePtr != nullptr ? locationScopePtr[thrust::get<3>(tup)] : 0;
                    bool closed = false;
                    for (unsigned k = 0; k < numClose; k++)
                        closed = closed || (((closeRules[k].types >> type) & 1u) && npi::inScope(where, closeRules[k].scope));
                    thrust::get<1>(tup) = !closed;
                });
        }

        // Masks: recomputed from the baseline, so the infectiousness returns exactly to it when all masks rules end.
        if (anyTypedMasks && changed({ npi::Kind::Masks })) {
            std::vector<MasksRuleDev> masksHost;
            for (std::size_t i = 0; i < n; i++) {
                if (!active[i] || typedRules[i].spec.kind != npi::Kind::Masks) continue;
                MasksRuleDev m_;
                for (int t : typedRules[i].spec.locationTypes) m_.types |= uint64_t(1) << t;
                m_.scope = typedRules[i].scope;
                m_.multiplier = static_cast<float>(typedRules[i].spec.multiplier);
                masksHost.push_back(m_);
            }
            thrust::device_vector<MasksRuleDev> masksDev(masksHost.begin(), masksHost.end());
            const MasksRuleDev* masksRules = masksHost.empty() ? nullptr : thrust::raw_pointer_cast(masksDev.data());
            unsigned numMasks = static_cast<unsigned>(masksHost.size());
            thrust::device_vector<float>& infectiousness = realThis->locs->infectiousness;
            thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
            if (!baselineCaptured) {
                baselineInfectiousness = infectiousness;
                baselineCaptured = true;
            }
            thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(
                                 locTypes.begin(), baselineInfectiousness.begin(), infectiousness.begin(), thrust::make_counting_iterator<unsigned>(0))),
                thrust::make_zip_iterator(thrust::make_tuple(locTypes.end(), baselineInfectiousness.end(), infectiousness.end(),
                    thrust::make_counting_iterator<unsigned>(0) + locTypes.size())),
                [masksRules, numMasks, locationScopePtr] HD(thrust::tuple<typename SimulationType::TypeOfLocation_t&, float&, float&, unsigned> tup) {
                    auto type = thrust::get<0>(tup);
                    float mult = 1.0f;
                    if (type <= npi::maxLocationTypeId) {
                        uint64_t where = locationScopePtr != nullptr ? locationScopePtr[thrust::get<3>(tup)] : 0;
                        for (unsigned k = 0; k < numMasks; k++)
                            if (((masksRules[k].types >> type) & 1u) && npi::inScope(where, masksRules[k].scope))
                                mult = mult < masksRules[k].multiplier ? mult : masksRules[k].multiplier;
                    }
                    thrust::get<2>(tup) = thrust::get<1>(tup) * mult;
                });
        }

        // Movement: rebuilt from the active rules whenever one of them switches.
        if (changed({ npi::Kind::CloseLocations, npi::Kind::Teleworking, npi::Kind::StayHome, npi::Kind::AccessCertificate,
                npi::Kind::CapacityLimit, npi::Kind::OpeningHours, npi::Kind::Curfew })) {
            npi::MovementRules m;
            for (std::size_t i = 0; i < n; i++) {
                if (!active[i]) continue;
                const TypedRule& tr = typedRules[i];
                const npi::InterventionSpec& s = tr.spec;
                uint64_t types = 0;
                for (int t : s.locationTypes) types |= uint64_t(1) << t;
                switch (s.kind) {
                case npi::Kind::CloseLocations:
                    if (s.enforceForWorkers) m.workClosures.push_back(npi::WorkClosureRule{ types, tr.scope });
                    break;
                case npi::Kind::Curfew: {
                    npi::CurfewRule c;
                    c.begin = s.curfewFrom / timeStep;
                    c.end = s.curfewUntil / timeStep;
                    c.exemptAgentTypes = tr.agentTypeMask;
                    c.scope = tr.scope;
                    c.adherence = static_cast<float>(s.adherence);
                    c.salt = tr.salt;
                    m.curfews.push_back(c);
                    break;
                }
                case npi::Kind::Teleworking: {
                    npi::TeleworkRule t;
                    t.share = static_cast<float>(s.share);
                    t.includeEssential = s.includeEssential;
                    t.scope = tr.scope;
                    m.telework.push_back(t);
                    break;
                }
                case npi::Kind::StayHome: {
                    npi::StayHomeTarget t;
                    t.ageMin = s.targetAgeMin;
                    t.ageMax = s.targetAgeMax;
                    for (int p : s.targetPreconditions) t.preconditionMask |= uint32_t(1) << p;
                    t.agentTypeMask = tr.agentTypeMask;
                    t.vaccinated = s.targetVaccinated;
                    for (int a : s.allowLocationTypes) t.allowedTypes |= uint64_t(1) << a;
                    t.scope = tr.scope;
                    t.adherence = static_cast<float>(s.adherence);
                    t.salt = tr.salt;
                    m.stayHome.push_back(t);
                    break;
                }
                case npi::Kind::AccessCertificate:
                case npi::Kind::CapacityLimit:
                case npi::Kind::OpeningHours: {
                    npi::LocationRule r;
                    r.kind = s.kind == npi::Kind::AccessCertificate ? npi::CertificateRule
                             : s.kind == npi::Kind::CapacityLimit   ? npi::CapacityRule
                                                                    : npi::OpeningHoursRule;
                    r.types = types;
                    r.includeEssential = s.includeEssential;
                    r.scope = tr.scope;
                    r.share = static_cast<float>(s.share);
                    r.acceptRecovered = s.acceptRecovered;
                    r.adherence = static_cast<float>(s.adherence);
                    r.salt = tr.salt;
                    r.closedFrom = s.closedFrom / timeStep;
                    r.closedUntil = s.closedUntil / timeStep;
                    m.anyOpeningHours = m.anyOpeningHours || r.kind == npi::OpeningHoursRule;
                    m.locationRules.push_back(r);
                    break;
                }
                default: break;
                }
            }
            realThis->setNpiMovement(m);
        }

        // Kinds with one global state
        TypedState next;
        next.quarantineLevel = appliedTyped.quarantineLevel;
        next.testingRule = appliedTyped.testingRule;
        bool anyQuarantine = false, anyTesting = false;
        int maxLevel = -1, levelRule = -1, testingRule = -1;
        for (std::size_t i = 0; i < n; i++) {
            const npi::InterventionSpec& s = typedRules[i].spec;
            if (!active[i]) continue;
            switch (s.kind) {
            case npi::Kind::HolidayMode: next.holiday = true; break;
            case npi::Kind::QuarantineImmune: next.quarantineImmune = true; break;
            case npi::Kind::LockdownNonImmune: next.lockdownNonImmune = true; break;
            case npi::Kind::QuarantinePolicy:
                anyQuarantine = true;
                if (s.level > maxLevel) {
                    maxLevel = s.level;
                    levelRule = static_cast<int>(i);
                }
                break;
            case npi::Kind::SchoolAgeLimit: next.schoolAgeLimit = std::min(next.schoolAgeLimit, s.minAgeExcluded); break;
            case npi::Kind::ReduceMovement: next.reduceMovement = std::max(next.reduceMovement, s.fraction); break;
            case npi::Kind::TestingProbabilities:
                anyTesting = true;
                testingRule = static_cast<int>(i);
                break;
            case npi::Kind::WorkContacts: next.workContactsRule = static_cast<int>(i); break;// the last one listed
            default: break;
            }
        }
        if (anyQuarantine) {
            next.quarantineLevel = maxLevel;
            lastQuarantineRule = levelRule;
        } else if (lastQuarantineRule >= 0 && typedRules[lastQuarantineRule].spec.revertOnEnd) {
            next.quarantineLevel = -1;
        }
        if (anyTesting) {
            next.testingRule = testingRule;
            lastTestingRule = testingRule;
        } else if (lastTestingRule >= 0 && typedRules[lastTestingRule].spec.revertOnEnd) {
            next.testingRule = -1;
        }
        if (next.holiday != appliedTyped.holiday) realThis->toggleHolidayMode(next.holiday);
        if (next.quarantineImmune != appliedTyped.quarantineImmune) realThis->toggleQuarantineImmune(next.quarantineImmune);
        if (next.lockdownNonImmune != appliedTyped.lockdownNonImmune) realThis->toggleLockdownNonvacc(next.lockdownNonImmune);
        if (next.quarantineLevel != appliedTyped.quarantineLevel)
            realThis->quarantinePolicy(next.quarantineLevel >= 0 ? static_cast<unsigned>(next.quarantineLevel) : baselineQuarantinePolicy);
        if (next.schoolAgeLimit != appliedTyped.schoolAgeLimit) realThis->setSchoolAgeRestriction(next.schoolAgeLimit);
        if (next.reduceMovement != appliedTyped.reduceMovement) {
            AgentTypeList& agentTypes = realThis->agents->agentTypes;
            unsigned homeType = realThis->homeType;
            if (appliedTyped.reduceMovement > 0.0) agentTypes.unsetStayHome(appliedTyped.reduceMovement, homeType);
            if (next.reduceMovement > 0.0) agentTypes.setStayHome(next.reduceMovement, homeType);
        }
        if (next.workContactsRule != appliedTyped.workContactsRule) {
            npi::WorkContacts w;
            if (next.workContactsRule >= 0) {
                const npi::InterventionSpec& s = typedRules[next.workContactsRule].spec;
                w.perCase = static_cast<float>(s.contactsPerCase * s.tracedShare);
                w.days = s.contactDays;
                w.everywhere = s.otherWorkplaces;
            }
            realThis->setWorkContacts(next.workContactsRule >= 0 ? &w : nullptr);
        }
        if (next.testingRule != appliedTyped.testingRule) {
            if (next.testingRule >= 0)
                realThis->updateTestingProbs(formatTestingProbabilities(typedRules[next.testingRule].spec.testingProbabilities));
            else
                realThis->updateTestingProbs(baselineTestingProbabilities);
        }
        appliedTyped = next;
        appliedActive = active;
    }

    void midnight(Timehandler simTime, unsigned timeStep, std::vector<unsigned>& stats) {
        for (GlobalCondition& c : globalConditions) { c.active = c.condition(&c, stats); }
        for (Rule& r : rules) { r.rule(&r); }
        if (!typedRules.empty()) applyTypedRules(timeStep);
    }
    void step(Timehandler simTime, unsigned timeStep) {}
};
