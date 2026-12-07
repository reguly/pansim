#pragma once
#include <iostream>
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
            cxxopts::value<unsigned>()->default_value("1"));
    }
    unsigned enableClosures;
    unsigned diagnosticLevel = 0;
    unsigned timeStepMinutes = 10;
    // Values from the command line, restored when typed quarantinePolicy / testingProbabilities rules end
    unsigned baselineQuarantinePolicy = 0;
    std::string baselineTestingProbabilities;
    void initializeArgs(const cxxopts::ParseResult& result) {
        enableClosures = result["enableClosures"].as<unsigned>();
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
    // is then recomputed from all active typed rules of that kind in applyTypedRules(), after all rules have run.
    struct TypedRule {
        npi::InterventionSpec spec;
        GlobalCondition* condition;
        uint64_t agentTypeMask = 0;   // curfew: exempt agent types; stayHome: targeted agent types (internal indices)
        bool closesWorkplaces = false;// closeLocations listing the work type with enforceForWorkers
    };
    std::vector<TypedRule> typedRules;
    struct TypedState {
        std::array<bool, npi::maxLocationTypeId + 1> closedTypes{};
        int curfewRule = -1;// index into typedRules, -1: no curfew
        bool holiday = false, quarantineImmune = false, lockdownNonImmune = false;
        int quarantineLevel = -1;// -1: not set by a typed rule
        unsigned schoolAgeLimit = 99;
        double reduceMovement = 0.0;
        int testingRule = -1;// index into typedRules, -1: not set by a typed rule
        std::array<float, npi::maxLocationTypeId + 1> maskMultiplier;
        npi::MovementState movement;
        TypedState() { maskMultiplier.fill(1.0f); }
    };
    TypedState appliedTyped;
    std::array<bool, npi::maxLocationTypeId + 1> typedManagedTypes{};// location types closed by any typed closeLocations rule
    bool anyTypedClosure = false;
    bool anyTypedMasks = false;
    thrust::device_vector<float> baselineInfectiousness;// location infectiousness before any typed masks rule acted
    bool baselineCaptured = false;
    int lastQuarantineRule = -1, lastTestingRule = -1;// typed rule applied last, for revertOnEnd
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
                addTypedRule(rule, data, diags);
                continue;
            }

            if (rule.kind == npi::Kind::MasksLegacy) {
                addMasksLegacyRule(rule.name, std::stod(rule.parameter), data.home, diags);
            } else if (rule.kind == npi::Kind::Curfew) {
                unsigned curfewBegin;
                unsigned curfewEnd;
                if (rule.parameter.length() == 9) {
                    unsigned bhours = atoi(rule.parameter.substr(0, 2).c_str());
                    unsigned bminutes = atoi(rule.parameter.substr(2, 2).c_str());
                    curfewBegin = bhours * 60 + bminutes;
                    unsigned ehours = atoi(rule.parameter.substr(5, 2).c_str());
                    unsigned eminutes = atoi(rule.parameter.substr(7, 2).c_str());
                    curfewEnd = ehours * 60 + eminutes;
                } else if (rule.parameter.length() > 0)
                    throw CustomErrors("curfew parameter string needs to be exactly 9 characters long");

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
                thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(realThis->agents->PPValues.begin(),
                                     realThis->agents->location.begin(),
                                     exposed.begin(),
                                     realThis->agents->agentStats.begin())),
                    thrust::make_zip_iterator(thrust::make_tuple(realThis->agents->PPValues.end(),
                        realThis->agents->location.end(),
                        exposed.end(),
                        realThis->agents->agentStats.end())),
                    [fraction, timestamp, variantIdx] HD(
                        thrust::tuple<typename SimulationType::PPState_t&, unsigned&, unsigned&, AgentStats&> tup) {
                        auto& state = thrust::get<0>(tup);
                        auto& agentLocation = thrust::get<1>(tup);
                        auto& exposed = thrust::get<2>(tup);
                        auto& agentStat = thrust::get<3>(tup);
                        if (state.getSusceptible(variantIdx) > 0.0f
                            && RandomGenerator::randomUnit() < fraction * state.getSusceptible(variantIdx)) {
                            state.gotInfected(variantIdx);
                            agentStat.infectedTimestamp = timestamp;
                            agentStat.infectedLocation = agentLocation;
                            agentStat.infectedCount++;
                            agentStat.worstState = state.getStateIdx();
                            agentStat.worstStateTimestamp = timestamp;
                            agentStat.variant |= 1<<variantIdx;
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
    void addTypedRule(const npi::InterventionSpec& spec, const parser::LocationTypes& data, unsigned diags) {
        GlobalCondition* cond = &globalConditions[globalConditions.size() - 1];
        std::vector<GlobalCondition*> conds = { cond };
        auto realThis = static_cast<SimulationType*>(this);
        switch (spec.kind) {
        case npi::Kind::MasksLegacy: addMasksLegacyRule(spec.name, spec.multiplier, data.home, diags); return;
        case npi::Kind::SeedVariant: addSeedVariantRule(spec.name, spec.fraction, spec.variant, diags); return;
        default: break;
        }
        TypedRule tr{ spec, cond };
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
    // Combination: closures union; curfew and testing probabilities: the active rule listed last; holiday mode,
    // quarantine of immune and lockdown of non-immune: any; quarantine level: highest; school age limit: lowest;
    // reduced movement: largest fraction.
    void applyTypedRules() {
        auto realThis = static_cast<SimulationType*>(this);
        TypedState next;
        next.quarantineLevel = appliedTyped.quarantineLevel;
        next.testingRule = appliedTyped.testingRule;
        bool anyQuarantine = false, anyTesting = false;
        int maxLevel = -1, levelRule = -1, testingRule = -1;
        for (std::size_t i = 0; i < typedRules.size(); i++) {
            const npi::InterventionSpec& s = typedRules[i].spec;
            if (!typedRules[i].condition->active) continue;
            switch (s.kind) {
            case npi::Kind::CloseLocations:
                for (int t : s.locationTypes) {
                    next.closedTypes[t] = true;
                    if (s.enforceForWorkers) next.movement.enforceWorkClosureTypes |= uint64_t(1) << t;
                }
                break;
            case npi::Kind::Curfew: next.curfewRule = static_cast<int>(i); break;
            case npi::Kind::Masks:
                for (int t : s.locationTypes) next.maskMultiplier[t] = std::min(next.maskMultiplier[t], static_cast<float>(s.multiplier));
                break;
            case npi::Kind::Teleworking: {
                float share = static_cast<float>(s.share);
                next.movement.teleworkShare = std::max(next.movement.teleworkShare, share);
                if (s.includeEssential) next.movement.teleworkEssentialShare = std::max(next.movement.teleworkEssentialShare, share);
                break;
            }
            case npi::Kind::StayHome: {
                npi::StayHomeTarget t;
                t.ageMin = s.targetAgeMin;
                t.ageMax = s.targetAgeMax;
                for (int p : s.targetPreconditions) t.preconditionMask |= uint32_t(1) << p;
                t.agentTypeMask = typedRules[i].agentTypeMask;
                for (int a : s.allowLocationTypes) t.allowedTypes |= uint64_t(1) << a;
                next.movement.stayHome[next.movement.numStayHome++] = t;
                break;
            }
            case npi::Kind::AccessCertificate:
                for (int t : s.locationTypes) {
                    uint64_t bit = uint64_t(1) << t;
                    next.movement.certificateTypes |= bit;
                    if (!s.acceptRecovered) next.movement.certificateVaccOnly |= bit;
                    if (s.includeEssential) {
                        next.movement.certificateEssentialTypes |= bit;
                        if (!s.acceptRecovered) next.movement.certificateEssentialVaccOnly |= bit;
                    }
                }
                break;
            case npi::Kind::CapacityLimit:
                for (int t : s.locationTypes) {
                    next.movement.capacityTypes |= uint64_t(1) << t;
                    next.movement.capacityShare[t] = std::min(next.movement.capacityShare[t], static_cast<float>(s.share));
                    if (s.includeEssential) {
                        next.movement.capacityEssentialToo |= uint64_t(1) << t;
                        next.movement.capacityEssentialShare[t] =
                            std::min(next.movement.capacityEssentialShare[t], static_cast<float>(s.share));
                    }
                }
                break;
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

        if (anyTypedClosure && next.closedTypes != appliedTyped.closedTypes) {
            thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
            thrust::device_vector<bool>& locationOpenState = realThis->locs->states;
            thrust::device_vector<uint8_t>& locationEssential = realThis->locs->essential;
            auto managed = typedManagedTypes;
            auto closed = next.closedTypes;
            thrust::for_each(
                thrust::make_zip_iterator(thrust::make_tuple(locTypes.begin(), locationOpenState.begin(), locationEssential.begin())),
                thrust::make_zip_iterator(thrust::make_tuple(locTypes.end(), locationOpenState.end(), locationEssential.end())),
                [managed, closed] HD(thrust::tuple<typename SimulationType::TypeOfLocation_t&, bool&, uint8_t&> tup) {
                    auto type = thrust::get<0>(tup);
                    if (thrust::get<2>(tup) == 1) return;// essential locations stay open
                    if (type <= npi::maxLocationTypeId && managed[type]) thrust::get<1>(tup) = !closed[type];
                });
        }
        if (next.curfewRule != appliedTyped.curfewRule) {
            if (next.curfewRule >= 0) {
                const npi::InterventionSpec& c = typedRules[next.curfewRule].spec;
                realThis->setCurfewOptions(true, typedRules[next.curfewRule].agentTypeMask);
                realThis->toggleCurfew(true, c.curfewFrom, c.curfewUntil);
            } else {
                const npi::InterventionSpec& c = typedRules[appliedTyped.curfewRule].spec;
                realThis->toggleCurfew(false, c.curfewFrom, c.curfewUntil);
                realThis->setCurfewOptions(false, uint64_t(1) << 6);// legacy defaults (for curfews set by control flags)
            }
        }
        if (anyTypedMasks && next.maskMultiplier != appliedTyped.maskMultiplier) {
            thrust::device_vector<float>& infectiousness = realThis->locs->infectiousness;
            thrust::device_vector<typename SimulationType::TypeOfLocation_t>& locTypes = realThis->locs->locType;
            if (!baselineCaptured) {
                baselineInfectiousness = infectiousness;
                baselineCaptured = true;
            }
            auto mult = next.maskMultiplier;
            // Recomputed from the baseline, so the infectiousness returns exactly to it when all masks rules end.
            thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(locTypes.begin(), baselineInfectiousness.begin(), infectiousness.begin())),
                thrust::make_zip_iterator(thrust::make_tuple(locTypes.end(), baselineInfectiousness.end(), infectiousness.end())),
                [mult] HD(thrust::tuple<typename SimulationType::TypeOfLocation_t&, float&, float&> tup) {
                    auto type = thrust::get<0>(tup);
                    thrust::get<2>(tup) = type <= npi::maxLocationTypeId ? thrust::get<1>(tup) * mult[type] : thrust::get<1>(tup);
                });
        }
        next.movement.anyActive = next.movement.enforceWorkClosureTypes != 0 || next.movement.teleworkShare > 0.0f
                                  || next.movement.teleworkEssentialShare > 0.0f || next.movement.certificateTypes != 0
                                  || next.movement.certificateEssentialTypes != 0 || next.movement.capacityTypes != 0
                                  || next.movement.numStayHome > 0;
        if (next.movement != appliedTyped.movement) realThis->setNpiMovement(next.movement);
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
        if (next.testingRule != appliedTyped.testingRule) {
            if (next.testingRule >= 0)
                realThis->updateTestingProbs(formatTestingProbabilities(typedRules[next.testingRule].spec.testingProbabilities));
            else
                realThis->updateTestingProbs(baselineTestingProbabilities);
        }
        appliedTyped = next;
    }

    void midnight(Timehandler simTime, unsigned timeStep, std::vector<unsigned>& stats) {
        for (GlobalCondition& c : globalConditions) { c.active = c.condition(&c, stats); }
        for (Rule& r : rules) { r.rule(&r); }
        if (!typedRules.empty()) applyTypedRules();
    }
    void step(Timehandler simTime, unsigned timeStep) {}
};
