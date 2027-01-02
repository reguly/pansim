#pragma once
#include "globalStates.h"
#include <string>
#include "progressionMatrices.h"
#include "progressionMatrixFormat.h"
#include "agentMeta.h"
#include "agentsList.h"
#include <vector>
#include <map>
#include "progressionType.h"

using ProgressionMatrix = MultiBadMatrix;

class DynamicPPState {
    float infectious = 0.0f;
    float shedMultiplier = 1.0f;
    float breakthroughInfMultiplier = 1.0f;
    float ageTransmissionMultiplier = 1.0f;
    unsigned progressionID = 0;
    float susceptible[MAX_STRAINS] = {0.0f};
    char state = 0;// a number (must precede daysBeforeNextState for ctor init order)
    int8_t pendingNextState = -1;
    bool pendingIsBad = false;
    uint8_t variant = 0;
    short daysBeforeNextState = -1;

    static HD ProgressionMatrix& getTransition(unsigned progressionID_p);

    void HD updateMeta();

public:
    static std::string initTransitionMatrix(
        std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>>& inputData,
        parser::ProgressionDirectory& config,
        std::vector<float> &variantMultiplier);
    static HD unsigned getNumberOfStates();
    static std::vector<std::string> getStateNames();

    DynamicPPState();
    DynamicPPState(const std::string& name, unsigned progressionID_p);
    // whether that constructor draws a random number (the days left in the state)
    static bool isStartRandom(const std::string& name, unsigned progressionID_p);
    void HD gotInfected(uint8_t variant);
    bool HD update(float scalingSymptons,
        AgentStats& agentStats,
        BasicAgentMeta &meta,
        unsigned simTime,
        unsigned agentID,
        unsigned tracked,
        unsigned timeStep,
        float icuScaling = 1.0f,
        float deathAgentScaling = 1.0f,
        float variantScaling = 1.0f,
        float deathVariantScaling = 1.0f,
        bool oddsScaleVariant = false);
    [[nodiscard]] char HD getStateIdx() const { return state; }
    [[nodiscard]] states::WBStates HD getWBState() const;
    void HD setInfectious(float inf) { infectious = inf; }
    void HD setShedMultiplier(float multiplier) {
        shedMultiplier = multiplier;
        updateMeta();
    }
    [[nodiscard]] float HD getShedMultiplier() const { return shedMultiplier; }
    void HD setBreakthroughInfMultiplier(float multiplier) {
        breakthroughInfMultiplier = multiplier;
        updateMeta();
    }
    [[nodiscard]] float HD getBreakthroughInfMultiplier() const { return breakthroughInfMultiplier; }
    void HD setAgeTransmissionMultiplier(float multiplier) {
        ageTransmissionMultiplier = multiplier;
        updateMeta();
    }
    [[nodiscard]] float HD getAgeTransmissionMultiplier() const { return ageTransmissionMultiplier; }
    void HD reduceInfectiousness(float multiplier);
    [[nodiscard]] float HD isInfectious() const { return infectious; }
    [[nodiscard]] float HD isInfectious(uint8_t variant) const { return (variant == this->variant) ? infectious : 0.0f; }
    [[nodiscard]] float HD getSusceptible(uint8_t variant) const { return susceptible[variant]; }
    [[nodiscard]] uint8_t HD getVariant() const { return variant; }
    void HD setSusceptible(float s, uint8_t variant) { this->susceptible[variant] = s; }
    [[nodiscard]] bool HD isInfected() const;
    [[nodiscard]] char HD die(bool covid);
    [[nodiscard]] float HD getAccuracyPCR() const;
    [[nodiscard]] float HD getAccuracyAntigen() const;
};
