#pragma once
#include <map>
#include <array>
#include <utility>
#include <vector>
#include <string>
#include "parametersFormat.h"
#include "datatypes.h"

class BasicAgentMeta {
public:
    // Compact semantic scaling slots per strain:
    //   slot 0 = symptomatic transition (I1, state 2)
    //   slot 1 = hospitalization transition (I3/I4, states 4 & 5)
    //   slot 2 = death-given-ICU transition (I6_h, state 7)
    // All other states use the baseline age/sex/precondition multiplier (scalingAgeSex).
    static constexpr uint8_t NUM_SCALING_SLOTS = 3;

private:
    class AgeInterval {
        unsigned from;
        unsigned to;
        float symptoms;
        float transmission;
        float susceptibility;

    public:
        explicit AgeInterval(parser::Parameters::Age in);
        bool operator==(unsigned age) const { return (from <= age) && (age < to); }
        [[nodiscard]] float getSymptoms() const;
        [[nodiscard]] float getTransmission() const;
        [[nodiscard]] float getSusceptibility() const;
    };

    struct SexScaling {
        char name = 'F';
        float symptoms = 1.0f;
        float hospitalization = 1.0f;
        float icu = 1.0f;
        float death = 1.0f;
    };

    float scalingSymptoms[NUM_SCALING_SLOTS * MAX_STRAINS] = {0.0f};
    float breakthroughInfScaling[MAX_STRAINS] = {1.0f};
    float scalingAgeSex = 1.0f;
    float scalingAgeSexHosp = 1.0f;
    float scalingAgeSexIcu = 1.0f;
    float scalingAgeSexDeath = 1.0f;
    float ageSusceptibility = 1.0f;
    float ageTransmission = 1.0f;
    uint8_t age = 0;
    uint8_t preCondIdx = 0;
    bool sex = false;

    static std::array<SexScaling, 2> sexScaling;
    static std::vector<AgeInterval> ageScaling;
    static std::map<std::string, float> preConditionScaling;

public:
    static void initData(const parser::Parameters& inputData);

    BasicAgentMeta(char gender, unsigned age, std::string preCondition);
    BasicAgentMeta();

    void HD setScalingSymptoms(float scaling, uint8_t state, uint8_t strain);
    [[nodiscard]] float HD getScalingSymptoms(uint8_t strain, uint8_t state) const;

    void HD setBreakthroughInfScaling(float scaling, uint8_t strain);
    [[nodiscard]] float HD getBreakthroughInfScaling(uint8_t strain) const;

    [[nodiscard]] float HD getAgeSusceptibility() const { return ageSusceptibility; }
    [[nodiscard]] float HD getAgeTransmission() const { return ageTransmission; }
    [[nodiscard]] float HD getSexIcuScaling() const { return scalingAgeSexIcu; }

    [[nodiscard]] uint8_t HD getAge() const;
    [[nodiscard]] bool HD getSex() const;
    [[nodiscard]] uint8_t HD getPrecondIdx() const;
};
