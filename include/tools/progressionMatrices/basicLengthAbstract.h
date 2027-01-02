#pragma once
#include "randomGenerator.h"
#include <vector>

class BasicLengthAbstract {
public:
    class LengthOfState {
        float avgLength[MAX_STRAINS];
        float maxLength[MAX_STRAINS];
        float shape[MAX_STRAINS];
        double p[MAX_STRAINS];
        double gammaScale[MAX_STRAINS];
        int maxDays[MAX_STRAINS];

        [[nodiscard]] static double expectedLength(double pInput, int maxD);
        [[nodiscard]] static double calculateModifiedP(float avgLength, int maxD);
        [[nodiscard]] static double expectedDiscreteGamma(double scale, double shapeVal, int maxD);
        [[nodiscard]] static double calculateGammaScale(float avgLength, float shapeVal, int maxD);

    public:
        LengthOfState();
        LengthOfState(std::vector<float> avgLength_p,
            std::vector<float> maxLength_p,
            std::vector<float> shape_p = {});
        [[nodiscard]] HD int calculateDays(int variant) const;
        [[nodiscard]] bool isRandom() const { return avgLength[0] != -1.0f && maxDays[0] > 1; }
        [[nodiscard]] HD float getAvgLength(int variant) const { return avgLength[variant]; }
        [[nodiscard]] HD float getShape(int variant) const { return shape[variant]; }
        [[nodiscard]] HD double getParamP(int variant) const { return p[variant]; }
        [[nodiscard]] HD double getGammaScale(int variant) const { return gammaScale[variant]; }
        [[nodiscard]] HD int getMaxDays(int variant) const { return maxDays[variant]; }
    };

protected:
    BasicLengthAbstract(std::size_t n);

public:
    LengthOfState* lengths;
    LengthOfState* deathLengths;
    bool* hasDeathLength;
    unsigned numStates;

    [[nodiscard]] HD int calculateJustDays(unsigned state, int variant) const;
    // whether calculateJustDays(state, 0) draws a random number
    [[nodiscard]] bool isLengthRandom(unsigned state) const { return lengths[state].isRandom(); }
    [[nodiscard]] HD bool stateHasDeathLength(unsigned state) const { return hasDeathLength != nullptr && hasDeathLength[state]; }
    [[nodiscard]] HD int calculateDeathDays(unsigned state, int variant) const;
};
