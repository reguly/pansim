#pragma once
#include "basicLengthAbstract.h"
#include <vector>
#include <tuple>
#include "progressionMatrixFormat.h"

class MultiBadMatrix : public BasicLengthAbstract {
public:
    class NextStates {
    public:
        unsigned neutralCount;
        unsigned badCount;
        thrust::pair<unsigned, float>* neutral;
        thrust::pair<unsigned, float>* bad;
        NextStates(unsigned _badCount,
            thrust::pair<unsigned, float>* _bad,
            unsigned _neutralCount,
            thrust::pair<unsigned, float>* _neutral);

        // scalingSymptoms scales total bad-progression probability (agent/immunity RR).
        // variantScaling scales baseline bad-progression probability linearly (default) or on the odds scale
        // when oddsScaleVariant is true (preventing saturation at high baseline probabilities such as 80+ Delta).
        // When badCount == 2 (e.g. I3/I4 -> {I5_h, I6_h}) and icuScaling != 1.0f,
        // icuScaling scales the conditional share of the higher-index bad state (I6_h)
        // among bad outcomes while preserving total hospitalization probability.
        [[nodiscard]] thrust::pair<unsigned, bool> HD selectNext(
            float scalingSypmtons,
            float icuScaling = 1.0f,
            float variantScaling = 1.0f,
            bool oddsScaleVariant = false) const;
    };

private:
    class NextStatesInit {
    public:
        // pair<index of new state, raw chance to get there>
        std::vector<std::pair<unsigned, float>> bad;
        std::vector<std::pair<unsigned, float>> neutral;

        NextStatesInit() = default;

        void addBad(std::pair<unsigned, float> bad_p);
        void addNeutral(std::pair<unsigned, float> newNeutral);
        void cleanUp(unsigned ownIndex);
    };

public:
    NextStates* transitions;

    MultiBadMatrix() = default;

    explicit MultiBadMatrix(const parser::TransitionFormat& inputData);
    explicit MultiBadMatrix(const std::string& fileName);

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    MultiBadMatrix* upload() const;
#endif

    [[nodiscard]] thrust::tuple<unsigned, int, bool> HD calculateNextState(
        unsigned currentState,
        float scalingSymptons,
        int variant,
        float icuScaling = 1.0f,
        float variantScaling = 1.0f,
        bool oddsScaleVariant = false) const;
};
