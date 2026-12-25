#include "multiBadMatrix.h"
#include <cassert>
#include <cstdlib>
#include <cstring>

MultiBadMatrix::NextStates::NextStates(unsigned _badCount,
    thrust::pair<unsigned, float>* _bad,
    unsigned _neutralCount,
    thrust::pair<unsigned, float>* _neutral)
    : neutralCount(_neutralCount), badCount(_badCount), neutral(_neutral), bad(_bad) {}

thrust::pair<unsigned, bool> HD MultiBadMatrix::NextStates::selectNext(
    float scalingSypmtons, float icuScaling, float variantScaling, bool oddsScaleVariant) const {
    if (neutralCount == 0) {
        scalingSypmtons = 1.0f;
        variantScaling = 1.0f;
    }
    if (scalingSypmtons < 0.0f) { scalingSypmtons = 0.0f; }
    if (variantScaling < 0.0f) { variantScaling = 0.0f; }
    if (icuScaling < 0.0f) { icuScaling = 0.0f; }

    double random = RandomGenerator::randomUnit();

    // Compute unnormalized scaled bad probabilities.
    double badSumBase = 0.0;
    for (unsigned i = 0; i < badCount; ++i) {
        badSumBase += static_cast<double>(bad[i].second);
    }

    double pVar = badSumBase;
    if (oddsScaleVariant && variantScaling != 1.0f && pVar > 0.0 && pVar < 1.0) {
        double v = static_cast<double>(variantScaling);
        pVar = (v * pVar) / (1.0 - pVar + v * pVar);
    } else {
        pVar *= static_cast<double>(variantScaling);
    }
    double scaledBadTotal = pVar * static_cast<double>(scalingSypmtons);
    if (neutralCount == 0 && badCount > 0) {
        scaledBadTotal = 1.0;
    }
    if (scaledBadTotal > 1.0) {
        scaledBadTotal = 1.0;
    }

    if (badCount > 0 && scaledBadTotal > 0.0) {
        if (random < scaledBadTotal) {
            // Choose among bad outcomes.
            if (badCount == 2 && icuScaling != 1.0f && badSumBase > 0.0) {
                // Identify the higher-index bad state (I6_h vs I5_h) and scale its conditional share.
                unsigned icuIdx = (bad[1].first > bad[0].first) ? 1u : 0u;
                unsigned wardIdx = 1u - icuIdx;
                double pIcuCond = static_cast<double>(bad[icuIdx].second) / badSumBase;
                double pIcuScaled = pIcuCond * static_cast<double>(icuScaling);
                if (pIcuScaled > 1.0) pIcuScaled = 1.0;
                double u = random / scaledBadTotal;
                if (u < pIcuScaled) {
                    return thrust::make_pair(bad[icuIdx].first, true);
                }
                return thrust::make_pair(bad[wardIdx].first, true);
            }
            double target = (random / scaledBadTotal) * badSumBase;
            double cum = 0.0;
            for (unsigned i = 0; i < badCount; ++i) {
                cum += static_cast<double>(bad[i].second);
                if (target < cum || i + 1 == badCount) {
                    return thrust::make_pair(bad[i].first, true);
                }
            }
        }
    }

    // Choose among neutral outcomes with remaining probability (1.0 - scaledBadTotal).
    if (neutralCount == 0) {
        return thrust::make_pair(bad[badCount - 1].first, true);
    }
    double neutralSumBase = 0.0;
    for (unsigned i = 0; i < neutralCount; ++i) {
        neutralSumBase += static_cast<double>(neutral[i].second);
    }
    double remProb = 1.0 - scaledBadTotal;
    if (remProb <= 0.0 || neutralCount == 1) {
        return thrust::make_pair(neutral[0].first, false);
    }
    double u = (random - scaledBadTotal) / remProb;
    if (neutralSumBase <= 1e-12) {
        // Guard against saturated badSum == 1.0 where neutral[i].second == 0.0
        unsigned pick = static_cast<unsigned>(u * neutralCount);
        if (pick >= neutralCount) pick = neutralCount - 1;
        return thrust::make_pair(neutral[pick].first, false);
    }
    double target = u * neutralSumBase;
    double cum = 0.0;
    for (unsigned i = 0; i < neutralCount; ++i) {
        cum += static_cast<double>(neutral[i].second);
        if (target < cum || i + 1 == neutralCount) {
            return thrust::make_pair(neutral[i].first, false);
        }
    }
    return thrust::make_pair(neutral[neutralCount - 1].first, false);
}

void MultiBadMatrix::NextStatesInit::addBad(std::pair<unsigned, float> bad_p) { bad.push_back(bad_p); }

void MultiBadMatrix::NextStatesInit::addNeutral(std::pair<unsigned, float> newNeutral) { neutral.push_back(newNeutral); }

void MultiBadMatrix::NextStatesInit::cleanUp(unsigned ownIndex) {
    if (neutral.empty() && bad.empty()) { neutral.emplace_back(ownIndex, 1.0F); }
}

bool doubleIsZero(double value) { return (0.9999 < value) && (value < 1.0001); }

MultiBadMatrix::MultiBadMatrix(const parser::TransitionFormat& inputData) : BasicLengthAbstract(inputData.states.size()) {
    std::vector<NextStatesInit> initTransitions(inputData.states.size());

    // malloc instead of new, because this way we can use free in both CPU and GPU code
    transitions = (NextStates*)malloc(sizeof(NextStates) * inputData.states.size());

    auto getStateIndex = [&inputData](const std::string& name) {
        unsigned idx = 0;
        while (idx < inputData.states.size() && inputData.states[idx].stateName != name) { ++idx; }
        if (idx == inputData.states.size()) { throw(IOProgression::WrongStateName(name)); }
        return idx;
    };

    unsigned i = 0;
    for (const auto& s : inputData.states) {
        lengths[i] = LengthOfState{ s.avgLength, s.maxlength, s.shape };
        if (!s.deathAvgLength.empty()) {
            const auto& dMax = s.deathMaxLength.empty() ? s.maxlength : s.deathMaxLength;
            deathLengths[i] = LengthOfState{ s.deathAvgLength, dMax, s.shape };
            hasDeathLength[i] = true;
        } else {
            hasDeathLength[i] = false;
        }
        double sumChance = 0.0;
        for (const auto& t : s.progressions) {
            auto idx = getStateIndex(t.name);
            sumChance += t.chance;
            if (t.isBadProgression) {
                initTransitions[i].addBad(std::make_pair(idx, static_cast<float>(t.chance)));
            } else {
                initTransitions[i].addNeutral(std::make_pair(idx, static_cast<float>(t.chance)));
            }
        }
        initTransitions[i].cleanUp(i);
        if (!doubleIsZero(sumChance) && !s.progressions.empty()) { throw(IOProgression::BadChances(s.stateName, sumChance)); }
        thrust::pair<unsigned, float>* bads =
            (thrust::pair<unsigned, float>*)malloc(initTransitions[i].bad.size() * sizeof(thrust::pair<unsigned, float>));
        thrust::pair<unsigned, float>* neutrals =
            (thrust::pair<unsigned, float>*)malloc(initTransitions[i].neutral.size() * sizeof(thrust::pair<unsigned, float>));

        for (std::size_t j = 0; j < initTransitions[i].neutral.size(); ++j) { neutrals[j] = initTransitions[i].neutral[j]; }
        for (std::size_t j = 0; j < initTransitions[i].bad.size(); ++j) { bads[j] = initTransitions[i].bad[j]; }

        transitions[i] = NextStates(
            static_cast<unsigned>(initTransitions[i].bad.size()), bads,
            static_cast<unsigned>(initTransitions[i].neutral.size()), neutrals);
        ++i;
    }
}

MultiBadMatrix::MultiBadMatrix(const std::string& fileName)
    : MultiBadMatrix(DECODE_JSON_FILE(fileName, parser::TransitionFormat)) {}

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
MultiBadMatrix* MultiBadMatrix::upload() const {
    MultiBadMatrix* tmp = (MultiBadMatrix*)malloc(sizeof(MultiBadMatrix));
    tmp->numStates = numStates;
    cudaMalloc((void**)&tmp->lengths, numStates * sizeof(LengthOfState));
    cudaMemcpy(tmp->lengths, lengths, numStates * sizeof(LengthOfState), cudaMemcpyHostToDevice);
    cudaMalloc((void**)&tmp->deathLengths, numStates * sizeof(LengthOfState));
    cudaMemcpy(tmp->deathLengths, deathLengths, numStates * sizeof(LengthOfState), cudaMemcpyHostToDevice);
    cudaMalloc((void**)&tmp->hasDeathLength, numStates * sizeof(bool));
    cudaMemcpy(tmp->hasDeathLength, hasDeathLength, numStates * sizeof(bool), cudaMemcpyHostToDevice);
    NextStates* tmp2 = (NextStates*)malloc(numStates * sizeof(NextStates));
    memcpy(tmp2, transitions, numStates * sizeof(NextStates));
    for (unsigned i = 0; i < numStates; i++) {
        cudaMalloc((void**)&tmp2[i].neutral, transitions[i].neutralCount * sizeof(thrust::pair<unsigned, float>));
        cudaMemcpy(tmp2[i].neutral,
            transitions[i].neutral,
            transitions[i].neutralCount * sizeof(thrust::pair<unsigned, float>),
            cudaMemcpyHostToDevice);

        cudaMalloc((void**)&tmp2[i].bad, transitions[i].badCount * sizeof(thrust::pair<unsigned, float>));
        cudaMemcpy(tmp2[i].bad,
            transitions[i].bad,
            transitions[i].badCount * sizeof(thrust::pair<unsigned, float>),
            cudaMemcpyHostToDevice);
    }
    cudaMalloc((void**)&tmp->transitions, numStates * sizeof(NextStates));
    cudaMemcpy(tmp->transitions, tmp2, numStates * sizeof(NextStates), cudaMemcpyHostToDevice);
    free(tmp2);
    MultiBadMatrix* dev;
    cudaMalloc((void**)&dev, sizeof(MultiBadMatrix));
    cudaMemcpy(dev, tmp, sizeof(MultiBadMatrix), cudaMemcpyHostToDevice);
    free(tmp);
    return dev;
}
#endif

thrust::tuple<unsigned, int, bool> HD MultiBadMatrix::calculateNextState(
    unsigned currentState,
    float scalingSymptons,
    int variant,
    float icuScaling,
    float variantScaling,
    bool oddsScaleVariant) const {
    thrust::pair<unsigned, bool> ret =
        transitions[currentState].selectNext(scalingSymptons, icuScaling, variantScaling, oddsScaleVariant);
    unsigned nextState = ret.first;
    int days = lengths[nextState].calculateDays(variant);
    return thrust::make_tuple(nextState, days, ret.second);
}
