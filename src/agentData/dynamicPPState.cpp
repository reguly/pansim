#include "dynamicPPState.h"
#include <cassert>
#include "customExceptions.h"

// static stuff
namespace detail {
    namespace DynamicPPState {
        unsigned h_numberOfStates = 0;
        char h_firstInfectedState = 0;
        char h_nonCOVIDDeadState = 0;
        char h_deadState;
        std::vector<float> h_infectious;
        std::vector<float> h_variantMultiplier;
        std::vector<float> h_accuracyPCR;
        std::vector<float> h_accuracyAntigen;
        std::vector<bool> h_susceptible;
        std::vector<bool> h_infected;
        std::vector<states::WBStates> h_WB;
        std::map<std::string, char> nameIndexMap;
        std::vector<ProgressionMatrix> h_transition;
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
        __constant__ unsigned numberOfStates = 0;
        __constant__ char firstInfectedState = 0;
        __constant__ char nonCOVIDDeadState = 0;
        __constant__ float* infectious;
        __constant__ float* variantMultiplier;
        __constant__ float* accuracyPCR;
        __constant__ float* accuracyAntigen;
        __constant__ bool* susceptible;
        __constant__ bool* infected;
        __constant__ states::WBStates* WB;
        __constant__ char deadState;
        __constant__ ProgressionMatrix** d_transition;
#endif
    }// namespace DynamicPPState
}// namespace detail

HD ProgressionMatrix& DynamicPPState::getTransition(unsigned progressionID_p) {
#ifdef __CUDA_ARCH__
    return *detail::DynamicPPState::d_transition[progressionID_p];
#else
    return detail::DynamicPPState::h_transition[progressionID_p];
#endif
}

void HD DynamicPPState::reduceInfectiousness(float multiplier) {
#ifdef __CUDA_ARCH__
    infectious = multiplier * shedMultiplier * breakthroughInfMultiplier * ageTransmissionMultiplier
        * detail::DynamicPPState::infectious[state] * detail::DynamicPPState::variantMultiplier[variant];
#else
    infectious = multiplier * shedMultiplier * breakthroughInfMultiplier * ageTransmissionMultiplier
        * detail::DynamicPPState::h_infectious[state] * detail::DynamicPPState::h_variantMultiplier[variant];
#endif
}

void HD DynamicPPState::updateMeta() {
#ifdef __CUDA_ARCH__
    infectious = shedMultiplier * breakthroughInfMultiplier * ageTransmissionMultiplier
        * detail::DynamicPPState::infectious[state] * detail::DynamicPPState::variantMultiplier[variant];
    for (int i = 0; i < MAX_STRAINS; i++)
        susceptible[i] = detail::DynamicPPState::susceptible[state];
#else
    infectious = shedMultiplier * breakthroughInfMultiplier * ageTransmissionMultiplier
        * detail::DynamicPPState::h_infectious[state] * detail::DynamicPPState::h_variantMultiplier[variant];
    for (int i = 0; i < MAX_STRAINS; i++)
        susceptible[i] = detail::DynamicPPState::h_susceptible[state];
#endif
}

std::string DynamicPPState::initTransitionMatrix(
    std::map<ProgressionType, std::pair<parser::TransitionFormat, unsigned>, std::less<>>& inputData,
    parser::ProgressionDirectory& config,
    std::vector<float> &multiplier) {
    // init global parameters that are used to be static
    detail::DynamicPPState::h_numberOfStates = config.stateInformation.stateNames.size();
    detail::DynamicPPState::h_infectious =
        decltype(detail::DynamicPPState::h_infectious)(detail::DynamicPPState::h_numberOfStates);
    detail::DynamicPPState::h_variantMultiplier = decltype(detail::DynamicPPState::h_variantMultiplier)(multiplier.size());
    detail::DynamicPPState::h_accuracyPCR =
        decltype(detail::DynamicPPState::h_accuracyPCR)(detail::DynamicPPState::h_numberOfStates);
    detail::DynamicPPState::h_accuracyAntigen =
        decltype(detail::DynamicPPState::h_accuracyAntigen)(detail::DynamicPPState::h_numberOfStates);
    detail::DynamicPPState::h_infected = decltype(detail::DynamicPPState::h_infected)(detail::DynamicPPState::h_numberOfStates);
    detail::DynamicPPState::h_WB = decltype(detail::DynamicPPState::h_WB)(detail::DynamicPPState::h_numberOfStates);
    detail::DynamicPPState::h_susceptible =
        decltype(detail::DynamicPPState::h_susceptible)(detail::DynamicPPState::h_numberOfStates, false);
    detail::DynamicPPState::nameIndexMap.clear();
    detail::DynamicPPState::h_transition.clear();
    detail::DynamicPPState::h_transition.reserve(inputData.size());

    char idx = 0;
    std::string header;
    for (const auto& e : config.stateInformation.stateNames) {
        header += e + '\t';
        detail::DynamicPPState::nameIndexMap.emplace(std::make_pair(e, idx));
        ++idx;
    }

    for (const auto& e : config.states) {
        auto idx = detail::DynamicPPState::nameIndexMap.at(e.stateName);
        detail::DynamicPPState::h_WB[idx] = states::parseWBState(e.WB);
        detail::DynamicPPState::h_infectious[idx] = e.infectious;
        detail::DynamicPPState::h_accuracyPCR[idx] = e.accuracyPCR;
        detail::DynamicPPState::h_accuracyAntigen[idx] = e.accuracyAntigen;
    }

    for (std::size_t i = 0; i < multiplier.size(); i++)
        detail::DynamicPPState::h_variantMultiplier[i] = multiplier[i];

    for (const auto& e : config.stateInformation.infectedStates) {
        auto idx = detail::DynamicPPState::nameIndexMap.at(e);
        detail::DynamicPPState::h_infected[idx] = true;
    }

    for (const auto& e : config.stateInformation.susceptibleStates) {
        auto idx = detail::DynamicPPState::nameIndexMap.at(e);
        detail::DynamicPPState::h_susceptible[idx] = true;
    }

    detail::DynamicPPState::h_firstInfectedState =
        detail::DynamicPPState::nameIndexMap.at(config.stateInformation.firstInfectedState);
    detail::DynamicPPState::h_nonCOVIDDeadState =
        detail::DynamicPPState::nameIndexMap.at(config.stateInformation.nonCOVIDDeadState);

    for (unsigned i = 0; i < inputData.size(); ++i) {
        auto it = std::find_if(inputData.begin(), inputData.end(), [i](const auto& e) { return e.second.second == i; });
        assert(it != inputData.end());
        detail::DynamicPPState::h_transition.emplace_back(it->second.first);
    }

    // Find which state is dead due to COVID
    for (unsigned i = 0; i < detail::DynamicPPState::h_numberOfStates; i++) {
        if (detail::DynamicPPState::h_WB[i] == states::WBStates::D) {
            detail::DynamicPPState::h_deadState = i;
            break;
        }
    }

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    ProgressionMatrix* tmpDevice;
    cudaMalloc((void**)&tmpDevice,
        detail::DynamicPPState::h_transition.size() * sizeof(ProgressionMatrix*));

    std::vector<ProgressionMatrix*> tmp;
    for (auto& e : detail::DynamicPPState::h_transition) { tmp.push_back(e.upload()); }
    cudaMemcpy(tmpDevice, tmp.data(), tmp.size() * sizeof(ProgressionMatrix*), cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::d_transition, &tmpDevice, sizeof(decltype(tmpDevice)));

    float* infTMP;
    cudaMalloc((void**)&infTMP, detail::DynamicPPState::h_numberOfStates * sizeof(float));
    cudaMemcpy(infTMP,
        detail::DynamicPPState::h_infectious.data(),
        detail::DynamicPPState::h_numberOfStates * sizeof(float),
        cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::infectious, &infTMP, sizeof(float*));

    float* varTMP;
    cudaMalloc((void**)&varTMP, (multiplier.size()) * sizeof(float));
    cudaMemcpy(varTMP, detail::DynamicPPState::h_variantMultiplier.data(), (multiplier.size()) * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::variantMultiplier, &varTMP, sizeof(float*));

    float* accuracyPCRTMP;
    cudaMalloc((void**)&accuracyPCRTMP, detail::DynamicPPState::h_numberOfStates * sizeof(float));
    cudaMemcpy(accuracyPCRTMP,
        detail::DynamicPPState::h_accuracyPCR.data(),
        detail::DynamicPPState::h_numberOfStates * sizeof(float),
        cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::accuracyPCR, &accuracyPCRTMP, sizeof(float*));

    float* accuracyAntigenTMP;
    cudaMalloc((void**)&accuracyAntigenTMP, detail::DynamicPPState::h_numberOfStates * sizeof(float));
    cudaMemcpy(accuracyAntigenTMP,
        detail::DynamicPPState::h_accuracyAntigen.data(),
        detail::DynamicPPState::h_numberOfStates * sizeof(float),
        cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::accuracyAntigen, &accuracyAntigenTMP, sizeof(float*));

    states::WBStates* wbTMP;
    cudaMalloc((void**)&wbTMP, detail::DynamicPPState::h_numberOfStates * sizeof(states::WBStates));
    cudaMemcpy(wbTMP,
        detail::DynamicPPState::h_WB.data(),
        detail::DynamicPPState::h_numberOfStates * sizeof(states::WBStates),
        cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::WB, &wbTMP, sizeof(states::WBStates*));

    bool* tmpSusceptible = new bool[detail::DynamicPPState::h_susceptible.size()];
    std::copy(detail::DynamicPPState::h_susceptible.begin(), detail::DynamicPPState::h_susceptible.end(), tmpSusceptible);
    bool* susTMP;
    cudaMalloc((void**)&susTMP, detail::DynamicPPState::h_numberOfStates * sizeof(bool));
    cudaMemcpy(susTMP, tmpSusceptible, detail::DynamicPPState::h_numberOfStates * sizeof(bool), cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::susceptible, &susTMP, sizeof(bool*));
    delete[] tmpSusceptible;

    bool* tmpInfected = new bool[detail::DynamicPPState::h_infected.size()];
    std::copy(detail::DynamicPPState::h_infected.begin(), detail::DynamicPPState::h_infected.end(), tmpInfected);
    bool* infectedTMP;
    cudaMalloc((void**)&infectedTMP, detail::DynamicPPState::h_infected.size() * sizeof(bool));
    cudaMemcpy(infectedTMP, tmpInfected, detail::DynamicPPState::h_infected.size() * sizeof(bool), cudaMemcpyHostToDevice);
    cudaMemcpyToSymbol(detail::DynamicPPState::infected, &infectedTMP, sizeof(bool*));
    delete[] tmpInfected;

    cudaMemcpyToSymbol(detail::DynamicPPState::numberOfStates,
        &detail::DynamicPPState::h_numberOfStates,
        sizeof(detail::DynamicPPState::h_numberOfStates));
    cudaMemcpyToSymbol(detail::DynamicPPState::firstInfectedState,
        &detail::DynamicPPState::h_firstInfectedState,
        sizeof(detail::DynamicPPState::h_firstInfectedState));
    cudaMemcpyToSymbol(detail::DynamicPPState::nonCOVIDDeadState,
        &detail::DynamicPPState::h_nonCOVIDDeadState,
        sizeof(detail::DynamicPPState::h_nonCOVIDDeadState));
    cudaMemcpyToSymbol(
        detail::DynamicPPState::deadState, &detail::DynamicPPState::h_deadState, sizeof(detail::DynamicPPState::h_deadState));
#endif
    return header;
}

HD unsigned DynamicPPState::getNumberOfStates() {
#ifdef __CUDA_ARCH__
    return detail::DynamicPPState::numberOfStates;
#else
    return detail::DynamicPPState::h_numberOfStates;
#endif
}

std::vector<std::string> DynamicPPState::getStateNames() {
    std::vector<std::string> names(detail::DynamicPPState::h_numberOfStates);
    for (const auto& e : detail::DynamicPPState::nameIndexMap) { names[e.second] = e.first; }
    return names;
}

DynamicPPState::DynamicPPState() : progressionID(0), state(0),
            daysBeforeNextState(getTransition(progressionID).calculateJustDays(state, 0)) {
    for (int i = 0; i < MAX_STRAINS; i++) susceptible[i] = 1.0f;
    updateMeta();
}

DynamicPPState::DynamicPPState(const std::string& name, unsigned progressionID_p)
    : progressionID(progressionID_p),
      state(detail::DynamicPPState::nameIndexMap.find(name)->second),
      daysBeforeNextState(getTransition(progressionID).calculateJustDays(state, 0)) {
    for (int i = 0; i < MAX_STRAINS; i++) susceptible[i] = 1.0f;
    updateMeta();
}

bool DynamicPPState::isStartRandom(const std::string& name, unsigned progressionID_p) {
    return getTransition(progressionID_p).isLengthRandom(detail::DynamicPPState::nameIndexMap.at(name));
}

void HD DynamicPPState::gotInfected(uint8_t v) {
#ifdef __CUDA_ARCH__
    state = detail::DynamicPPState::firstInfectedState;
#else
    state = detail::DynamicPPState::h_firstInfectedState;
#endif
    variant = v;
    daysBeforeNextState = -2;
    pendingNextState = -1;
    pendingIsBad = false;
    breakthroughInfMultiplier = 1.0f;
    updateMeta();
}

bool HD DynamicPPState::update(float scalingSymptoms,
    AgentStats& stats,
    BasicAgentMeta &meta,
    unsigned simTime,
    unsigned agentID,
    unsigned tracked,
    unsigned timeStep,
    float icuScaling,
    float deathAgentScaling,
    float variantScaling,
    float deathVariantScaling,
    bool oddsScaleVariant) {
    if (daysBeforeNextState == -2) {
        // First midnight after infection: draw stay d in {0..maxD-1} representing d+1 days.
        // If infected during the day (elapsed < 1 full day at first midnight), probabilistically add 1 day
        // with probability deficit = 1 - elapsedFrac so continuous E duration is unbiased for daytime transmission.
        // Midnight seeding (ExposeToMutation) has elapsed == stepsPerDay -> deficit == 0 (no extra RNG draw).
        int drawn = getTransition(progressionID).calculateJustDays(state, variant);
        const unsigned stepsPerDay = (timeStep > 0u) ? (24u * 60u / timeStep) : 144u;
        if (stats.infectedTimestamp != 0xffffffffu && simTime > stats.infectedTimestamp) {
            const unsigned elapsedSteps = simTime - stats.infectedTimestamp;
            if (elapsedSteps < stepsPerDay) {
                const double deficit = 1.0 - static_cast<double>(elapsedSteps) / static_cast<double>(stepsPerDay);
                if (RandomGenerator::randomUnit() < deficit) {
                    ++drawn;
                }
            }
        }
        if (drawn > 0) {
            daysBeforeNextState = static_cast<short>(drawn - 1);
            return false;
        }
        daysBeforeNextState = 0;
    } else if (daysBeforeNextState > 0) {
        --daysBeforeNextState;
        return false;
    }

    if (daysBeforeNextState == 0) {
        states::WBStates oldWBState = this->getWBState();
        auto oldState = state;
        bool wasInfected = this->isInfected();

        unsigned nextState = static_cast<unsigned>(state);
        int nextDays = -1;
        bool isBad = false;
        auto& trans = getTransition(progressionID);

        if (pendingNextState >= 0) {
            nextState = static_cast<unsigned>(pendingNextState);
            isBad = pendingIsBad;
            pendingNextState = -1;
            pendingIsBad = false;
            nextDays = trans.calculateJustDays(nextState, variant);
        } else {
            auto tmp = trans.calculateNextState(
                state, scalingSymptoms, variant, icuScaling, variantScaling, oddsScaleVariant);
            nextState = thrust::get<0>(tmp);
            nextDays = thrust::get<1>(tmp);
            isBad = thrust::get<2>(tmp);
        }

        state = static_cast<char>(nextState);
        // If entering a state with separate fatal vs survivor durations (e.g. I6_h),
        // pre-sample its outcome now (immunity & variant scaling are invariant while infected)
        // so fatal and survivor trajectories draw from their respective duration distributions.
        if (trans.stateHasDeathLength(nextState)) {
            auto exitPick = trans.transitions[nextState].selectNext(
                deathAgentScaling, 1.0f, deathVariantScaling, oddsScaleVariant);
            pendingNextState = static_cast<int8_t>(exitPick.first);
            pendingIsBad = exitPick.second;
            nextDays = pendingIsBad
                ? trans.calculateDeathDays(nextState, variant)
                : trans.calculateJustDays(nextState, variant);
        }

        updateMeta();
        if (state == 0) {
            float ageSusc = meta.getAgeSusceptibility();
            for (int i = 0; i < MAX_STRAINS; ++i) {
                susceptible[i] *= ageSusc;
            }
            breakthroughInfMultiplier = 1.0f;
            shedMultiplier = 1.0f;
        }
        if (stats.symptomOnsetTimestamp == 0xffffffffu && isInfected() && getWBState() != states::WBStates::W) {
            stats.symptomOnsetTimestamp = simTime;
        }
        daysBeforeNextState = static_cast<short>(nextDays);

        if (isBad) {// was a bad progression
            stats.worstState = state;
            stats.worstStateTimestamp = simTime;
            stats.worstStateEndTimestamp = simTime + (daysBeforeNextState + 1) * 60 * 24 / timeStep;
            if (agentID == tracked) {
                printf(
                    "Agent %d bad progression %d->%d WBState: %d->%d for %d "
                    "days\n",
                    agentID,
                    static_cast<int>(oldState),
                    static_cast<int>(state),
                    static_cast<int>(oldWBState),
                    static_cast<int>(this->getWBState()),
                    daysBeforeNextState + 1);
            }
        } else if (oldState != state) {
            if (agentID == tracked) {
                printf("Agent %d progression %d->%d WBState: %d->%d\n",
                    agentID,
                    static_cast<int>(oldState),
                    static_cast<int>(state),
                    static_cast<int>(oldWBState),
                    static_cast<int>(this->getWBState()));
            }
            if (wasInfected && !this->isInfected()) {
                stats.recoveredTimestamp = simTime;
                return true;// recovered
            }
        }
    }
    return false;
}

states::WBStates DynamicPPState::getWBState() const {
#ifdef __CUDA_ARCH__
    return detail::DynamicPPState::WB[state];
#else
    return detail::DynamicPPState::h_WB[state];
#endif
}

HD char DynamicPPState::die(bool covid) {
    daysBeforeNextState = -1;
    pendingNextState = -1;
    pendingIsBad = false;
#ifdef __CUDA_ARCH__
    state = covid ? detail::DynamicPPState::deadState : detail::DynamicPPState::nonCOVIDDeadState;
    updateMeta();
    return state;
#else
    state = covid ? detail::DynamicPPState::h_deadState : detail::DynamicPPState::h_nonCOVIDDeadState;
    updateMeta();
    return state;
#endif
}
bool HD DynamicPPState::isInfected() const {
#ifdef __CUDA_ARCH__
    return detail::DynamicPPState::infected[state];
#else
    return detail::DynamicPPState::h_infected[state];
#endif
}
float HD DynamicPPState::getAccuracyPCR() const {
#ifdef __CUDA_ARCH__
    return detail::DynamicPPState::accuracyPCR[state];
#else
    return detail::DynamicPPState::h_accuracyPCR[state];
#endif
}
float HD DynamicPPState::getAccuracyAntigen() const {
#ifdef __CUDA_ARCH__
    return detail::DynamicPPState::accuracyAntigen[state];
#else
    return detail::DynamicPPState::h_accuracyAntigen[state];
#endif
}
