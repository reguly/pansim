#include <cassert>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "agentMeta.h"
#include "agentStats.h"
#include "basicLengthAbstract.h"
#include "dynamicPPState.h"
#include "immunityModel.h"
#include "multiBadMatrix.h"
#include "parametersFormat.h"
#include "progressionConfigFormat.h"
#include "progressionType.h"
#include "randomGenerator.h"

namespace {

int g_failed = 0;

void check(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << "\n";
        ++g_failed;
    } else {
        std::cout << "[PASS] " << msg << "\n";
    }
}

void checkNear(double actual, double expected, double tol, const std::string& msg) {
    if (std::fabs(actual - expected) > tol) {
        std::cerr << "[FAIL] " << msg << " (actual=" << actual << ", expected=" << expected
                  << ", tol=" << tol << ")\n";
        ++g_failed;
    } else {
        std::cout << "[PASS] " << msg << " (actual=" << actual << ", expected=" << expected << ")\n";
    }
}

void testAgentMetaSlotsAndScaling(const std::string& repoRoot) {
    auto params = DECODE_JSON_FILE(repoRoot + "/inputConfigFiles/parameters_grounded.json", parser::Parameters);
    BasicAgentMeta::initData(params);

    BasicAgentMeta childF('F', 7, "0");
    BasicAgentMeta adultM('M', 45, "1");

    checkNear(childF.getAgeSusceptibility(), 0.5, 1e-5, "Child (age 7) susceptibility is 0.50");
    checkNear(adultM.getAgeSusceptibility(), 1.0, 1e-5, "Adult (age 45) susceptibility is 1.00");
    checkNear(adultM.getSexIcuScaling() / childF.getSexIcuScaling(), 1.21, 1e-3, "Male/Female ICU scaling ratio is 1.21");

    // Verify compact memory footprint (BasicAgentMeta + AgentStats + DynamicPPState <= 308 B, smaller than main!)
    const std::size_t perAgentBytes = sizeof(BasicAgentMeta) + sizeof(AgentStats) + sizeof(DynamicPPState);
    check(perAgentBytes <= 308, "Per-agent state footprint (" + std::to_string(perAgentBytes) + " B) <= main (308 B)");

    // Verify independent semantic slots {2: I1, 4/5: hosp, 7: death} x variants 0..6
    // (regression check for MAX(6, state) bug)
    const uint8_t semanticStates[] = {2, 4, 7};
    for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
        for (uint8_t s : semanticStates) {
            float val = 0.1f + 0.01f * static_cast<float>(v * 10 + s);
            childF.setScalingSymptoms(val, s, v);
        }
    }
    bool allDistinct = true;
    for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
        for (uint8_t s : semanticStates) {
            float val = 0.1f + 0.01f * static_cast<float>(v * 10 + s);
            float base = 1.0f;
            if (s == 4) base = 0.892857f;
            else if (s == 7) base = 0.952381f;
            float got = childF.getScalingSymptoms(v, s);
            if (std::fabs(got - base * val) > 1e-4f) {
                allDistinct = false;
            }
        }
        // State 5 (I4) shares hospitalization slot with state 4 (I3)
        if (std::fabs(childF.getScalingSymptoms(v, 5) - childF.getScalingSymptoms(v, 4)) > 1e-6f) {
            allDistinct = false;
        }
        // Non-semantic states return baseline scalingAgeSex (1.0 for healthy childF)
        if (std::fabs(childF.getScalingSymptoms(v, 0) - 1.0f) > 1e-6f) {
            allDistinct = false;
        }
    }
    check(allDistinct, "BasicAgentMeta stores independent scalingSymptoms for semantic states {2, 4/5, 7} x 7 variants");

    adultM.setBreakthroughInfScaling(0.65f, 3);
    checkNear(adultM.getBreakthroughInfScaling(3), 0.65, 1e-5, "BasicAgentMeta stores per-variant breakthroughInfScaling");
    checkNear(adultM.getBreakthroughInfScaling(2), 1.0, 1e-5, "Other variants keep default breakthroughInfScaling=1.0");
}

void testProgressionTypeBoundaries(const std::string& repoRoot) {
    auto dir = DECODE_JSON_FILE(
        repoRoot + "/inputConfigFiles/progressions_grounded/transition_config.json",
        parser::ProgressionDirectory);
    std::map<ProgressionType, std::string, std::less<>> table;
    for (const auto& entry : dir.transitionMatrices) {
        table.emplace(ProgressionType(entry), entry.fileName);
    }

    const int expectedBandLo[] = {0, 5, 15, 30, 40, 50, 60, 70, 80};
    const int expectedBandHi[] = {4, 14, 29, 39, 49, 59, 69, 79, 200};

    bool allMatched = true;
    for (unsigned age = 0; age <= 95; ++age) {
        int bandIdx = -1;
        for (int b = 0; b < NUM_AGE_BANDS; ++b) {
            if (static_cast<int>(age) >= expectedBandLo[b] && static_cast<int>(age) <= expectedBandHi[b]) {
                bandIdx = b + 1;
                break;
            }
        }
        // the band of --variantHospAgeScaling must be the band of the matrices
        if (static_cast<int>(ageBandOf(age)) + 1 != bandIdx) {
            std::cerr << "  ageBandOf(" << age << ") = " << ageBandOf(age) << ", matrices use band " << bandIdx << "\n";
            allMatched = false;
        }
        for (int c = 0; c <= 5; ++c) {
            std::string pre = std::to_string(c);
            auto it = table.find(std::make_pair(age, pre));
            std::string expectedFile = "transition_illness" + pre + "_" + std::to_string(bandIdx) + ".json";
            if (it == table.end() || it->second != expectedFile) {
                std::cerr << "  Mismatch at age=" << age << " preCond=" << pre
                          << " got=" << (it == table.end() ? "<END>" : it->second)
                          << " expected=" << expectedFile << "\n";
                allMatched = false;
            }
        }
    }
    check(allMatched, "ProgressionType resolves all ages 0..95 x preCond 0..4 including boundary ages");
}

void testGammaAndDurationDistributions(const std::string& repoRoot) {
    RandomGenerator::init(16, 424242ULL);

    // 1. RandomGenerator::gammaMeanOne moments
    for (double shape : {0.3, 1.0, 2.5}) {
        const int N = 80000;
        double sum = 0.0;
        double sum2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double x = RandomGenerator::gammaMeanOne(shape);
            sum += x;
            sum2 += x * x;
        }
        double mean = sum / N;
        double var = sum2 / N - mean * mean;
        checkNear(mean, 1.0, 0.04, "gammaMeanOne(shape=" + std::to_string(shape) + ") mean ~ 1.0");
        checkNear(var, 1.0 / shape, 0.15 / shape + 0.05, "gammaMeanOne(shape=" + std::to_string(shape) + ") var ~ 1/shape");
    }

    // 2. Truncated geometric calibration for R (avg=21, max=42 previously failed to ~15.4d)
    {
        BasicLengthAbstract::LengthOfState rGeom({21.0f}, {42.0f}, {1.0f});
        const int N = 40000;
        double sum = 0.0;
        int maxSeen = 0;
        for (int i = 0; i < N; ++i) {
            int d = rGeom.calculateDays(0);
            int stay = d + 1;
            sum += stay;
            if (stay > maxSeen) maxSeen = stay;
        }
        checkNear(sum / N, 21.0, 0.25, "Truncated geometric R(avg=21, max=42) achieves exact mean ~ 21.0");
        check(maxSeen <= 42, "Truncated geometric R(avg=21, max=42) never exceeds maxLength=42");
    }

    // 3. Discrete truncated gamma calibration on grounded progression file (age 60-69 healthy)
    MultiBadMatrix mat(repoRoot + "/inputConfigFiles/progressions_grounded/transition_illness0_7.json");
    struct CheckSpec { unsigned state; int variant; double expectedMean; int maxD; bool checkInteriorMode; std::string label; };
    std::vector<CheckSpec> specs = {
        {1, 0, 3.0, 10, false, "E WT (avg=3.0, shape=2.5)"},
        {1, 3, 2.0, 8,  false, "E BA.1 (avg=2.0, shape=2.5)"},
        {2, 0, 2.0, 10, false, "I1 WT (avg=2.0, shape=2.5)"},
        {2, 3, 1.6, 8,  false, "I1 BA.1 (avg=1.6, shape=2.5)"},
        {6, 0, 12.6, 60, false, "I5_h 60-69 WT (avg=12.6, max=60)"},
        {6, 3, 6.72, 60, false, "I5_h 60-69 BA.1 (avg=6.72, max=60)"},
        {7, 0, 11.0, 60, false, "I6_h survivor WT (avg=11.0, max=60)"},
        {7, 3, 5.5, 60,  false, "I6_h survivor BA.1 (avg=5.5, max=60)"},
        {9, 0, 21.0, 60, true,  "R (avg=21.0, max=60, shape=2.0)"},
    };
    for (const auto& sp : specs) {
        const int N = 30000;
        double sum = 0.0;
        int maxSeen = 0;
        std::vector<int> hist(sp.maxD + 2, 0);
        for (int i = 0; i < N; ++i) {
            int stay = mat.calculateJustDays(sp.state, sp.variant) + 1;
            sum += stay;
            if (stay > maxSeen) maxSeen = stay;
            if (stay >= 0 && stay < static_cast<int>(hist.size())) hist[stay]++;
        }
        checkNear(sum / N, sp.expectedMean, 0.20, "Grounded duration " + sp.label);
        check(maxSeen <= sp.maxD, "Grounded duration max bound " + sp.label);
        if (sp.checkInteriorMode) {
            int modeDay = 1;
            for (int d = 2; d <= sp.maxD; ++d) {
                if (hist[d] > hist[modeDay]) modeDay = d;
            }
            check(modeDay > 3, "Discrete gamma has interior mode (modeDay=" + std::to_string(modeDay) + ") for " + sp.label);
        }
    }
    // Also verify I6_h fatal duration (80+ has 7.5d WT, 5.25d BA.1)
    MultiBadMatrix mat80(repoRoot + "/inputConfigFiles/progressions_grounded/transition_illness0_9.json");
    check(mat80.stateHasDeathLength(7), "I6_h in grounded matrix has separate fatal duration");
    {
        const int N = 30000;
        double sumWT = 0.0, sumBA1 = 0.0;
        for (int i = 0; i < N; ++i) {
            sumWT += mat80.calculateDeathDays(7, 0) + 1;
            sumBA1 += mat80.calculateDeathDays(7, 3) + 1;
        }
        checkNear(sumWT / N, 7.5, 0.2, "I6_h 80+ fatal duration WT ~ 7.5d");
        checkNear(sumBA1 / N, 5.25, 0.2, "I6_h 80+ fatal duration BA.1 ~ 5.25d");
    }
}

void testMultiBadMatrixSelectNext() {
    RandomGenerator::init(16, 1337ULL);

    // 1. Orthogonal icuScaling: preserves total hospitalization while scaling P(I6_h | hosp)
    thrust::pair<unsigned, float> bads[2] = {{6, 0.14f}, {7, 0.06f}}; // total hosp = 0.20, P(ICU|hosp) = 0.30
    thrust::pair<unsigned, float> neutrals[1] = {{9, 0.80f}};
    MultiBadMatrix::NextStates ns(2, bads, 1, neutrals);

    const int N = 100000;
    int cWard = 0, cIcu = 0, cRec = 0;
    for (int i = 0; i < N; ++i) {
        auto r = ns.selectNext(1.5f, 0.3f); // expected total hosp = 0.30, P(ICU|hosp) = 0.09
        if (r.first == 6) ++cWard;
        else if (r.first == 7) ++cIcu;
        else if (r.first == 9) ++cRec;
    }
    double pHosp = static_cast<double>(cWard + cIcu) / N;
    double pIcuGivenHosp = static_cast<double>(cIcu) / (cWard + cIcu);
    checkNear(pHosp, 0.30, 0.01, "selectNext total hospitalization scales cleanly by 1.5x");
    checkNear(pIcuGivenHosp, 0.09, 0.008, "selectNext icuScaling=0.3 scales P(ICU|hosp) orthogonally");

    // 2. Proportional normalization when totalBad * scaling > 1.0 (no I6_h starvation)
    int cWardSat = 0, cIcuSat = 0;
    for (int i = 0; i < N; ++i) {
        auto r = ns.selectNext(10.0f, 1.0f);
        if (r.first == 6) ++cWardSat;
        else if (r.first == 7) ++cIcuSat;
    }
    check(cWardSat + cIcuSat == N, "selectNext caps total bad probability at 1.0");
    checkNear(static_cast<double>(cIcuSat) / N, 0.30, 0.01, "selectNext preserves bad edge ratios under saturation");

    // 3. Zero-NaN guard when badSum == 1.0 and neutralCount > 0 with scaling < 1.0
    thrust::pair<unsigned, float> satBad[1] = {{10, 1.0f}};
    thrust::pair<unsigned, float> zeroNeut[1] = {{8, 0.0f}};
    MultiBadMatrix::NextStates nsSat(1, satBad, 1, zeroNeut);
    int cBad = 0, cNeut = 0;
    for (int i = 0; i < 20000; ++i) {
        auto r = nsSat.selectNext(0.5f, 1.0f);
        if (r.first == 10) ++cBad;
        else if (r.first == 8) ++cNeut;
    }
    checkNear(static_cast<double>(cBad) / 20000.0, 0.5, 0.02, "selectNext handles badSum==1.0 & scaling<1 without NaN");
    check(cBad + cNeut == 20000, "selectNext routes remaining mass to neutral state cleanly");

    // 4. Odds-scale variant severity prevents saturation at high baseline probability (80+ Delta)
    // Baseline 80+ healthy P(hosp|sympt) = 0.3792; Delta OR = 2.5 -> odds-scale 0.6043 (vs linear 0.948)
    thrust::pair<unsigned, float> bad80[2] = {{6, 0.1437f}, {7, 0.2355f}}; // sum = 0.3792
    thrust::pair<unsigned, float> neut80[1] = {{9, 0.6208f}};
    MultiBadMatrix::NextStates ns80(2, bad80, 1, neut80);
    int cHospOdds = 0, cHospOddsVacc = 0;
    for (int i = 0; i < N; ++i) {
        auto r1 = ns80.selectNext(1.0f, 1.0f, 2.5f, true);
        if (r1.second) ++cHospOdds;
        // Immunity RR = 0.5 applies linearly on top of odds-scaled variant probability -> 0.5 * 0.6043 = 0.3022
        auto r2 = ns80.selectNext(0.5f, 1.0f, 2.5f, true);
        if (r2.second) ++cHospOddsVacc;
    }
    const double expOdds = (2.5 * 0.3792) / (1.0 - 0.3792 + 2.5 * 0.3792);
    checkNear(static_cast<double>(cHospOdds) / N, expOdds, 0.01, "selectNext odds-scale Delta 2.5 on 80+ avoids saturation (~0.604)");
    checkNear(static_cast<double>(cHospOddsVacc) / N, 0.5 * expOdds, 0.01, "selectNext keeps immunity RR linear on top of odds-scaled variant");
}

void testImmunityModel() {
    ImmunityConfig cfg;
    cfg.numVariants = 7;
    cfg.exponentialWaning = true;
    cfg.floorInf = 0.0f;
    cfg.floorSympt = 0.0f;
    cfg.floorHosp = 0.0f;
    cfg.sameStrainProtection = 0.95f;
    cfg.sameStrainWaning = 0.015f;
    // Calibrated grounded slots: priorInf(0,1), 2d(2,3), 3d(4,5), hyb2d(6,7), hyb3d(8,9)
    const float pInf[10]  = {0.90f, 0.85f, 0.80f, 0.40f, 0.88f, 0.65f, 0.92f, 0.80f, 0.94f, 0.83f};
    const float wInf[10]  = {0.0035f, 0.023f, 0.015f, 0.060f, 0.010f, 0.045f, 0.0035f, 0.014f, 0.0035f, 0.0145f};
    const float pSym[10]  = {0.92f, 0.85f, 0.85f, 0.65f, 0.92f, 0.68f, 0.94f, 0.82f, 0.95f, 0.85f};
    const float wSym[10]  = {0.0035f, 0.023f, 0.015f, 0.056f, 0.010f, 0.045f, 0.0035f, 0.014f, 0.0035f, 0.0145f};
    const float pHosp[10] = {0.93f, 0.88f, 0.92f, 0.75f, 0.96f, 0.90f, 0.975f, 0.97f, 0.98f, 0.975f};
    const float wHosp[10] = {0.002f, 0.003f, 0.010f, 0.020f, 0.008f, 0.012f, 0.001f, 0.001f, 0.001f, 0.001f};
    const float pTr[10]   = {0.45f, 0.20f, 0.45f, 0.20f, 0.50f, 0.20f, 0.55f, 0.40f, 0.55f, 0.40f};
    const float wTr[10]   = {0.015f, 0.030f, 0.025f, 0.055f, 0.020f, 0.045f, 0.015f, 0.025f, 0.015f, 0.025f};
    const float pDH[10]   = {0.0f, 0.0f, 0.50f, 0.15f, 0.54f, 0.30f, 0.50f, 0.15f, 0.54f, 0.30f};
    for (int i = 0; i < 10; ++i) {
        cfg.protInf[i] = pInf[i]; cfg.protInfWaning[i] = wInf[i];
        cfg.protSympt[i] = pSym[i]; cfg.protSymptWaning[i] = wSym[i];
        cfg.protHosp[i] = pHosp[i]; cfg.protHospWaning[i] = wHosp[i];
        cfg.protTrans[i] = pTr[i]; cfg.protTransWaning[i] = wTr[i];
        cfg.protDeathHosp[i] = pDH[i];
    }

    // 1. Exponential waning + conditional progression identity + HUN-VE 2 Omicron death VE anchors
    auto out0 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 1, 0, 4, 45, 0); // 2-dose vs BA.1 at 4 wk
    double veInf4 = 1.0 - out0.susceptibility;
    double veSympt4 = 1.0 - out0.susceptibility * out0.symptGivenInfMult;
    double veHosp4 = 1.0 - out0.susceptibility * out0.symptGivenInfMult * out0.hospGivenSymptMult;
    checkNear(veInf4, 0.40 * std::exp(-0.060 * 4.0), 1e-4, "2-dose vs BA.1 VE_inf at 4 wk matches exponential");
    checkNear(veSympt4, 0.65 * std::exp(-0.056 * 4.0), 1e-4, "2-dose vs BA.1 VE_sympt at 4 wk matches exponential");
    checkNear(veHosp4, 0.75 * std::exp(-0.020 * 4.0), 1e-4, "2-dose vs BA.1 VE_hosp at 4 wk matches exponential");
    checkNear(1.0 - out0.breakthroughInfMult, 0.20 * std::exp(-0.055 * 4.0), 1e-4, "Breakthrough VEI matches exponential");

    // HUN-VE 2 anchors: 2-dose primary series at 39 wk (~9 mo) ~40% VE_death; booster at 14 wk ~82% VE_death
    auto out2d39 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 1, 0, 39, 45, 0);
    double veDeath2d39 = 1.0 - out2d39.susceptibility * out2d39.symptGivenInfMult * out2d39.hospGivenSymptMult * out2d39.deathGivenHospMult;
    checkNear(veDeath2d39, 0.39, 0.04, "HUN-VE 2: 2-dose vs BA.1 VE_death at 39 wk matches ~40% (no 0.52 floor!)");
    auto out3d14 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 2, 0, 14, 45, 0);
    double veDeath3d14 = 1.0 - out3d14.susceptibility * out3d14.symptGivenInfMult * out3d14.hospGivenSymptMult * out3d14.deathGivenHospMult;
    checkNear(veDeath3d14, 0.82, 0.04, "HUN-VE 2: 3-dose booster vs BA.1 VE_death at 14 wk matches ~82%");

    // 2. Asymptotic behavior at 400 weeks (never negative, no hidden permanent death floor!)
    auto out400 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 1, 0, 400, 45, 0);
    double veDeath400 = 1.0 - out400.susceptibility * out400.symptGivenInfMult * out400.hospGivenSymptMult * out400.deathGivenHospMult;
    check(out400.susceptibility <= 1.0f && out400.susceptibility > 0.99f, "Infection VE approaches 0 (never negative) at 400 wk");
    check(veDeath400 < 0.02, "No undocumented permanent death floor when floorHosp=0 (VE_death at 400 wk < 0.02)");

    // 3. Explicit hospital floor still works when configured, and linear mode clamps without negative VE
    ImmunityConfig linCfg = cfg;
    linCfg.exponentialWaning = false;
    linCfg.floorHosp = 0.40f;
    auto outLin200 = immunity::evaluateForVariant(linCfg, 3, 0u, 0, 1, 0, 200, 45, 0);
    double veHospLin200 = 1.0 - outLin200.susceptibility * outLin200.symptGivenInfMult * outLin200.hospGivenSymptMult;
    checkNear(outLin200.susceptibility, 1.0, 1e-5, "Linear waning clamps susceptibility at 1.0 (no negative VE)");
    checkNear(veHospLin200, 0.40, 1e-4, "Linear waning respects configured floorHosp=0.40");
    // Linear half-dose (< 4 wk) halves the full waned value (ve0 - w*weeks)/2, matching main
    auto outLinHalf = immunity::evaluateForVariant(linCfg, 0, 0u, 0, 1, 0, 2, 45, 0);
    checkNear(1.0 - outLinHalf.susceptibility, 0.5 * (0.80 - 0.015 * 2.0), 1e-5,
              "Linear half-dose matches main's (ve0 - w*weeks)/2");

    // 4. Prior infection & hybrid waning anchors (Carazo, Forecasting Team, Bobrovitz) + non-crossing same-strain!
    cfg.useCrossProtectionMatrix = true;
    for (int r = 0; r < MAX_STRAINS; ++r)
        for (int c = 0; c < MAX_STRAINS; ++c)
            cfg.crossProtection[r * MAX_STRAINS + c] = (r == c) ? 1.0f : 0.0f;
    cfg.crossProtection[3 * MAX_STRAINS + 4] = 1.00f; // BA.1 -> BA.2 weight
    cfg.crossProtection[4 * MAX_STRAINS + 3] = 0.70f; // BA.2 -> BA.1 weight
    cfg.crossProtection[3 * MAX_STRAINS + 5] = 0.65f; // BA.1 -> BA.5 weight
    cfg.crossProtection[3 * MAX_STRAINS + 6] = 0.10f; // BA.1 -> XBB weight

    // Pre-Omicron -> Omicron (match=0): Carazo ~65% at 3 mo, FT 36.1% at 40 wk, Bobrovitz 24.7% at 12 mo
    auto piDiff13 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 0, 13, 0, 40, 0);
    auto piDiff40 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 0, 40, 0, 40, 0);
    auto piDiff52 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 0, 52, 0, 40, 0);
    checkNear(1.0 - piDiff13.susceptibility, 0.630, 0.03, "Prior inf vs Omicron at 3 mo (~63%, Carazo/Bobrovitz)");
    checkNear(1.0 - piDiff40.susceptibility, 0.339, 0.03, "Prior inf vs Omicron at 40 wk (~34%, Forecasting Team 36.1%)");
    checkNear(1.0 - piDiff52.susceptibility, 0.257, 0.03, "Prior inf vs Omicron at 12 mo (~26%, Bobrovitz 24.7%)");

    // Hybrid 2-dose & 3-dose vs Omicron: Bobrovitz 41.8% (12 mo) / 46.5% (6 mo) and monotone (3d >= 2d)
    auto hyb2_52 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 1, 52, 52, 40, 0);
    auto hyb3_26 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 2, 26, 26, 40, 0);
    auto hyb3_52 = immunity::evaluateForVariant(cfg, 3, 1u << 0, 1, 2, 52, 52, 40, 0);
    checkNear(1.0 - hyb2_52.susceptibility, 0.386, 0.04, "Hybrid 2-dose vs Omicron at 12 mo (~39%, Bobrovitz 41.8%)");
    checkNear(1.0 - hyb3_26.susceptibility, 0.569, 0.04, "Hybrid 3-dose vs Omicron at 6 mo (inside Bobrovitz 95% CI 36-57%)");
    check((1.0 - hyb3_52.susceptibility) >= (1.0 - hyb2_52.susceptibility), "Hybrid 3-dose stays >= hybrid 2-dose at 52 wk");

    // Same-strain NEVER drops below similar-strain at any week (fixes comment #8 crossing bug!)
    bool sameNeverCrosses = true;
    for (unsigned wk : {0u, 4u, 8u, 16u, 24u, 40u, 52u}) {
        auto samePi = immunity::evaluateForVariant(cfg, 3, 1u << 3, 1, 0, wk, 0, 40, 0);
        auto simPi  = immunity::evaluateForVariant(cfg, 4, 1u << 3, 1, 0, wk, 0, 40, 0); // BA.1->BA.2 weight=1.0
        if ((1.0 - samePi.susceptibility) + 1e-6 < (1.0 - simPi.susceptibility)) sameNeverCrosses = false;
        auto sameHyb = immunity::evaluateForVariant(cfg, 3, 1u << 3, 1, 1, wk, wk, 40, 0);
        auto simHyb  = immunity::evaluateForVariant(cfg, 4, 1u << 3, 1, 1, wk, wk, 40, 0);
        if ((1.0 - sameHyb.susceptibility) + 1e-6 < (1.0 - simHyb.susceptibility)) sameNeverCrosses = false;
    }
    check(sameNeverCrosses, "Exact same-strain protection never falls below similar-strain protection (weeks 0..52)");

    auto same0 = immunity::evaluateForVariant(cfg, 3, 1u << 3, 1, 0, 0, 0, 40, 0);
    auto ba1ToBa2 = immunity::evaluateForVariant(cfg, 4, 1u << 3, 1, 0, 10, 0, 40, 0);
    auto ba1ToBa5 = immunity::evaluateForVariant(cfg, 5, 1u << 3, 1, 0, 10, 0, 40, 0);
    auto ba1ToXbb = immunity::evaluateForVariant(cfg, 6, 1u << 3, 1, 0, 10, 0, 40, 0);
    checkNear(1.0 - same0.susceptibility, 0.95, 1e-4, "Exact same-strain protection starts at 0.95");
    check((1.0 - ba1ToBa2.susceptibility) > (1.0 - ba1ToBa5.susceptibility) &&
          (1.0 - ba1ToBa5.susceptibility) > (1.0 - ba1ToXbb.susceptibility),
          "Graded cross-protection strictly orders BA.1->BA.2 > BA.1->BA.5 > BA.1->XBB");

    // 5. Hybrid immunity recognizes vaccine class 0 even when prior infection was Omicron (class 1)
    ImmunityConfig hybCfg;
    hybCfg.numVariants = 7;
    hybCfg.useCrossProtectionMatrix = false;
    auto hybVsWt = immunity::evaluateForVariant(hybCfg, 0, 1u << 3, 1, 1, 4, 4, 40, 0);
    check((1.0 - hybVsWt.susceptibility) > 0.85, "Hybrid (vacc + prior BA.1) retains high class-0 protection vs WT");

    // 6. Product-specific VE and 65+ multiplier
    cfg.numProducts = 2;
    cfg.productCumShares[0] = 0.7f; cfg.productCumShares[1] = 1.0f;
    cfg.productRelVE[0] = 1.0f; cfg.productRelVE[1] = 0.70f;
    cfg.veAge65Multiplier = 0.85f;
    auto pMrnaYoung = immunity::evaluateForVariant(cfg, 0, 0u, 0, 1, 0, 4, 40, 0);
    auto pInactYoung = immunity::evaluateForVariant(cfg, 0, 0u, 0, 1, 0, 4, 40, 1);
    auto pMrnaOld = immunity::evaluateForVariant(cfg, 0, 0u, 0, 1, 0, 4, 70, 0);
    check((1.0 - pInactYoung.susceptibility) < (1.0 - pMrnaYoung.susceptibility), "Inactivated vaccine product has lower VE than mRNA");
    check((1.0 - pMrnaOld.susceptibility) < (1.0 - pMrnaYoung.susceptibility), "Age 65+ VE multiplier lowers initial VE");

    // 7. Round 2 P8/P9: variant- & dose-specific VEI via variantTransScaling (wk5 above Madewell time-average, wk12 on target)
    ImmunityConfig veiCfg = cfg;
    veiCfg.numProducts = 1;
    veiCfg.veAge65Multiplier = 1.0f;
    veiCfg.protTrans[2] = 0.88f; veiCfg.protTrans[3] = 0.25f;
    veiCfg.protTrans[4] = 0.88f; veiCfg.protTrans[5] = 0.38f;
    veiCfg.protTransWaning[2] = 0.010f; veiCfg.protTransWaning[3] = 0.035f;
    veiCfg.protTransWaning[4] = 0.010f; veiCfg.protTransWaning[5] = 0.035f;
    veiCfg.crossProtection[0 * MAX_STRAINS + 0] = 1.0f;
    veiCfg.crossProtection[0 * MAX_STRAINS + 1] = 0.95f;
    veiCfg.crossProtection[0 * MAX_STRAINS + 2] = 0.85f;
    veiCfg.variantTransScaling[2] = 0.35f; // Delta
    auto veiAlpha12 = immunity::evaluateForVariant(veiCfg, 1, 0u, 0, 1, 0, 12, 40, 0);
    auto veiDelta12 = immunity::evaluateForVariant(veiCfg, 2, 0u, 0, 1, 0, 12, 40, 0);
    auto veiBa1_12  = immunity::evaluateForVariant(veiCfg, 3, 0u, 0, 1, 0, 12, 40, 0);
    auto veiBa1_3   = immunity::evaluateForVariant(veiCfg, 3, 0u, 0, 2, 0, 2, 40, 0);
    checkNear(1.0 - veiAlpha12.breakthroughInfMult, 0.741, 0.02, "Round 2 P8: Alpha 2-dose VEI at wk12 ~ 0.74 (Madewell 0.75)");
    checkNear(1.0 - veiDelta12.breakthroughInfMult, 0.230, 0.02, "Round 2 P8: Delta 2-dose VEI at wk12 ~ 0.23 (Madewell 0.22)");
    checkNear(1.0 - veiBa1_12.breakthroughInfMult,  0.164, 0.02, "Round 2 P9: BA.1 2-dose VEI at wk12 ~ 0.16 (Madewell 0.18)");
    checkNear(1.0 - veiBa1_3.breakthroughInfMult,   0.354, 0.02, "Round 2 P9: BA.1 3-dose booster VEI at wk2 ~ 0.35 (Puhach/P9 0.2-0.5)");
}

} // namespace

int main(int argc, char** argv) {
    std::string repoRoot = (argc > 1) ? std::string(argv[1]) : ".";
    testAgentMetaSlotsAndScaling(repoRoot);
    testProgressionTypeBoundaries(repoRoot);
    testGammaAndDurationDistributions(repoRoot);
    testMultiBadMatrixSelectNext();
    testImmunityModel();

    if (g_failed == 0) {
        std::cout << "\nALL DISEASE UNIT TESTS PASSED.\n";
        return 0;
    }
    std::cerr << "\n" << g_failed << " DISEASE UNIT TEST(S) FAILED.\n";
    return 1;
}
