#include <cassert>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "agentMeta.h"
#include "basicLengthAbstract.h"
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
    checkNear(adultM.getSexIcuScaling() / childF.getSexIcuScaling(), 1.35, 1e-3, "Male/Female ICU scaling ratio is 1.35");

    // Verify independent slots 0..7 x variants 0..6 (regression check for MAX(6, state) bug)
    for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
        for (uint8_t s = 0; s < BasicAgentMeta::NUM_SCALING_SLOTS; ++s) {
            float val = 0.1f + 0.01f * static_cast<float>(v * 10 + s);
            childF.setScalingSymptoms(val, s, v);
        }
    }
    bool allDistinct = true;
    for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
        for (uint8_t s = 0; s < BasicAgentMeta::NUM_SCALING_SLOTS; ++s) {
            float val = 0.1f + 0.01f * static_cast<float>(v * 10 + s);
            float base = 1.0f;
            if (s == 4 || s == 5) base = 0.869565f;
            else if (s == 7) base = 0.947867f;
            float got = childF.getScalingSymptoms(v, s);
            if (std::fabs(got - base * val) > 1e-4f) {
                allDistinct = false;
            }
        }
    }
    check(allDistinct, "BasicAgentMeta stores independent scalingSymptoms for all 8 states x 7 variants");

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

    const int expectedBandLo[] = {0, 5, 15, 30, 60, 70, 80};
    const int expectedBandHi[] = {4, 14, 29, 59, 69, 79, 200};

    bool allMatched = true;
    for (unsigned age = 0; age <= 95; ++age) {
        int bandIdx = -1;
        for (int b = 0; b < 7; ++b) {
            if (static_cast<int>(age) >= expectedBandLo[b] && static_cast<int>(age) <= expectedBandHi[b]) {
                bandIdx = b + 1;
                break;
            }
        }
        for (int c = 0; c <= 4; ++c) {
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
    MultiBadMatrix mat(repoRoot + "/inputConfigFiles/progressions_grounded/transition_illness0_5.json");
    struct CheckSpec { unsigned state; int variant; double expectedMean; int maxD; bool checkInteriorMode; std::string label; };
    std::vector<CheckSpec> specs = {
        {1, 0, 3.0, 10, false, "E WT (avg=3.0, shape=2.5)"},
        {1, 3, 2.0, 8,  false, "E BA.1 (avg=2.0, shape=2.5)"},
        {2, 0, 2.0, 10, false, "I1 WT (avg=2.0, shape=2.5)"},
        {2, 3, 1.6, 8,  false, "I1 BA.1 (avg=1.6, shape=2.5)"},
        {6, 0, 13.5, 60, false, "I5_h 60-69 WT (avg=13.5, max=60)"},
        {6, 3, 9.0, 60,  false, "I5_h 60-69 BA.1 (avg=9.0, max=60)"},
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
    MultiBadMatrix mat80(repoRoot + "/inputConfigFiles/progressions_grounded/transition_illness0_7.json");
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
}

void testImmunityModel() {
    ImmunityConfig cfg;
    cfg.numVariants = 7;
    cfg.exponentialWaning = true;
    cfg.floorInf = 0.0f;
    cfg.floorSympt = 0.0f;
    cfg.floorHosp = 0.40f;
    cfg.sameStrainProtection = 0.95f;
    cfg.sameStrainWaning = 0.015f;
    // Grounded 2-dose (indices 2, 3) & prior inf (0, 1)
    cfg.protInf[0] = 0.85f; cfg.protInf[1] = 0.45f;
    cfg.protInfWaning[0] = 0.008f; cfg.protInfWaning[1] = 0.018f;
    cfg.protInf[2] = 0.80f; cfg.protInf[3] = 0.40f;
    cfg.protInfWaning[2] = 0.015f; cfg.protInfWaning[3] = 0.060f;
    cfg.protSympt[2] = 0.85f; cfg.protSympt[3] = 0.65f;
    cfg.protSymptWaning[2] = 0.015f; cfg.protSymptWaning[3] = 0.056f;
    cfg.protHosp[2] = 0.92f; cfg.protHosp[3] = 0.80f;
    cfg.protHospWaning[2] = 0.010f; cfg.protHospWaning[3] = 0.015f;
    cfg.protTrans[2] = 0.45f; cfg.protTrans[3] = 0.20f;
    cfg.protTransWaning[2] = 0.025f; cfg.protTransWaning[3] = 0.055f;
    cfg.protDeathHosp[2] = 0.50f; cfg.protDeathHosp[3] = 0.50f;

    // 1. Exponential waning + conditional progression identity + hospital floor
    auto out0 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 1, 0, 4, 45, 0); // 2-dose vs BA.1 at 4 wk
    double veInf4 = 1.0 - out0.susceptibility;
    double veSympt4 = 1.0 - out0.susceptibility * out0.symptGivenInfMult;
    double veHosp4 = 1.0 - out0.susceptibility * out0.symptGivenInfMult * out0.hospGivenSymptMult;
    checkNear(veInf4, 0.40 * std::exp(-0.060 * 4.0), 1e-4, "2-dose vs BA.1 VE_inf at 4 wk matches exponential");
    checkNear(veSympt4, 0.65 * std::exp(-0.056 * 4.0), 1e-4, "2-dose vs BA.1 VE_sympt at 4 wk matches exponential");
    checkNear(veHosp4, 0.40 + 0.40 * std::exp(-0.015 * 4.0), 1e-4, "2-dose vs BA.1 VE_hosp at 4 wk matches exponential+floor");
    checkNear(1.0 - out0.breakthroughInfMult, 0.20 * std::exp(-0.055 * 4.0), 1e-4, "Breakthrough VEI matches exponential");
    check(out0.deathGivenHospMult < 0.60f && out0.deathGivenHospMult > 0.45f, "Death-given-hosp protection (~0.50 RRR) active");

    // 2. Asymptotic floor at 200 weeks (never negative!)
    auto out200 = immunity::evaluateForVariant(cfg, 3, 0u, 0, 1, 0, 200, 45, 0);
    double veHosp200 = 1.0 - out200.susceptibility * out200.symptGivenInfMult * out200.hospGivenSymptMult;
    check(out200.susceptibility <= 1.0f && out200.susceptibility > 0.99f, "Infection VE approaches 0 (never negative) at 200 wk");
    checkNear(veHosp200, 0.40, 0.03, "Hospitalization VE plateaus at floor=0.40 at 200 wk");

    // 3. Linear mode never goes negative at 200 weeks
    ImmunityConfig linCfg = cfg;
    linCfg.exponentialWaning = false;
    auto outLin200 = immunity::evaluateForVariant(linCfg, 3, 0u, 0, 1, 0, 200, 45, 0);
    double veHospLin200 = 1.0 - outLin200.susceptibility * outLin200.symptGivenInfMult * outLin200.hospGivenSymptMult;
    checkNear(outLin200.susceptibility, 1.0, 1e-5, "Linear waning clamps susceptibility at 1.0 (no negative VE)");
    checkNear(veHospLin200, 0.40, 1e-4, "Linear waning clamps hospitalization VE at floor=0.40");

    // 4. Graded cross-protection matrix + waning same-strain protection
    cfg.useCrossProtectionMatrix = true;
    for (int r = 0; r < MAX_STRAINS; ++r)
        for (int c = 0; c < MAX_STRAINS; ++c)
            cfg.crossProtection[r * MAX_STRAINS + c] = (r == c) ? 1.0f : 0.0f;
    cfg.crossProtection[3 * MAX_STRAINS + 4] = 0.94f; // BA.1 -> BA.2
    cfg.crossProtection[3 * MAX_STRAINS + 5] = 0.80f; // BA.1 -> BA.5
    cfg.crossProtection[3 * MAX_STRAINS + 6] = 0.25f; // BA.1 -> XBB

    auto same0 = immunity::evaluateForVariant(cfg, 3, 1u << 3, 1, 0, 0, 0, 40, 0);
    auto same52 = immunity::evaluateForVariant(cfg, 3, 1u << 3, 1, 0, 52, 0, 40, 0);
    auto ba1ToBa2 = immunity::evaluateForVariant(cfg, 4, 1u << 3, 1, 0, 4, 0, 40, 0);
    auto ba1ToBa5 = immunity::evaluateForVariant(cfg, 5, 1u << 3, 1, 0, 4, 0, 40, 0);
    auto ba1ToXbb = immunity::evaluateForVariant(cfg, 6, 1u << 3, 1, 0, 4, 0, 40, 0);
    checkNear(1.0 - same0.susceptibility, 0.95, 1e-4, "Exact same-strain protection starts at 0.95");
    checkNear(1.0 - same52.susceptibility, 0.95 * std::exp(-0.015 * 52.0), 1e-3, "Same-strain protection wanes over 52 wk");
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
