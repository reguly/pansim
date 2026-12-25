#pragma once
#include "datatypes.h"
#include <cmath>
#include <cstdint>

struct ImmunityConfig {
    static constexpr int MAX_PRODUCTS = 8;

    // 5 tiers: 0=priorInf, 1=2dose, 2=3dose, 3=inf+2dose, 4=inf+3dose
    // Within each tier t: 2*t = similar antigenic match, 2*t + 1 = different antigenic match.
    float protInf[10] = {0.85f, 0.50f, 0.77f, 0.40f, 0.85f, 0.63f, 0.90f, 0.65f, 0.92f, 0.70f};
    float protInfWaning[10] = {0.003f, 0.006f, 0.01f, 0.02f, 0.005f, 0.02f, 0.002f, 0.004f, 0.002f, 0.004f};
    float protSympt[10] = {0.90f, 0.55f, 0.80f, 0.60f, 0.95f, 0.69f, 0.92f, 0.70f, 0.94f, 0.77f};
    float protSymptWaning[10] = {0.003f, 0.006f, 0.01f, 0.02f, 0.005f, 0.02f, 0.002f, 0.004f, 0.002f, 0.004f};
    float protHosp[10] = {0.92f, 0.85f, 0.95f, 0.90f, 0.97f, 0.92f, 0.974f, 0.93f, 0.98f, 0.97f};
    float protHospWaning[10] = {0.0021f, 0.006f, 0.006f, 0.006f, 0.003f, 0.003f, 0.0014f, 0.003f, 0.0014f, 0.003f};
    float protTrans[10] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float protTransWaning[10] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float protDeathHosp[10] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    float floorInf = 0.0f;
    float floorSympt = 0.0f;
    float floorHosp = 0.0f;
    float sameStrainProtection = 0.95f;
    float sameStrainWaning = -1.0f; // < 0 uses the tier's similar infection waning rate
    float veAge65Multiplier = 1.0f;
    bool exponentialWaning = false;
    bool useCrossProtectionMatrix = false;

    int variantSimilarity[MAX_STRAINS] = {0, 0, 0, 1, 1, 1, 1};
    float variantSimilarMultiplier[MAX_STRAINS] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float variantTransScaling[MAX_STRAINS] = {1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f};
    float crossProtection[MAX_STRAINS * MAX_STRAINS] = {0.0f};

    int numProducts = 1;
    float productCumShares[MAX_PRODUCTS] = {1.0f};
    float productRelVE[MAX_PRODUCTS] = {1.0f};
    unsigned numVariants = 1;
};

struct ImmunityOutcome {
    float susceptibility = 1.0f;
    float symptGivenInfMult = 1.0f;
    float hospGivenSymptMult = 1.0f;
    float deathGivenHospMult = 1.0f;
    float breakthroughInfMult = 1.0f;
};

namespace immunity {

inline HD float clampVE(float v) {
    if (v < 0.0f) return 0.0f;
    if (v > 0.999f) return 0.999f;
    return v;
}

inline HD float evalWanedVE(float ve0, float rate, float floorVal, unsigned weeks, bool exponentialMode) {
    ve0 = clampVE(ve0);
    float fl = floorVal;
    if (fl < 0.0f) fl = 0.0f;
    if (fl > ve0) fl = ve0;
    float ve;
    if (exponentialMode) {
        ve = fl + (ve0 - fl) * expf(-rate * static_cast<float>(weeks));
    } else {
        ve = ve0 - rate * static_cast<float>(weeks);
        if (ve < fl) ve = fl;
    }
    return clampVE(ve);
}

inline HD float lerpF(float diffVal, float simVal, float match) {
    return diffVal + (simVal - diffVal) * match;
}

inline HD ImmunityOutcome evaluateForVariant(const ImmunityConfig& cfg,
    int targetVariant,
    unsigned priorTypeMask,
    uint8_t infectedCount,
    uint8_t immunizationCount,
    unsigned weeksSinceInf,
    unsigned weeksSinceImm,
    uint8_t age,
    uint8_t vaccineProduct) {
    ImmunityOutcome out;

    const bool hasInf = infectedCount > 0;
    const bool hasVacc = immunizationCount > 0;
    if (!hasInf && !hasVacc) {
        return out;
    }
    // No vaccine protection in the first 7 days after 1st dose
    if (!hasInf && immunizationCount == 1 && weeksSinceImm == 0) {
        return out;
    }

    int tier = 0;
    unsigned weeks = 0;
    bool halfDose = false;
    bool isCase1 = false;
    bool isCase2 = false;
    bool isCase3 = false;

    if (hasInf && (!hasVacc || (immunizationCount == 1 && weeksSinceImm < 4))) {
        isCase1 = true;
        tier = 0;
        weeks = weeksSinceInf;
    } else if (!hasInf && hasVacc) {
        isCase2 = true;
        weeks = weeksSinceImm;
        if (immunizationCount == 1) {
            tier = 1;
            halfDose = (weeksSinceImm < 4);
        } else {
            tier = 2;
        }
    } else {
        isCase3 = true;
        weeks = weeksSinceInf < weeksSinceImm ? weeksSinceInf : weeksSinceImm;
        tier = (immunizationCount == 1) ? 3 : 4;
    }

    const bool exactSameStrain = hasInf && ((priorTypeMask & (1u << targetVariant)) != 0u);
    float match = 0.0f;

    if (cfg.useCrossProtectionMatrix) {
        if (isCase1) {
            for (unsigned j = 0; j < cfg.numVariants; ++j) {
                if (priorTypeMask & (1u << j)) {
                    float m = cfg.crossProtection[j * MAX_STRAINS + targetVariant];
                    if (m > match) match = m;
                }
            }
        } else if (isCase2) {
            match = cfg.crossProtection[0 * MAX_STRAINS + targetVariant];
        } else {
            match = cfg.crossProtection[0 * MAX_STRAINS + targetVariant];
            for (unsigned j = 0; j < cfg.numVariants; ++j) {
                if (priorTypeMask & (1u << j)) {
                    float m = cfg.crossProtection[j * MAX_STRAINS + targetVariant];
                    if (m > match) match = m;
                }
            }
        }
        if (match < 0.0f) match = 0.0f;
        if (match > 1.0f) match = 1.0f;
    } else {
        bool similar = false;
        if (isCase1) {
            for (unsigned j = 0; j < cfg.numVariants; ++j) {
                if ((priorTypeMask & (1u << j)) && cfg.variantSimilarity[targetVariant] == cfg.variantSimilarity[j]) {
                    similar = true;
                    break;
                }
            }
        } else if (isCase2) {
            similar = (cfg.variantSimilarity[targetVariant] == 0);
        } else {
            // Hybrid: recognize BOTH vaccine class 0 and prior infection antigenic class
            similar = (cfg.variantSimilarity[targetVariant] == 0);
            for (unsigned j = 0; j < cfg.numVariants && !similar; ++j) {
                if ((priorTypeMask & (1u << j)) && cfg.variantSimilarity[targetVariant] == cfg.variantSimilarity[j]) {
                    similar = true;
                }
            }
        }
        if (similar) {
            if (!exactSameStrain && !halfDose && cfg.variantSimilarMultiplier[targetVariant] > 0.0f) {
                match = 1.0f - cfg.variantSimilarMultiplier[targetVariant];
                if (match < 0.0f) match = 0.0f;
                if (match > 1.0f) match = 1.0f;
            } else {
                match = 1.0f;
            }
        } else {
            match = 0.0f;
        }
    }

    const int idxSim = 2 * tier;
    const int idxDiff = 2 * tier + 1;

    float ve0Inf = lerpF(cfg.protInf[idxDiff], cfg.protInf[idxSim], match);
    float wInf = lerpF(cfg.protInfWaning[idxDiff], cfg.protInfWaning[idxSim], match);

    float ve0Sympt = lerpF(cfg.protSympt[idxDiff], cfg.protSympt[idxSim], match);
    float wSympt = lerpF(cfg.protSymptWaning[idxDiff], cfg.protSymptWaning[idxSim], match);

    float ve0Hosp = lerpF(cfg.protHosp[idxDiff], cfg.protHosp[idxSim], match);
    float wHosp = lerpF(cfg.protHospWaning[idxDiff], cfg.protHospWaning[idxSim], match);

    float ve0Trans = lerpF(cfg.protTrans[idxDiff], cfg.protTrans[idxSim], match);
    if (targetVariant >= 0 && targetVariant < MAX_STRAINS) {
        ve0Trans *= cfg.variantTransScaling[targetVariant];
    }
    float wTrans = lerpF(cfg.protTransWaning[idxDiff], cfg.protTransWaning[idxSim], match);

    float ve0DeathHosp = lerpF(cfg.protDeathHosp[idxDiff], cfg.protDeathHosp[idxSim], match);

    // Optional vaccine-product relative VE scaling (applied to vaccine-only immunity; partially restored by booster)
    float scaleMult = 1.0f;
    if (isCase2 && cfg.numProducts > 1 && vaccineProduct < static_cast<uint8_t>(cfg.numProducts)) {
        float prodRel = cfg.productRelVE[vaccineProduct];
        if (immunizationCount > 1) {
            prodRel = 0.5f + 0.5f * prodRel;
        }
        scaleMult *= prodRel;
    }
    if (age >= 65 && cfg.veAge65Multiplier != 1.0f) {
        scaleMult *= cfg.veAge65Multiplier;
    }

    ve0Inf *= scaleMult;
    ve0Sympt *= scaleMult;
    ve0Hosp *= scaleMult;
    ve0Trans *= scaleMult;
    ve0DeathHosp *= scaleMult;

    float flInf = cfg.floorInf * scaleMult;
    float flSympt = cfg.floorSympt * scaleMult;
    float flHosp = cfg.floorHosp * scaleMult;

    float vsInf = evalWanedVE(ve0Inf, wInf, flInf, weeks, cfg.exponentialWaning);
    if (exactSameStrain && (isCase1 || isCase3)) {
        // Keep the stronger of the exact same-strain curve and the matched tier curve
        // so homologous protection never falls below heterologous/similar protection.
        float wSame = (cfg.sameStrainWaning >= 0.0f) ? cfg.sameStrainWaning : cfg.protInfWaning[idxSim];
        float vsInfSame = evalWanedVE(cfg.sameStrainProtection * scaleMult, wSame, flInf, weeks, cfg.exponentialWaning);
        if (vsInfSame > vsInf) {
            vsInf = vsInfSame;
        }
    }
    float vsSympt = evalWanedVE(ve0Sympt, wSympt, flSympt, weeks, cfg.exponentialWaning);
    float vsHosp = evalWanedVE(ve0Hosp, wHosp, flHosp, weeks, cfg.exponentialWaning);
    float vsTrans = evalWanedVE(ve0Trans, wTrans, 0.0f, weeks, cfg.exponentialWaning);
    float vsDeathHosp = evalWanedVE(ve0DeathHosp, wHosp, 0.0f, weeks, cfg.exponentialWaning);

    // Partial 1st-dose protection (< 4 weeks) halves the waned VE (matches main's linear-mode
    // (ve0 - w*weeks)/2 and is identical in exponential mode).
    if (halfDose) {
        vsInf *= 0.5f;
        vsSympt *= 0.5f;
        vsHosp *= 0.5f;
        vsTrans *= 0.5f;
        vsDeathHosp *= 0.5f;
    }

    // Ensure logical hierarchy VE_hosp >= VE_sympt >= VE_inf so conditional progression multipliers stay in (0, 1].
    if (vsSympt < vsInf) vsSympt = vsInf;
    if (vsHosp < vsSympt) vsHosp = vsSympt;

    out.susceptibility = 1.0f - vsInf;
    out.symptGivenInfMult = (1.0f - vsSympt) / (1.0f - vsInf);
    out.hospGivenSymptMult = (1.0f - vsHosp) / (1.0f - vsSympt);
    out.deathGivenHospMult = 1.0f - vsDeathHosp;
    out.breakthroughInfMult = 1.0f - vsTrans;
    return out;
}

} // namespace immunity
