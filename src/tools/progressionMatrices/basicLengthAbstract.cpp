#include "basicLengthAbstract.h"
#include "smallTools.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <set>
#include <utility>

namespace {

// Regularized lower incomplete gamma P(a, x) for host-side discrete-gamma calibration.
double regularizedGammaP(double a, double x) {
    if (x <= 0.0) return 0.0;
    if (x < a + 1.0) {
        // Series representation
        double ap = a;
        double sum = 1.0 / a;
        double del = sum;
        for (int n = 1; n <= 200; ++n) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (std::fabs(del) < std::fabs(sum) * 1e-13) break;
        }
        return std::min(1.0, std::max(0.0, sum * std::exp(-x + a * std::log(x) - std::lgamma(a))));
    } else {
        // Lentz continued fraction for Q(a, x) = 1 - P(a, x)
        const double fpmin = 1e-300;
        double b = x + 1.0 - a;
        double c = 1.0 / fpmin;
        double d = 1.0 / b;
        double h = d;
        for (int i = 1; i <= 200; ++i) {
            double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
            b += 2.0;
            d = an * d + b;
            if (std::fabs(d) < fpmin) d = fpmin;
            c = b + an / c;
            if (std::fabs(c) < fpmin) c = fpmin;
            d = 1.0 / d;
            double del = d * c;
            h *= del;
            if (std::fabs(del - 1.0) < 1e-13) break;
        }
        double q = std::exp(-x + a * std::log(x) - std::lgamma(a)) * h;
        return std::min(1.0, std::max(0.0, 1.0 - q));
    }
}

} // namespace

BasicLengthAbstract::LengthOfState::LengthOfState() {
    for (int v = 0; v < MAX_STRAINS; ++v) {
        avgLength[v] = -1.0f;
        maxLength[v] = -1.0f;
        shape[v] = 1.0f;
        p[v] = 1.0;
        gammaScale[v] = 1.0;
        maxDays[v] = -1;
    }
}

// Exact expectation of stay length (in {1, ..., maxD}) for truncated geometric with parameter pInput.
// E[stay] = sum_{i=0}^{maxD-1} (i+1) * (1-p)^i / sum_{i=0}^{maxD-1} (1-p)^i
double BasicLengthAbstract::LengthOfState::expectedLength(double pInput, int maxD) {
    if (maxD <= 1) return 1.0;
    if (pInput <= 0.0) return 0.5 * static_cast<double>(maxD + 1);
    if (pInput >= 1.0) return 1.0;
    const double q = 1.0 - pInput;
    double weight = 1.0;
    double sumExpected = 0.0;
    double sumChance = 0.0;
    for (int i = 0; i < maxD; ++i) {
        sumExpected += static_cast<double>(i + 1) * weight;
        sumChance += weight;
        weight *= q;
        if (weight < 1e-300) break;
    }
    return sumExpected / sumChance;
}

double BasicLengthAbstract::LengthOfState::calculateModifiedP(float avgLengthVal, int maxD) {
    if (avgLengthVal == -1.0f) return 1.0;
    const double target = static_cast<double>(avgLengthVal);
    if (target <= 1.0) return 1.0;
    if (maxD <= 0 || maxD >= 1000000) {
        return std::min(1.0, 1.0 / target);
    }
    // Truncated geometric on {1..maxD} has strictly decreasing mean from (maxD+1)/2 (p->0+) to 1.0 (p=1).
    const double maxUniformMean = 0.5 * static_cast<double>(maxD + 1);
    if (target >= maxUniformMean - 1e-9) {
        if (target > maxUniformMean + 1e-6) {
            static std::set<std::pair<int, int>> warnedPairs;
            const auto key = std::make_pair(static_cast<int>(std::llround(target * 100.0)), maxD);
            if (warnedPairs.insert(key).second) {
                std::cerr << "Warning: truncated geometric duration avgLength=" << target
                          << " exceeds maximum achievable mean (maxlength+1)/2=" << maxUniformMean
                          << " for maxlength=" << maxD
                          << "; clamping to uniform on {1.." << maxD
                          << "} (increase maxlength or set shape > 1.0).\n";
            }
        }
        return 0.0; // signal uniform on {0, ..., maxD-1}
    }
    double lo = 1e-12;
    double hi = 1.0;
    for (int iter = 0; iter < 64; ++iter) {
        double mid = 0.5 * (lo + hi);
        if (expectedLength(mid, maxD) > target) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

// Exact expectation of stay = floor(scale * Gamma(shape, 1/shape) + 0.5) truncated to {1, ..., maxD}.
// Note: scale * Gamma(shape, 1/shape) ~ Gamma(shape, rate = shape / scale).
double BasicLengthAbstract::LengthOfState::expectedDiscreteGamma(double scale, double shapeVal, int maxD) {
    if (maxD <= 1) return 1.0;
    if (scale <= 1e-9) return 1.0;
    const double rate = shapeVal / scale;
    double prevCdf = regularizedGammaP(shapeVal, 0.5 * rate);
    double sumW = 0.0;
    double sumExp = 0.0;
    const int limit = std::min(maxD, 2000);
    for (int k = 1; k <= limit; ++k) {
        double nextCdf = regularizedGammaP(shapeVal, (static_cast<double>(k) + 0.5) * rate);
        double w = nextCdf - prevCdf;
        if (w > 0.0) {
            sumW += w;
            sumExp += static_cast<double>(k) * w;
        }
        prevCdf = nextCdf;
        if (prevCdf > 1.0 - 1e-14 && k > static_cast<int>(scale)) break;
    }
    if (sumW <= 1e-15) {
        return (scale < 1.0) ? 1.0 : static_cast<double>(maxD);
    }
    return sumExp / sumW;
}

double BasicLengthAbstract::LengthOfState::calculateGammaScale(float avgLengthVal, float shapeVal, int maxD) {
    if (avgLengthVal <= 1.0f || maxD <= 1) return static_cast<double>(avgLengthVal);
    const double target = std::min(static_cast<double>(avgLengthVal), static_cast<double>(maxD) - 1e-4);
    double lo = 0.05;
    double hi = std::max(target * 2.0, 2.0);
    while (hi < static_cast<double>(maxD) * 4.0 && expectedDiscreteGamma(hi, shapeVal, maxD) < target) {
        hi *= 2.0;
    }
    for (int iter = 0; iter < 50; ++iter) {
        double mid = 0.5 * (lo + hi);
        if (expectedDiscreteGamma(mid, shapeVal, maxD) < target) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

BasicLengthAbstract::LengthOfState::LengthOfState(
    std::vector<float> avgLength_p,
    std::vector<float> maxLength_p,
    std::vector<float> shape_p) : LengthOfState() {
    if (avgLength_p.empty()) return;
    const int nFill = std::min<int>(static_cast<int>(avgLength_p.size()), MAX_STRAINS);
    for (int v = 0; v < nFill; ++v) {
        avgLength[v] = avgLength_p[v];
        float rawMax = (v < static_cast<int>(maxLength_p.size())) ? maxLength_p[v] : maxLength_p.back();
        maxLength[v] = (rawMax == -1.0f) ? std::numeric_limits<float>::max() : rawMax;
        maxDays[v] = (rawMax == -1.0f) ? 1000000 : std::max(1, static_cast<int>(std::round(rawMax)));
        float rawShape = 1.0f;
        if (!shape_p.empty()) {
            rawShape = (v < static_cast<int>(shape_p.size())) ? shape_p[v] : shape_p.back();
        }
        shape[v] = (rawShape > 0.0f) ? rawShape : 1.0f;
        if (avgLength[v] == -1.0f) {
            p[v] = 1.0;
            gammaScale[v] = 1.0;
        } else if (shape[v] > 1.001f) {
            p[v] = 1.0 / static_cast<double>(avgLength[v]);
            gammaScale[v] = calculateGammaScale(avgLength[v], shape[v], maxDays[v]);
        } else {
            p[v] = calculateModifiedP(avgLength[v], maxDays[v]);
            gammaScale[v] = static_cast<double>(avgLength[v]);
        }
    }
    for (int v = nFill; v < MAX_STRAINS; ++v) {
        avgLength[v] = avgLength[nFill - 1];
        maxLength[v] = maxLength[nFill - 1];
        maxDays[v] = maxDays[nFill - 1];
        shape[v] = shape[nFill - 1];
        p[v] = p[nFill - 1];
        gammaScale[v] = gammaScale[nFill - 1];
    }
}

// Returns k in {0, 1, ..., maxDays - 1}, corresponding to a state stay of k + 1 days.
[[nodiscard]] HD int BasicLengthAbstract::LengthOfState::calculateDays(int variant) const {
    if (variant < 0 || variant >= MAX_STRAINS) variant = 0;
    if (avgLength[variant] == -1.0f) { return -1; }
    const int maxD = maxDays[variant];
    if (maxD <= 1) return 0;

    if (shape[variant] > 1.001f) {
        const double sc = gammaScale[variant];
        const double sh = static_cast<double>(shape[variant]);
        for (int tries = 0; tries < 64; ++tries) {
            double x = sc * RandomGenerator::gammaMeanOne(sh);
            int stay = static_cast<int>(floor(x + 0.5));
            if (stay >= 1 && stay <= maxD) {
                return stay - 1;
            }
        }
        int fallback = static_cast<int>(floor(static_cast<double>(avgLength[variant]) + 0.5));
        if (fallback < 1) fallback = 1;
        if (fallback > maxD) fallback = maxD;
        return fallback - 1;
    }

    if (p[variant] <= 0.0) {
        // Uniform on {0, ..., maxD - 1}
        return static_cast<int>(RandomGenerator::randomUnsigned(static_cast<unsigned>(maxD)));
    }
    if (p[variant] >= 1.0) {
        return 0;
    }

    int days = RandomGenerator::geometric(p[variant]);
    while (days >= maxD) { days = RandomGenerator::geometric(p[variant]); }
    return days;
}

BasicLengthAbstract::BasicLengthAbstract(std::size_t n)
    : lengths(static_cast<LengthOfState*>(malloc(sizeof(LengthOfState) * n))),
      deathLengths(static_cast<LengthOfState*>(malloc(sizeof(LengthOfState) * n))),
      hasDeathLength(static_cast<bool*>(malloc(sizeof(bool) * n))),
      numStates(static_cast<unsigned>(n)) {
    for (std::size_t i = 0; i < n; ++i) {
        lengths[i] = LengthOfState();
        deathLengths[i] = LengthOfState();
        hasDeathLength[i] = false;
    }
}

HD int BasicLengthAbstract::calculateJustDays(unsigned state, int variant) const {
    return lengths[state].calculateDays(variant);
}

HD int BasicLengthAbstract::calculateDeathDays(unsigned state, int variant) const {
    if (hasDeathLength != nullptr && hasDeathLength[state]) {
        return deathLengths[state].calculateDays(variant);
    }
    return lengths[state].calculateDays(variant);
}
