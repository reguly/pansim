#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "calendar.h"
#include "customExceptions.h"
#include "datatypes.h"
#include "hospitalStaysFormat.h"

// Hospital stays for causes other than COVID: chances of admission, lengths and deaths by kind of stay (0 short, 1 long), sex and age.
// Plain data, copied into the device lambdas.
struct HospitalStays {
    static constexpr unsigned MAX_KINDS = 2;
    static constexpr unsigned MAX_AGES = 24;
    static constexpr unsigned MAX_PRECOND = 8;

    unsigned kinds = 0;
    unsigned ages = 0;
    unsigned preConds = 0;
    unsigned ageFrom[MAX_AGES] = {};
    unsigned locationType[MAX_KINDS] = {};
    float admission[MAX_KINDS][2][MAX_AGES] = {};// per person and day; second index: 0 women, 1 men
    float meanStay[MAX_KINDS][2][MAX_AGES] = {}; // days, at least 1
    float death[MAX_KINDS][2][MAX_AGES] = {};    // at the end of the stay
    float preCondFactor[MAX_PRECOND] = {};

    HD unsigned ageGroup(unsigned age) const {
        unsigned g = 0;
        while (g + 1 < ages && age >= ageFrom[g + 1]) g++;
        return g;
    }
    HD double admissionChance(unsigned kind, bool man, unsigned g, unsigned preCond) const {
        return static_cast<double>(admission[kind][man][g]) * (preCond < preConds ? preCondFactor[preCond] : 1.0f);
    }
    // Share of these people who are in hospital for this kind of stay when admissions and discharges balance; factor scales the admissions.
    HD double prevalence(unsigned kind, bool man, unsigned g, unsigned preCond, double factor) const {
        double all = 0.0;
        for (unsigned k = 0; k < kinds; k++) all += factor * admissionChance(k, man, g, preCond) * meanStay[k][man][g];
        return factor * admissionChance(kind, man, g, preCond) * meanStay[kind][man][g] / (1.0 + all);
    }

    // Reads and checks the file. Stops with a message that names what is wrong.
    static HospitalStays fromFormat(const parser::HospitalStays& f, const std::string& file, std::vector<double>& factorByDay, const calendar::Run& run) {
        const std::string where = "--otherDiseaseRates file '" + file + "': ";
        HospitalStays t;
        if (f.ageFrom.empty() || f.ageFrom.size() > MAX_AGES || f.ageFrom[0] != 0) throw CustomErrors(where + "ageFrom needs 1 to 24 ages, the first one 0");
        for (std::size_t i = 1; i < f.ageFrom.size(); i++)
            if (f.ageFrom[i] <= f.ageFrom[i - 1]) throw CustomErrors(where + "ageFrom must increase");
        if (f.kinds.empty() || f.kinds.size() > MAX_KINDS) throw CustomErrors(where + "one or two kinds of stay are possible");
        if (f.preCondFactors.size() > MAX_PRECOND) throw CustomErrors(where + "at most 8 preCondFactors are possible");
        if (f.referencePopulation <= 0) throw CustomErrors(where + "referencePopulation must be positive");
        t.kinds = f.kinds.size();
        t.ages = f.ageFrom.size();
        t.preConds = f.preCondFactors.size();
        for (unsigned g = 0; g < t.ages; g++) t.ageFrom[g] = f.ageFrom[g];
        for (unsigned c = 0; c < t.preConds; c++) {
            if (!(f.preCondFactors[c] >= 0.0)) throw CustomErrors(where + "preCondFactors must not be negative");
            t.preCondFactor[c] = f.preCondFactors[c];
        }
        for (unsigned k = 0; k < t.kinds; k++) {
            const auto& kind = f.kinds[k];
            t.locationType[k] = kind.locationType;
            for (int man = 0; man < 2; man++) {
                const auto& p = man ? kind.admissionsPerDay.M : kind.admissionsPerDay.F;
                const auto& m = man ? kind.meanStayDays.M : kind.meanStayDays.F;
                const auto& d = man ? kind.deathAtEnd.M : kind.deathAtEnd.F;
                if (p.size() != t.ages || m.size() != t.ages || d.size() != t.ages)
                    throw CustomErrors(where + "kind '" + kind.name + "' needs one value per age for admissionsPerDay, meanStayDays and deathAtEnd, for M and F");
                for (unsigned g = 0; g < t.ages; g++) {
                    if (!(p[g] >= 0.0 && p[g] <= 1.0) || !(d[g] >= 0.0 && d[g] <= 1.0)) throw CustomErrors(where + "chances of kind '" + kind.name + "' must be between 0 and 1");
                    if (!(m[g] >= 1.0)) throw CustomErrors(where + "meanStayDays of kind '" + kind.name + "' must be at least 1");
                    t.admission[k][man][g] = p[g];
                    t.meanStay[k][man][g] = m[g];
                    t.death[k][man][g] = d[g];
                }
            }
        }
        factorByDay.clear();
        int last = -1;
        std::size_t dated = 0;
        for (const auto& d : f.dateFactors) dated += !d.from.empty();
        if (dated > 0) {
            if (dated != f.dateFactors.size() || std::any_of(f.dateFactors.begin(), f.dateFactors.end(), [](const auto& d) { return d.fromDay != -1; }))
                throw CustomErrors(where + "dateFactors have either a date for every factor (from) or a day of the run (fromDay)");
            run.need(where + "dateFactors");
            long previous = std::numeric_limits<long>::min();
            for (const auto& d : f.dateFactors) {
                const long date = calendar::parse(d.from, where + "dateFactors, from");
                if (date <= previous || d.factor < 0.0) throw CustomErrors(where + "dateFactors need increasing dates and factors that are not negative");
                previous = date;
                const long day = run.day(date);
                if (day <= 0) factorByDay.assign(1, d.factor);// already in force when the run starts
                else if (day < static_cast<long>(run.days)) {
                    factorByDay.resize(day, factorByDay.empty() ? 1.0 : factorByDay.back());
                    factorByDay.push_back(d.factor);
                }
            }
        } else for (const auto& d : f.dateFactors) {
            if (d.fromDay <= last || d.factor < 0.0) throw CustomErrors(where + "dateFactors need increasing fromDay and factors that are not negative");
            factorByDay.resize(d.fromDay, factorByDay.empty() ? 1.0 : factorByDay.back());
            factorByDay.push_back(d.factor);
            last = d.fromDay;
        }
        if (factorByDay.empty()) factorByDay.push_back(1.0);
        return t;
    }
};
