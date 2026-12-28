#include "immunization.h"

#include "simulation.h"
#include "calendar.h"
#include <cctype>
#include <fstream>
#include "configTypes.h"

namespace {

void parseDailyOrWeeklyRate(const std::string& input, unsigned& dailyRate, std::vector<float>& weeklyRates) {
    char* endptr = nullptr;
    dailyRate = strtoul(input.c_str(), &endptr, 10) / 7;
    if (endptr != input.c_str() + input.length()) {
        weeklyRates = readWeeklyRatesFile(input);
    }
}

template<class Simulation>
void parseBoosterScheduleConfig(
    const std::string& input,
    unsigned boosterRounds,
    unsigned& dailyBoosters,
    std::vector<std::vector<float>>& boosterPerWeek,
    std::vector<std::vector<float>>& boosterAgePercent) {
    char* endptr = nullptr;
    dailyBoosters = strtoul(input.c_str(), &endptr, 10) / 7;
    if (endptr == input.c_str() + input.length()) {
        return;
    }
    readBoosterScheduleFile(input, boosterRounds, boosterPerWeek, boosterAgePercent);
}

// First days given as days of the run or as dates, all in the same way
std::vector<long> parseStarts(const std::string& text, const calendar::Run& run, const std::string& option) {
    std::vector<long> out;
    bool dates = false;
    for (std::size_t i = 1; i < text.size(); i++) dates = dates || (text[i] == '-' && std::isdigit(static_cast<unsigned char>(text[i - 1])));
    if (!dates) {
        for (int day : splitStringInt(text, ',')) out.push_back(day);
        if (out.empty() && !text.empty()) throw CustomErrors(option + ": expected days of the run or dates YYYY-MM-DD, got '" + text + "'");
        return out;
    }
    run.need(option);
    for (const std::string& part : calendar::split(text, ',')) out.push_back(run.day(calendar::parse(part, option)));
    return out;
}

void requireNotBefore(long day, bool anyDoses, const calendar::Run& run, const std::string& option) {
    if (day < 0 && anyDoses) {
        throw CustomErrors(option + " " + calendar::text(run.start + day) + " is before the run starts on " + calendar::text(run.start)
            + ". PanSim cannot give doses before the start; start the run earlier or vaccinate from its first day");
    }
}

void validateVaccinationOrder(const std::vector<int>& vaccinationOrder) {
    if (vaccinationOrder.size() != numberOfCategories) {
        throw CustomErrors("immunizationOrder mush have exactly " + std::to_string(numberOfCategories) + " values");
    }
    for (int i = 0; i < numberOfCategories; i++) {
        if (vaccinationOrder[i] > numberOfCategories) {
            throw CustomErrors("immunizationOrder values have to be  less or equal to " + std::to_string(numberOfCategories));
        }
    }
}

} // namespace

template<class Simulation>
void Immunization<Simulation>::initializeArgs(const cxxopts::ParseResult& result) {
    const calendar::Run& run = sim->run;
    const std::string dosesFile = result["immunizationsPerWeek"].as<std::string>();
    const std::string boostersFile = result["boostersPerWeek"].as<std::string>();

    if (calendar::trim(result["immunizationStart"].as<std::string>()).find_first_not_of("0123456789-") != std::string::npos) {
        throw CustomErrors("--immunizationStart: expected a day of the run or a date YYYY-MM-DD, got '" + result["immunizationStart"].as<std::string>() + "'");
    }
    const auto start = parseStarts(result["immunizationStart"].as<std::string>(), run, "--immunizationStart");
    if (start.size() != 1 || (!run.dated && start[0] < 0)) throw CustomErrors("--immunizationStart needs one day or one date");
    if (weeklyFileHasDates(dosesFile)) {
        std::ifstream t(dosesFile);
        std::string line;
        while (std::getline(t, line) && (line.empty() || line[0] == '#' || line == "\r")) {}
        const std::string what = "--immunizationsPerWeek file '" + dosesFile + "'";
        DatedWeeks weeks = parseDatedWeeks(line, what);
        run.need(what);
        if (result.count("immunizationStart") != 0 && start[0] != run.day(weeks.first)) {
            throw CustomErrors("--immunizationStart does not fit the first week (" + calendar::text(weeks.first) + ") of the " + what + "; leave it out");
        }
        startAfterDay = weeksFromStart(weeks, run, what);
        vaccPerWeek = weeks.perWeek;
    } else {
        parseDailyOrWeeklyRate(dosesFile, dailyDoses, vaccPerWeek);
        requireNotBefore(start[0], !vaccPerWeek.empty() || dailyDoses > 0, run, "--immunizationStart");
        startAfterDay = static_cast<unsigned>(std::max(0L, start[0]));
    }

    const auto boosterStarts = parseStarts(result["boosterStart"].as<std::string>(), run, "--boosterStart");
    if (weeklyFileHasDates(boostersFile)) {
        const std::string what = "--boostersPerWeek file '" + boostersFile + "'";
        run.need(what);
        std::vector<DatedWeeks> rounds;
        readDatedBoosterFile(boostersFile, rounds, boosterAgePercent);
        boosterRounds = rounds.size();
        if (result.count("boosterStart") != 0) {
            bool same = boosterStarts.size() == rounds.size();
            for (std::size_t r = 0; same && r < rounds.size(); r++) same = boosterStarts[r] == run.day(rounds[r].first);
            if (!same) throw CustomErrors("--boosterStart does not fit the first weeks of the " + what + "; leave it out");
        }
        for (DatedWeeks& round : rounds) {
            boosterStartAfterDay.push_back(static_cast<int>(weeksFromStart(round, run, what)));
            boosterPerWeek.push_back(round.perWeek);
        }
    } else {
        boosterRounds = boosterStarts.size();
        boosterPerWeek.resize(boosterRounds);
        boosterAgePercent.resize(boosterRounds);
        parseBoosterScheduleConfig<Simulation>(boostersFile, boosterRounds, dailyBoosters, boosterPerWeek, boosterAgePercent);
        for (std::size_t r = 0; r < boosterStarts.size(); r++) {
            requireNotBefore(boosterStarts[r], !boosterPerWeek[r].empty() || dailyBoosters > 0, run, "--boosterStart");
            boosterStartAfterDay.push_back(static_cast<int>(run.dated ? std::max(0L, boosterStarts[r]) : boosterStarts[r]));
        }
    }

    ageGroupSize.resize(boosterRounds);
    ageGroupFrac.resize(boosterRounds);

    try {
        diagnosticLevel = result["diags"].as<unsigned>();
    } catch (std::exception&) {
    }

    vaccinationOrder = splitStringInt(result["immunizationOrder"].as<std::string>(), ',');
    validateVaccinationOrder(vaccinationOrder);

    protectionInfection = splitStringFloat(result["protectionInfection"].as<std::string>(), ',');
    protectionInfectionWaning = splitStringFloat(result["protectionInfectionWaning"].as<std::string>(), ',');
    protectionSymptomatic = splitStringFloat(result["protectionSymptomatic"].as<std::string>(), ',');
    protectionSymptomaticWaning = splitStringFloat(result["protectionSymptomaticWaning"].as<std::string>(), ',');
    protectionHospitalization = splitStringFloat(result["protectionHospitalization"].as<std::string>(), ',');
    protectionHospitalizationWaning = splitStringFloat(result["protectionHospitalizationWaning"].as<std::string>(), ',');
    protectionTransmission = splitStringFloat(result["protectionTransmission"].as<std::string>(), ',');
    protectionTransmissionWaning = splitStringFloat(result["protectionTransmissionWaning"].as<std::string>(), ',');
    {
        const std::string vtStr = result["variantTransScaling"].as<std::string>();
        if (!vtStr.empty() && vtStr != "none") {
            variantTransScaling = splitStringFloat(vtStr, ',');
        } else {
            variantTransScaling.clear();
        }
    }
    protectionDeathGivenHosp = splitStringFloat(result["protectionDeathGivenHosp"].as<std::string>(), ',');
    variantSimilarMultiplier = splitStringFloat(result["variantSimilarMultiplier"].as<std::string>(), ',');
    variantSimilarity = splitStringInt(result["variantSimilarity"].as<std::string>(), ',');
    vaccinationGroupLevel = splitStringFloat(result["vaccinationGroupLevel"].as<std::string>(), ',');
    waningMode = result["waningMode"].as<std::string>();
    if (waningMode != "linear" && waningMode != "exponential") {
        throw CustomErrors("--waningMode must be linear or exponential");
    }
    protectionInfectionFloor = result["protectionInfectionFloor"].as<float>();
    protectionSymptomaticFloor = result["protectionSymptomaticFloor"].as<float>();
    protectionHospitalizationFloor = result["protectionHospitalizationFloor"].as<float>();
    sameStrainProtection = result["sameStrainProtection"].as<float>();
    sameStrainWaning = result["sameStrainWaning"].as<float>();
    veAge65Multiplier = result["veAge65Multiplier"].as<float>();

    std::string crossMatStr = result["crossProtectionMatrix"].as<std::string>();
    if (!crossMatStr.empty() && crossMatStr != "none") {
        crossProtectionMatrix = splitStringFloat(crossMatStr, ',');
    } else {
        crossProtectionMatrix.clear();
    }
    vaccineProductShares = splitStringFloat(result["vaccineProductShares"].as<std::string>(), ',');
    vaccineProductRelVE = splitStringFloat(result["vaccineProductRelVE"].as<std::string>(), ',');

    numVariants = sim->infectiousnessMultiplier.size();
    // One value per variant (as many variants as --infectiousnessMultiplier values). Fewer values used to leave the
    // remaining entries of fixed-size arrays uninitialised, so results changed from run to run.
    if (numVariants > MAX_STRAINS)
        throw CustomErrors("--infectiousnessMultiplier gives " + std::to_string(numVariants) + " variants; at most "
                           + std::to_string(MAX_STRAINS) + " are supported");
    auto requirePerVariant = [&](std::size_t given, const char* option) {
        if (given < numVariants)
            throw CustomErrors(std::string(option) + " gives " + std::to_string(given) + " values, but there are "
                               + std::to_string(numVariants) + " variants (--infectiousnessMultiplier); give one value per variant");
    };
    requirePerVariant(variantSimilarity.size(), "--variantSimilarity");
    requirePerVariant(variantSimilarMultiplier.size(), "--variantSimilarMultiplier");
    requirePerVariant(sim->diseaseProgressionScaling.size(), "--diseaseProgressionScaling");
    requirePerVariant(sim->diseaseProgressionDeathScaling.size(), "--diseaseProgressionDeathScaling");
    requirePerVariant(sim->diseaseProgressionSymptScaling.size(), "--diseaseProgressionSymptScaling");
    requirePerVariant(sim->diseaseProgressionICUScaling.size(), "--diseaseProgressionICUScaling");

    auto requireTen = [](const std::vector<float>& vec, const char* option) {
        if (vec.size() < 10)
            throw CustomErrors(std::string(option) + " requires 10 values (5 tiers x similar/different)");
    };
    requireTen(protectionInfection, "--protectionInfection");
    requireTen(protectionInfectionWaning, "--protectionInfectionWaning");
    requireTen(protectionSymptomatic, "--protectionSymptomatic");
    requireTen(protectionSymptomaticWaning, "--protectionSymptomaticWaning");
    requireTen(protectionHospitalization, "--protectionHospitalization");
    requireTen(protectionHospitalizationWaning, "--protectionHospitalizationWaning");
    requireTen(protectionTransmission, "--protectionTransmission");
    requireTen(protectionTransmissionWaning, "--protectionTransmissionWaning");
    requireTen(protectionDeathGivenHosp, "--protectionDeathGivenHosp");

    immunityCfg = ImmunityConfig();
    immunityCfg.numVariants = numVariants;
    immunityCfg.exponentialWaning = (waningMode == "exponential");
    immunityCfg.floorInf = protectionInfectionFloor;
    immunityCfg.floorSympt = protectionSymptomaticFloor;
    immunityCfg.floorHosp = protectionHospitalizationFloor;
    immunityCfg.sameStrainProtection = sameStrainProtection;
    immunityCfg.sameStrainWaning = sameStrainWaning;
    immunityCfg.veAge65Multiplier = veAge65Multiplier;
    for (int i = 0; i < 10; ++i) {
        immunityCfg.protInf[i] = protectionInfection[i];
        immunityCfg.protInfWaning[i] = protectionInfectionWaning[i];
        immunityCfg.protSympt[i] = protectionSymptomatic[i];
        immunityCfg.protSymptWaning[i] = protectionSymptomaticWaning[i];
        immunityCfg.protHosp[i] = protectionHospitalization[i];
        immunityCfg.protHospWaning[i] = protectionHospitalizationWaning[i];
        immunityCfg.protTrans[i] = protectionTransmission[i];
        immunityCfg.protTransWaning[i] = protectionTransmissionWaning[i];
        immunityCfg.protDeathHosp[i] = protectionDeathGivenHosp[i];
    }
    for (unsigned i = 0; i < numVariants; ++i) {
        immunityCfg.variantSimilarity[i] = variantSimilarity[i];
        immunityCfg.variantSimilarMultiplier[i] = variantSimilarMultiplier[i];
    }
    if (!variantTransScaling.empty()) {
        requirePerVariant(variantTransScaling.size(), "--variantTransScaling");
        for (unsigned i = 0; i < numVariants; ++i) {
            if (variantTransScaling[i] < 0.0f) {
                throw CustomErrors("--variantTransScaling values must be non-negative");
            }
            immunityCfg.variantTransScaling[i] = variantTransScaling[i];
        }
    }
    if (!crossProtectionMatrix.empty()) {
        unsigned srcDim = 0;
        if (crossProtectionMatrix.size() == numVariants * numVariants) {
            srcDim = numVariants;
        } else if (crossProtectionMatrix.size() == MAX_STRAINS * MAX_STRAINS && numVariants < MAX_STRAINS) {
            srcDim = MAX_STRAINS;
        } else {
            throw CustomErrors("--crossProtectionMatrix requires numVariants*numVariants ("
                               + std::to_string(numVariants * numVariants) + ") values");
        }
        immunityCfg.useCrossProtectionMatrix = true;
        for (unsigned r = 0; r < numVariants; ++r) {
            for (unsigned c = 0; c < numVariants; ++c) {
                immunityCfg.crossProtection[r * MAX_STRAINS + c] = crossProtectionMatrix[r * srcDim + c];
            }
        }
    }
    if (vaccineProductShares.size() != vaccineProductRelVE.size() || vaccineProductShares.empty()) {
        throw CustomErrors("--vaccineProductShares and --vaccineProductRelVE must have the same non-empty length");
    }
    if (vaccineProductShares.size() > static_cast<std::size_t>(ImmunityConfig::MAX_PRODUCTS)) {
        throw CustomErrors("At most " + std::to_string(ImmunityConfig::MAX_PRODUCTS) + " vaccine products are supported");
    }
    immunityCfg.numProducts = static_cast<int>(vaccineProductShares.size());
    float shareSum = 0.0f;
    for (float s : vaccineProductShares) shareSum += s;
    if (!(shareSum > 0.0f)) throw CustomErrors("--vaccineProductShares must sum to a positive value");
    float cumShare = 0.0f;
    for (int pIdx = 0; pIdx < immunityCfg.numProducts; ++pIdx) {
        cumShare += vaccineProductShares[pIdx] / shareSum;
        immunityCfg.productCumShares[pIdx] = cumShare;
        immunityCfg.productRelVE[pIdx] = vaccineProductRelVE[pIdx];
    }
    immunityCfg.productCumShares[immunityCfg.numProducts - 1] = 1.0f;
}

template<class Simulation>
void Immunization<Simulation>::initCategories() {
    immunizationRound.resize(sim->agents->PPValues.size(), 0);

    auto* agentMetaDataPtr = thrust::raw_pointer_cast(sim->agents->agentMetaData.data());
    auto* locationOffsetPtr = thrust::raw_pointer_cast(sim->agents->locationOffset.data());
    auto* possibleTypesPtr = thrust::raw_pointer_cast(sim->agents->possibleTypes.data());
    auto* locationTypePtr = thrust::raw_pointer_cast(sim->locs->locType.data());
    auto* possibleLocationsPtr = thrust::raw_pointer_cast(sim->agents->possibleLocations.data());
    auto* essentialPtr = thrust::raw_pointer_cast(sim->locs->essential.data());

    float cat0_lvl = vaccinationGroupLevel[0];
    auto cat_healthworker = [locationOffsetPtr, possibleTypesPtr, possibleLocationsPtr, locationTypePtr, cat0_lvl] HD(
                                unsigned id) -> thrust::pair<bool, float> {
        for (unsigned long idx = locationOffsetPtr[id]; idx < locationOffsetPtr[id + 1]; idx++) {
            if (possibleTypesPtr[idx] == 4 &&
                (locationTypePtr[possibleLocationsPtr[idx]] == 12 || locationTypePtr[possibleLocationsPtr[idx]] == 14)) {
                return thrust::make_pair(true, cat0_lvl);
            }
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat1_lvl = vaccinationGroupLevel[1];
    auto cat_nursery = [locationOffsetPtr, possibleTypesPtr, locationTypePtr, possibleLocationsPtr, cat1_lvl] HD(
                           unsigned id) -> thrust::pair<bool, float> {
        for (unsigned long idx = locationOffsetPtr[id]; idx < locationOffsetPtr[id + 1]; idx++) {
            if ((possibleTypesPtr[idx] == 4 || possibleTypesPtr[idx] == 2) &&
                locationTypePtr[possibleLocationsPtr[idx]] == 22) {
                return thrust::make_pair(true, cat1_lvl);
            }
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat2_lvl = vaccinationGroupLevel[6];
    auto cat_elderly_underlying = [agentMetaDataPtr, cat2_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getPrecondIdx() > 0 && agentMetaDataPtr[id].getAge() >= 60) {
            return thrust::make_pair(true, cat2_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat3_lvl = vaccinationGroupLevel[2];
    auto cat_elderly = [agentMetaDataPtr, cat3_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getAge() >= 60) {
            return thrust::make_pair(true, cat3_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat4_lvl = vaccinationGroupLevel[3];
    auto cat_underlying = [agentMetaDataPtr, cat4_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getPrecondIdx() > 0 && agentMetaDataPtr[id].getAge() >= 18 &&
            agentMetaDataPtr[id].getAge() < 60) {
            return thrust::make_pair(true, cat4_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat5_lvl = vaccinationGroupLevel[4];
    auto cat_essential = [locationOffsetPtr, possibleTypesPtr, essentialPtr, possibleLocationsPtr, cat5_lvl] HD(
                             unsigned id) -> thrust::pair<bool, float> {
        for (unsigned long idx = locationOffsetPtr[id]; idx < locationOffsetPtr[id + 1]; idx++) {
            if (possibleTypesPtr[idx] == 4 && essentialPtr[possibleLocationsPtr[idx]] == 1) {
                return thrust::make_pair(true, cat5_lvl);
            }
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat6_lvl = vaccinationGroupLevel[7];
    auto cat_school = [locationOffsetPtr, possibleTypesPtr, locationTypePtr, possibleLocationsPtr, cat6_lvl] HD(
                          unsigned id) -> thrust::pair<bool, float> {
        for (unsigned long idx = locationOffsetPtr[id]; idx < locationOffsetPtr[id + 1]; idx++) {
            // A teacher's workplace is the school or, with a class of their own, the classroom.
            if (possibleTypesPtr[idx] == 4 &&
                (locationTypePtr[possibleLocationsPtr[idx]] == 3 || locationTypePtr[possibleLocationsPtr[idx]] == 33)) {
                return thrust::make_pair(true, cat6_lvl);
            }
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat7_lvl = vaccinationGroupLevel[5];
    auto cat_adult = [agentMetaDataPtr, cat7_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getAge() > 17 && agentMetaDataPtr[id].getAge() < 60) {
            return thrust::make_pair(true, cat7_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat8_lvl = vaccinationGroupLevel[8];
    auto cat_child = [agentMetaDataPtr, cat8_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getAge() >= 12 && agentMetaDataPtr[id].getAge() < 18) {
            return thrust::make_pair(true, cat8_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    float cat9_lvl = vaccinationGroupLevel[9];
    auto cat_child5 = [agentMetaDataPtr, cat9_lvl] HD(unsigned id) -> thrust::pair<bool, float> {
        if (agentMetaDataPtr[id].getAge() >= 5 && agentMetaDataPtr[id].getAge() < 12) {
            return thrust::make_pair(true, cat9_lvl);
        }
        return thrust::make_pair(false, 0.0f);
    };

    uint8_t lorder[numberOfCategories];
    for (unsigned i = 0; i < numberOfCategories; i++) {
        lorder[i] = vaccinationOrder[i];
    }

    for (unsigned i = 0; i < numberOfCategories; i++) {
        auto it = std::find(vaccinationOrder.begin(), vaccinationOrder.end(), i + 1);
        while (it != vaccinationOrder.end()) {
            auto it = std::find(vaccinationOrder.begin(), vaccinationOrder.end(), i + 1);
            if (it == vaccinationOrder.end()) {
                break;
            }
            *it = -1 * (*it);
            unsigned groupIdx = std::distance(vaccinationOrder.begin(), it);
            thrust::for_each(
                thrust::make_zip_iterator(thrust::make_tuple(immunizationRound.begin(), thrust::make_counting_iterator(0))),
                thrust::make_zip_iterator(thrust::make_tuple(
                    immunizationRound.end(), thrust::make_counting_iterator((int)immunizationRound.size()))),
                [cat_healthworker,
                    cat_nursery,
                    cat_elderly,
                    cat_underlying,
                    cat_essential,
                    cat_adult,
                    cat_elderly_underlying,
                    cat_school,
                    cat_child,
                    cat_child5,
                    lorder,
                    groupIdx] HD(thrust::tuple<uint8_t&, int> tup) {
                    uint8_t& round = thrust::get<0>(tup);
                    unsigned id = thrust::get<1>(tup);

                    auto ret = cat_healthworker(id);
                    if (groupIdx == 0 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[0] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_nursery(id);
                    if (groupIdx == 1 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[1] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_elderly(id);
                    if (groupIdx == 2 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[2] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_underlying(id);
                    if (groupIdx == 3 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[3] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_essential(id);
                    if (groupIdx == 4 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[4] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_adult(id);
                    if (groupIdx == 5 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[5] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_elderly_underlying(id);
                    if (groupIdx == 6 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[6] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_school(id);
                    if (groupIdx == 7 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[7] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_child(id);
                    if (groupIdx == 8 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[8] : (uint8_t)-1;
                        return;
                    }

                    ret = cat_child5(id);
                    if (groupIdx == 9 && ret.first && round == 0) {
                        round = RandomGenerator::randomUnit() < ret.second ? lorder[9] : (uint8_t)-1;
                        return;
                    }
                });
        }
    }
    for (unsigned i = 0; i < numberOfCategories; i++) {
        vaccinationOrder[i] = -1 * vaccinationOrder[i];
    }
}

template<class Simulation>
void Immunization<Simulation>::initAgeGroups() {
    initializedAgeGroups = 1;
    for (int boosterRound = 0; boosterRound < boosterRounds; boosterRound++) {
        if (boosterAgePercent[boosterRound].empty()) {
            // Scalar --boostersPerWeek has no per-age-group vector: default to all 10+ eligible.
            boosterAgePercent[boosterRound] = {0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f};
        } else if (boosterAgePercent[boosterRound].size() != 10) {
            throw CustomErrors("Invalid booster age-group percentage vector for round " + std::to_string(boosterRound)
                + ": expected 10 entries, got " + std::to_string(boosterAgePercent[boosterRound].size()));
        }
        for (int agegroup = 0; agegroup < 10; agegroup++) {
            unsigned low = agegroup * 10;
            unsigned high = agegroup * 10 + 10;
            if (agegroup == 9) {
                high = 200;
            }
            ageGroupSize[boosterRound][agegroup] = thrust::count_if(
                sim->agents->agentMetaData.begin(),
                sim->agents->agentMetaData.end(),
                [low, high] HD(typename Simulation::AgentMeta_t meta) { return meta.getAge() >= low && meta.getAge() < high; });
            ageGroupSize[boosterRound][agegroup] =
                (float)ageGroupSize[boosterRound][agegroup] * boosterAgePercent[boosterRound][agegroup];
        }
        unsigned sum = std::accumulate(ageGroupSize[boosterRound].begin(), ageGroupSize[boosterRound].end(), (unsigned)0);
        for (int agegroup = 0; agegroup < 10; agegroup++) {
            ageGroupFrac[boosterRound][agegroup] = (float)ageGroupSize[boosterRound][agegroup] / (float)sum;
        }
    }
}

template class Immunization<config::Simulation_t>;
