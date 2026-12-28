#pragma once
#include <vector>
#include "datatypes.h"
#include <string>
#include "agentType.h"
#include <map>
#include <array>
#include <numeric>
#include "parametersFormat.h"
#include "agentTypesFormat.h"
#include "customExceptions.h"
#include "globalStates.h"
#include "timeHandler.h"
#include <iterator>
#include "agentsFormat.h"
#include "agentMeta.h"
#include "agentStats.h"
#include "agentStatOutput.h"
#include "progressionMatrixFormat.h"
#include "dataProvider.h"
#include "progressionType.h"
#include "smallTools.h"
#include "immunityModel.h"

template<class Simulation>
class Immunization {
    Simulation* sim;
    thrust::device_vector<uint8_t> immunizationRound;
    unsigned currentCategory = 0;
#define numberOfCategories 10
    std::vector<int> vaccinationOrder;
    std::vector<float> vaccinationGroupLevel;
    std::vector<float> protectionInfection;
    std::vector<float> protectionInfectionWaning;
    std::vector<float> protectionSymptomatic;
    std::vector<float> protectionSymptomaticWaning;
    std::vector<float> protectionHospitalization;
    std::vector<float> protectionHospitalizationWaning;
    std::vector<float> protectionTransmission;
    std::vector<float> protectionTransmissionWaning;
    std::vector<float> variantTransScaling;
    std::vector<float> protectionDeathGivenHosp;
    std::vector<float> crossProtectionMatrix;
    std::vector<float> vaccineProductShares;
    std::vector<float> vaccineProductRelVE;
    std::string waningMode = "linear";
    float protectionInfectionFloor = 0.0f;
    float protectionSymptomaticFloor = 0.0f;
    float protectionHospitalizationFloor = 0.0f;
    float sameStrainProtection = 0.95f;
    float sameStrainWaning = -1.0f;
    float veAge65Multiplier = 1.0f;
    std::vector<float> variantSimilarMultiplier;
    std::vector<int> variantSimilarity;
    ImmunityConfig immunityCfg;
    std::vector<float> vaccPerWeek;
    unsigned boosterRounds;
    std::vector<std::vector<float>> boosterPerWeek;
    std::vector<std::vector<float>> boosterAgePercent;
    unsigned initializedAgeGroups = 0;
    std::vector<std::array<unsigned, 10>> ageGroupSize;
    std::vector<std::array<float, 10>> ageGroupFrac;
    unsigned startAfterDay = 0;
    std::vector<int> boosterStartAfterDay;
    //unsigned boosterStartAfterDay = 0;
    unsigned dailyDoses = 0;
    unsigned dailyBoosters = 0;
    unsigned diagnosticLevel = 0;
    unsigned numVariants = 1;
#define pct75 0
    unsigned numberOfVaccinesToday(Timehandler& simTime) {
        #if pct75==1
        /* kelet+nyugat 75%-ra */
        // float availPerWeek[] = {1083, 919, 395, 1599, 796, 1038, 1726, 4630, 5703,6052,4474, 5897, 7951, 9656, 6495, 5994, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424, 8424};
        #else
        // /* kelet+nyugat */ float availPerWeek[] = {189, 941, 1074, 465, 1410, 1183, 897, 2028, 4266, 5581, 6208, 4483, 6252, 7515, 9617, 7656, 6313, 8601, 4124, 5721, 7454, 2413, 2267, 1187, 1177, 1209, 754, 616, 547, 535, 533, 452, 498, 445, 590, 1364, 650, 369, 340, 325, 268, 259, 280, 277, 321, 448, 472, 1280, 1075, 1075, 1075};
        #endif
        //float availPerWeek[] = {189, 941, 1073, 465, 1410, 1182, 896, 2027, 4264, 5578, 6206, 4481, 6249, 7512, 9613, 7653, 6310, 8597, 4122, 5719, 7451, 2412, 2266, 1581, 1177, 1209, 753, 616, 546, 534, 532, 452, 498, 543, 590, 1364};
        /* csak nyugat */ // float availPerWeek[] = {1083, 919, 395, 1599, 796, 994, 1435,1734, 2055, 3572, 2671,3937 ,5097, 5935, 3564,5283,2447,1705,2778,5727,2686,2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686, 2686};
        if (simTime.getTimestamp() / (24 * 60 / simTime.getTimeStep()) >= startAfterDay) {
            if (vaccPerWeek.size() == 0) return dailyDoses;
            unsigned day = simTime.getTimestamp()/(24*60/simTime.getTimeStep())-startAfterDay;
            unsigned week = day/7;
            return vaccPerWeek[week>=vaccPerWeek.size()?vaccPerWeek.size()-1:week]/7.0;
        } else
            return 0;
    }

    unsigned numberOfBoostersToday(Timehandler& simTime, unsigned round) {
        // float availPerWeek[] = {955, 1433, 1190, 1911, 2095, 1966, 1856, 1819, 1672, 1746, 1856, 1984, 1856, 3234, 4263, 5707, 10580, 5050, 4128, 4128, 4128, 4128, 4128, 0, 0};
        if (simTime.getTimestamp() / (24 * 60 / simTime.getTimeStep()) >= boosterStartAfterDay[round]) {
            if (boosterPerWeek[round].size() == 0) return dailyBoosters;
            unsigned day = simTime.getTimestamp()/(24*60/simTime.getTimeStep())-boosterStartAfterDay[round];
            unsigned week = day/7;
            return boosterPerWeek[round][week>=boosterPerWeek[round].size()?boosterPerWeek[round].size()-1:week]/7.0;
        } else
            return 0;
    }

public:
    unsigned immunizedToday = 0;

    Immunization(Simulation* s) { this->sim = s; }
    static void addProgramParameters(cxxopts::Options& options) {
        options.add_options()("immunizationStart",
            "first day of immunization: days into the simulation, or a date YYYY-MM-DD. Not needed if the file of --immunizationsPerWeek has dates",
            cxxopts::value<std::string>()->default_value(std::to_string(unsigned(96))))
            ("boosterStart",
            "first day of each booster round, comma separated: days into the simulation, or dates YYYY-MM-DD. Not needed if the file of --boostersPerWeek has dates",
            cxxopts::value<std::string>()->default_value("315"))("immunizationsPerWeek",
            "number of immunizations per week - number or file with comma separated values for each week, all with the date of the first day of the week (YYYY-MM-DD:number) or none",
            cxxopts::value<std::string>()->default_value("inputConfigFiles/vaccPerWeek.txt"))
            ("boostersPerWeek",
            "number of boosters per week - number or file with comma separated values for each week, all with the date of the first day of the week (YYYY-MM-DD:number) or none",
            cxxopts::value<std::string>()->default_value("inputConfigFiles/boosterPerWeek.txt"))
            ("immunizationOrder",
            "Order of immunization (starting at 1, 0 to skip) for agents in different categories health workers, nursery home "
            "worker/resident, 60+, 18-60 with underlying condition, essential worker, 18+, 60+underlying, school teachers, "
            "12-18 children, 5-12 children",
            cxxopts::value<std::string>()->default_value("1,2,3,4,5,6,0,0,7,8"))
            ("vaccinationGroupLevel",
            "Immunization level in different groups in the order listed in immunizationOrder's description",
            cxxopts::value<std::string>()->default_value("0.9,0.85,0.9,0.82,0.8,0.75,0.8,0.67,0.4,0.2")) //75%: "0.9,0.85,0.9,0.89,0.95,0.85,0.8,0.88,0.6,0.4"
            
            ("protectionInfection","Efficiency vs. infection of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.90,0.85,0.80,0.40,0.88,0.65,0.92,0.80,0.94,0.83"))
            ("protectionInfectionWaning","Waning per week of efficiency vs. infection of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.0035,0.023,0.015,0.060,0.010,0.045,0.0035,0.014,0.0035,0.0145"))
            ("protectionSymptomatic","Efficiency vs. symptomatic infection of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.92,0.85,0.85,0.65,0.92,0.68,0.94,0.82,0.95,0.85"))
            ("protectionSymptomaticWaning","Waning per week of efficiency vs. symptomatic infection of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.0035,0.023,0.015,0.056,0.010,0.045,0.0035,0.014,0.0035,0.0145"))
            ("protectionHospitalization","Efficiency vs. hospitalization of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.93,0.88,0.92,0.75,0.96,0.90,0.975,0.97,0.98,0.975"))
            ("protectionHospitalizationWaning","Waning per week of efficiency vs. hospitalization of prior inf x(similar/different) strain, 2 dose, 3 dose, inf+2 dose, inf+3 dose", 
                    cxxopts::value<std::string>()->default_value("0.002,0.003,0.010,0.020,0.008,0.012,0.001,0.001,0.001,0.001"))
            ("variantSimilarity","Variant similarity vs. immunization",
            cxxopts::value<std::string>()->default_value("0,0,0,1,1,2,3"))
            ("variantSimilarMultiplier","immunity level weight between similar(0.0)/immune-evading(1.0) for similar strain",
            cxxopts::value<std::string>()->default_value("0.0,0.0,0.0,0.0,0.0,0.0,0.0"))
            ("waningMode","Immunity waning functional form: exponential (default, rate = k/week) or linear (clamped at floor)",
            cxxopts::value<std::string>()->default_value("exponential"))
            ("protectionInfectionFloor","Asymptotic floor for protection against infection",
            cxxopts::value<float>()->default_value("0.0"))
            ("protectionSymptomaticFloor","Asymptotic floor for protection against symptomatic disease",
            cxxopts::value<float>()->default_value("0.0"))
            ("protectionHospitalizationFloor","Asymptotic floor for protection against hospitalization/severe disease",
            cxxopts::value<float>()->default_value("0.0"))
            ("sameStrainProtection","Initial infection protection against exact same prior strain",
            cxxopts::value<float>()->default_value("0.95"))
            ("sameStrainWaning","Weekly waning rate for exact same-strain protection (<0 uses tier similar rate)",
            cxxopts::value<float>()->default_value("0.015"))
            ("crossProtectionMatrix","NxN row-major cross-protection matrix in [0,1] (prior strain row, target strain col); 'none' or empty uses variantSimilarity",
            cxxopts::value<std::string>()->default_value(
                "1.0,0.95,0.85,0.0,0.0,0.0,0.0,"
                "0.95,1.0,0.88,0.0,0.0,0.0,0.0,"
                "0.85,0.88,1.0,0.0,0.0,0.0,0.0,"
                "0.0,0.0,0.0,1.0,1.0,0.65,0.10,"
                "0.0,0.0,0.0,0.70,1.0,0.65,0.10,"
                "0.0,0.0,0.0,0.65,0.65,1.0,0.20,"
                "0.0,0.0,0.0,0.10,0.10,0.20,1.0"))
            ("protectionTransmission","Breakthrough/reinfection infectiousness reduction (VEI) for prior inf, 2 dose, 3 dose, inf+2, inf+3 (similar/different pairs)",
            cxxopts::value<std::string>()->default_value("0.65,0.25,0.88,0.25,0.88,0.38,0.88,0.44,0.88,0.50"))
            ("protectionTransmissionWaning","Weekly waning rate of VEI (same 10-slot layout as protectionInfectionWaning)",
            cxxopts::value<std::string>()->default_value("0.010,0.030,0.010,0.035,0.010,0.035,0.010,0.025,0.010,0.025"))
            ("variantTransScaling","Per-variant multiplier on initial VEI ('none' or empty = 1.0; enables distinct Alpha/Delta/Omicron VEI)",
            cxxopts::value<std::string>()->default_value("1.0,1.0,0.35,1.0,1.0,1.0,1.0"))
            ("protectionDeathGivenHosp","Relative risk reduction on in-hospital death (I6_h -> D1) for prior inf, 2 dose, 3 dose, inf+2, inf+3 (similar/different pairs)",
            cxxopts::value<std::string>()->default_value("0.0,0.0,0.50,0.15,0.54,0.30,0.50,0.15,0.54,0.30"))
            ("vaccineProductShares","Comma-separated population shares of vaccine products (e.g. mRNA,vector,inactivated)",
            cxxopts::value<std::string>()->default_value("1.0"))
            ("vaccineProductRelVE","Comma-separated relative VE multipliers for each vaccine product",
            cxxopts::value<std::string>()->default_value("1.0"))
            ("veAge65Multiplier","Multiplier applied to initial vaccine/prior-infection VE for agents aged 65+",
            cxxopts::value<float>()->default_value("1.0"));
            /*("immunizationEfficiencyInfection",
            "Efficiency of immunization against infection after 12 days, 28 days, and after booster (pairs of comma-separated values for different strains)",
            cxxopts::value<std::string>()->default_value("0.52,0.96,0.99,0.2,0.82,0.95,0.09,0.71,0.91"))
            ("immunizationEfficiencyProgression",
            "Efficiency of immunization in mitigating disease progression after 12 days, 28 days, and after booster (pairs of comma-separated values for different strains)",
            cxxopts::value<std::string>()->default_value("1.0,1.0,1.0,0.4,0.22,0.1,0.4,0.22,0.1"))
            ("acquiredMultiplier",
            "susceptibility vs. reinfection and progression weight with acquired immunity ",
            cxxopts::value<std::string>()->default_value("0.9,0.22,0.8,0.22,0.8,0.22"));*/
    }

    void initializeArgs(const cxxopts::ParseResult& result);

    void initCategories();

    void initAgeGroups();
    void update(Timehandler& simTime, unsigned timeStep) {
        if (initializedAgeGroups == 0) initAgeGroups();

        unsigned timestamp = simTime.getTimestamp();
        if (timestamp == 0) timestamp++;// First day already immunizing, then we sohuld not set immunizedTimestamp to 0

        // Update immunity based on weeks since immunization/infection using unified ImmunityConfig
        ImmunityConfig cfgLocal = immunityCfg;
        thrust::for_each(
            thrust::make_zip_iterator(thrust::make_tuple(sim->agents->PPValues.begin(), sim->agents->agentStats.begin(), sim->agents->agentMetaData.begin(), thrust::make_counting_iterator<unsigned>(0))),
            thrust::make_zip_iterator(thrust::make_tuple(sim->agents->PPValues.end(), sim->agents->agentStats.end(), sim->agents->agentMetaData.end(), thrust::make_counting_iterator<unsigned>(0)+sim->agents->agentMetaData.size())),
            [timeStep, timestamp, cfgLocal] HD(thrust::tuple<typename Simulation::PPState_t&, AgentStats&, typename Simulation::AgentMeta_t&, unsigned> tup) {
                auto& pp = thrust::get<0>(tup);
                if (pp.getStateIdx() != 0) return;

                auto& stat = thrust::get<1>(tup);
                auto& meta = thrust::get<2>(tup);
                const float ageSusc = meta.getAgeSusceptibility();

                if (stat.infectedCount == 0 && stat.immunizationCount == 0) {
                    for (unsigned i = 0; i < cfgLocal.numVariants; ++i) {
                        pp.setSusceptible(ageSusc, i);
                    }
                    return;
                }

                const unsigned stepsPerWeek = 7 * 24 * 60 / timeStep;
                const unsigned weeksSinceImm = (stat.immunizationCount > 0 && timestamp >= stat.immunizationTimestamp)
                    ? (timestamp - stat.immunizationTimestamp) / stepsPerWeek : 0u;
                const unsigned weeksSinceInf = (stat.infectedCount > 0 && timestamp >= stat.infectedTimestamp)
                    ? (timestamp - stat.infectedTimestamp) / stepsPerWeek : 0u;

                for (unsigned i = 0; i < cfgLocal.numVariants; ++i) {
                    ImmunityOutcome out = immunity::evaluateForVariant(
                        cfgLocal,
                        static_cast<int>(i),
                        stat.variant,
                        stat.infectedCount,
                        stat.immunizationCount,
                        weeksSinceInf,
                        weeksSinceImm,
                        meta.getAge(),
                        stat.vaccineProduct);
                    pp.setSusceptible(MIN(1.0f, out.susceptibility) * ageSusc, i);
                    meta.setScalingSymptoms(out.symptGivenInfMult, 2, i);  // I1 -> I3/I4
                    meta.setScalingSymptoms(out.hospGivenSymptMult, 4, i); // I3 -> I5_h/I6_h
                    meta.setScalingSymptoms(out.hospGivenSymptMult, 5, i); // I4 -> I5_h/I6_h
                    meta.setScalingSymptoms(out.deathGivenHospMult, 7, i); // I6_h -> D1
                    meta.setBreakthroughInfScaling(out.breakthroughInfMult, i);
                }
            });

        for (int boosterRound = 0; boosterRound < boosterRounds; boosterRound++) {
            //boosters - fully random distribution
            if (numberOfBoostersToday(simTime, boosterRound)) {

                unsigned available = numberOfBoostersToday(simTime, boosterRound);
                //Count how many people eligible (4 months since last infection or previous vaccine)
                std::array<unsigned, 10> counts;
                for (int agegroup = 0; agegroup < 10; agegroup++) {
                    unsigned low = agegroup*10;
                    unsigned high = agegroup*10+10;
                    if (agegroup == 9) high = 200;
                    counts[agegroup] = thrust::count_if(
                        thrust::make_zip_iterator(thrust::make_tuple(
                            sim->agents->agentStats.begin(), sim->agents->PPValues.begin(), sim->agents->agentMetaData.begin())),
                        thrust::make_zip_iterator(thrust::make_tuple(
                            sim->agents->agentStats.end(), sim->agents->PPValues.end(), sim->agents->agentMetaData.end())),
                        [timeStep, timestamp, low, high] HD(
                            thrust::tuple<AgentStats, typename Simulation::PPState_t, typename Simulation::AgentMeta_t> tup) {
                            if (thrust::get<2>(tup).getAge()>=low && thrust::get<2>(tup).getAge()<high &&
                                thrust::get<0>(tup).immunizationTimestamp > 0 &&
                                thrust::get<0>(tup).immunizationCount >= 1 && //at least initial double-dose required to qualify for booster
                                (timestamp - thrust::get<0>(tup).immunizationTimestamp) / (24 * 60 / timeStep) > 4 * 30
                                && thrust::get<1>(tup).getWBState() == states::WBStates::W
                                && (timestamp >= (24 * 60 / timeStep) * 3 * 30
                                        && thrust::get<0>(tup).diagnosedTimestamp < timestamp - (24 * 60 / timeStep) * 4 * 30)) {
                                return true;
                            }
                            return false;
                        });
                }
                
                // //Total eligible for boosters today
                // unsigned total = std::accumulate(counts.begin(), counts.end(), (unsigned)0);

                // //distribute boosters among age groups equally, and scale by willingness of each age group
                // std::array<float, 10> probs;
                // for (int agegroup = 0; agegroup < 10; agegroup++)
                //     probs[agegroup] = ((float)counts[agegroup]/(float)total) * boosterAgePercent[agegroup];

                // //scale back up so all available today are used
                // float sum = std::accumulate(probs.begin(), probs.end(), 0.0f);
                // for (int agegroup = 0; agegroup < 10; agegroup++)
                //     if (counts[agegroup] > 0)
                //         probs[agegroup] = 1.0f/sum * probs[agegroup] * ((float)available / (float)counts[agegroup]);
                //     else
                //         probs[agegroup] = 0.0f;

                // float sum2 = std::accumulate(probs.begin(), probs.end(), 0.0f);

                
                for (int agegroup = 0; agegroup < 10; agegroup++) {
                    unsigned availableForGroup = (float)available * ageGroupFrac[boosterRound][agegroup];
                    // Probability of each getting vaccinated today
                    float prob;
                    if (counts[agegroup] < availableForGroup)
                        prob = 1.0;
                    else
                        prob = (float)availableForGroup/(float)counts[agegroup];
                    
                    unsigned low = agegroup*10;
                    unsigned high = agegroup*10+10;
                    if (agegroup == 9) high = 200;
                    thrust::for_each(
                            thrust::make_zip_iterator(thrust::make_tuple(
                                sim->agents->agentStats.begin(), sim->agents->PPValues.begin(), sim->agents->agentMetaData.begin())),
                            thrust::make_zip_iterator(thrust::make_tuple(
                                sim->agents->agentStats.end(), sim->agents->PPValues.end(), sim->agents->agentMetaData.end())),
                            [timeStep, timestamp, prob, low, high] HD(
                                thrust::tuple<AgentStats&, typename Simulation::PPState_t&, typename Simulation::AgentMeta_t&> tup) {
                                if (thrust::get<2>(tup).getAge()>=low && thrust::get<2>(tup).getAge()<high &&
                                    thrust::get<0>(tup).immunizationTimestamp > 0 &&
                                    thrust::get<0>(tup).immunizationCount >= 1 &&
                                    (timestamp - thrust::get<0>(tup).immunizationTimestamp) / (24 * 60 / timeStep) > 120 
                                    && thrust::get<1>(tup).getWBState() == states::WBStates::W
                                    && (timestamp >= (24 * 60 / timeStep) * 3 * 30
                                            && thrust::get<0>(tup).diagnosedTimestamp < timestamp - (24 * 60 / timeStep) * 4 * 30)) {
                                    if (prob == 1.0f || RandomGenerator::randomUnit() < prob) {
                                        thrust::get<0>(tup).immunizationTimestamp = timestamp;
                                        thrust::get<0>(tup).immunizationCount++;
                                    }
                                }
                            });
                }

                // for (int agegroup = 0; agegroup < 10; agegroup++) {
                //     unsigned low = agegroup*10;
                //     unsigned high = agegroup*10+10;
                //     if (agegroup == 9) high = 200;
                //     counts[agegroup] = thrust::count_if(sim->agents->agentMetaData.begin(),
                //                                         sim->agents->agentMetaData.end(),
                //         [low, high] HD(typename Simulation::AgentMeta_t meta) {
                //             if (meta.getAge()>=low && meta.getAge()<high) {
                //                 return true;
                //             }
                //             return false;
                //         });
                // }
                // std::copy( counts.begin(), counts.end(), std::ostream_iterator<unsigned>( std::cout, " "));
                // std::cout << "\n";
                // for (int agegroup = 0; agegroup < 10; agegroup++) {
                //     unsigned low = agegroup*10;
                //     unsigned high = agegroup*10+10;
                //     if (agegroup == 9) high = 200;
                //     counts[agegroup] = thrust::count_if(
                //         thrust::make_zip_iterator(thrust::make_tuple(
                //             sim->agents->agentStats.begin(), sim->agents->PPValues.begin(), sim->agents->agentMetaData.begin())),
                //         thrust::make_zip_iterator(thrust::make_tuple(
                //             sim->agents->agentStats.end(), sim->agents->PPValues.end(), sim->agents->agentMetaData.end())),
                //         [timeStep, timestamp, low, high] HD(
                //             thrust::tuple<AgentStats, typename Simulation::PPState_t, typename Simulation::AgentMeta_t> tup) {
                //             if (thrust::get<2>(tup).getAge()>=low && thrust::get<2>(tup).getAge()<high &&
                //                 thrust::get<0>(tup).immunizationCount == 2) {
                //                 return true;
                //             }
                //             return false;
                //         });
                // }
                // std::copy( counts.begin(), counts.end(), std::ostream_iterator<unsigned>( std::cout, " "));
                // std::cout << "\n";
            }
        }

        // unsigned count2 = thrust::count_if(sim->agents->agentStats.begin(), sim->agents->agentStats.end(),
        //                  [timestamp] HD (AgentStats s){return s.immunizationCount == 1;});
        // std::cout << "middle " << count2 << "\n";

        this->immunizedToday = 0;
        // no vaccines today, or everybody already immunized, return
        // if (numberOfVaccinesToday(simTime) == 0 || currentCategory > numberOfCategories) return;

        unsigned available = numberOfVaccinesToday(simTime);

        while (available > 0 && currentCategory < numberOfCategories) {
            // Count number of eligible in current group
            unsigned count = 0;
            while (count == 0 && currentCategory <= numberOfCategories) {
                unsigned currentCategoryLocal = currentCategory + 1;// agents' categories start at 1
                unsigned numberOfCategoriesLocal = numberOfCategories + 1;
                count = thrust::count_if(
                    thrust::make_zip_iterator(thrust::make_tuple(
                        immunizationRound.begin(), sim->agents->agentStats.begin(), sim->agents->PPValues.begin())),
                    thrust::make_zip_iterator(thrust::make_tuple(
                        immunizationRound.end(), sim->agents->agentStats.end(), sim->agents->PPValues.end())),
                    [currentCategoryLocal, numberOfCategoriesLocal, timeStep, timestamp] HD(
                        thrust::tuple<uint8_t, AgentStats, typename Simulation::PPState_t> tup) {
                        if ((thrust::get<0>(tup) == currentCategoryLocal || currentCategoryLocal==numberOfCategoriesLocal) &&
                            thrust::get<1>(tup).immunizationCount == 0
                            && thrust::get<2>(tup).getWBState() == states::WBStates::W
                            && ((timestamp < (24 * 60 / timeStep) * 3 * 30 && thrust::get<1>(tup).diagnosedTimestamp == 0)
                                || (timestamp >= (24 * 60 / timeStep) * 3 * 30
                                    && thrust::get<1>(tup).diagnosedTimestamp < timestamp - (24 * 60 / timeStep) * 3 * 30))) {
                            return true;
                        }
                        return false;
                    });
                if (count == 0) currentCategory++;
            }


            // Probability of each getting vaccinated today
            float prob;
            if (count < available)
                prob = 1.0;
            else
                prob = (float)available / (float)count;
            // printf("count %d avail %d category %d\n", count, available, currentCategory);

            // immunize available number of people in current category
            unsigned currentCategoryLocal = currentCategory + 1;
            ImmunityConfig prodCfg = immunityCfg;
            thrust::for_each(thrust::make_zip_iterator(thrust::make_tuple(
                                 immunizationRound.begin(), sim->agents->agentStats.begin(), sim->agents->PPValues.begin())),
                thrust::make_zip_iterator(
                    thrust::make_tuple(immunizationRound.end(), sim->agents->agentStats.end(), sim->agents->PPValues.end())),
                [currentCategoryLocal, timeStep, timestamp, prob, prodCfg] HD(
                    thrust::tuple<uint8_t&, AgentStats&, typename Simulation::PPState_t&> tup) {
                    if (thrust::get<0>(tup) == currentCategoryLocal &&// TODO how many days since diagnosis?
                        thrust::get<1>(tup).immunizationCount == 0
                        && thrust::get<2>(tup).getWBState() == states::WBStates::W
                        && ((timestamp < (24 * 60 / timeStep) * 3 * 30 && thrust::get<1>(tup).diagnosedTimestamp == 0)
                            || (timestamp >= (24 * 60 / timeStep) * 3 * 30
                                && thrust::get<1>(tup).diagnosedTimestamp < timestamp - (24 * 60 / timeStep) * 3 * 30))) {
                        if (prob == 1.0f || RandomGenerator::randomUnit() < prob) {
                            thrust::get<1>(tup).immunizationTimestamp = timestamp;
                            thrust::get<1>(tup).immunizationCount = 1;
                            uint8_t prod = 0;
                            if (prodCfg.numProducts > 1) {
                                float u = static_cast<float>(RandomGenerator::randomUnit());
                                for (int pIdx = 0; pIdx < prodCfg.numProducts; ++pIdx) {
                                    if (u <= prodCfg.productCumShares[pIdx] || pIdx + 1 == prodCfg.numProducts) {
                                        prod = static_cast<uint8_t>(pIdx);
                                        break;
                                    }
                                }
                            }
                            thrust::get<1>(tup).vaccineProduct = prod;
                        }
                    }
                });
            if (diagnosticLevel > 0) {
                auto it = std::find(vaccinationOrder.begin(), vaccinationOrder.end(), currentCategory + 1);
                unsigned groupIdx = std::distance(vaccinationOrder.begin(), it);
                std::cout << "Immunized " << (count < available ? count : available) << " people from group " << groupIdx
                          << std::endl;
            }
            this->immunizedToday += (count < available ? count : available);
            // subtract from available
            if (count < available)
                available -= count;
            else
                available = 0;
        }
        this->immunizedToday = thrust::count_if(sim->agents->agentStats.begin(), sim->agents->agentStats.end(),
                          [timestamp] HD (AgentStats s){return s.immunizationTimestamp == timestamp;});
        //  std::cout << "end " << count2 << "\n";
    }
};
