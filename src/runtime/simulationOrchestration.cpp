#include "simulation.h"
#include "configTypes.h"
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::otherDisease(Timehandler& simTime, unsigned timeStep) {
    PROFILE_FUNCTION();
    auto& ppstates = agents->PPValues;
    auto& agentStats = agents->agentStats;
    auto& agentMeta = agents->agentMetaData;
    const unsigned timestamp = simTime.getTimestamp();
    const unsigned stepsPerDay = simTime.getStepsPerDay();
    const unsigned simDay = timestamp / stepsPerDay;
    const unsigned tracked = locs->tracked;
    const HospitalStays table = hospitalStays;
    const auto begin = thrust::make_zip_iterator(thrust::make_tuple(
        ppstates.begin(), agentMeta.begin(), agentStats.begin(), thrust::make_counting_iterator<unsigned>(0)));
    const auto end = thrust::make_zip_iterator(thrust::make_tuple(
        ppstates.end(), agentMeta.end(), agentStats.end(), thrust::make_counting_iterator<unsigned>(0) + ppstates.size()));

    // Stays that end now: the patient dies or goes home
    if (timestamp > 0) {
        thrust::for_each(begin, end, [timestamp, tracked, table] HD(thrust::tuple<PPState&, AgentMeta&, AgentStats&, unsigned> tup) {
            auto& ppstate = thrust::get<0>(tup);
            auto& meta = thrust::get<1>(tup);
            auto& agentStat = thrust::get<2>(tup);
            if (ppstate.getWBState() == states::WBStates::D || agentStat.hospitalizedUntilTimestamp != timestamp) return;
            const bool dies = RandomGenerator::randomReal(1.0) <
                table.death[agentStat.hospitalStayKind][meta.getSex() ? 1 : 0][table.ageGroup(meta.getAge())];
            if (dies) {
                const char dead = ppstate.die(false);
                agentStat.otherDeathTimestamp = timestamp;
                if (agentStat.infectedCount == 0) {// who has been infected keeps the worst state of the infection
                    agentStat.worstState = dead;
                    agentStat.worstStateTimestamp = timestamp;
                }
            }
            if (thrust::get<3>(tup) == tracked)
                printf("Agent %d %s at the end of hospital stay %d\n", tracked, dies ? "died" : "recovered", timestamp);
        });
    }

    // The factor of today: from the rates file, or such that the target of today is reached (every patient, also those with COVID, counts once)
    const bool first = timestamp == 0;// hospitals do not start empty: everybody is a patient with the chance that they would be on an average day
    double factor = hospitalStaysFactorByDay[std::min<std::size_t>(simDay, hospitalStaysFactorByDay.size() - 1)];
    double scale = 1.0;// of the chance to be a patient at the start
    if (simDay >= totalHospitalizationsFirstDay && simDay - totalHospitalizationsFirstDay < totalHospitalizations.size()) {
        const double target = double(totalHospitalizations[simDay - totalHospitalizationsFirstDay]) * double(ppstates.size()) / hospitalStaysReferencePopulation;
        const auto patients = thrust::count_if(
            thrust::make_zip_iterator(thrust::make_tuple(ppstates.begin(), agentStats.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(ppstates.end(), agentStats.end())),
            [timestamp] HD(thrust::tuple<PPState, AgentStats> tup) {
                auto state = thrust::get<0>(tup).getWBState();
                return state == states::WBStates::S || (state != states::WBStates::D && timestamp < thrust::get<1>(tup).hospitalizedUntilTimestamp);
            });
        const double expected = thrust::transform_reduce(begin, end,
            [timestamp, table, first] HD(thrust::tuple<PPState, AgentMeta, AgentStats, unsigned> tup) -> double {
                auto state = thrust::get<0>(tup).getWBState();
                if (state == states::WBStates::S || state == states::WBStates::D || timestamp < thrust::get<2>(tup).hospitalizedUntilTimestamp) return 0.0;
                auto meta = thrust::get<1>(tup);
                const unsigned g = table.ageGroup(meta.getAge());
                double sum = 0.0;
                for (unsigned k = 0; k < table.kinds; k++)
                    sum += first ? table.prevalence(k, meta.getSex(), g, meta.getPrecondIdx(), 1.0)
                                 : table.admissionChance(k, meta.getSex(), g, meta.getPrecondIdx());
                return sum;
            },
            0.0, thrust::plus<double>());
        const double wanted = std::max(0.0, target - double(patients));
        factor = expected > 0.0 ? wanted / expected : 0.0;
        if (first) {
            scale = factor;
            factor = 1.0;
        }
    }

    // Admissions
    thrust::for_each(begin, end, [timestamp, stepsPerDay, tracked, table, factor, scale, first] HD(thrust::tuple<PPState&, AgentMeta&, AgentStats&, unsigned> tup) {
        auto& ppstate = thrust::get<0>(tup);
        auto& meta = thrust::get<1>(tup);
        auto& agentStat = thrust::get<2>(tup);
        if (ppstate.getWBState() == states::WBStates::D || ppstate.getWBState() == states::WBStates::S ||
            timestamp < agentStat.hospitalizedUntilTimestamp)
            return;
        const bool man = meta.getSex();
        const unsigned g = table.ageGroup(meta.getAge());
        const double draw = RandomGenerator::randomReal(1.0);
        double sum = 0.0;
        for (unsigned k = 0; k < table.kinds; k++) {
            sum += first ? scale * table.prevalence(k, man, g, meta.getPrecondIdx(), factor)
                         : factor * table.admissionChance(k, man, g, meta.getPrecondIdx());
            if (draw < sum) {
                // Days: 1, 2, 3 ... with the mean of the table. The rest of a stay has the same distribution, so it also holds for patients at the start.
                const double mean = table.meanStay[k][man][g];
                const unsigned days = mean > 1.0 ? 1 + RandomGenerator::geometric(1.0 / mean) : 1;
                agentStat.hospitalizedTimestamp = timestamp;
                agentStat.hospitalizedUntilTimestamp = timestamp + days * stepsPerDay;
                agentStat.hospitalStayKind = k;
                agentStat.hospitalLocation = std::numeric_limits<unsigned>::max();
                agentStat.hospitalForCovid = false;
                if (thrust::get<3>(tup) == tracked)
                    printf("Agent %d (%s, age %d) hospitalized for non-COVID disease, kind %d, timestamp %d-%d\n",
                        tracked, man ? "M" : "F", (int)meta.getAge(), k, timestamp, agentStat.hospitalizedUntilTimestamp);
                return;
            }
        }
    });
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::updateAgents(Timehandler& simTime) {
    PROFILE_FUNCTION();
    auto& ppstates = agents->PPValues;
    auto& agentStats = agents->agentStats;
    auto& agentMeta = agents->agentMetaData;
    auto& diagnosed = agents->diagnosed;
    unsigned timestamp = simTime.getTimestamp();
    unsigned tracked = locs->tracked;
    unsigned timeStepL = timeStep;
    float progressionScaling[MAX_STRAINS];
    float hospAgeScaling[MAX_STRAINS * NUM_AGE_BANDS];
    float symptScaling[MAX_STRAINS];
    float icuScaling[MAX_STRAINS];
    float deathScaling[MAX_STRAINS];
    assert(diseaseProgressionScaling.size() <= MAX_STRAINS);
    for (int i = 0; i < MAX_STRAINS; i++) {
        progressionScaling[i] = 1.0f;
        symptScaling[i] = 1.0f;
        icuScaling[i] = 1.0f;
        deathScaling[i] = 1.0f;
        for (int b = 0; b < NUM_AGE_BANDS; b++) {
            hospAgeScaling[i * NUM_AGE_BANDS + b] = 1.0f;
        }
    }
    for (std::size_t i = 0; i < diseaseProgressionScaling.size(); i++) {
        progressionScaling[i] = diseaseProgressionScaling[i];
    }
    for (std::size_t i = 0; i < variantHospAgeScaling.size() && i < MAX_STRAINS * NUM_AGE_BANDS; i++) {
        hospAgeScaling[i] = variantHospAgeScaling[i];
    }
    for (std::size_t i = 0; i < diseaseProgressionSymptScaling.size(); i++) {
        symptScaling[i] = diseaseProgressionSymptScaling[i];
    }
    for (std::size_t i = 0; i < diseaseProgressionICUScaling.size(); i++) {
        icuScaling[i] = diseaseProgressionICUScaling[i];
    }
    for (std::size_t i = 0; i < diseaseProgressionDeathScaling.size(); i++) {
        deathScaling[i] = diseaseProgressionDeathScaling[i];
    }

    const bool oddsScaleLocal = oddsScaleVariant;
    const float postOnsetDecayLocal = postOnsetInfectiousDecay;
    const unsigned stepsPerDayLocal = simTime.getStepsPerDay();

    thrust::for_each(
        thrust::make_zip_iterator(thrust::make_tuple(
            ppstates.begin(),
            agentMeta.begin(),
            agentStats.begin(),
            diagnosed.begin(),
            thrust::make_counting_iterator<unsigned>(0))),
        thrust::make_zip_iterator(thrust::make_tuple(
            ppstates.end(),
            agentMeta.end(),
            agentStats.end(),
            diagnosed.end(),
            thrust::make_counting_iterator<unsigned>(0) + ppstates.size())),
        [timestamp, tracked, progressionScaling, hospAgeScaling, symptScaling, icuScaling, deathScaling, timeStepL, oddsScaleLocal, postOnsetDecayLocal, stepsPerDayLocal] HD(
            thrust::tuple<PPState&, AgentMeta&, AgentStats&, bool&, unsigned> tup) {
            auto& ppstate = thrust::get<0>(tup);
            auto& meta = thrust::get<1>(tup);
            auto& agentStat = thrust::get<2>(tup);
            auto& diagnosed = thrust::get<3>(tup);
            unsigned agentID = thrust::get<4>(tup);
            const uint8_t var = ppstate.getVariant();
            const char st = ppstate.getStateIdx();
            float progScaling = 1.0f;
            float icuMult = 1.0f;
            if (st == 2) {
                // I1 -> I2 / I3 / I4 (symptomatic share scaling)
                progScaling = symptScaling[var];
            } else if (st == 4 || st == 5) {
                // I3/I4 -> I5_h / I6_h / R (single-step hospitalization scaling + optional age-band modifier + orthogonal ICU share scaling)
                const uint8_t age = meta.getAge();
                progScaling = progressionScaling[var] * hospAgeScaling[var * NUM_AGE_BANDS + ageBandOf(age)];
                icuMult = icuScaling[var] * meta.getSexIcuScaling();
            } else if (st == 7) {
                // I6_h -> D1 / R_h (death-given-ICU scaling; preserves immunity and sex scaling in meta slot 7)
                progScaling = deathScaling[var];
            }
            bool recovered = ppstate.update(
                meta.getScalingSymptoms(var, static_cast<uint8_t>(st)),
                agentStat,
                meta,
                timestamp,
                agentID,
                tracked,
                timeStepL,
                icuMult,
                meta.getScalingSymptoms(var, 7),
                progScaling,
                deathScaling[var],
                oddsScaleLocal);
            if (recovered) {
                diagnosed = false;
            } else if (postOnsetDecayLocal > 0.0f) {
                const char curSt = ppstate.getStateIdx();
                if ((curSt == 4 || curSt == 5) && agentStat.symptomOnsetTimestamp != 0xffffffffu && timestamp >= agentStat.symptomOnsetTimestamp) {
                    const float daysSinceOnset = static_cast<float>(timestamp - agentStat.symptomOnsetTimestamp)
                        / static_cast<float>(stepsPerDayLocal);
                    ppstate.reduceInfectiousness(expf(-postOnsetDecayLocal * daysSinceOnset));
                }
            }
        });
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::flagHealthcareWorkers() {
    auto& ppstates = agents->PPValues;
    auto& agentStats = agents->agentStats;

    healthcareWorker.resize(ppstates.size());
    auto* locationOffsetPtr = thrust::raw_pointer_cast(agents->locationOffset.data());
    auto* possibleTypesPtr = thrust::raw_pointer_cast(agents->possibleTypes.data());
    auto* locationTypePtr = thrust::raw_pointer_cast(locs->locType.data());
    auto* possibleLocationsPtr = thrust::raw_pointer_cast(agents->possibleLocations.data());
    auto healthworker = [locationOffsetPtr, possibleTypesPtr, possibleLocationsPtr, locationTypePtr] HD(
                            unsigned id) -> bool {
        for (unsigned long idx = locationOffsetPtr[id]; idx < locationOffsetPtr[id + 1]; idx++) {
            if (possibleTypesPtr[idx] == 4 &&
                (locationTypePtr[possibleLocationsPtr[idx]] == 12 || locationTypePtr[possibleLocationsPtr[idx]] == 14)) {
                return true;
            }
        }
        return false;
    };

    thrust::transform(
        thrust::make_counting_iterator(unsigned(0)),
        thrust::make_counting_iterator(unsigned(agentStats.size())),
        healthcareWorker.begin(),
        healthworker);

    healthcareWorkerCount = thrust::count(healthcareWorker.begin(), healthcareWorker.end(), true);
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::setupHospitalizations(const cxxopts::ParseResult& result) {
    dueWithCOVID = result["dueWithCOVID"].as<unsigned>();
    hospitalStays.kinds = 0;
    if (enableOtherDisease) {
        const std::string rates = result["otherDiseaseRates"].as<std::string>();
        if (!std::ifstream(rates).is_open()) throw CustomErrors("--otherDiseaseRates file '" + rates + "' not found (needed for --otherDisease 1; use --otherDisease 0 to leave these stays out)");
        const auto format = DECODE_JSON_FILE(rates, parser::HospitalStays);
        hospitalStays = HospitalStays::fromFormat(format, rates, hospitalStaysFactorByDay, run);
        hospitalStaysReferencePopulation = format.referencePopulation;
    }
    std::string countStr = result["totalHospitalizations"].as<std::string>();
    if (countStr.empty()) {
        return;
    }
    std::ifstream t(countStr.c_str());
    if (!t.is_open()) {
        std::cerr << "Warning: --totalHospitalizations file '" << countStr
                  << "' not found; running without daily non-COVID hospitalization targets.\n";
        return;
    }
    std::string buffer;
    const std::string what = "--totalHospitalizations file '" + countStr + "'";
    std::vector<calendar::Dated> dated;

    while (std::getline(t, buffer)) {
        if (buffer.length() == 0 || buffer.at(0) == '#') {
            continue;
        }
        if (calendar::hasDates(buffer) || !dated.empty()) {
            if (!totalHospitalizations.empty()) {
                throw CustomErrors(what + ": a file has either a date for every number (YYYY-MM-DD:number) or none");
            }
            const auto line = calendar::parseDatedLine(buffer, what);
            dated.insert(dated.end(), line.begin(), line.end());
            continue;
        }
        const auto days = splitStringInt(buffer, ',');
        totalHospitalizations.insert(totalHospitalizations.end(), days.begin(), days.end());
    }
    if (!dated.empty()) {
        run.need(what);
        calendar::checkSteps(dated, 1, what);
        totalHospitalizationsFirstDay = static_cast<unsigned>(std::max(0L, run.day(dated.front().date)));
        for (const auto& d : dated) {
            if (d.number.find_first_not_of("0123456789") != std::string::npos) throw CustomErrors(what + ": '" + d.number + "' is not a whole number");
            if (d.date >= run.start) totalHospitalizations.push_back(std::stoi(d.number));// the days before the start are over
        }
    }
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::Simulation(const cxxopts::ParseResult& result)
    : timeStep(result["deltat"].as<decltype(timeStep)>()),
      run(calendar::Run::read(result["startDate"].as<std::string>(), result["startDay"].as<unsigned>(), result.count("startDay") != 0,
          result["weeks"].as<unsigned>(), result.count("weeks") != 0, result["endDate"].as<std::string>())),
      simTime(timeStep, 0, static_cast<Days>(run.startDay), run.startDate) {
    PROFILE_FUNCTION();
    outAgentStat = result["outAgentStat"].as<std::string>();
    dateColumn = result["dateColumn"].as<unsigned>() != 0;
    if (dateColumn && !run.dated) throw CustomErrors("--dateColumn needs the start of the run as a date (--startDate YYYY-MM-DD)");
    enableOtherDisease = result["otherDisease"].as<int>();
    infectiousnessMultiplier = splitStringFloat(result["infectiousnessMultiplier"].as<std::string>(), ',');
    diseaseProgressionScaling = splitStringFloat(result["diseaseProgressionScaling"].as<std::string>(), ',');
    {
        const std::string ageScaleStr = result["variantHospAgeScaling"].as<std::string>();
        if (!ageScaleStr.empty() && ageScaleStr != "none") {
            variantHospAgeScaling = splitStringFloat(ageScaleStr, ',');
            const std::size_t expected = infectiousnessMultiplier.size() * NUM_AGE_BANDS;
            if (variantHospAgeScaling.size() == static_cast<std::size_t>(MAX_STRAINS * NUM_AGE_BANDS)
                && infectiousnessMultiplier.size() < MAX_STRAINS) {
                variantHospAgeScaling.resize(expected);
            } else if (variantHospAgeScaling.size() != expected) {
                // Seven bands were used before the 30-59 band was split into decades. A list of that
                // length must not be read as if it had nine: the values would land on wrong ages.
                const bool oldSevenBands = variantHospAgeScaling.size() == infectiousnessMultiplier.size() * 7
                    || variantHospAgeScaling.size() == static_cast<std::size_t>(MAX_STRAINS * 7);
                throw CustomErrors("--variantHospAgeScaling must have numVariants * "
                    + std::to_string(NUM_AGE_BANDS) + " entries (got " + std::to_string(variantHospAgeScaling.size())
                    + "). The bands are 0-4, 5-14, 15-29, 30-39, 40-49, 50-59, 60-69, 70-79 and 80+"
                    + (oldSevenBands ? "; a list of 7 per variant is from before 30-59 was split into 30-39, "
                                       "40-49 and 50-59. Repeat the 30-59 value for these three bands." : "."));
            }
            for (float v : variantHospAgeScaling) {
                if (v < 0.0f) {
                    throw CustomErrors("--variantHospAgeScaling entries must be non-negative");
                }
            }
        }
    }
    diseaseProgressionSymptScaling = splitStringFloat(result["diseaseProgressionSymptScaling"].as<std::string>(), ',');
    diseaseProgressionICUScaling = splitStringFloat(result["diseaseProgressionICUScaling"].as<std::string>(), ',');
    diseaseProgressionDeathScaling = splitStringFloat(result["diseaseProgressionDeathScaling"].as<std::string>(), ',');
    {
        const std::string sevMode = result["variantSeverityMode"].as<std::string>();
        if (sevMode == "linear") {
            oddsScaleVariant = false;
        } else if (sevMode == "odds") {
            oddsScaleVariant = true;
        } else {
            throw CustomErrors("Invalid --variantSeverityMode '" + sevMode + "' (expected 'linear' or 'odds')");
        }
    }
    postOnsetInfectiousDecay = result["postOnsetInfectiousDecay"].as<float>();
    if (postOnsetInfectiousDecay < 0.0f) {
        throw CustomErrors("--postOnsetInfectiousDecay must be non-negative");
    }
    diagnosticLevel = result["diags"].as<unsigned>();
    setupHospitalizations(result);
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
    if (omp_get_max_threads() == 1) {
        Util::needAgentsSortedByLocation = 0;
    }
#endif
    InfectionPolicy<Simulation>::initializeArgs(result);
    MovementPolicy<Simulation>::initializeArgs(result);
    TestingPolicy<Simulation>::initializeArgs(result);
    ClosurePolicy<Simulation>::initializeArgs(result);
    immunization = new Immunization<Simulation>(this);
    immunization->initializeArgs(result);
    agents->initializeArgs(result);
    BEGIN_PROFILING("DataProvider");
    DataProvider data{ result, run };
    END_PROFILING("DataProvider");
    try {
        std::string header = PPState_t::initTransitionMatrix(
            data.acquireProgressionMatrices(), data.acquireProgressionConfig(), infectiousnessMultiplier);
        agents->initAgentMeta(data.acquireParameters());
        locs->initLocationTypes(data.acquireLocationTypes());
        BEGIN_PROFILING("initLocations");
        auto cemeteryID = locs->initLocations(data.acquireLocations(), data.acquireLocationTypes());
        locationIdToIndex = std::move(data.acquireLocations().names);
        data.acquireLocations() = population::Locations();
        END_PROFILING("initLocations");
        locs->initializeArgs(result);
        MovementPolicy<Simulation>::init(data.acquireLocationTypes(), cemeteryID);
        this->hospitalType = data.acquireLocationTypes().hospital;
        TestingPolicy<Simulation>::init(data.acquireLocationTypes());
        auto agentTypeMapping = agents->initAgentTypes(data.acquireAgentTypes());
        agentTypeIdToIndex = agentTypeMapping;
        BEGIN_PROFILING("initAgents");
        agents->initAgents(
            data.acquireAgents(),
            agentTypeMapping,
            data.getAgentTypeLocTypes(),
            data.acquireProgressionMatrices(),
            data.acquireLocationTypes());
        END_PROFILING("initAgents");
        if (result["numagents"].as<int>() == -1) {
            // Compare the loaded population with the one the progression matrices were solved
            // against, using the record the generator writes into the config. What matters is the
            // expected burden, not the class mix alone: a population with the same comorbidity
            // classes but a different share of men carries a materially different mortality.
            const auto& prov = data.acquireProgressionConfig().populationProvenance;
            if (prov.bands.empty()) {
                std::cerr << "Note: " << result["progression"].as<std::string>()
                          << " has no populationProvenance record, so PanSim cannot check that the "
                             "loaded population matches the one its healthy baselines were solved "
                             "for. Re-run scripts/generate_grounded_transitions.py to add one.\n";
            } else {
                const std::size_t nBands = prov.bands.size();
                std::vector<std::vector<std::size_t>> male(nBands), female(nBands);
                std::vector<std::size_t> totals(nBands, 0);
                for (std::size_t b = 0; b < nBands; ++b) {
                    male[b].assign(prov.bands[b].classShares.size(), 0);
                    female[b].assign(prov.bands[b].classShares.size(), 0);
                }
                const population::Agents& people = data.acquireAgents();// without tourists if these are disabled
                // The class of each precondition name, or kNoClass when the name is not a plain class number.
                constexpr std::size_t kNoClass = std::numeric_limits<std::size_t>::max();
                std::vector<std::size_t> classOf;
                classOf.reserve(people.preCondNames.size());
                for (const auto& preCond : people.preCondNames) {
                    char* parseEnd = nullptr;
                    const long cls = std::strtol(preCond.c_str(), &parseEnd, 10);
                    const bool known = parseEnd != preCond.c_str() && *parseEnd == '\0' && cls >= 0;
                    classOf.push_back(known ? static_cast<std::size_t>(cls) : kNoClass);
                }
                for (std::size_t i = 0; i < people.size(); ++i) {
                    const int age = people.age[i];
                    for (std::size_t b = 0; b < nBands; ++b) {
                        const auto& band = prov.bands[b];
                        if (band.age.size() < 2 || age < band.age[0] || age > band.age[1]) { continue; }
                        ++totals[b];
                        const std::size_t cls = classOf[people.preCond[i]];
                        if (cls < male[b].size()) { (people.sex[i] == 'M' ? male : female)[b][cls]++; }
                        break;
                    }
                }
                // Worst band by relative difference in expected deaths per infection.
                constexpr double burdenTolerance = 0.02;
                constexpr std::size_t minBandSize = 200;
                double worstDiff = 0.0, worstLoaded = 0.0, worstRecorded = 0.0;
                std::size_t worstBand = 0;
                bool anyChecked = false, anyBurdenRecord = false;
                for (std::size_t b = 0; b < nBands; ++b) {
                    const auto& band = prov.bands[b];
                    const std::size_t nClasses = band.classShares.size();
                    if (totals[b] < minBandSize || nClasses == 0) { continue; }
                    if (band.expectedIfr <= 0.0f || band.cellIfrM.size() != nClasses
                        || band.cellIfrF.size() != nClasses) {
                        continue;// older record without the expected-burden tables
                    }
                    anyBurdenRecord = true;
                    anyChecked = true;
                    double loadedIfr = 0.0;
                    for (std::size_t c = 0; c < nClasses; ++c) {
                        loadedIfr += static_cast<double>(male[b][c]) * static_cast<double>(band.cellIfrM[c]);
                        loadedIfr += static_cast<double>(female[b][c]) * static_cast<double>(band.cellIfrF[c]);
                    }
                    loadedIfr /= static_cast<double>(totals[b]);
                    const double recordedIfr = static_cast<double>(band.expectedIfr);
                    const double diff = std::abs(loadedIfr - recordedIfr) / recordedIfr;
                    if (diff > worstDiff) {
                        worstDiff = diff;
                        worstBand = b;
                        worstLoaded = loadedIfr;
                        worstRecorded = recordedIfr;
                    }
                }
                if (anyChecked && anyBurdenRecord && worstDiff > burdenTolerance) {
                    const auto& band = prov.bands[worstBand];
                    const std::size_t nClasses = band.classShares.size();
                    double loadedMale = 0.0, loadedComorb = 0.0;
                    for (std::size_t c = 0; c < nClasses; ++c) {
                        loadedMale += static_cast<double>(male[worstBand][c]);
                        if (c > 0) { loadedComorb += static_cast<double>(male[worstBand][c] + female[worstBand][c]); }
                    }
                    loadedMale /= static_cast<double>(totals[worstBand]);
                    loadedComorb /= static_cast<double>(totals[worstBand]);
                    const double recordedComorb =
                        band.classShares.empty() ? 0.0 : 1.0 - static_cast<double>(band.classShares[0]);
                    std::cerr << "Warning: the loaded population does not match the one these progression "
                                 "matrices were solved for (" << prov.source << ", sha256 " << prov.sha256
                              << "). Largest difference in band " << band.band << ": expected deaths per "
                                 "infection " << (worstLoaded * 100.0) << "% against " << (worstRecorded * 100.0)
                              << "% in the record (" << (worstDiff * 100.0) << "%, tolerance "
                              << (burdenTolerance * 100.0) << "%); that band is " << (loadedComorb * 100.0)
                              << "% comorbid and " << (loadedMale * 100.0) << "% male, against "
                              << (recordedComorb * 100.0) << "% and "
                              << (static_cast<double>(band.maleShare) * 100.0)
                              << "% in the record. Age-band IHR/IFR targets will not hold. Re-run "
                                 "scripts/generate_grounded_transitions.py --agents <file> --out <dir> "
                                 "and point -P at <dir>.\n";
                }
            }
        }
        RandomGenerator::resize(agents->PPValues.size());
        statesHeader = header + "H\tT\tP1\tP2\tQ\tQT\tNQ\tMUT\tHOM\tVAC\tNI\tINF\tREINF\tBSTR\tIMM\tHCI\tHCE\tINFV\tINFH\tVNI";
        std::cout << statesHeader << (dateColumn ? "\tDATE" : "") << '\n';
        auto locTypes = data.acquireLocationTypes();
        homeType = locTypes.home;
        ClosurePolicy<Simulation>::init(locTypes, data.acquireClosureRules(), statesHeader);
        locs->initialize();
        immunization->initCategories();
        flagHealthcareWorkers();
    } catch (const CustomErrors& e) {
        std::cerr << e.what() << '\n';
        succesfullyInitialized = false;
    }
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
std::vector<unsigned> Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::refreshAndPrintStatistics(Timehandler& simTime, bool print) {
    PROFILE_FUNCTION();
    auto result = locs->refreshAndGetStatistic();
    if (print) {
        for (auto val : result) {
            std::cout << val << "\t";
        }
    }

    auto& ppstates = agents->PPValues;
    auto& diagnosed = agents->diagnosed;
    auto& agentStats = agents->agentStats;
    unsigned timestamp = simTime.getTimestamp();
    unsigned hospitalized = thrust::count_if(
        thrust::make_zip_iterator(thrust::make_tuple(ppstates.begin(), agentStats.begin(), diagnosed.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(ppstates.end(), agentStats.end(), diagnosed.end())),
        [timestamp] HD(thrust::tuple<PPState, AgentStats, bool> tup) {
            auto ppstate = thrust::get<0>(tup);
            auto agentStat = thrust::get<1>(tup);
            if (ppstate.getWBState() != states::WBStates::D &&
                ppstate.getWBState() != states::WBStates::S &&
                timestamp < agentStat.hospitalizedUntilTimestamp) {
                return true;
            }
            return false;
        });

    unsigned stayedHome = thrust::count_if(
        thrust::make_zip_iterator(thrust::make_tuple(agents->stayedHome.begin(), ppstates.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(agents->stayedHome.end(), ppstates.end())),
        [] HD(thrust::tuple<bool, PPState> tup) {
            return thrust::get<0>(tup) && thrust::get<1>(tup).getWBState() != states::WBStates::D;
        });
    std::vector<unsigned> stats(result);
    stats.push_back(hospitalized);
    if (print) {
        std::cout << hospitalized << "\t";
    }

    auto tests = TestingPolicy<Simulation>::getStats();
    if (print) {
        std::cout << thrust::get<0>(tests) << "\t" << thrust::get<1>(tests) << "\t" << thrust::get<2>(tests) << "\t";
    }
    stats.push_back(thrust::get<0>(tests));
    stats.push_back(thrust::get<1>(tests));
    stats.push_back(thrust::get<2>(tests));

    auto quarant = agents->getQuarantineStats(timestamp);
    if (print) {
        std::cout << thrust::get<0>(quarant) << "\t" << thrust::get<1>(quarant) << "\t" << thrust::get<2>(quarant) << "\t";
    }
    stats.push_back(thrust::get<0>(quarant));
    stats.push_back(thrust::get<1>(quarant));
    stats.push_back(thrust::get<2>(quarant));

    if (infectiousnessMultiplier.size() > 1) {
        unsigned allInfected = thrust::count_if(ppstates.begin(), ppstates.end(), [] HD(PPState state) { return state.isInfected(); });
        std::vector<unsigned> variantcounts(infectiousnessMultiplier.size() - 1);
        std::string out;
        for (int variant = 0; variant < infectiousnessMultiplier.size() - 1; variant++) {
            variantcounts[variant] = thrust::count_if(ppstates.begin(), ppstates.end(), [variant] HD(PPState state) {
                return state.isInfected() && state.getVariant() == variant + 1;
            });
            variantcounts[variant] = unsigned(double(variantcounts[variant]) / double(allInfected) * 100.0);
            if (variant > 0) {
                out += "," + std::to_string(variantcounts[variant]);
            } else {
                out = std::to_string(variantcounts[variant]);
            }
            stats.push_back(variantcounts[variant]);
        }
        if (print) {
            std::cout << out << "\t";
        }
    } else {
        if (print) {
            std::cout << unsigned(0) << "\t";
        }
        stats.push_back(unsigned(0));
    }

    if (print) {
        std::cout << stayedHome << "\t";
    }
    stats.push_back(stayedHome);

    stats.push_back(immunization->immunizedToday);
    if (print) {
        std::cout << immunization->immunizedToday << "\t";
    }

    unsigned timeStepL = timeStep;
    unsigned newInfected = thrust::count_if(agentStats.begin(), agentStats.end(), [timestamp, timeStepL] HD(AgentStats agentStat) {
        return agentStat.infectedTimestamp > timestamp - 24 * 60 / timeStepL && agentStat.infectedTimestamp <= timestamp;
    });
    stats.push_back(newInfected);
    if (print) {
        std::cout << newInfected << "\t";
    }

    unsigned infectionCount =
        thrust::count_if(agentStats.begin(), agentStats.end(), [] HD(AgentStats agentStat) { return agentStat.infectedCount > 0; });
    stats.push_back(infectionCount);
    if (print) {
        std::cout << infectionCount << "\t";
    }

    unsigned reinfectionCount = thrust::transform_reduce(
        agentStats.begin(),
        agentStats.end(),
        [] HD(AgentStats agentStat) { return unsigned(agentStat.infectedCount > 1 ? agentStat.infectedCount - 1 : 0); },
        unsigned(0),
        thrust::plus<unsigned>());
    stats.push_back(reinfectionCount);
    if (print) {
        std::cout << reinfectionCount << "\t";
    }

    unsigned boosters = thrust::transform_reduce(
        agentStats.begin(),
        agentStats.end(),
        [] HD(AgentStats agentStat) { return unsigned(agentStat.immunizationCount > 1 ? agentStat.immunizationCount - 1 : 0); },
        unsigned(0),
        thrust::plus<unsigned>());
    stats.push_back(boosters);
    if (print) {
        std::cout << boosters << "\t";
    }

    std::string out;
    for (int variant = 0; variant < infectiousnessMultiplier.size(); variant++) {
        double susceptib = thrust::transform_reduce(
            ppstates.begin(),
            ppstates.end(),
            [variant] HD(PPState state) { return 1.0 - static_cast<double>(state.getSusceptible(variant)); },
            0.0,
            thrust::plus<double>());
        unsigned immRounded = static_cast<unsigned>(std::llround(susceptib));
        if (variant == 0) {
            out = std::to_string(immRounded);
        } else {
            out += "," + std::to_string(immRounded);
        }
        stats.push_back(immRounded);
    }
    if (print) {
        std::cout << out << "\t";
    }

    auto& quarantined = agents->quarantined;
    unsigned infectedHCWorker = thrust::count_if(
        thrust::make_zip_iterator(thrust::make_tuple(healthcareWorker.begin(), ppstates.begin(), quarantined.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(healthcareWorker.end(), ppstates.end(), quarantined.end())),
        [] HD(thrust::tuple<bool, PPState, bool> tup) {
            return thrust::get<0>(tup) && (thrust::get<1>(tup).isInfected() || thrust::get<2>(tup));
        });
    unsigned exposedHCWorker = thrust::count_if(
        thrust::make_zip_iterator(thrust::make_tuple(healthcareWorker.begin(), agentStats.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(healthcareWorker.end(), agentStats.end())),
        [timestamp, timeStepL] HD(thrust::tuple<bool, AgentStats> tup) {
            return thrust::get<0>(tup) &&
                (thrust::get<1>(tup).infectedTimestamp > timestamp - 24 * 60 / timeStepL &&
                    thrust::get<1>(tup).infectedTimestamp <= timestamp);
        });
    stats.push_back((unsigned)(infectedHCWorker * 100) / MAX(1, healthcareWorkerCount));
    stats.push_back((unsigned)exposedHCWorker);
    if (print) {
        std::cout << (unsigned)(infectedHCWorker * 100) / MAX(1, healthcareWorkerCount) << "\t";
        std::cout << (unsigned)exposedHCWorker << "\t";
    }

    unsigned countInf;
    for (int variant = 0; variant < infectiousnessMultiplier.size(); variant++) {
        countInf = thrust::count_if(agentStats.begin(), agentStats.end(), [variant] HD(AgentStats stats) {
            return ((1 << variant) & stats.variant) ? true : false;
        });
        if (variant == 0) {
            out = std::to_string(unsigned(countInf));
        } else {
            out += "," + std::to_string(unsigned(countInf));
        }
        stats.push_back((unsigned)countInf);
    }
    if (print) {
        std::cout << out << "\t";
    }

    unsigned hospitalTypeLocal = hospitalType;
    unsigned infInHosp = thrust::count_if(
        thrust::make_zip_iterator(
            thrust::make_tuple(ppstates.begin(), thrust::make_permutation_iterator(locs->locType.begin(), agents->location.begin()))),
        thrust::make_zip_iterator(
            thrust::make_tuple(ppstates.end(), thrust::make_permutation_iterator(locs->locType.begin(), agents->location.end()))),
        [hospitalTypeLocal] HD(thrust::tuple<PPState, unsigned> tup) {
            return (thrust::get<0>(tup).isInfected() && thrust::get<1>(tup) == hospitalTypeLocal);
        });
    stats.push_back(infInHosp);
    if (print) {
        std::cout << infInHosp << "\t";
    }

    unsigned vaccNotInf = thrust::count_if(agentStats.begin(), agentStats.end(), [] HD(AgentStats agentStat) {
        return agentStat.infectedCount == 0 && agentStat.immunizationCount > 0;
    });
    stats.push_back(vaccNotInf);
    if (print) {
        std::cout << vaccNotInf;
        if (dateColumn) std::cout << '\t' << calendar::text(run.start + timestamp / simTime.getStepsPerDay());
        std::cout << '\n';
    }

    return stats;
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
std::vector<unsigned> Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::countVariantCases() {
    auto& ppstates = agents->PPValues;
    std::vector<unsigned> variantCounts;
    for (int variant = 0; variant < infectiousnessMultiplier.size(); variant++) {
        variantCounts.push_back(thrust::count_if(ppstates.begin(), ppstates.end(), [variant] HD(PPState state) {
            return state.isInfected() && state.getVariant() == variant;
        }));
    }
    return variantCounts;
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType, TypeOfLocation, PPState, AgentMeta, MovementPolicy, InfectionPolicy, TestingPolicy, ClosurePolicy>::processFlags(
    char **argv, int argc) {
    for (int i = 0; i < argc; i++) {
        std::string flag = argv[i];
        std::string prefix = flag.substr(0, 2);

        if (prefix == "TP") {
            if (diagnosticLevel > 0) {
                std::cout << "Testing policy " << flag << std::endl;
            }
            if (flag == "TPdef") {
                updateTestingProbs("0.00005,0.01,0.0005,0.0005,0.005,0.05");
            } else if (flag == "TP015") {
                updateTestingProbs("0.00005,0.2,0.04,0.04,0.005,0.05");
            } else if (flag == "TP035") {
                updateTestingProbs("0.00005,1.0,0.2,0.2,0.005,0.05");
            }
        } else if (prefix == "PL") {
            if (diagnosticLevel > 0) {
                std::cout << "Location closures " << flag << std::endl;
            }
            if (flag == "PLNONE" || flag == "PL0") {
                const bool shouldOpen = flag == "PLNONE";
                int fixListArr[4] = {5, 6, 22, 44};
                thrust::for_each(
                    thrust::make_zip_iterator(thrust::make_tuple(locs->locType.begin(), locs->states.begin(), locs->essential.begin())),
                    thrust::make_zip_iterator(thrust::make_tuple(locs->locType.end(), locs->states.end(), locs->essential.end())),
                    [fixListArr, shouldOpen] HD(thrust::tuple<unsigned&, bool&, uint8_t&> tup) {
                        auto& type = thrust::get<0>(tup);
                        auto& isOpen = thrust::get<1>(tup);
                        auto& isEssential = thrust::get<2>(tup);
                        if (isEssential == 1) {
                            return;
                        }
                        for (unsigned idx = 0; idx < 4; idx++) {
                            if (type == fixListArr[idx]) {
                                isOpen = shouldOpen;
                            }
                        }
                    });
            }
        } else if (prefix == "CF") {
            if (diagnosticLevel > 0) {
                std::cout << "Curfew policy: " << flag << std::endl;
            }
            if (flag == "CFNONE") {
                toggleCurfew(false, 0, 0);
            } else if (flag == "CF2000-0500") {
                toggleCurfew(true, 20 * 60, 5 * 60);
            }
        } else if (prefix == "SO") {
            if (diagnosticLevel > 0) {
                std::cout << "School age restriction: " << flag << std::endl;
            }
            if (flag == "SONONE") {
                setSchoolAgeRestriction(99);
            } else if (flag == "SO12") {
                setSchoolAgeRestriction(12);
            } else if (flag == "SO3") {
                setSchoolAgeRestriction(3);
            }
        } else if (prefix == "QU") {
            if (diagnosticLevel > 0) {
                std::cout << "Quarantine policy: " << flag << std::endl;
            }
            if (flag == "QU0") {
                quarantinePolicy(0);
            } else if (flag == "QU1") {
                quarantinePolicy(1);
            } else if (flag == "QU2") {
                quarantinePolicy(2);
            } else if (flag == "QU3") {
                quarantinePolicy(3);
            }
        } else if (prefix == "MA") {
            if (flag == "MA1.0") {
                if (currentMaskValue != 1.0) {
                    if (diagnosticLevel > 0) {
                        std::cout << "Masks at 100%" << std::endl;
                    }
                    double currentMaskValue_local = currentMaskValue;
                    int homeType_l = homeType;
                    thrust::for_each(
                        thrust::make_zip_iterator(thrust::make_tuple(locs->locType.begin(), locs->infectiousness.begin())),
                        thrust::make_zip_iterator(thrust::make_tuple(locs->locType.end(), locs->infectiousness.end())),
                        [currentMaskValue_local, homeType_l] HD(thrust::tuple<unsigned&, float&> tup) {
                            auto& type = thrust::get<0>(tup);
                            auto& infectiousness = thrust::get<1>(tup);
                            if (type != homeType_l) {
                                infectiousness = infectiousness / currentMaskValue_local;
                            }
                        });
                    currentMaskValue = 1.0;
                }
            } else if (flag == "MA0.8") {
                if (currentMaskValue != 0.8) {
                    if (diagnosticLevel > 0) {
                        std::cout << "Masks at 80%" << std::endl;
                    }
                    currentMaskValue = 0.8;
                    double currentMaskValue_local = currentMaskValue;
                    int homeType_l = homeType;
                    thrust::for_each(
                        thrust::make_zip_iterator(thrust::make_tuple(locs->locType.begin(), locs->infectiousness.begin())),
                        thrust::make_zip_iterator(thrust::make_tuple(locs->locType.end(), locs->infectiousness.end())),
                        [currentMaskValue_local, homeType_l] HD(thrust::tuple<unsigned&, float&> tup) {
                            auto& type = thrust::get<0>(tup);
                            auto& infectiousness = thrust::get<1>(tup);
                            if (type != homeType_l) {
                                infectiousness = infectiousness * currentMaskValue_local;
                            }
                        });
                }
            }
        }
    }
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType, TypeOfLocation, PPState, AgentMeta, MovementPolicy, InfectionPolicy, TestingPolicy, ClosurePolicy>::runSimulation() {
    std::vector<unsigned> variantCounts;
    if (!succesfullyInitialized) {
        return;
    }
    PROFILE_FUNCTION();
    const unsigned endStep = run.days * simTime.getStepsPerDay();
    while (simTime.getTimestamp() < endStep) {
        if (simTime.isMidnight()) {
            BEGIN_PROFILING("midnight")
            if (simTime.getTimestamp() > 0) {
                TestingPolicy<Simulation>::performTests(simTime, timeStep);
            }
            if (simTime.getTimestamp() > 0) {
                updateAgents(simTime);
            }
            immunization->update(simTime, timeStep);
            if (enableOtherDisease) {
                otherDisease(simTime, timeStep);
            }
            auto stats = refreshAndPrintStatistics(simTime);
            ClosurePolicy<Simulation>::midnight(simTime, timeStep, stats);
            MovementPolicy<Simulation>::planLocations(simTime, timeStep);
            variantCounts = countVariantCases();
            END_PROFILING("midnight")
        }
        MovementPolicy<Simulation>::movement(simTime, timeStep);
        ClosurePolicy<Simulation>::step(simTime, timeStep);
        for (int variant = 0; variant < infectiousnessMultiplier.size(); variant++) {
            if (variantCounts[variant] > 0) {
                InfectionPolicy<Simulation>::infectionsAtLocations(simTime, timeStep, variant);
            }
        }
        ++simTime;
    }
    agents->printAgentStatJSON(outAgentStat);
    InfectionPolicy<Simulation>::finalize();
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
std::vector<unsigned> Simulation<PositionType,
    TypeOfLocation,
    PPState,
    AgentMeta,
    MovementPolicy,
    InfectionPolicy,
    TestingPolicy,
    ClosurePolicy>::runForDay(int argc, char **args) {
    std::vector<unsigned> variantCounts;

    PROFILE_FUNCTION();
    processFlags(args, argc);
    auto stats = refreshAndPrintStatistics(simTime, false);
    ClosurePolicy<Simulation>::midnight(simTime, timeStep, stats);
    MovementPolicy<Simulation>::planLocations(simTime, timeStep);
    variantCounts = countVariantCases();

    unsigned stepsPerDay = simTime.getStepsPerDay();
    for (unsigned i = 0; i < stepsPerDay; i++) {
        MovementPolicy<Simulation>::movement(simTime, timeStep);
        ClosurePolicy<Simulation>::step(simTime, timeStep);
        for (int variant = 0; variant < infectiousnessMultiplier.size(); variant++) {
            if (variantCounts[variant] > 0) {
                InfectionPolicy<Simulation>::infectionsAtLocations(simTime, timeStep, variant);
            }
        }
        ++simTime;
    }

    BEGIN_PROFILING("midnight")
    if (simTime.getTimestamp() > 0) {
        TestingPolicy<Simulation>::performTests(simTime, timeStep);
    }
    if (simTime.getTimestamp() > 0) {
        updateAgents(simTime);
    }
    immunization->update(simTime, timeStep);
    if (enableOtherDisease) {
        otherDisease(simTime, timeStep);
    }
    stats = refreshAndPrintStatistics(simTime);
    END_PROFILING("midnight")

    return stats;
}

template<typename PositionType,
    typename TypeOfLocation,
    typename PPState,
    typename AgentMeta,
    template<typename>
    typename MovementPolicy,
    template<typename>
    typename InfectionPolicy,
    template<typename>
    typename TestingPolicy,
    template<typename>
    typename ClosurePolicy>
void Simulation<PositionType, TypeOfLocation, PPState, AgentMeta, MovementPolicy, InfectionPolicy, TestingPolicy, ClosurePolicy>::finalize() {
    agents->printAgentStatJSON(outAgentStat);
    InfectionPolicy<Simulation>::finalize();
}

template class Simulation<config::PositionType,
    config::TypeOfLocation,
    config::PPStates,
    BasicAgentMeta,
    RealMovement,
    BasicInfection,
    DetailedTesting,
    RuleClosure>;
