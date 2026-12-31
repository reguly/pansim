#pragma once
#include "calendar.h"
#include "datatypes.h"
#include "agentsList.h"
#include "locationList.h"
#include "timeHandler.h"
#include "customExceptions.h"
#include "globalStates.h"
#include "statistics.h"
#include "timing.h"
#include "util.h"
#include "npiMovement.h"
#include <map>
#include <cxxopts.hpp>
#include "dataProvider.h"
#include "immunization.h"
#include "smallTools.h"
#include "hospitalStays.h"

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
class Simulation
    : private MovementPolicy<Simulation<PositionType,
          TypeOfLocation,
          PPState,
          AgentMeta,
          MovementPolicy,
          InfectionPolicy,
          TestingPolicy,
          ClosurePolicy>>
    , InfectionPolicy<Simulation<PositionType,
          TypeOfLocation,
          PPState,
          AgentMeta,
          MovementPolicy,
          InfectionPolicy,
          TestingPolicy,
          ClosurePolicy>>
    , TestingPolicy<Simulation<PositionType,
          TypeOfLocation,
          PPState,
          AgentMeta,
          MovementPolicy,
          InfectionPolicy,
          TestingPolicy,
          ClosurePolicy>>
    , ClosurePolicy<Simulation<PositionType,
          TypeOfLocation,
          PPState,
          AgentMeta,
          MovementPolicy,
          InfectionPolicy,
          TestingPolicy,
          ClosurePolicy>> {

public:
    using PPState_t = PPState;
    using AgentMeta_t = AgentMeta;
    using LocationType = LocationsList<Simulation>;
    using PositionType_t = PositionType;
    using TypeOfLocation_t = TypeOfLocation;
    using AgentListType = AgentList<PPState_t, AgentMeta_t, LocationType>;

    // private:
    AgentListType* agents = AgentListType::getInstance();
    LocationType* locs = LocationType::getInstance();
    unsigned timeStep;
    calendar::Run run;// start and length
    bool succesfullyInitialized = true;
    std::string outAgentStat;
    std::string statesHeader;
    int enableOtherDisease = 1;
    unsigned hospitalType;
    Immunization<Simulation>* immunization;
    std::vector<float> infectiousnessMultiplier;
    std::vector<float> diseaseProgressionScaling;
    std::vector<float> variantHospAgeScaling;
    std::vector<float> diseaseProgressionSymptScaling;
    std::vector<float> diseaseProgressionICUScaling;
    std::vector<float> diseaseProgressionDeathScaling;
    bool oddsScaleVariant = false;
    float postOnsetInfectiousDecay = 0.0f;
    Timehandler simTime;
    thrust::device_vector<bool> healthcareWorker;
    unsigned healthcareWorkerCount;
    std::vector<int> totalHospitalizations;
    unsigned totalHospitalizationsFirstDay = 0;// day of the run of the first number
    bool dateColumn = false;
    HospitalStays hospitalStays;
    std::vector<double> hospitalStaysFactorByDay;
    double hospitalStaysReferencePopulation = 0.0;
    unsigned dueWithCOVID;
    double currentMaskValue = 1.0;
    std::map<unsigned, unsigned> agentTypeIdToIndex;// agent type ID (agentTypes.json) -> internal index
    population::NameIndex locationIdToIndex;// location ID (locations file) -> internal index
    int diagnosticLevel;
    unsigned homeType;

    friend class MovementPolicy<Simulation>;
    friend class InfectionPolicy<Simulation>;
    friend class TestingPolicy<Simulation>;
    friend class ClosurePolicy<Simulation>;

    static void addProgramParameters(cxxopts::Options& options) {
        options.add_options()("otherDisease",
            "Enable (1) or disable (0) non-COVID related hospitalization and sudden death ",
            cxxopts::value<int>()->default_value("1"))
            ("infectiousnessMultiplier",
            "infectiousness multiplier for original strain and variants ",
            cxxopts::value<std::string>()->default_value("1.0,1.5,1.9,2.0,2.5,3.0,3.0"))
            ("diseaseProgressionScaling",
            "disease progression scaling for hospitalization (I3/I4 -> I5_h/I6_h) for original strain and variants ",
            cxxopts::value<std::string>()->default_value("1.0,1.48,2.50,0.65,0.60,0.72,0.72"))
            ("variantHospAgeScaling",
            "row-major [numVariants x 9] age-band multipliers on hospitalization scaling for bands [0-4,5-14,15-29,30-39,40-49,50-59,60-69,70-79,80+] ('none' or empty = 1.0)",
            cxxopts::value<std::string>()->default_value(
                "1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,"
                "1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,"
                "1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,"
                "3.8,2.2,1.2,1.0,1.0,1.0,0.9,0.95,1.0,"
                "3.8,2.2,1.2,1.0,1.0,1.0,0.9,0.95,1.0,"
                "3.8,2.2,1.2,1.0,1.0,1.0,0.9,0.95,1.0,"
                "3.8,2.2,1.2,1.0,1.0,1.0,0.9,0.95,1.0"))
            ("diseaseProgressionSymptScaling",
            "disease progression scaling for symptomatic probability (I1 -> I3/I4) for original strain and variants ",
            cxxopts::value<std::string>()->default_value("1.0,1.0,1.0,1.0,1.0,1.0,1.0"))
            ("diseaseProgressionICUScaling",
            "conditional ICU share scaling P(I6_h|hosp) preserving total IHR for original strain and variants ",
            cxxopts::value<std::string>()->default_value("1.0,1.0,1.0,0.80,0.76,0.80,0.80"))
            ("diseaseProgressionDeathScaling",
            "disease progression scaling for death (I6_h -> D1) for original strain and variants ",
            cxxopts::value<std::string>()->default_value("1.0,1.07,1.12,1.0,1.0,1.0,1.0"))
            ("variantSeverityMode",
            "how variant severity multipliers scale baseline probabilities: odds (default) or linear",
            cxxopts::value<std::string>()->default_value("odds"))
            ("postOnsetInfectiousDecay",
            "optional exponential daily decay rate (per day) applied to I3/I4 infectiousness after symptom onset (0.0 = flat step, default)",
            cxxopts::value<float>()->default_value("0.0"))
            ("startDay",
            "day of the week to start the simulation with (Monday is 0); not needed if --startDate is a date",
            cxxopts::value<unsigned>()->default_value("2"))
            ("startDate",
            "first day of the simulation: a date YYYY-MM-DD, or days into the year (Jan 1 is 0)",
            cxxopts::value<std::string>()->default_value("267"))
            ("endDate",
            "last day of the simulation, YYYY-MM-DD, in place of --weeks (needs a date as --startDate)",
            cxxopts::value<std::string>()->default_value(""))
            ("dateColumn",
            "1: the daily output has a last column DATE (needs a date as --startDate)",
            cxxopts::value<unsigned>()->default_value("0"))
            ("totalHospitalizations",
            "people in hospital for any reason on every day, in the reference population of --otherDiseaseRates",
            cxxopts::value<std::string>()->default_value("inputConfigFiles/dailyHospitalizationTargets.txt"))
            ("otherDiseaseRates",
            "JSON file with the hospital stays for causes other than COVID (used with --otherDisease 1)",
            cxxopts::value<std::string>()->default_value("inputConfigFiles/otherHospitalStays_HU2019.json"))
            ("dueWithCOVID",
            "total hospitalization target should be reached with 0 - unrelated+due to COVID, or 1 - unrelated+with COVID",
            cxxopts::value<unsigned>()->default_value("0"));

        InfectionPolicy<Simulation>::addProgramParameters(options);
        MovementPolicy<Simulation>::addProgramParameters(options);
        TestingPolicy<Simulation>::addProgramParameters(options);
        ClosurePolicy<Simulation>::addProgramParameters(options);
        AgentListType::addProgramParameters(options);
        Immunization<Simulation>::addProgramParameters(options);
    }

    void otherDisease(Timehandler& simTime, unsigned timeStep);

    void updateAgents(Timehandler& simTime);

    std::vector<unsigned> refreshAndPrintStatistics(Timehandler& simTime, bool print = true);

    void flagHealthcareWorkers();

    void setupHospitalizations(const cxxopts::ParseResult& result);

public:
    explicit Simulation(const cxxopts::ParseResult& result);

    std::vector<unsigned> countVariantCases();
    void processFlags(char **argv, int argc);
    void runSimulation();
    std::vector<unsigned> runForDay(int argc, char **args);
    void finalize();

    void toggleCurfew(bool enable, unsigned curfewBegin, unsigned curfewEnd) {
        MovementPolicy<Simulation>::enableCurfew = enable;
        MovementPolicy<Simulation>::curfewBegin = curfewBegin;
        MovementPolicy<Simulation>::curfewEnd = curfewEnd;
        MovementPolicy<Simulation>::curfewTimeConverted = false;
    }
    void setSchoolAgeRestriction(unsigned limit) { MovementPolicy<Simulation>::schoolAgeRestriction = limit; }
    void toggleHolidayMode(bool enable) { MovementPolicy<Simulation>::holidayModeActive = enable; }
    void toggleQuarantineImmune(bool enable) { MovementPolicy<Simulation>::quarantineImmuneActive = enable; }
    void toggleLockdownNonvacc(bool enable) { MovementPolicy<Simulation>::lockdownNonvaccActive = enable; }
    // Typed interventions (docs/INTERVENTIONS.md)
    void setNpiMovement(const npi::MovementRules& rules) { MovementPolicy<Simulation>::setNpiMovementRules(rules); }
    // Region codes (bits) of every location and of every agent's home, for typed rules with a "scope".
    void setNpiScopes(const thrust::host_vector<uint64_t>& locationScope, const thrust::host_vector<uint64_t>& agentScope) {
        MovementPolicy<Simulation>::npiLocationScope = locationScope;
        MovementPolicy<Simulation>::npiAgentScope = agentScope;
    }
    void quarantinePolicy(unsigned newQP) { MovementPolicy<Simulation>::quarantinePolicy = newQP; }
    // nullptr: back to the values from the command line
    void setWorkContacts(const npi::WorkContacts* w) { MovementPolicy<Simulation>::setWorkContacts(w); }
    void updateTestingProbs(const std::string &probs) {TestingPolicy<Simulation>::updateTestingProbs(probs);};
    [[nodiscard]] double getSheddingShape() const { return InfectionPolicy<Simulation>::getSheddingShape(); }
    [[nodiscard]] const float* getTraitInfectiousnessPtr() const { return InfectionPolicy<Simulation>::getTraitInfectiousnessPtr(); }
    Timehandler& getSimTime() { return simTime; }
};
