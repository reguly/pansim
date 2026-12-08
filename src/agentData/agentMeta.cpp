#include "agentMeta.h"
#include "customExceptions.h"
#include "JSONDecoder.h"
#include <limits>
#include <algorithm>

BasicAgentMeta::AgeInterval::AgeInterval(parser::Parameters::Age in)
    : symptoms(static_cast<float>(in.symptoms)),
      transmission(static_cast<float>(in.transmission)),
      susceptibility(static_cast<float>(in.susceptibility)) {
    if (in.from < 0) { throw IOParameters::NegativeFrom(); }
    from = in.from;
    if (in.to < 0) {
        to = std::numeric_limits<decltype(to)>::max();
    } else {
        to = in.to;
    }
    if (to < from) { throw IOParameters::NegativeInterval(from, to); }
}

float BasicAgentMeta::AgeInterval::getSymptoms() const { return symptoms; }

float BasicAgentMeta::AgeInterval::getTransmission() const { return transmission; }

float BasicAgentMeta::AgeInterval::getSusceptibility() const { return susceptibility; }

std::array<BasicAgentMeta::SexScaling, 2> BasicAgentMeta::sexScaling;
std::vector<BasicAgentMeta::AgeInterval> BasicAgentMeta::ageScaling;
std::map<std::string, float> BasicAgentMeta::preConditionScaling;

// init the three static variables with the data coming from parameters json file
void BasicAgentMeta::initData(const parser::Parameters& inputData) {
    // init the scaling based on sex
    if (inputData.sex.size() != 2) { throw IOParameters::NotBinary(); }
    for (unsigned i = 0; i < sexScaling.size(); ++i) {
        if (!(inputData.sex[i].name == "F" || inputData.sex[i].name == "M")) { throw IOParameters::WrongGenderName(); }
        SexScaling entry;
        entry.name = inputData.sex[i].name[0];
        entry.symptoms = static_cast<float>(inputData.sex[i].symptoms);
        entry.hospitalization = inputData.sex[i].hospitalization >= 0.0
            ? static_cast<float>(inputData.sex[i].hospitalization)
            : entry.symptoms;
        entry.icu = inputData.sex[i].icu >= 0.0
            ? static_cast<float>(inputData.sex[i].icu)
            : 1.0f;
        entry.death = inputData.sex[i].death >= 0.0
            ? static_cast<float>(inputData.sex[i].death)
            : entry.symptoms;
        sexScaling[i] = entry;
    }
    if (sexScaling[0].name == sexScaling[1].name) { throw IOParameters::WrongGenderName(); }
    if (sexScaling[0].name == 'M') { std::swap(sexScaling[0], sexScaling[1]); }

    // init the scalings based on age (clear first so repeated initData in unit tests is safe)
    ageScaling.clear();
    ageScaling.reserve(inputData.age.size());
    for (auto ageInter : inputData.age) { ageScaling.emplace_back(ageInter); }

    // init the scaling coming from pre-conditions
    preConditionScaling.clear();
    for (const auto& cond : inputData.preCondition) {
        preConditionScaling.emplace(std::make_pair(cond.ID, static_cast<float>(cond.symptoms)));
    }
}

BasicAgentMeta::BasicAgentMeta() {
    for (int i = 0; i < MAX_STRAINS * NUM_SCALING_SLOTS; ++i) { scalingSymptoms[i] = 1.0f; }
    for (int i = 0; i < MAX_STRAINS; ++i) { breakthroughInfScaling[i] = 1.0f; }
}

BasicAgentMeta::BasicAgentMeta(char gender, unsigned age, std::string preCondition) {
    scalingAgeSex = 1.0f;
    scalingAgeSexHosp = 1.0f;
    scalingAgeSexIcu = 1.0f;
    scalingAgeSexDeath = 1.0f;
    ageSusceptibility = 1.0f;
    ageTransmission = 1.0f;

    // modify based on gender
    unsigned sexIdx = 0;
    if (gender == 'F') {
        sexIdx = 0;
        this->sex = false;
    } else if (gender == 'M') {
        sexIdx = 1;
        this->sex = true;
    } else {
        throw IOAgents::InvalidGender(std::to_string(gender));
    }
    scalingAgeSex *= sexScaling[sexIdx].symptoms;
    scalingAgeSexHosp *= sexScaling[sexIdx].hospitalization;
    scalingAgeSexIcu *= sexScaling[sexIdx].icu;
    scalingAgeSexDeath *= sexScaling[sexIdx].death;

    this->age = static_cast<uint8_t>(age);
    // modify based on age
    auto it = std::find(ageScaling.begin(), ageScaling.end(), age);
    if (it == ageScaling.end()) { throw IOAgents::NotDefinedAge(age); }
    float ageSympt = it->getSymptoms();
    scalingAgeSex *= ageSympt;
    scalingAgeSexHosp *= ageSympt;
    scalingAgeSexDeath *= ageSympt;
    ageSusceptibility = it->getSusceptibility();
    ageTransmission = it->getTransmission();

    // modify based on pre-condition
    auto itMap = preConditionScaling.find(preCondition);
    if (itMap == preConditionScaling.end()) { throw IOAgents::NotDefinedCondition(preCondition); }
    preCondIdx = static_cast<uint8_t>(std::stoi(preCondition));
    scalingAgeSex *= itMap->second;
    scalingAgeSexHosp *= itMap->second;
    scalingAgeSexDeath *= itMap->second;

    for (uint8_t v = 0; v < MAX_STRAINS; ++v) {
        breakthroughInfScaling[v] = 1.0f;
        scalingSymptoms[v * NUM_SCALING_SLOTS + 0] = scalingAgeSex;
        scalingSymptoms[v * NUM_SCALING_SLOTS + 1] = scalingAgeSexHosp;
        scalingSymptoms[v * NUM_SCALING_SLOTS + 2] = scalingAgeSexDeath;
    }
}

void HD BasicAgentMeta::setScalingSymptoms(float scaling, uint8_t state, uint8_t variant) {
    if (variant >= MAX_STRAINS) return;
    if (state == 2) {
        scalingSymptoms[variant * NUM_SCALING_SLOTS + 0] = scalingAgeSex * scaling;
    } else if (state == 4 || state == 5) {
        scalingSymptoms[variant * NUM_SCALING_SLOTS + 1] = scalingAgeSexHosp * scaling;
    } else if (state == 7) {
        scalingSymptoms[variant * NUM_SCALING_SLOTS + 2] = scalingAgeSexDeath * scaling;
    }
}

float HD BasicAgentMeta::getScalingSymptoms(uint8_t variant, uint8_t state) const {
    if (variant >= MAX_STRAINS) return scalingAgeSex;
    if (state == 2) {
        return scalingSymptoms[variant * NUM_SCALING_SLOTS + 0];
    }
    if (state == 4 || state == 5) {
        return scalingSymptoms[variant * NUM_SCALING_SLOTS + 1];
    }
    if (state == 7) {
        return scalingSymptoms[variant * NUM_SCALING_SLOTS + 2];
    }
    return scalingAgeSex;
}

void HD BasicAgentMeta::setBreakthroughInfScaling(float scaling, uint8_t variant) {
    if (variant < MAX_STRAINS) {
        breakthroughInfScaling[variant] = scaling;
    }
}

float HD BasicAgentMeta::getBreakthroughInfScaling(uint8_t variant) const {
    return (variant < MAX_STRAINS) ? breakthroughInfScaling[variant] : 1.0f;
}

uint8_t HD BasicAgentMeta::getAge() const { return age; }

bool HD BasicAgentMeta::getSex() const { return sex; }

uint8_t HD BasicAgentMeta::getPrecondIdx() const { return preCondIdx; }
