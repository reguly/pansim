#pragma once
#include <cstdint>
#include <limits>
#include <iostream>

class AgentStats {
public:
    unsigned infectedTimestamp = std::numeric_limits<unsigned>::max();
    unsigned infectedLocation = 0;
    unsigned infectorId = std::numeric_limits<unsigned>::max();
    float shedMultiplier = 1.0f;
    float breakthroughInfMultiplier = 1.0f;
    unsigned infectedOccupancy = 0;
    float infectiousPresent = 0.0f;
    float infectorShed = 1.0f;
    unsigned infectorInfectedTimestamp = std::numeric_limits<unsigned>::max();
    unsigned symptomOnsetTimestamp = std::numeric_limits<unsigned>::max();
    unsigned worstStateTimestamp = 0;
    unsigned worstStateEndTimestamp = 0;
    unsigned otherDeathTimestamp = std::numeric_limits<unsigned>::max();// death from a cause other than COVID, max: none
    unsigned diagnosedTimestamp = 0;
    unsigned quarantinedTimestamp = 0;
    unsigned quarantinedUntilTimestamp = 0;
    unsigned daysInQuarantine = 0;
    unsigned hospitalizedTimestamp = 0;
    unsigned hospitalizedUntilTimestamp = 0;
    unsigned hospitalLocation = std::numeric_limits<unsigned>::max();// ward of the present stay in hospital, max: none
    unsigned immunizationTimestamp = 0;
    unsigned recoveredTimestamp = std::numeric_limits<unsigned>::max();
    unsigned variant = 0;
    uint8_t immunizationCount = 0;
    uint8_t vaccineProduct = 0;
    int8_t infectorState = -1;
    uint8_t infectedCount = 0;
    char worstState = 0;
    uint8_t hospitalStayKind = 0;// 0 short, 1 long (HospitalStays); COVID counts as short
    bool hospitalForCovid = false;// the present stay is for COVID
    friend std::ostream& operator<<(std::ostream& os, const AgentStats& s);
};
