#pragma once
#include <string>
#include "datatypes.h"
#include "agentStats.h"

class AgentStatOutput {
public:
    // One JSON record per agent, written in pieces by all threads.
    static void write(const std::string& fileName, const thrust::device_vector<AgentStats>& stats);
};
