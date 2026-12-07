#pragma once
#include "datatypes.h"
#include "timing.h"


#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
template<typename UnaryFunction, typename Count_t, typename PPState_t>
__global__ void reduce_by_location_kernel(unsigned* locationListOffsetsPtr,
    unsigned* locationAgentListPtr,
    Count_t* fullInfectedCountsPtr,
    PPState_t* PPValuesPtr,
    unsigned numLocations,
    UnaryFunction lam) {
    unsigned l = threadIdx.x + blockIdx.x * blockDim.x;
    if (l < numLocations) {
        for (unsigned agent = locationListOffsetsPtr[l]; agent < locationListOffsetsPtr[l + 1]; agent++) {
            fullInfectedCountsPtr[l] += lam(PPValuesPtr[locationAgentListPtr[agent]]);
        }
    }
}
template<typename UnaryFunction, typename Count_t, typename PPState_t>
__global__ void reduce_by_location_kernel_atomics(const unsigned* agentLocationsPtr,
    Count_t* fullInfectedCountsPtr,
    PPState_t* PPValuesPtr,
    unsigned numAgents,
    UnaryFunction lam) {
    unsigned agent = threadIdx.x + blockIdx.x * blockDim.x;
    if (agent < numAgents) { atomicAdd(&fullInfectedCountsPtr[agentLocationsPtr[agent]], lam(PPValuesPtr[agent])); }
}

#endif

class Util {
public:
    static int needAgentsSortedByLocation;
    static thrust::device_vector<unsigned> reduced_keys;
    static thrust::device_vector<unsigned> reduced_values_unsigned;
    static thrust::device_vector<float> reduced_values_float;
    template <typename Count_t>
    static thrust::device_vector<Count_t>& getBuffer(Count_t valtype);
    // Frees the static reduction buffers. Call before the program exits: static device vectors destroyed after
    // the CUDA runtime has unloaded abort with cudaErrorCudartUnloading.
    static void releaseBuffers();
    static void updatePerLocationAgentLists(const thrust::device_vector<unsigned>& locationOfAgents,
        thrust::device_vector<unsigned>& locationIdsOfAgents,
        thrust::device_vector<unsigned>& locationAgentList,
        thrust::device_vector<unsigned>& locationListOffsets);


template<typename UnaryFunction, typename Count_t, typename PPState_t>
static void reduce_by_location(thrust::device_vector<unsigned>& locationListOffsets,
    thrust::device_vector<unsigned>& locationAgentList,
    thrust::device_vector<Count_t>& fullInfectedCounts,
    thrust::device_vector<PPState_t>& PPValues,
    const thrust::device_vector<unsigned>& agentLocations,
    thrust::device_vector<unsigned>& locationIdsOfAgents,
    UnaryFunction lam) {
    unsigned numLocations = locationListOffsets.size() - 1;
    unsigned* locationListOffsetsPtr = thrust::raw_pointer_cast(locationListOffsets.data());
    Count_t* fullInfectedCountsPtr = thrust::raw_pointer_cast(fullInfectedCounts.data());
    PPState_t* PPValuesPtr = thrust::raw_pointer_cast(PPValues.data());
    const unsigned* agentLocationsPtr = thrust::raw_pointer_cast(agentLocations.data());
    unsigned* locationAgentListPtr = thrust::raw_pointer_cast(locationAgentList.data());
    unsigned numAgents = PPValues.size();
    
    PROFILE_FUNCTION();

    if (numLocations == 1) {
        fullInfectedCounts[0] = thrust::reduce(thrust::make_transform_iterator(PPValues.begin(), lam),
            thrust::make_transform_iterator(PPValues.end(), lam),
            (Count_t)0.0f);
    } else {

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
        if (omp_get_max_threads() == 1) {
            for (unsigned agent = 0; agent < numAgents; agent++) {
                fullInfectedCountsPtr[agentLocationsPtr[agent]] += lam(PPValuesPtr[agent]);
            }
        } else {
            #pragma omp parallel for
            for (unsigned l = 0; l < numLocations; l++) {
                for (unsigned agent = locationListOffsetsPtr[l]; agent < locationListOffsetsPtr[l + 1]; agent++) {
                    fullInfectedCountsPtr[l] += lam(PPValuesPtr[locationAgentListPtr[agent]]);
                }
            }
        }
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
#ifdef ATOMICS
        reduce_by_location_kernel_atomics<<<(numAgents - 1) / 256 + 1, 256>>>(
            agentLocationsPtr, fullInfectedCountsPtr, PPValuesPtr, numAgents, lam);
        cudaDeviceSynchronize();
#else
        // Deterministic path: one thread per location sums its agents in the order of the sorted agent list (agents are
        // sorted by location whenever GPU_ATOMICS is off), the same order as the multi-threaded CPU path.
        // (thrust::reduce_by_key, used before, could sum a location's values in a different order from run to run,
        // and the scatter of its output also wrote stale entries of the previous steps into location 0.)
        thrust::fill(fullInfectedCounts.begin(), fullInfectedCounts.end(), (Count_t)0);
        reduce_by_location_kernel<<<(numLocations - 1) / 256 + 1, 256>>>(
            locationListOffsetsPtr, locationAgentListPtr, fullInfectedCountsPtr, PPValuesPtr, numLocations, lam);
        cudaDeviceSynchronize();
#endif
#endif
    }
}
};