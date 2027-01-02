#include "util.h"
#include "timing.h"
#include <algorithm>
#include <vector>

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA && defined(ATOMICS)
int Util::needAgentsSortedByLocation = 0;
#else
int Util::needAgentsSortedByLocation = 1;
#endif

thrust::device_vector<unsigned> Util::reduced_keys;
thrust::device_vector<float> Util::reduced_values_float;
thrust::device_vector<unsigned> Util::reduced_values_unsigned;

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
namespace {
// Working memory of the sort, kept between the steps of the simulation.
thrust::device_vector<unsigned> sortKeys, sortValues;
std::vector<unsigned> sortCounts;
}// namespace
#endif

void Util::releaseBuffers() {
    reduced_keys.clear();
    reduced_keys.shrink_to_fit();
    reduced_values_float.clear();
    reduced_values_float.shrink_to_fit();
    reduced_values_unsigned.clear();
    reduced_values_unsigned.shrink_to_fit();
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
    thrust::device_vector<unsigned>().swap(sortKeys);
    thrust::device_vector<unsigned>().swap(sortValues);
#endif
}

template <>
thrust::device_vector<float>& Util::getBuffer(float valtype) {
    return reduced_values_float;
}

template <>
thrust::device_vector<unsigned>& Util::getBuffer(unsigned valtype) {
    return reduced_values_unsigned;
}

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
__global__ void extractOffsets_kernel(unsigned* locOfAgents, unsigned* locationListOffsets, unsigned length, unsigned nLocs) {
    unsigned i = threadIdx.x + blockIdx.x * blockDim.x;
    if (i == 0) {
        if (length == 0) {
            for (unsigned j = 0; j <= nLocs; j++) { locationListOffsets[j] = 0; }
        } else {
            for (unsigned j = 0; j <= locOfAgents[0] && j <= nLocs; j++) { locationListOffsets[j] = 0; }
            if (length == 1) {
                for (unsigned j = locOfAgents[0] + 1; j <= nLocs; j++) { locationListOffsets[j] = 1; }
            }
        }
    } else if (i < length) {
        if (locOfAgents[i - 1] != locOfAgents[i]) {
            for (unsigned j = locOfAgents[i - 1] + 1; j <= locOfAgents[i]; j++) { locationListOffsets[j] = i; }
        }
        if (i == length - 1) {
            for (unsigned j = locOfAgents[length - 1] + 1; j <= nLocs; j++) { locationListOffsets[j] = length; }
        }
    }
}
#endif
void extractOffsets(unsigned* locOfAgents, unsigned* locationListOffsets, unsigned length, unsigned nLocs) {
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
    if (length == 0) {
        for (unsigned j = 0; j <= nLocs; j++) { locationListOffsets[j] = 0; }
        return;
    }
    // Locations before the first occupied one are empty: their offsets are all 0. (Only offsets[0] used to be set,
    // so when location 0 was empty, offsets[1..first] kept the values of the previous step.)
    for (unsigned j = 0; j <= locOfAgents[0] && j <= nLocs; j++) { locationListOffsets[j] = 0; }
#pragma omp parallel for
    for (unsigned i = 1; i < length; i++) {
        if (locOfAgents[i - 1] != locOfAgents[i]) {
            for (unsigned j = locOfAgents[i - 1] + 1; j <= locOfAgents[i]; j++) { locationListOffsets[j] = i; }
        }
    }
    for (unsigned j = locOfAgents[length - 1] + 1; j <= nLocs; j++) { locationListOffsets[j] = length; }
    locationListOffsets[nLocs] = length;
#elif THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
    unsigned blocks = length == 0 ? 1 : (length - 1) / 256 + 1;
    extractOffsets_kernel<<<blocks, 256>>>(locOfAgents, locationListOffsets, length, nLocs);
    cudaDeviceSynchronize();
#endif
}
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
namespace {
// Same result as thrust::stable_sort_by_key for keys up to maxKey: counts the keys by 12 bits at a time, lowest bits first.
void sortByLocation(thrust::device_vector<unsigned>& keys, thrust::device_vector<unsigned>& values, unsigned maxKey) {
    constexpr unsigned kBits = 12, kBuckets = 1U << kBits;
    const std::size_t n = keys.size();
    sortKeys.resize(n);
    sortValues.resize(n);
    const std::size_t parts = omp_get_max_threads();
    sortCounts.resize(parts * kBuckets);
    bool swapped = false;
    for (unsigned shift = 0; shift < 32 && (maxKey >> shift) > 0; shift += kBits) {
        const unsigned *k = thrust::raw_pointer_cast(keys.data()), *v = thrust::raw_pointer_cast(values.data());
        unsigned *k2 = thrust::raw_pointer_cast(sortKeys.data()), *v2 = thrust::raw_pointer_cast(sortValues.data());
#pragma omp parallel for schedule(static, 1)
        for (std::size_t p = 0; p < parts; ++p) {
            unsigned* c = &sortCounts[p * kBuckets];
            std::fill(c, c + kBuckets, 0U);
            for (std::size_t i = n * p / parts; i < n * (p + 1) / parts; ++i) { ++c[(k[i] >> shift) & (kBuckets - 1)]; }
        }
        unsigned sum = 0;
        for (unsigned b = 0; b < kBuckets; ++b) {
            for (std::size_t p = 0; p < parts; ++p) {
                const unsigned c = sortCounts[p * kBuckets + b];
                sortCounts[p * kBuckets + b] = sum;
                sum += c;
            }
        }
#pragma omp parallel for schedule(static, 1)
        for (std::size_t p = 0; p < parts; ++p) {
            std::vector<unsigned> c(sortCounts.begin() + p * kBuckets, sortCounts.begin() + (p + 1) * kBuckets);
            for (std::size_t i = n * p / parts; i < n * (p + 1) / parts; ++i) {
                const unsigned to = c[(k[i] >> shift) & (kBuckets - 1)]++;
                k2[to] = k[i];
                v2[to] = v[i];
            }
        }
        keys.swap(sortKeys);
        values.swap(sortValues);
        swapped = !swapped;
    }
    if (swapped) {// pointers that callers hold stay valid
        keys.swap(sortKeys);
        values.swap(sortValues);
        thrust::copy(sortKeys.begin(), sortKeys.end(), keys.begin());
        thrust::copy(sortValues.begin(), sortValues.end(), values.begin());
    }
}
}// namespace
#endif

void Util::updatePerLocationAgentLists(const thrust::device_vector<unsigned>& locationOfAgents,
    thrust::device_vector<unsigned>& locationIdsOfAgents,
    thrust::device_vector<unsigned>& locationAgentList,
    thrust::device_vector<unsigned>& locationListOffsets) {
    PROFILE_FUNCTION();

    // Make a copy of locationOfAgents
    thrust::copy(locationOfAgents.begin(), locationOfAgents.end(), locationIdsOfAgents.begin());
    thrust::sequence(locationAgentList.begin(), locationAgentList.end());

    // Now sort by location, so locationAgentList contains agent IDs sorted by
    // location
    if (Util::needAgentsSortedByLocation) {
        BEGIN_PROFILING("sort")
#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_OMP
        sortByLocation(locationIdsOfAgents, locationAgentList, static_cast<unsigned>(locationListOffsets.size()));
#else
        thrust::stable_sort_by_key(locationIdsOfAgents.begin(), locationIdsOfAgents.end(), locationAgentList.begin());
#endif
        END_PROFILING("sort")
    }
#if (THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA)
    #ifdef ATOMICS
    // Count number of people at any given location
    thrust::fill(locationListOffsets.begin(), locationListOffsets.end(), 0);
    Util::reduce_by_location(locationListOffsets,
        locationAgentList,
        locationListOffsets,
        locationAgentList /* will be unused */,
        locationOfAgents,
        locationIdsOfAgents,
        [] HD(const unsigned& a) -> unsigned {
            return unsigned(1);
        });
    thrust::exclusive_scan(locationListOffsets.begin(), locationListOffsets.end(), locationListOffsets.begin());
    #else
    thrust::sequence(locationListOffsets.begin(), locationListOffsets.end());
    thrust::lower_bound(locationIdsOfAgents.begin(), locationIdsOfAgents.end(), locationListOffsets.begin(), locationListOffsets.end(), locationListOffsets.begin());
    #endif
#else
    if (Util::needAgentsSortedByLocation) {
        // Now extract offsets into locationAgentList where locations begin
        unsigned* locationIdsOfAgentsPtr = thrust::raw_pointer_cast(locationIdsOfAgents.data());
        unsigned* locationListOffsetsPtr = thrust::raw_pointer_cast(locationListOffsets.data());
        extractOffsets(locationIdsOfAgentsPtr, locationListOffsetsPtr, locationIdsOfAgents.size(), locationListOffsets.size() - 1);
    } else {
        thrust::fill(locationListOffsets.begin(), locationListOffsets.end(), 0);
        Util::reduce_by_location(locationListOffsets,
            locationAgentList,
            locationListOffsets,
            locationAgentList /* will be unused */,
            locationOfAgents,
            locationIdsOfAgents,
            [] HD(const unsigned& a) -> unsigned {
                return unsigned(1);
            });
        thrust::exclusive_scan(locationListOffsets.begin(), locationListOffsets.end(), locationListOffsets.begin());
    }
#endif
};