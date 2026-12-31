#pragma once
#ifndef THRUST_DEVICE_SYSTEM
#define THRUST_DEVICE_SYSTEM THRUST_DEVICE_SYSTEM_OMP
#endif

#if !defined(__CUDACC__) && !defined(__CUDA_ARCH__)
#ifndef __host__
#define __host__
#endif
#ifndef __device__
#define __device__
#endif
#endif

#if defined(__CUDACC__) || defined(__CUDA_ARCH__)
#define HD __host__ __device__
#else
#define HD
#endif

#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include <thrust/count.h>
#include <thrust/distance.h>
#include <thrust/iterator/constant_iterator.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/pair.h>
#include <thrust/binary_search.h>
#include <thrust/sort.h>
#include <thrust/sequence.h>
#include <thrust/tuple.h>

#define MAX_STRAINS 7
// Age bands of the disease model: 0-4, 5-14, 15-29, 30-39, 40-49, 50-59, 60-69, 70-79, 80+.
// They must be the bands of scripts/generate_grounded_transitions.py (AGE_BANDS).
#define NUM_AGE_BANDS 9
HD inline unsigned ageBandOf(unsigned age) {
    return (age < 5) ? 0 : (age < 15) ? 1 : (age < 30) ? 2 : (age < 40) ? 3 : (age < 50) ? 4
         : (age < 60) ? 5 : (age < 70) ? 6 : (age < 80) ? 7 : 8;
}
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) < (b) ? (b) : (a))
