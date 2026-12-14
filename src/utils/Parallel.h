#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace meshlib::utils::parallel {

// Number of threads parallel loops use; 1 without OpenMP.
inline std::size_t numberOfThreads()
{
#ifdef _OPENMP
    return static_cast<std::size_t>(omp_get_max_threads());
#else
    return 1;
#endif
}

// Index of the calling thread inside a parallel region; 0 outside or without OpenMP.
inline std::size_t threadNumber()
{
#ifdef _OPENMP
    return static_cast<std::size_t>(omp_get_thread_num());
#else
    return 0;
#endif
}

// Splits [0, size) into contiguous chunks, one per thread at most, so that
// per-chunk results can be merged in input order and give the same result as
// a serial loop.
inline std::vector<std::size_t> chunkBounds(std::size_t size, std::size_t minimumChunkSize = 256)
{
    std::size_t chunks = numberOfThreads();
    if (minimumChunkSize > 0) {
        chunks = std::min(chunks, std::max<std::size_t>(1, size / minimumChunkSize));
    }
    std::vector<std::size_t> bounds(chunks + 1);
    for (std::size_t c = 0; c <= chunks; ++c) {
        bounds[c] = size * c / chunks;
    }
    return bounds;
}

}
