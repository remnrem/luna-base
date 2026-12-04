#ifndef LUNA_WORKER_CONTEXT_H
#define LUNA_WORKER_CONTEXT_H

#include <cstdint>

// Zero in the serial CLI and in library consumers.
inline unsigned int luna_cli_worker_index = 0;

// Use distinct, reproducible starting seeds across workers. CRandom requires
// a positive seed below its 31-bit modulus.
inline unsigned long luna_worker_seed(std::uint64_t seed)
{
  constexpr std::uint64_t range = 2147483646;
  return 1 + (seed % range + 104729ULL * luna_cli_worker_index) % range;
}

#endif
