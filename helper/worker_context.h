//    --------------------------------------------------------------------
//
//    This file is part of Luna.
//
//    LUNA is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    Luna is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with Luna. If not, see <http://www.gnu.org/licenses/>.
//
//    Please see LICENSE.txt for more details.
//
//    --------------------------------------------------------------------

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
