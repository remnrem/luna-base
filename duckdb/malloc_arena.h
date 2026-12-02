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

#ifndef LUNA_DUCKDB_MALLOC_ARENA_H
#define LUNA_DUCKDB_MALLOC_ARENA_H

// glibc gives threads their own malloc arenas (up to 8 per core), and each
// extra arena reserves up to 64 MB of address space. On hosts that cap
// virtual memory (ulimit -v, common on HPC login nodes), DuckDB's threads
// can then exhaust the cap and fail with "Out of Memory Error: Allocation
// failure" while using little real memory. When such a cap is in place, and
// the user has not set MALLOC_ARENA_MAX, limit the process to a few arenas
// (8 x 64 MB = at most 512 MB reserved). Elsewhere this does nothing.
// Call it early, before any database is opened.

#if defined(__linux__) && defined(__GLIBC__)
#include <cstdlib>
#include <malloc.h>
#include <sys/resource.h>
#endif

inline void luna_limit_malloc_arenas()
{
#if defined(__linux__) && defined(__GLIBC__)
  if ( std::getenv( "MALLOC_ARENA_MAX" ) ) return; // the user's choice wins
  struct rlimit as;
  if ( getrlimit( RLIMIT_AS , &as ) == 0 && as.rlim_cur != RLIM_INFINITY )
    mallopt( M_ARENA_MAX , 8 );
#endif
}

#endif
