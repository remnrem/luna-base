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

#pragma once

// Catalog of the typed DuckDB schema: creation, recognition and loading.
// Errors are reported as std::runtime_error.

#include "connection.h"
#include "schema.h"
#include <cstdint>
#include <string>
#include <vector>

namespace luna_duck {

struct column_def {
  int ordinal = 0;
  std::string sql_name;     // physical column name
  std::string name;         // logical name (factor or variable; bookkeeping role name)
  std::string role;         // see schema.h role_*
  ltype type = ltype::text;
  std::string description;
};

struct table_def {
  int ref = 0;
  std::string sql_name;
  std::string command;
  std::vector<std::string> factors;   // runtime factor set, sorted, tags included
  std::string core_factors;           // cmddefs table identity (comma-separated)
  std::string description;
  std::vector<column_def> columns;    // in ordinal (= physical) order
};

struct factor_def {
  std::string name;                   // includes command factors (_CMD) and tags
  ltype type = ltype::text;
};

struct catalog_t {
  std::vector<factor_def> factors;    // in Luna's declaration order
  std::vector<table_def> tables;
  int64_t max_indiv = 0, max_exec = 0, max_seq = 0;
  int max_table = 0;
};

enum class schema_kind { empty, typed, experimental, unknown };

// Classify an open database. For a typed database, verifies the format and
// version, throwing if this Luna cannot read or extend it.
schema_kind inspect_schema(connection &db);

void create_catalog(connection &db, const std::string &luna_version, const std::string &created);

// A Luna build that has written to the database. Fields may be empty.
struct build_def {
  std::string luna_version;
  std::string release_date;
  std::string build_date;
  std::string git_commit;             // '-dirty.<hash>' appended for modified sources
  std::string platform;
  std::string libraries;
  std::string added;                  // when this build first wrote to the file
};

// Adds a build unless it is already listed, creating luna_builds in files that
// predate it (keeping the version that luna_schema gives for the original).
void record_build(connection &db, const build_def &build);

// Builds in the order added. Files without luna_builds give the version and
// creation time from luna_schema, or nothing if those are missing too.
std::vector<build_def> load_builds(connection &db);

// Loads table and column definitions and verifies them against the physical
// tables; also returns the highest identifiers in use.
catalog_t load_catalog(connection &db);

std::string join(const std::vector<std::string> &v, const std::string &delim);
std::vector<std::string> split(const std::string &s, char delim);

} // namespace luna_duck
