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

// Structured result-database queries for API consumers (see result_query.h).
//
// Strata selection follows destrat: the requested factor set (the command's
// _CMD factor plus row and column factors, including E/T) must exactly match
// one group of strata in each input. Values are merged in source order, so a
// later emission replaces an earlier one, including across inputs. Missing and
// not-written values are equivalent and do not create cells.

#include "lunapi/result_query.h"
#include "duckdb/format.h"
#include "duckdb/reader_source.h"
#include "helper/helper.h"
#include "db/db.h"
#include "defs/defs.h"

#include <algorithm>
#include <charconv>
#include <climits>
#include <cstring>
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <numeric>
#include <sstream>
#include <string_view>
#include "db/retval.h"

#ifdef HAS_DUCKDB
#include "duckdb/parquet.h"
#include "duckdb/catalog.h"
#include "duckdb/connection.h"
#include "duckdb/reader_db.h"
#endif

namespace luna_results {
namespace {

using luna_reader::cell_t;

std::unique_ptr<luna_reader::source_t> open_input(const std::string &path)
{
  const auto format = luna_duck::detect_format(path);
  if (format == luna_duck::file_format::absent) throw std::invalid_argument("result database not found: " + path);
#ifdef HAS_DUCKDB
  if (format == luna_duck::file_format::sqlite || format == luna_duck::file_format::duckdb)
    return luna_reader::open_source(path, false);
#else
  if (format == luna_duck::file_format::duckdb)
    throw std::runtime_error("DuckDB support not compiled in; cannot read " + path);
  if (format == luna_duck::file_format::sqlite) return luna_reader::make_sqlite_source(path, false);
#endif
  throw std::invalid_argument(path + " is neither an SQLite nor a DuckDB Luna results database");
}

bool is_command_factor(const std::string &f) { return !f.empty() && f[0] == '_'; }

const std::string &epoch_factor() { return globals::epoch_strat; }
const std::string &time_factor() { return globals::time_strat; }

bool missing_level(const std::string &s) { return s.empty() || s == "." || s == "NA"; }

// Row-factor levels as typed values: numeric factors become integers/reals when
// every level parses (as destrat --parquet); text factors stay verbatim.
cell_t level_cell(const std::set<char> &kinds, const std::string &level)
{
  cell_t c;
  if (!kinds.count('t') && !kinds.empty()) {
    if (missing_level(level)) return c;
    int64_t i = 0;
    const auto r = std::from_chars(level.data(), level.data() + level.size(), i);
    if (!kinds.count('r') && r.ec == std::errc() && r.ptr == level.data() + level.size()) {
      c.kind = cell_t::integer; c.i = i; return c;
    }
    double d = 0;
    if (Helper::str2dbl(level, &d)) { c.kind = cell_t::real; c.d = d; return c; }
  }
  c.kind = cell_t::text; c.s = level;
  return c;
}

std::string combine_types(const std::set<int> &kinds)
{
  if (kinds.empty() || kinds.count(cell_t::text)) return "VARCHAR";
  if (kinds.count(cell_t::real)) return "DOUBLE";
  if (kinds.count(cell_t::integer)) return "BIGINT";
  return "BOOLEAN";
}

constexpr int64_t exact_double_limit = int64_t(1) << 53;

// Converts a cell to its column's logical type (for a mixed text column, the
// original values are retained: they are not guessed or stringified here).
cell_t conform(const cell_t &c, const std::string &type, const std::string &column)
{
  if (c.kind == cell_t::null) return c;
  cell_t x = c;
  if (type == "DOUBLE" && c.kind != cell_t::real) {
    if (c.i > exact_double_limit || c.i < -exact_double_limit)
      throw std::overflow_error("column " + column + " mixes real values with an integer that a double cannot represent exactly");
    x.kind = cell_t::real; x.d = double(c.i);
  } else if (type == "BIGINT" && c.kind == cell_t::boolean) {
    x.kind = cell_t::integer;
  }
  return x;
}

rtable_elem_t to_element(const cell_t &c)
{
  switch (c.kind) {
  case cell_t::integer:
    if (c.i >= INT_MIN && c.i <= INT_MAX) return int(c.i);
    return c.i;
  case cell_t::real: return c.d;
  case cell_t::boolean: return c.i != 0;
  case cell_t::text: return c.s;
  default: return std::monostate{};
  }
}

std::string variable_key(const std::string &cmd, const std::string &var) { return cmd + '\x1f' + var; }

struct filter_t {
  std::set<std::string> levels;
  bool restricts = false;
};

struct row_t {
  std::unordered_map<uint64_t, cell_t> cells;   // (variable, column label) -> value
};

struct individual_t {
  std::map<std::vector<std::string>, size_t> row_ids;
  std::vector<std::vector<std::string>> row_levels;
  std::vector<row_t> rows;
};

// Wide extraction accumulated across inputs.
class extraction_t {
public:
  explicit extraction_t(const query_t &q) : q(q)
  {
    for (const auto &f : q.row_factors) check_factor(f, "row");
    for (const auto &f : q.col_factors) check_factor(f, "column");
    std::set<std::string> seen;
    for (const auto &f : q.row_factors) if (!seen.insert(f).second) throw std::invalid_argument("duplicate row factor: " + f);
    for (const auto &f : q.col_factors)
      if (!seen.insert(f).second) throw std::invalid_argument("factor cannot be both a row and column factor, or repeated: " + f);
    for (const auto &l : q.levels)
      if (!seen.count(l.first)) throw std::invalid_argument("level restriction for unrequested factor: " + l.first);
    if (q.paths.empty()) throw std::invalid_argument("no result databases given");
    if (is_command_factor(q.command) || q.command.find('\x1f') != std::string::npos)
      throw std::invalid_argument("invalid command name: " + q.command);
    for (size_t i = 0; i < q.variables.size(); ++i) {
      if (q.variables[i].empty()) throw std::invalid_argument("empty variable name");
      variable_rank.emplace(q.variables[i], i);
    }
  }

  void read(const std::string &path)
  {
    auto source = open_input(path);
    writer_t meta;
    source->load(meta);
    for (const auto &k : source->factor_kinds()) kinds[k.first].insert(k.second);

    // requested factor set, by name
    std::set<std::string> requested(q.row_factors.begin(), q.row_factors.end());
    requested.insert(q.col_factors.begin(), q.col_factors.end());
    if (!q.command.empty()) requested.insert("_" + q.command);
    const bool timepoints = requested.count(epoch_factor()) || requested.count(time_factor());
    const bool baseline = requested.empty();

    std::set<int> strata;
    if (!baseline) {
      bool file_matched = false;
      for (const auto &f : requested) if (!meta.factors_idmap.count(f)) return;   // no match in this input
      for (const auto &s : meta.strata) {
        if (s.second.levels.size() != requested.size()) continue;
        bool same = true, keep = true;
        for (const auto &l : s.second.levels) {
          const auto &name = l.first.factor_name;
          if (!requested.count(name)) { same = false; break; }
          if (name == epoch_factor() || name == time_factor()) continue;   // timepoint-level filters below
          const auto f = q.levels.find(name);
          if (f != q.levels.end() && !f->second.count(l.second.level_name)) keep = false;
        }
        if (same && keep) strata.insert(s.first);
        if (same) file_matched = true;
      }
      if (!file_matched) return;
    }
    matched = true;
    matched_files.push_back(path);
    if (!baseline && strata.empty()) return;

    std::set<int> cmds, vars, inds;
    if (!q.command.empty())
      for (const auto &c : meta.commands) if (c.second.cmd_name == q.command) cmds.insert(c.first);
    if (!q.all_variables) {
      for (const auto &v : meta.variables) if (variable_rank.count(v.second.var_name)) vars.insert(v.first);
      if (vars.empty()) return;
    }
    if (!q.all_ids) {
      for (const auto &i : meta.individuals_idmap) if (q.ids.count(i.first)) inds.insert(i.second);
      if (inds.empty()) return;
    }

    luna_reader::extract_request_t req;
    req.strata = &strata;
    req.baseline = baseline;
    req.timepoints = timepoints;
    req.inds = &inds;
    req.vars = &vars;
    req.cmds = &cmds;

    struct labels_t { std::vector<std::string> row; size_t column_label = 0; bool keep = true; };
    std::map<std::pair<int, int>, labels_t> label_cache;
    std::unordered_map<int, individual_t *> people;
    std::unordered_map<int, size_t> variable_ids;
    const strata_t root;

    source->extract(req, [&](const luna_reader::datapoint_t &dp) {
      if (dp.value.kind == cell_t::null) return;   // missing == not written
      const auto key = std::make_pair(dp.strata, timepoints ? dp.tp_key : -1);
      auto lab = label_cache.find(key);
      if (lab == label_cache.end()) {
        const auto s = meta.strata.find(dp.strata);
        const strata_t &stratum = s == meta.strata.end() ? root : s->second;
        std::map<std::string, std::string> levels;
        for (const auto &l : stratum.levels) levels[l.first.factor_name] = l.second.level_name;
        if (dp.tp.is_epoch()) levels[epoch_factor()] = std::to_string(dp.tp.epoch);
        if (dp.tp.is_interval()) levels[time_factor()] = std::to_string(dp.tp.start) + "_" + std::to_string(dp.tp.stop);
        labels_t x;
        for (const auto *tf : {&epoch_factor(), &time_factor()}) {
          const auto f = q.levels.find(*tf);
          if (f == q.levels.end()) continue;
          const auto l = levels.find(*tf);
          if (l == levels.end() || !f->second.count(l->second)) x.keep = false;
        }
        for (const auto &f : q.row_factors) {
          const auto l = levels.find(f);
          x.row.push_back(l == levels.end() ? std::string(".") : l->second);
        }
        std::string label;
        for (const auto &f : q.col_factors) {
          const auto l = levels.find(f);
          if (!label.empty()) label += '.';
          label += f + "_" + (l == levels.end() ? std::string("NA") : l->second);
        }
        x.column_label = column_label_ids.emplace(label, column_label_ids.size()).first->second;
        if (x.column_label == column_labels.size()) column_labels.push_back(label);
        lab = label_cache.emplace(key, std::move(x)).first;
      }
      if (!lab->second.keep) return;

      auto person = people.find(dp.indiv);
      if (person == people.end())
        person = people.emplace(dp.indiv, &individuals[meta.individuals.at(dp.indiv).indiv_name]).first;
      auto variable = variable_ids.find(dp.var);
      if (variable == variable_ids.end()) {
        const auto &name = meta.variables.at(dp.var).var_name;
        variable = variable_ids.emplace(dp.var, variable_names.emplace(name, variable_names.size()).first->second).first;
      }
      individual_t &ind = *person->second;
      auto row = ind.row_ids.emplace(lab->second.row, ind.rows.size());
      if (row.second) { ind.row_levels.push_back(lab->second.row); ind.rows.emplace_back(); }
      // a later emission replaces an earlier one, as in destrat
      ind.rows[row.first->second].cells[cell_index(variable->second, lab->second.column_label)] = dp.value;
    });
  }

  table_t finish(std::vector<std::vector<cell_t>> *rows_out)
  {
    table_t t;
    t.matched_files = matched_files;

    // variables: requested order, otherwise by name; column labels sorted
    std::vector<std::pair<std::string, size_t>> vars(variable_names.begin(), variable_names.end());
    if (!variable_rank.empty())
      std::stable_sort(vars.begin(), vars.end(), [&](const auto &a, const auto &b) {
        return variable_rank.at(a.first) < variable_rank.at(b.first);
      });
    std::vector<size_t> labels(column_labels.size());
    for (size_t i = 0; i < labels.size(); ++i) labels[i] = i;
    std::stable_sort(labels.begin(), labels.end(), [&](size_t a, size_t b) { return column_labels[a] < column_labels[b]; });

    t.columns.push_back("ID");
    for (const auto &f : q.row_factors) t.columns.push_back(f);
    std::vector<uint64_t> cells;
    for (const auto &v : vars)
      for (size_t l : labels) {
        t.columns.push_back(column_labels[l].empty() ? v.first : v.first + "." + column_labels[l]);
        cells.push_back(cell_index(v.second, l));
      }
    std::set<std::string> unique;
    for (const auto &c : t.columns)
      if (!unique.insert(c).second) throw std::invalid_argument("duplicate output column: " + c);

    // assemble typed rows
    std::vector<std::vector<cell_t>> rows;
    std::vector<std::set<int>> kind_sets(t.columns.size());
    for (const auto &person : individuals)
      for (size_t r = 0; r < person.second.rows.size(); ++r) {
        std::vector<cell_t> fields;
        cell_t id; id.kind = cell_t::text; id.s = person.first;
        fields.push_back(id);
        const auto &levels = person.second.row_levels[r];
        for (size_t i = 0; i < q.row_factors.size(); ++i) {
          const std::string &f = q.row_factors[i];
          const std::set<char> k = f == epoch_factor() ? std::set<char>{'i'} : f == time_factor() ? std::set<char>{'t'} : kinds[f];
          fields.push_back(level_cell(k, levels[i]));
        }
        const auto &found = person.second.rows[r].cells;
        for (uint64_t c : cells) {
          const auto x = found.find(c);
          fields.push_back(x == found.end() ? cell_t() : x->second);
        }
        for (size_t i = 0; i < fields.size(); ++i)
          if (fields[i].kind != cell_t::null) kind_sets[i].insert(fields[i].kind);
        rows.push_back(std::move(fields));
      }
    for (size_t i = 0; i < t.columns.size(); ++i) t.types.push_back(i ? combine_types(kind_sets[i]) : "VARCHAR");
    for (auto &row : rows)
      for (size_t i = 0; i < row.size(); ++i) row[i] = conform(row[i], t.types[i], t.columns[i]);

    if (rows_out) { *rows_out = std::move(rows); return t; }
    t.data.assign(t.columns.size(), {});
    for (auto &col : t.data) col.reserve(rows.size());
    for (const auto &row : rows)
      for (size_t i = 0; i < row.size(); ++i) t.data[i].push_back(to_element(row[i]));
    return t;
  }

  bool matched = false;

private:
  static void check_factor(const std::string &f, const char *role)
  {
    if (f.empty() || is_command_factor(f) || f == "ID")
      throw std::invalid_argument(std::string("invalid ") + role + " factor: '" + f + "'");
  }

  static uint64_t cell_index(size_t variable, size_t label) { return (uint64_t(variable) << 32) | uint64_t(label); }

  const query_t &q;
  std::map<std::string, size_t> variable_rank;
  std::map<std::string, std::set<char>> kinds;
  std::map<std::string, individual_t> individuals;          // by ID
  std::map<std::string, size_t> variable_names;              // name -> index
  std::map<std::string, size_t> column_label_ids;
  std::vector<std::string> column_labels;
  std::vector<std::string> matched_files;
};

table_t run(const query_t &q, std::vector<std::vector<cell_t>> *rows)
{
  extraction_t x(q);
  if (!q.all_ids && q.ids.empty()) return x.finish(rows);   // explicitly no subjects
  if (!q.all_variables && q.variables.empty()) return x.finish(rows);
  for (const auto &p : q.paths) x.read(p);
  return x.finish(rows);
}

} // namespace

std::string detect_format(const std::string &path)
{
  switch (luna_duck::detect_format(path)) {
  case luna_duck::file_format::sqlite: return "sqlite";
  case luna_duck::file_format::duckdb: return "duckdb";
  case luna_duck::file_format::absent: return "absent";
  default: return "unknown";
  }
}

bool can_read(const std::string &format)
{
  if (format == "sqlite") return true;
#ifdef HAS_DUCKDB
  if (format == "duckdb") return true;
#endif
  return false;
}

file_info_t inspect(const std::string &path, bool tables)
{
  file_info_t info;
  info.path = path;
  info.format = detect_format(path);
  auto source = open_input(path);
  writer_t meta;
  source->load(meta);
  for (const auto &i : meta.individuals) info.ids.push_back(i.second.indiv_name);
  std::set<std::string> commands;
  for (const auto &c : meta.commands) if (commands.insert(c.second.cmd_name).second) info.commands.push_back(c.second.cmd_name);
  std::set<std::string> dictionary;
  for (const auto &v : meta.variables) {
    const auto c = meta.commands.find(v.second.cmd_id);
    variable_info_t d{c == meta.commands.end() ? std::string() : c->second.cmd_name, v.second.var_name,
                      v.second.var_label == "." ? std::string() : v.second.var_label};
    if (dictionary.insert(variable_key(d.command, d.variable)).second) info.variables.push_back(d);
  }
  if (!tables) return info;

  // group strata by factor set, as destrat's summary does
  std::map<std::set<std::string>, std::set<int>> groups;
  for (const auto &s : meta.strata) {
    if (s.second.levels.empty()) continue;
    std::set<std::string> names;
    for (const auto &l : s.second.levels) names.insert(l.first.factor_name);
    groups[names].insert(s.first);
  }
  const auto vars = source->vars_by_stratum();
  auto variable_names = [&](const std::set<int> &sids) {
    std::set<std::string> r;
    for (int sid : sids) {
      const auto v = vars.find(sid);
      if (v == vars.end()) continue;
      for (int id : v->second) r.insert(meta.variables.at(id).var_name);
    }
    return std::vector<std::string>(r.begin(), r.end());
  };
  // baseline (root) values: SQLite reports NULL strata as 1, with no levels
  const auto root = meta.strata.find(1);
  if (root == meta.strata.end() || root->second.levels.empty()) {
    table_info_t t;
    t.variables = variable_names({1});
    if (!t.variables.empty()) info.tables.push_back(t);
  }
  for (const auto &g : groups) {
    table_info_t t;
    for (const auto &f : g.first) {
      if (is_command_factor(f)) t.command = f.substr(1);
      else t.factors.push_back(f);
      if (f == epoch_factor() || f == time_factor()) t.timepoints = true;
    }
    t.levels = int(g.second.size());
    t.variables = variable_names(g.second);
    if (!t.variables.empty()) info.tables.push_back(t);
  }
  std::stable_sort(info.tables.begin(), info.tables.end(), [](const table_info_t &a, const table_info_t &b) {
    return std::tie(a.command, a.factors) < std::tie(b.command, b.factors);
  });
  return info;
}

table_t query(const query_t &request) { return run(request, nullptr); }

void export_parquet(const query_t &request, const std::string &output)
{
#ifndef HAS_DUCKDB
  (void)request; (void)output;
  throw std::runtime_error("Parquet export requires DuckDB support compiled in");
#else
  namespace fs = std::filesystem;
  if (output.empty() || output == "-" || output == ":memory:" || fs::is_directory(output))
    throw std::invalid_argument("Parquet output requires a file path");
  for (const auto &p : request.paths)
    if (fs::absolute(p).lexically_normal() == fs::absolute(output).lexically_normal() ||
        (fs::exists(output) && fs::exists(p) && fs::equivalent(p, output)))
      throw std::invalid_argument("Parquet output must differ from its input database: " + p);
  std::vector<std::vector<cell_t>> rows;
  const table_t t = run(request, &rows);
  if (t.matched_files.empty()) throw std::invalid_argument("no matching strata for Parquet export");
  luna_duck::parquet_table out;
  out.path = output;
  out.columns(t.columns, t.types);
  for (const auto &r : rows) out.append(r);
  out.finish();
#endif
}


// ---------------------------------------------------------------------------
// Stored tables (see result_query.h)
// ---------------------------------------------------------------------------

namespace {

std::string stored_key(std::vector<std::string> factors)
{
  std::sort(factors.begin(), factors.end());
  factors.erase(std::unique(factors.begin(), factors.end()), factors.end());
  return factors.empty() ? std::string("BL") : Helper::stringize(factors, "_");
}

std::vector<std::string> key_factors(const std::string &key)
{
  std::vector<std::string> out;
  if (key.empty() || key == "BL") return out;
  std::istringstream in(key);
  std::string f;
  while (std::getline(in, f, '_')) out.push_back(f);
  return out;
}

void finish_column(column_t &c)
{
  if (std::find(c.missing.begin(), c.missing.end(), uint8_t(1)) == c.missing.end()) c.missing.clear();
}

// Text dictionary builder; consecutive repeats (IDs, channels) skip the lookup.
struct dictionary_t {
  std::unordered_map<std::string, int32_t> index;
  int32_t last = -1;
  int32_t code(column_t &c, std::string_view v)
  {
    if (last >= 0 && c.levels[last] == v) return last;
    auto it = index.find(std::string(v));
    if (it == index.end()) {
      it = index.emplace(std::string(v), int32_t(c.levels.size())).first;
      c.levels.emplace_back(v);
    }
    return last = it->second;
  }
};

bool missing_elem(const rtable_elem_t &x)
{
  if (std::holds_alternative<std::monostate>(x)) return true;
  if (const auto p = std::get_if<double>(&x)) return std::isnan(*p);
  return false;
}

column_t convert_column(const std::string &name, std::vector<rtable_elem_t> &&v)
{
  column_t c;
  c.name = name;
  bool b = false, i = false, f = false, t = false;
  for (const auto &x : v) {
    if (missing_elem(x)) continue;
    if (std::holds_alternative<bool>(x)) b = true;
    else if (std::holds_alternative<int>(x) || std::holds_alternative<int64_t>(x)) i = true;
    else if (std::holds_alternative<double>(x)) f = true;
    else t = true;
  }
  const int nk = int(b) + int(i) + int(f) + int(t);
  const size_t n = v.size();
  auto as_int = [](const rtable_elem_t &x) -> int64_t {
    if (const auto p = std::get_if<int>(&x)) return *p;
    if (const auto p = std::get_if<int64_t>(&x)) return *p;
    return 0;
  };
  if (nk == 1 && b) {
    c.kind = column_t::boolean; c.bools.resize(n); c.missing.resize(n);
    for (size_t r = 0; r < n; ++r)
      if (missing_elem(v[r])) c.missing[r] = 1; else c.bools[r] = std::get<bool>(v[r]);
  } else if (nk == 1 && i) {
    c.kind = column_t::integer; c.ints.resize(n); c.missing.resize(n);
    for (size_t r = 0; r < n; ++r)
      if (missing_elem(v[r])) c.missing[r] = 1; else c.ints[r] = as_int(v[r]);
  } else if (nk >= 1 && !b && !t) {   // reals, or reals with integers
    c.kind = column_t::real; c.reals.resize(n);
    for (size_t r = 0; r < n; ++r) {
      if (missing_elem(v[r])) c.reals[r] = std::nan("");
      else if (const auto p = std::get_if<double>(&v[r])) c.reals[r] = *p;
      else c.reals[r] = double(as_int(v[r]));
    }
  } else if (nk == 1 && t) {
    c.kind = column_t::text; c.codes.resize(n);
    dictionary_t d;
    for (size_t r = 0; r < n; ++r)
      c.codes[r] = missing_elem(v[r]) ? -1 : d.code(c, std::get<std::string>(v[r]));
  } else {   // all missing, or kinds that cannot be unified: keep the values
    c.kind = column_t::mixed;
    c.cells = std::move(v);
    for (auto &x : c.cells) if (missing_elem(x)) x = std::monostate{};
  }
  v.clear(); v.shrink_to_fit();
  finish_column(c);
  return c;
}

// Row order for the first `keys` columns (missing first; text by value,
// numeric factors numerically), as a permutation.
std::vector<size_t> sorted_order(const columns_t &t, size_t keys)
{
  struct key_t { const column_t *c; std::vector<int32_t> rank; };
  std::vector<key_t> k;
  for (size_t i = 0; i < keys && i < t.columns.size(); ++i) {
    key_t x{&t.columns[i], {}};
    if (x.c->kind == column_t::text) {
      std::vector<int32_t> by(x.c->levels.size());
      std::iota(by.begin(), by.end(), 0);
      std::sort(by.begin(), by.end(), [&](int32_t a, int32_t b) { return x.c->levels[a] < x.c->levels[b]; });
      x.rank.resize(by.size());
      for (size_t r = 0; r < by.size(); ++r) x.rank[by[r]] = int32_t(r);
    }
    k.push_back(std::move(x));
  }
  auto cmp = [&](size_t a, size_t b) -> int {
    for (const auto &x : k) {
      const column_t &c = *x.c;
      const bool ma = !c.missing.empty() && c.missing[a], mb = !c.missing.empty() && c.missing[b];
      if (ma || mb) { if (ma != mb) return ma ? -1 : 1; continue; }
      switch (c.kind) {
      case column_t::integer: if (c.ints[a] != c.ints[b]) return c.ints[a] < c.ints[b] ? -1 : 1; break;
      case column_t::real: if (c.reals[a] != c.reals[b]) return c.reals[a] < c.reals[b] ? -1 : 1; break;
      case column_t::boolean: if (c.bools[a] != c.bools[b]) return c.bools[a] < c.bools[b] ? -1 : 1; break;
      case column_t::text: {
        const int32_t ra = c.codes[a] < 0 ? -1 : x.rank[c.codes[a]], rb = c.codes[b] < 0 ? -1 : x.rank[c.codes[b]];
        if (ra != rb) return ra < rb ? -1 : 1;
        break;
      }
      default: break;
      }
    }
    return 0;
  };
  std::vector<size_t> order(t.rows);
  std::iota(order.begin(), order.end(), size_t(0));
  bool sorted = true;
  for (size_t r = 1; r < t.rows && sorted; ++r) sorted = cmp(r - 1, r) <= 0;
  if (!sorted) std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cmp(a, b) < 0; });
  return order;
}

template <class T> void permute(std::vector<T> &v, const std::vector<size_t> &order)
{
  if (v.empty()) return;
  std::vector<T> out;
  out.reserve(order.size());
  for (size_t r : order) out.push_back(std::move(v[r]));
  v.swap(out);
}

void apply_order(columns_t &t, const std::vector<size_t> &order)
{
  bool identity = true;
  for (size_t r = 0; r < order.size() && identity; ++r) identity = order[r] == r;
  if (identity) return;
  for (auto &c : t.columns) {
    permute(c.ints, order); permute(c.reals, order); permute(c.bools, order);
    permute(c.codes, order); permute(c.cells, order); permute(c.missing, order);
  }
}

void sort_rows(columns_t &t, size_t keys)
{
  if (t.rows < 2 || keys == 0) return;
  apply_order(t, sorted_order(t, keys));
}

// Generic path: the import reader restricted to one table.
columns_t read_table_generic(const std::string &path, const std::string &command, const std::string &strata,
                             bool all_ids, const std::set<std::string> &ids, bool sort)
{
  columns_t out;
  auto tables = read_tables(path, all_ids ? std::set<std::string>{} : ids, nullptr, command, {}, strata);
  const auto c = tables.tables.find(Helper::sanitize(command));
  if (c == tables.tables.end()) return out;
  const auto t = c->second.find(strata);
  if (t == c->second.end()) return out;
  rtable_t table = std::move(t->second);
  tables.tables.clear();
  out = to_columns(table.cols, std::move(table.data));
  if (sort) sort_rows(out, 1 + key_factors(strata).size());
  return out;
}

stored_catalog_t stored_tables_generic(const std::string &path, bool all_ids, const std::set<std::string> &ids)
{
  stored_catalog_t cat;
  cat.format = detect_format(path);
  auto source = open_input(path);
  writer_t meta;
  source->load(meta);
  std::set<int> inds, strata, none;
  for (const auto &i : meta.individuals_idmap)
    if (all_ids || ids.count(i.first)) { inds.insert(i.second); cat.ids.push_back(i.first); }
  if (inds.empty()) return cat;
  for (const auto &s : meta.strata) strata.insert(s.first);

  struct acc_t { std::vector<std::string> factors; std::map<std::string, int64_t> counts; };
  std::map<std::pair<std::string, std::string>, acc_t> acc;
  std::map<std::tuple<int, int, int>, acc_t *> where;   // (cmd, stratum, timepoint kind)
  luna_reader::extract_request_t req;
  req.dump = true; req.include_root = true;
  req.strata = &strata; req.inds = &inds; req.vars = &none; req.cmds = &none;
  const strata_t empty;
  source->extract(req, [&](const luna_reader::datapoint_t &dp) {
    if (dp.value.kind == cell_t::null) return;
    const auto k = std::make_tuple(dp.cmd, dp.strata, dp.tp.is_epoch() ? 1 : dp.tp.is_interval() ? 2 : 0);
    auto w = where.find(k);
    if (w == where.end()) {
      const auto &s = dp.strata < 0 ? empty : meta.strata.at(dp.strata);
      const retval_factor_t fac(s, dp.tp);
      std::vector<std::string> f(fac.factors.begin(), fac.factors.end());
      const auto key = f.empty() ? std::string("BL") : Helper::sanitize(Helper::stringize(fac.factors, "_"));
      auto &a = acc[std::make_pair(Helper::sanitize(meta.commands.at(dp.cmd).cmd_name), key)];
      a.factors = key_factors(key);
      w = where.emplace(k, &a).first;
    }
    ++w->second->counts[meta.variables.at(dp.var).var_name];
  });
  for (auto &a : acc) {
    stored_table_t t;
    t.command = a.first.first; t.strata = a.first.second; t.factors = a.second.factors;
    for (const auto &c : a.second.counts) {
      t.variables.push_back(c.first); t.values += c.second; t.rows = std::max(t.rows, c.second);
    }
    cat.tables.push_back(std::move(t));
  }
  return cat;
}

#ifdef HAS_DUCKDB
using luna_duck::quote_ident;

std::string sql_text(const std::string &s)
{
  std::string r = "'";
  for (char c : s) { if (c == '\'') r += '\''; r += c; }
  return r + "'";
}

std::string ids_filter(bool all_ids, const std::set<std::string> &ids)
{
  if (all_ids) return "";
  std::string sel;
  for (const auto &i : ids) sel += (sel.empty() ? "" : ",") + sql_text(i);
  return "t._indiv IN (SELECT indiv_ref FROM luna_individuals WHERE indiv_id IN (" + sel + "))";
}

struct typed_table_t {
  const luna_duck::table_def *def = nullptr;
  std::string key;
  std::vector<std::pair<std::string, const luna_duck::column_def *>> factors;   // output name, column (key order)
  std::vector<std::pair<std::string, const luna_duck::column_def *>> vars;      // sorted by name
};

typed_table_t describe(const luna_duck::table_def &t)
{
  typed_table_t x;
  x.def = &t;
  std::map<std::string, const luna_duck::column_def *> f, v;
  for (const auto &c : t.columns) {
    if (c.role == luna_duck::role_factor) f[c.name] = &c;
    else if (c.role == luna_duck::role_interval_start) f[c.name + "1"] = &c;
    else if (c.role == luna_duck::role_interval_stop) f[c.name + "2"] = &c;
    else if (c.role == luna_duck::role_variable) v[c.name] = &c;
  }
  std::vector<std::string> names;
  for (const auto &c : f) { x.factors.emplace_back(c.first, c.second); names.push_back(c.first); }
  for (const auto &c : v) x.vars.emplace_back(c.first, c.second);
  x.key = stored_key(names);
  return x;
}

bool open_typed(const std::string &path, luna_duck::connection &db, luna_duck::catalog_t &cat)
{
  if (luna_duck::detect_format(path) != luna_duck::file_format::duckdb) return false;
  db.open(path.c_str(), true);
  if (luna_duck::inspect_schema(db) != luna_duck::schema_kind::typed) return false;
  cat = luna_duck::load_catalog(db);
  return true;
}

stored_catalog_t stored_tables_typed(luna_duck::connection &db, const luna_duck::catalog_t &dcat,
                                     bool all_ids, const std::set<std::string> &ids)
{
  stored_catalog_t cat;
  cat.format = "duckdb";
  {
    luna_duck::cursor c(db, "SELECT DISTINCT indiv_id FROM luna_individuals ORDER BY indiv_id");
    while (c.next()) { auto id = c.text(0); if (all_ids || ids.count(id)) cat.ids.push_back(id); }
  }
  if (cat.ids.empty()) return cat;
  const auto filter = ids_filter(all_ids, ids);
  std::map<std::pair<std::string, std::string>, stored_table_t> acc;
  for (const auto &def : dcat.tables) {
    const auto t = describe(def);
    if (t.vars.empty()) continue;
    std::string present, counts;
    for (const auto &v : t.vars) {
      const auto col = "t." + quote_ident(v.second->sql_name);
      present += (present.empty() ? "" : " OR ") + col + " IS NOT NULL";
      counts += ", count(" + col + ")";
    }
    std::string sql = "SELECT count(*) FILTER (WHERE " + present + ")" + counts + " FROM " + quote_ident(def.sql_name) + " AS t";
    if (!filter.empty()) sql += " WHERE " + filter;
    luna_duck::cursor c(db, sql);
    if (!c.next()) continue;
    const int64_t rows = std::stoll(c.text(0));
    if (!rows) continue;
    auto &s = acc[std::make_pair(def.command, t.key)];
    s.command = def.command; s.strata = t.key;
    s.factors.clear();
    for (const auto &f : t.factors) s.factors.push_back(f.first);
    s.rows += rows;
    std::set<std::string> vars(s.variables.begin(), s.variables.end());
    for (size_t i = 0; i < t.vars.size(); ++i) {
      const int64_t n = std::stoll(c.text(int(i) + 1));
      s.values += n;
      if (n) vars.insert(t.vars[i].first);
    }
    s.variables.assign(vars.begin(), vars.end());
  }
  for (auto &a : acc) cat.tables.push_back(std::move(a.second));
  return cat;
}

// Streams one query's chunks with typed vectors.
class chunks_t {
  duckdb_prepared_statement stmt = nullptr;
  duckdb_result res{};
  bool have = false;
public:
  duckdb_data_chunk chunk = nullptr;
  chunks_t(luna_duck::connection &db, const std::string &sql)
  {
    if (duckdb_prepare(db.handle, sql.c_str(), &stmt) != DuckDBSuccess) throw std::runtime_error(duckdb_prepare_error(stmt));
    duckdb_pending_result pending;
    if (duckdb_pending_prepared_streaming(stmt, &pending) != DuckDBSuccess) {
      const std::string e = duckdb_pending_error(pending);
      duckdb_destroy_pending(&pending);
      throw std::runtime_error(e);
    }
    const auto state = duckdb_execute_pending(pending, &res);
    duckdb_destroy_pending(&pending);
    have = true;
    if (state != DuckDBSuccess) throw std::runtime_error(duckdb_result_error(&res));
  }
  chunks_t(const chunks_t &) = delete;
  ~chunks_t()
  {
    if (chunk) duckdb_destroy_data_chunk(&chunk);
    if (have) duckdb_destroy_result(&res);
    duckdb_destroy_prepare(&stmt);
  }
  bool next()
  {
    if (chunk) duckdb_destroy_data_chunk(&chunk);
    chunk = duckdb_fetch_chunk(res);
    if (!chunk) { if (const char *e = duckdb_result_error(&res)) throw std::runtime_error(e); return false; }
    return true;
  }
};

struct vec_t {
  void *data = nullptr;
  uint64_t *valid = nullptr;
  bool ok(idx_t r) const { return !valid || duckdb_validity_row_is_valid(valid, r); }
  std::string_view text(idx_t r) const
  {
    auto &v = static_cast<duckdb_string_t *>(data)[r];
    return std::string_view(duckdb_string_t_data(&v), duckdb_string_t_length(v));
  }
};

bool same_value(const column_t &c, size_t a, size_t b)
{
  const bool ma = !c.missing.empty() && c.missing[a], mb = !c.missing.empty() && c.missing[b];
  if (ma || mb) return ma == mb;
  switch (c.kind) {
  case column_t::integer: return c.ints[a] == c.ints[b];
  case column_t::real: return c.reals[a] == c.reals[b];
  case column_t::boolean: return c.bools[a] == c.bools[b];
  case column_t::text: return c.codes[a] == c.codes[b];
  default: return false;
  }
}

bool present(const column_t &c, size_t r)
{
  switch (c.kind) {
  case column_t::real: return !std::isnan(c.reals[r]);
  case column_t::text: return c.codes[r] >= 0;
  default: return c.missing.empty() || !c.missing[r];
  }
}

void copy_cell(column_t &c, size_t from, size_t to)
{
  switch (c.kind) {
  case column_t::integer: c.ints[to] = c.ints[from]; break;
  case column_t::real: c.reals[to] = c.reals[from]; break;
  case column_t::boolean: c.bools[to] = c.bools[from]; break;
  case column_t::text: c.codes[to] = c.codes[from]; break;
  default: break;
  }
  if (!c.missing.empty()) c.missing[to] = c.missing[from];
}

void truncate(column_t &c, size_t n)
{
  if (!c.ints.empty()) c.ints.resize(n);
  if (!c.reals.empty()) c.reals.resize(n);
  if (!c.bools.empty()) c.bools.resize(n);
  if (!c.codes.empty()) c.codes.resize(n);
  if (!c.missing.empty()) c.missing.resize(n);
}

uint64_t row_hash(const columns_t &t, size_t from, size_t to, size_t r)
{
  uint64_t h = 1469598103934665603ULL;
  auto mix = [&](uint64_t x) { h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
  for (size_t i = from; i < to; ++i) {
    const auto &c = t.columns[i];
    if (!c.missing.empty() && c.missing[r]) { mix(0x5bd1e995); continue; }
    switch (c.kind) {
    case column_t::integer: mix(uint64_t(c.ints[r])); break;
    case column_t::real: { uint64_t x; std::memcpy(&x, &c.reals[r], sizeof x); mix(x); break; }
    case column_t::boolean: mix(c.bools[r]); break;
    case column_t::text: mix(uint64_t(int64_t(c.codes[r]))); break;
    default: break;
    }
  }
  return h;
}

} // namespace

indiv_sql_t indiv_sql(luna_duck::connection &db, bool all_ids, const std::set<std::string> &ids)
{
  std::map<int64_t, std::string> refs;
  {
    luna_duck::cursor c(db, "SELECT indiv_ref, indiv_id FROM luna_individuals");
    while (c.next()) refs[std::stoll(c.text(0))] = c.text(1);
  }
  indiv_sql_t out;
  if (refs.empty()) { out.id = "NULL::VARCHAR"; out.keep = all_ids ? "" : "FALSE"; return out; }
  const int64_t lo = refs.begin()->first, hi = refs.rbegin()->first;
  // refs are assigned 1, 2, ...: index a list by ref; otherwise a MAP literal
  const bool dense = lo >= 1 && hi <= int64_t(4 * refs.size()) + 4096;
  auto keep = [&](const std::string &id) { return all_ids || ids.count(id); };
  bool any = false, every = true;
  for (const auto &r : refs) {
    if (keep(r.second)) any = true;
    else every = false;
  }
  if (dense) {
    std::string names, sel;
    auto r = refs.begin();
    for (int64_t i = 1; i <= hi; ++i) {
      const bool has = r != refs.end() && r->first == i;
      names += (i > 1 ? "," : "") + (has ? sql_text(r->second) : std::string("NULL"));
      sel += (i > 1 ? "," : "") + std::string(has && keep(r->second) ? "true" : "false");
      if (has) ++r;
    }
    out.id = "([" + names + "]::VARCHAR[])[t._indiv]";
    if (!every) out.keep = any ? "([" + sel + "]::BOOLEAN[])[t._indiv]" : "FALSE";
  } else {
    std::string names, sel;
    for (const auto &r : refs) {
      names += (names.empty() ? "" : ", ") + std::to_string(r.first) + ": " + sql_text(r.second);
      if (keep(r.second)) sel += (sel.empty() ? "" : ", ") + std::to_string(r.first) + ": true";
    }
    out.id = "MAP {" + names + "}[t._indiv]";
    if (!every) out.keep = any ? "coalesce(MAP {" + sel + "}[t._indiv], false)" : "FALSE";
  }
  return out;
}

namespace {

columns_t read_table_typed(luna_duck::connection &db, const typed_table_t &t, bool all_ids, const std::set<std::string> &ids, bool sort)
{
  using luna_duck::ltype;
  if (t.vars.empty()) return columns_t{};
  columns_t out;
  // output columns: ID, factors, _seq (dropped below), variables
  std::vector<ltype> types{ltype::text};
  out.columns.emplace_back(); out.columns.back().name = "ID"; out.columns.back().kind = column_t::text;
  const auto who = indiv_sql(db, all_ids, ids);
  std::string select = "SELECT " + who.id, present_sql;
  auto add = [&](const std::string &name, const std::string &sql, ltype type, bool variable) {
    const char *cast = type == ltype::integer ? "BIGINT" : type == ltype::real ? "DOUBLE"
                     : type == ltype::boolean ? "BOOLEAN" : type == ltype::timepoint ? "UBIGINT" : "VARCHAR";
    select += ", CAST(" + sql + " AS " + cast + ")";
    if (variable) present_sql += (present_sql.empty() ? "" : " OR ") + sql + " IS NOT NULL";
    column_t col; col.name = name;
    col.kind = type == ltype::integer || type == ltype::timepoint ? column_t::integer
             : type == ltype::real ? column_t::real : type == ltype::boolean ? column_t::boolean : column_t::text;
    types.push_back(type);
    out.columns.push_back(std::move(col));
  };
  for (const auto &f : t.factors) add(f.first, "t." + quote_ident(f.second->sql_name), f.second->type, false);
  add("_seq", "t._seq", ltype::integer, false);
  const size_t nkeys = out.columns.size() - 1;   // ID + factors
  const size_t seq = nkeys;
  for (const auto &v : t.vars) add(v.first, "t." + quote_ident(v.second->sql_name), v.second->type, true);
  const size_t ncols = out.columns.size();

  // no join: stored row order (see indiv_sql)
  std::string from = " FROM " + quote_ident(t.def->sql_name) + " AS t WHERE (" + present_sql + ")";
  if (!who.keep.empty()) from += " AND " + who.keep;
  size_t expected = 0;
  {
    luna_duck::cursor c(db, "SELECT count(*)" + from);
    if (c.next()) expected = size_t(std::stoll(c.text(0)));
  }
  if (!expected) return columns_t{};
  for (auto &c : out.columns) {
    switch (c.kind) {
    case column_t::integer: c.ints.reserve(expected); c.missing.reserve(expected); break;
    case column_t::real: c.reals.reserve(expected); break;
    case column_t::boolean: c.bools.reserve(expected); c.missing.reserve(expected); break;
    default: c.codes.reserve(expected); break;
    }
  }

  // Stored order (sorting, when asked, is done below on row indices: a DuckDB
  // ORDER BY would hold a sorted copy of the table).
  std::vector<dictionary_t> dicts(ncols);
  std::vector<char> any(ncols, 0);
  std::vector<vec_t> vecs(ncols);
  chunks_t q(db, select + from);
  size_t n = 0;
  while (q.next()) {
    const idx_t size = duckdb_data_chunk_get_size(q.chunk);
    for (size_t i = 0; i < ncols; ++i) {
      auto v = duckdb_data_chunk_get_vector(q.chunk, i);
      vecs[i].data = duckdb_vector_get_data(v);
      vecs[i].valid = duckdb_vector_get_validity(v);
    }
    for (size_t i = 0; i < ncols; ++i) {
      auto &c = out.columns[i];
      const auto &v = vecs[i];
      for (idx_t r = 0; r < size; ++r) {
        const bool ok = v.ok(r);
        any[i] |= ok;
        switch (c.kind) {
        case column_t::integer: {
          int64_t x = 0;
          if (ok) {
            if (types[i] == ltype::timepoint) {
              const uint64_t u = static_cast<uint64_t *>(v.data)[r];
              if (u > uint64_t(INT64_MAX)) throw std::overflow_error("interval exceeds the signed 64-bit range: " + c.name);
              x = int64_t(u);
            } else x = static_cast<int64_t *>(v.data)[r];
          }
          c.ints.push_back(x); c.missing.push_back(!ok);
          break;
        }
        case column_t::real: c.reals.push_back(ok ? static_cast<double *>(v.data)[r] : std::nan("")); break;
        case column_t::boolean: c.bools.push_back(ok && static_cast<bool *>(v.data)[r]); c.missing.push_back(!ok); break;
        default: c.codes.push_back(ok ? dicts[i].code(c, v.text(r)) : -1); break;
        }
      }
    }
    n += size;
  }
  out.rows = n;
  if (!n) return columns_t{};
  for (auto &c : out.columns) finish_column(c);

  // The same (ID, factors) written more than once (the command run again with
  // the same levels) is one row, later values replacing earlier ones, as in
  // the result cache. Stored rows are grouped by individual (Luna writes one
  // at a time), so repeats are found per individual; an individual whose rows
  // are not contiguous falls back to sorting.
  if (!sort) {
    std::vector<char> seen(out.columns[0].levels.size(), 0);
    const auto &id = out.columns[0].codes;
    for (size_t r = 0; r < n && !sort; ++r)
      if (r == 0 || id[r] != id[r - 1]) {
        if (seen[id[r]]) sort = true;
        seen[id[r]] = 1;
      }
  }
  size_t kept = 0;
  auto merge = [&](size_t r, size_t into) {   // the later write wins each value
    auto &w = out.columns[seq].ints;
    const bool later = w[r] >= w[into];
    for (size_t i = nkeys + 1; i < ncols; ++i)
      if (present(out.columns[i], r) && (later || !present(out.columns[i], into))) copy_cell(out.columns[i], r, into);
    if (later) w[into] = w[r];
  };
  auto keep = [&](size_t r) {
    if (kept != r) for (auto &c : out.columns) copy_cell(c, r, kept);
    return kept++;
  };
  if (sort) {
    sort_rows(out, nkeys + 1);   // ID, factors, then write order
    for (size_t r = 0; r < n; ++r) {
      bool same = kept > 0;
      for (size_t i = 0; i < nkeys && same; ++i) same = same_value(out.columns[i], kept - 1, r);
      if (same) merge(r, kept - 1); else keep(r);
    }
  } else {
    // stored order is write order (_seq) within each individual
    std::unordered_multimap<uint64_t, size_t> rows;
    for (size_t r = 0; r < n; ++r) {
      if (r == 0 || out.columns[0].codes[r] != out.columns[0].codes[r - 1]) rows.clear();
      const uint64_t h = row_hash(out, 1, nkeys, r);
      size_t into = SIZE_MAX;
      for (auto [a, b] = rows.equal_range(h); a != b && into == SIZE_MAX; ++a) {
        bool same = true;
        for (size_t i = 1; i < nkeys && same; ++i) same = same_value(out.columns[i], a->second, r);
        if (same) into = a->second;
      }
      if (into != SIZE_MAX) merge(r, into);
      else rows.emplace(h, keep(r));
    }
  }
  if (kept != n) { for (auto &c : out.columns) truncate(c, kept); out.rows = kept; }

  std::vector<column_t> cols;
  for (size_t i = 0; i < ncols; ++i) {
    if (i == seq || (i > seq && !any[i])) continue;   // a variable with no values here is not a column
    finish_column(out.columns[i]);
    cols.push_back(std::move(out.columns[i]));
  }
  out.columns.swap(cols);
  return out;
}
#endif

} // namespace

columns_t to_columns(const std::vector<std::string> &names, rtable_data_t &&data)
{
  if (names.size() != data.size()) throw std::invalid_argument("result table has mismatched columns and data");
  columns_t t;
  t.rows = data.empty() ? 0 : data[0].size();
  for (size_t i = 0; i < names.size(); ++i) {
    if (data[i].size() != t.rows) throw std::invalid_argument("result table columns differ in length");
    t.columns.push_back(convert_column(names[i], std::move(data[i])));
  }
  data.clear();
  return t;
}

stored_catalog_t stored_tables(const std::string &path, bool all_ids, const std::set<std::string> &ids)
{
#ifdef HAS_DUCKDB
  luna_duck::connection db;
  luna_duck::catalog_t cat;
  if (open_typed(path, db, cat)) return stored_tables_typed(db, cat, all_ids, ids);
#endif
  return stored_tables_generic(path, all_ids, ids);
}

columns_t read_table(const std::string &path, const std::string &command, const std::string &strata,
                     bool all_ids, const std::set<std::string> &ids, bool sort)
{
  if (!all_ids && ids.empty()) return columns_t{};
#ifdef HAS_DUCKDB
  {
    luna_duck::connection db;
    luna_duck::catalog_t cat;
    if (open_typed(path, db, cat)) {
      std::vector<typed_table_t> match;
      for (const auto &def : cat.tables)
        if (def.command == command) {
          auto t = describe(def);
          if (t.key == strata) match.push_back(std::move(t));
        }
      if (match.empty()) return columns_t{};
      if (match.size() == 1) return read_table_typed(db, match[0], all_ids, ids, sort);
      // several stored tables share this key: merge through the import reader
    }
  }
#endif
  return read_table_generic(path, command, strata, all_ids, ids, sort);
}

} // namespace luna_results
