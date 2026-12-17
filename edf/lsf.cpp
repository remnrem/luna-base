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

// Luna Signal Format, with columnar input for either sample store.
#include "edf.h"
#include "dense_sample_store.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "defs/defs.h"
#include "param.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <utility>

extern logger_t logger;

#ifdef HAS_LSF
#include "duckdb/connection.h"

namespace {
namespace fs = std::filesystem;

constexpr uint64_t lsf_version = 1;

void require(bool ok, const std::string &message) {
  if (!ok) throw std::runtime_error(message);
}

std::string sql_string(const std::string &s) {
  std::string q = "'";
  for (char c : s) { q += c; if (c == '\'') q += c; }
  return q + "'";
}

std::string column(int s) { return "c" + std::to_string(s); }
std::string grid(int n) { return "grid-" + std::to_string(n) + ".parquet"; }

// Hex text preserves reserved bytes (including NUL), whitespace and arbitrary
// labels without introducing delimiters into the manifest grammar.
std::string hex(const std::string &s) {
  if (s.empty()) return "-";
  const char *digits = "0123456789abcdef";
  std::string out;
  for (unsigned char c : s) { out += digits[c >> 4]; out += digits[c & 15]; }
  return out;
}
std::string unhex(const std::string &s) {
  if (s == "-") return "";
  require(s.size() % 2 == 0, "invalid manifest string");
  auto digit = [](char c) -> int {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    throw std::runtime_error("invalid manifest hex digit");
  };
  std::string out;
  for (size_t i = 0; i < s.size(); i += 2)
    out += char(digit(s[i]) * 16 + digit(s[i+1]));
  return out;
}
std::string text(std::istream &in) {
  std::string s;
  require(bool(in >> s), "truncated manifest string");
  return unhex(s);
}
uint64_t integer(std::istream &in) {
  std::string s;
  require(bool(in >> s) && !s.empty(), "truncated manifest integer");
  uint64_t n = 0;
  for (char c : s) {
    require(c >= '0' && c <= '9', "invalid unsigned manifest integer");
    require(n <= (UINT64_MAX - (c-'0')) / 10, "manifest integer overflow");
    n = n * 10 + (c-'0');
  }
  return n;
}

struct channel_t {
  std::string label, transducer, unit, prefilter, reserved;
  int n = 0, dmin = 0, dmax = 0;
  double pmin = 0, pmax = 0;
};

void append_channel(edf_header_t &h, const channel_t &c, bool annotation = false) {
  const int s = h.ns++;
  h.label.push_back(c.label);
  h.transducer_type.push_back(c.transducer);
  h.phys_dimension.push_back(c.unit);
  h.prefiltering.push_back(c.prefilter);
  h.signal_reserved.push_back(c.reserved);
  h.n_samples.push_back(c.n);
  h.physical_min.push_back(c.pmin); h.physical_max.push_back(c.pmax);
  h.digital_min.push_back(c.dmin); h.digital_max.push_back(c.dmax);
  h.orig_physical_min.push_back(c.pmin); h.orig_physical_max.push_back(c.pmax);
  h.orig_digital_min.push_back(c.dmin); h.orig_digital_max.push_back(c.dmax);
  const double bv = (c.pmax-c.pmin) / double(c.dmax-c.dmin);
  h.bitvalue.push_back(annotation ? 1 : bv);
  h.offset.push_back(annotation ? 0 : c.pmax/bv-c.dmax);
  h.annotation_channel.push_back(annotation);
  if (!annotation) h.label2header[Helper::toupper(c.label)] = s;
  else h.t_track = s;
}

std::string onset_text(uint64_t tp) {
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out << '+' << tp / globals::tp_1sec;
  const uint64_t fraction = tp % globals::tp_1sec;
  if (fraction) {
    // LSF uses the Luna timeline's nanosecond time points.
    out << '.' << std::setw(9) << std::setfill('0') << fraction;
  }
  out << "\x14\x14";
  return out.str();
}

struct chunk_t {
  duckdb_data_chunk data = nullptr;
  ~chunk_t() { if (data) duckdb_destroy_data_chunk(&data); }
};
struct appender_t {
  duckdb_appender data = nullptr;
  ~appender_t() { if (data) duckdb_appender_destroy(&data); }
};
struct stream_statement {
  duckdb_prepared_statement data = nullptr;
  ~stream_statement() { if (data) duckdb_destroy_prepare(&data); }
  void execute(luna_duck::connection &db, const std::string &sql, luna_duck::result &result) {
    auto status = duckdb_prepare(db.handle,sql.c_str(),&data);
    luna_duck::check(status,duckdb_prepare_error(data));
    status = duckdb_execute_prepared_streaming(data,&result.data);
    luna_duck::check(status,duckdb_result_error(&result.data));
  }
};

// A sibling temporary directory is removed on failure; the manifest is written
// last and a successful bundle is published by rename. Existing outputs are
// refused, including attempts to overwrite the input bundle.
struct pending_bundle {
  fs::path path;
  bool committed = false;
  explicit pending_bundle(const fs::path &target) {
    for (unsigned i = 0; i < 1000; ++i) {
      path = fs::u8path(target.u8string() + ".tmp-" + std::to_string(i));
      std::error_code ec;
      if (fs::create_directory(path, ec)) return;
      require(!ec || ec == std::errc::file_exists, "cannot create temporary LSF bundle: " + ec.message());
    }
    throw std::runtime_error("cannot reserve temporary LSF bundle");
  }
  ~pending_bundle() {
    if (!committed) { std::error_code ec; fs::remove_all(path, ec); }
  }
};
}
#endif

bool edf_t::has_lsf() {
#ifdef HAS_LSF
  return true;
#else
  return false;
#endif
}

bool edf_t::write_lsf(const std::string &path, const std::vector<int> &channels) {
#ifndef HAS_LSF
  return Helper::vmode_halt("LSF support requires a build with LSF=1 (DuckDB SDK)");
#else
  try {
    const fs::path target = fs::u8path(Helper::expand(path));
    require(!fs::exists(target), "output already exists: " + target.u8string());
    require(!channels.empty(), "no data channels selected");
    require(header.nr > 0 && header.record_duration_tp > 0, "empty or invalid recording");
    require(std::isfinite(header.record_duration) && header.record_duration > 0
            && std::fabs(header.record_duration*globals::tp_1sec-double(header.record_duration_tp)) <= 1.0,
            "inconsistent record duration");
    require(header.reserved.size() == 44 && (header.edfplus || header.continuous), "invalid recording header");
    require(globals::tp_1sec == 1000000000ULL, "unsupported time-point unit");

    std::set<int> unique;
    std::vector<int> rr;
    for (int r = timeline.first_record(); r != -1; r = timeline.next_record(r)) rr.push_back(r);
    require(rr.size() == size_t(header.nr), "record count differs from retained timeline");
    std::map<int,std::vector<int>> groups;
    for (size_t i = 0; i < channels.size(); ++i) {
      const int s = channels[i];
      require(s >= 0 && s < header.ns && header.is_data_channel(s), "invalid data channel selection");
      require(unique.insert(s).second, "duplicate data channel selection");
      require(header.n_samples[s] > 0 && uint64_t(header.n_samples[s]) <= header.record_duration_tp,
              "LSF requires positive samples per record within time-point resolution");
      require(std::isfinite(header.physical_min[s]) && std::isfinite(header.physical_max[s])
              && header.physical_min[s] != header.physical_max[s]
              && header.digital_min[s] >= -32768 && header.digital_max[s] <= 32767
              && header.digital_min[s] < header.digital_max[s], "invalid channel calibration");
      groups[header.n_samples[s]].push_back(int(i));
    }
    require(read_records(0, header.nr_all-1), "could not load EDF records");
    uint64_t previous_end = 0;
    for (size_t i = 0; i < rr.size(); ++i) {
      const int r = rr[i];
      const uint64_t tp = timeline.timepoint(r);
      require(tp >= previous_end && tp <= UINT64_MAX-header.record_duration_tp,
              "overlapping records or time-point overflow");
      if (header.continuous)
        require(tp == uint64_t(i)*header.record_duration_tp, "continuous recording has discontinuous timing");
      previous_end = tp + header.record_duration_tp;
      for (int s : channels)
        require(records.at(r).data[s].size() == size_t(header.n_samples[s]), "invalid record sample count");
    }

    pending_bundle pending(target);
    luna_duck::connection db;
    db.open(nullptr);
    db.exec("SET threads=1");
    db.exec("SET preserve_insertion_order=true");
    // First-stage writer stages one rate group at a time in DuckDB. Chunked
    // appends avoid per-cell SQL; a streaming encoder can replace this later.
    for (const auto &g : groups) {
      std::string sql = "CREATE TABLE samples (";
      for (size_t j = 0; j < g.second.size(); ++j)
        sql += (j ? ", " : "") + column(g.second[j]) + " SMALLINT";
      db.exec(sql + ")");
      {
        appender_t app;
        luna_duck::check(duckdb_appender_create(db.handle, nullptr, "samples", &app.data), "creating LSF appender");
        std::vector<duckdb_logical_type> types;
        for (size_t j = 0; j < g.second.size(); ++j) types.push_back(duckdb_create_logical_type(DUCKDB_TYPE_SMALLINT));
        chunk_t chunk;
        chunk.data = duckdb_create_data_chunk(types.data(), types.size());
        for (auto &type : types) duckdb_destroy_logical_type(&type);
        require(chunk.data != nullptr, "creating LSF data chunk");
        const uint64_t total = uint64_t(rr.size()) * g.first;
        const idx_t capacity = duckdb_vector_size();
        for (uint64_t base = 0; base < total; base += capacity) {
          const idx_t count = idx_t(std::min<uint64_t>(capacity, total-base));
          for (size_t j = 0; j < g.second.size(); ++j) {
            auto *out = static_cast<int16_t*>(duckdb_vector_get_data(duckdb_data_chunk_get_vector(chunk.data,j)));
            const int s = channels[g.second[j]];
            for (uint64_t i = base; i < base+count; ) {
              const size_t offset = i%g.first;
              const size_t n = std::min<uint64_t>(g.first-offset,base+count-i);
              const auto &samples = records.at(rr[i/g.first]).data[s];
              std::copy_n(samples.data()+offset,n,out+(i-base));
              i += n;
            }
          }
          duckdb_data_chunk_set_size(chunk.data,count);
          luna_duck::check(duckdb_append_data_chunk(app.data,chunk.data), "appending LSF samples");
        }
        luna_duck::check(duckdb_appender_close(app.data), "closing LSF appender");
      }
      // LSF uses physical row order as sample order. Preserve it during COPY.
      db.exec("COPY samples TO "
              + sql_string((pending.path/grid(g.first)).u8string())
              + " (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 262144)");
      db.exec("DROP TABLE samples");
    }

    std::ofstream out(pending.path/"manifest.txt", std::ios::binary);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "LUNA_LSF " << lsf_version << '\n' << globals::tp_1sec << ' ' << rr.size() << ' '
        << header.record_duration << ' ' << header.record_duration_tp << ' '
        << header.edfplus << ' ' << header.continuous << ' ' << channels.size() << '\n';
    out << hex(id) << '\n' << hex(header.version) << '\n' << hex(header.patient_id) << '\n'
        << hex(header.recording_info) << '\n' << hex(header.startdate) << '\n'
        << hex(header.starttime) << '\n'
        << hex(std::string(header.reserved.begin(),header.reserved.end())) << '\n';
    for (int s : channels) {
      out << hex(header.label[s]) << ' ' << hex(header.transducer_type[s]) << ' '
          << hex(header.phys_dimension[s]) << ' ' << hex(header.prefiltering[s]) << ' '
          << hex(header.signal_reserved[s]) << ' ' << header.n_samples[s] << ' '
          << header.physical_min[s] << ' ' << header.physical_max[s] << ' '
          << header.digital_min[s] << ' ' << header.digital_max[s] << '\n';
    }
    for (int r : rr) out << timeline.timepoint(r) << '\n';
    out << "END\n";
    out.close();
    require(bool(out), "could not write LSF manifest");
    require(!fs::exists(target), "LSF output appeared while writing");
    fs::rename(pending.path,target);
    pending.committed = true;
    if (has_edf_annots)
      logger << "  LSF does not embed EDF annotation events; use WRITE-ANNOTS to save these separately\n";
    logger << "  wrote LSF " << target.u8string() << " (" << channels.size() << " signals, " << rr.size() << " records)\n";
    return true;
  } catch (const std::exception &e) {
    return Helper::vmode_halt(std::string("could not write LSF: ") + e.what());
  }
#endif
}

bool edf_t::attach_lsf(const std::string &path, const std::string &individual,
                       const std::set<std::string> *signals,
                       const std::set<std::string> *drop, bool silent) {
#ifndef HAS_LSF
  return Helper::vmode_halt("LSF support requires a build with LSF=1 (DuckDB SDK)");
#else
  init();
  filename = Helper::expand(path);
  id = individual;
  try {
    const bool dense = globals::use_dense_sample_store;
    require(!dense || !globals::read_digital_values, "sample-store=dense currently requires physical samples");
    std::ifstream in(fs::u8path(filename)/"manifest.txt",std::ios::binary);
    in.imbue(std::locale::classic());
    std::string magic;
    require(bool(in >> magic) && magic == "LUNA_LSF", "missing LSF manifest signature");
    require(integer(in) == lsf_version, "unsupported LSF version");
    require(integer(in) == globals::tp_1sec && globals::tp_1sec == 1000000000ULL, "LSF time-point unit mismatch");
    const uint64_t nr = integer(in);
    require(nr > 0 && nr <= INT32_MAX, "invalid LSF record count");
    double duration = 0;
    require(bool(in >> duration) && std::isfinite(duration) && duration > 0, "invalid LSF record duration");
    const uint64_t duration_tp = integer(in);
    require(duration_tp > 0 && duration_tp <= UINT64_MAX/nr, "invalid LSF duration in time points");
    require(std::fabs(duration*globals::tp_1sec - double(duration_tp)) <= 1.0, "inconsistent LSF duration");
    const uint64_t plus = integer(in), continuous = integer(in), ns = integer(in);
    require(plus <= 1 && continuous <= 1 && (plus || continuous), "invalid LSF continuity flags");
    require(ns > 0 && ns < 65535, "invalid LSF channel count");
    text(in); // source ID is provenance; caller controls the current ID
    header.version = text(in); header.patient_id = text(in);
    header.recording_info = text(in); header.startdate = text(in);
    header.starttime = text(in);
    const std::string reserved = text(in);
    require(reserved.size() == 44, "invalid LSF recording reserved field");
    header.reserved.assign(reserved.begin(),reserved.end());
    header.nr = header.nr_all = int(nr);
    header.record_duration = duration; header.record_duration_tp = duration_tp;
    header.edfplus = plus; header.continuous = continuous;

    std::vector<channel_t> cc(ns);
    std::set<std::string> labels;
    std::map<int,std::vector<int>> groups;
    for (size_t i = 0; i < ns; ++i) {
      auto &c = cc[i];
      c.label = text(in); c.transducer = text(in); c.unit = text(in);
      c.prefilter = text(in); c.reserved = text(in);
      const uint64_t n = integer(in);
      require(n > 0 && n <= INT32_MAX && n <= duration_tp, "invalid LSF samples per record");
      c.n = int(n);
      require(bool(in >> c.pmin >> c.pmax >> c.dmin >> c.dmax), "truncated LSF calibration");
      require(std::isfinite(c.pmin) && std::isfinite(c.pmax) && c.pmin != c.pmax
              && c.dmin >= -32768 && c.dmax <= 32767 && c.dmin < c.dmax, "invalid LSF calibration");
      require(!c.label.empty() && !Helper::imatch(c.label,"EDF Annotation",14), "invalid LSF data channel label");
      c.label = Helper::repair_label_commas(c.label);
      if (globals::replace_channel_spaces) c.label = Helper::search_replace(c.label,' ',globals::space_replacement);
      if (globals::sanitize_everything)
        c.label = Helper::trim(globals::replace_channel_spaces ? Helper::sanitize(c.label) : Helper::sanitize(c.label,' '),'_');
      if (globals::uppercase_channels) c.label = Helper::toupper(c.label);
      std::string base = c.label;
      for (int suffix = 1; labels.count(Helper::toupper(c.label)); ++suffix)
        c.label = base + "." + std::to_string(suffix);
      labels.insert(Helper::toupper(c.label));
      groups[c.n].push_back(int(i));
    }
    std::vector<uint64_t> onsets;
    uint64_t end = 0;
    for (uint64_t r = 0; r < nr; ++r) {
      const uint64_t tp = integer(in);
      require(tp >= end && tp <= UINT64_MAX-duration_tp, "invalid LSF record onsets");
      if (continuous) require(tp == r*duration_tp, "continuous LSF has discontinuous timing");
      onsets.push_back(tp); end = tp+duration_tp;
    }
    std::string token;
    require(bool(in >> token) && token == "END" && !(in >> token), "invalid LSF manifest terminator");

    // Validate payload schemas/counts before allocating the sample store.
    // A corrupt manifest must not turn a small file into an enormous allocation.
    luna_duck::connection db;
    db.open(nullptr);
    // Preserve physical sample order during projected scans.
    db.exec("SET threads=1");
    db.exec("SET preserve_insertion_order=true");
    for (const auto &g : groups) {
      const std::string source = "read_parquet(" + sql_string((fs::u8path(filename)/grid(g.first)).u8string()) + ")";
      luna_duck::result schema;
      db.query("SELECT * FROM " + source + " LIMIT 0",schema);
      require(duckdb_column_count(&schema.data) == g.second.size(), "LSF grid schema column count mismatch");
      for (size_t j = 0; j < g.second.size(); ++j)
        require(duckdb_column_type(&schema.data,j) == DUCKDB_TYPE_SMALLINT
                && std::string(duckdb_column_name(&schema.data,j)) == column(g.second[j]), "invalid LSF channel schema");
      luna_duck::result count;
      db.query("SELECT count(*) FROM " + source,count);
      require(duckdb_value_uint64(&count.data,0,0) == nr*uint64_t(g.first), "LSF sample count mismatch");
    }

    if (globals::clear_reserved) {
      header.reserved.assign(44,' ');
      for (auto &c : cc) c.reserved.assign(32,' ');
    }
    if (globals::anon) {
      header.patient_id = plus ? "X X X X" : ".";
      header.recording_info = plus ? "Startdate X X X X" : ".";
      header.startdate = "01.01.85";
    }
    if (!globals::force_starttime.empty()) header.starttime = globals::force_starttime;
    if (!globals::force_startdate.empty()) header.startdate = globals::force_startdate;
    if (globals::force_edf) {
      header.edfplus = false; header.continuous = true;
      for (uint64_t r = 0; r < nr; ++r) onsets[r] = r*duration_tp;
      std::fill(header.reserved.begin(),header.reserved.begin()+5,' ');
    }

    std::vector<int> slots(ns,-1);
    for (size_t i = 0; i < ns; ++i) {
      auto c = cc[i];
      header.label_all[Helper::toupper(c.label)] = int(i);
      header.n_samples_all.push_back(c.n);
      bool include = !signals || signal_list_t::match(signals,&c.label,labels);
      std::string d = cc[i].label;
      if (include && drop && signal_list_t::match(drop,&d,labels)) include = false;
      if (!include) continue;
      slots[i] = header.ns;
      inp_signals_n.insert(int(i));
      append_channel(header,c);
    }
    require(header.ns > 0, "no LSF data channels matched selection");
    // Add a timing-only TAL channel to satisfy the established EDF+ contracts.
    if (header.edfplus) {
      channel_t tt;
      tt.label = "EDF Annotations"; tt.pmin = 0; tt.pmax = 1;
      tt.dmin = -32768; tt.dmax = 32767;
      tt.n = std::max<int>(globals::edf_timetrack_size, (onset_text(onsets.back()).size()+2)/2);
      uint64_t offset = 0;
      for (int n : header.n_samples_all) offset += uint64_t(n)*2;
      require(offset <= INT32_MAX, "LSF record too large for existing EDF store");
      header.t_track_edf_offset = int(offset);
      append_channel(header,tt,true);
      header.label_all[Helper::toupper(tt.label)] = int(ns);
      header.n_samples_all.push_back(tt.n);
      inp_signals_n.insert(int(ns));
    }
    header.ns_all = int(header.n_samples_all.size());
    header.nbytes_header = header_size = 256+256*header.ns_all;
    uint64_t bytes = 0;
    for (int n : header.n_samples_all) bytes += uint64_t(n)*2;
    require(bytes <= INT32_MAX, "LSF record too large for existing EDF store");
    record_size = int(bytes);
    if (header.edfplus) {
      header.reserved[0]='E'; header.reserved[1]='D'; header.reserved[2]='F';
      header.reserved[3]='+'; header.reserved[4]=header.continuous ? 'C' : 'D';
    }
    lsf_input = true;
    if (!header.continuous)
      for (int r = 0; r < header.nr; ++r) cached_EDF_timepoints[r] = onsets[r];
    timeline.init_timeline();
    header.last_time_point_tp_orig = timeline.last_time_point_tp;

    std::vector<edf_record_t*> record_slots;
    if (dense) {
      dense_samples = std::make_shared<dense_sample_store_t>(*this);
      dense_quantize_updates = globals::quantize_dense_updates;
    } else {
      record_slots.reserve(header.nr);
      for (int r = 0; r < header.nr; ++r) {
        auto record = records.emplace_hint(records.end(),r,edf_record_t(this));
        record_slots.push_back(&record->second);
        if (header.t_track >= 0) record->second.add_annot(onset_text(onsets[r]),header.t_track);
      }
    }

    for (const auto &g : groups) {
      const std::string source = "read_parquet(" + sql_string((fs::u8path(filename)/grid(g.first)).u8string()) + ")";
      std::vector<int> selected;
      std::string query = "SELECT ";
      for (int i : g.second) if (slots[i] >= 0) {
        if (!selected.empty()) query += ", ";
        selected.push_back(i); query += column(i);
      }
      if (selected.empty()) continue; // schemas/counts already validated
      stream_statement scan;
      luna_duck::result result;
      scan.execute(db,query + " FROM " + source,result);
      uint64_t pos = 0;
      const uint64_t expected = nr * uint64_t(g.first);
      std::vector<std::vector<double>> packed;
      if (dense) {
        packed.resize(selected.size());
        for (auto &samples : packed) {
          require(expected <= samples.max_size(), "LSF channel exceeds the addressable sample count");
          samples.resize(size_t(expected));
        }
      }
      while (true) {
        chunk_t chunk;
        chunk.data = duckdb_fetch_chunk(result.data);
        if (!chunk.data) break;
        const idx_t count = duckdb_data_chunk_get_size(chunk.data);
        require(pos <= expected && count <= expected-pos, "too many LSF samples");
        for (size_t c = 0; c < selected.size(); ++c) {
          const int s = slots[selected[c]];
          auto vec = duckdb_data_chunk_get_vector(chunk.data,c);
          const auto *data = static_cast<const int16_t*>(duckdb_vector_get_data(vec));
          auto *validity = duckdb_vector_get_validity(vec);
          if (validity) for (idx_t k = 0; k < count; ++k)
            require(duckdb_validity_row_is_valid(validity,k), "NULL LSF signal sample");
          if (dense) {
            const double scale = header.bitvalue[s], offset = header.offset[s];
            double *out = packed[c].data()+size_t(pos);
            for (idx_t k = 0; k < count; ++k)
              out[k] = edf_record_t::dig2phys(data[k],scale,offset);
            continue;
          }
          for (uint64_t i = pos; i < pos+count; ) {
            const size_t offset = i%g.first;
            const size_t n = std::min<uint64_t>(g.first-offset,pos+count-i);
            auto &samples = record_slots[i/g.first]->data[s];
            std::copy_n(data+(i-pos),n,samples.data()+offset);
            i += n;
          }
        }
        pos += count;
      }
      const char *error = duckdb_result_error(&result.data);
      require(!error, error ? error : "LSF scan failed");
      require(pos == expected, "LSF sample count mismatch");
      if (dense)
        for (size_t c = 0; c < selected.size(); ++c)
          dense_samples->replace(slots[selected[c]],std::move(packed[c]));
    }
    swap_in_aliases();
    if (!silent) logger << "  attached LSF " << filename << ": " << header.nr
                        << " records, " << header.ns << " selected signals (including timing track), "
                        << timeline.total_duration_tp*globals::tp_duration << "s of data"
                        << (dense ? " in the dense sample store" : "") << "\n";
    return true;
  } catch (const std::exception &e) {
    const std::string message = std::string("could not read LSF: ") + e.what();
    init();
    return Helper::vmode_halt(message);
  }
#endif
}

void proc_write_lsf(edf_t &edf, param_t &param) {
  if (!edf_t::has_lsf()) {
    Helper::halt("LSF support requires a build with LSF=1 (DuckDB SDK)");
    return;
  }
  std::string path = param.requires("out");
  if (!Helper::file_extension(path,"lsf")) path += ".lsf";
  // Match WRITE's mask/restructure policy before serializing retained records.
  if (!edf.timeline.epoched()) edf.timeline.set_epoch(30,30);
  edf.restructure();
  std::vector<int> channels;
  if (param.has("channels")) {
    for (const auto &label : param.strvector("channels")) {
      const int s = edf.header.signal(label);
      if (s < 0 || !edf.header.is_data_channel(s)) Helper::halt("unknown LSF data channel: " + label);
      channels.push_back(s);
    }
  } else {
    signal_list_t selected = edf.header.signal_list(param.has("sig") ? param.value("sig") : "*",true);
    for (int i = 0; i < selected.size(); ++i) channels.push_back(selected(i));
  }
  if (!edf.write_lsf(path,channels)) return;
  if (param.has("sample-list")) {
    std::ofstream out(std::filesystem::u8path(Helper::expand(param.value("sample-list"))),std::ios::app);
    out << edf.id << '\t' << Helper::expand(path);
    if (param.has("with-annots")) for (const auto &a : edf.annot_files) out << '\t' << a;
    out << '\n';
    out.close();
    if (!out) Helper::halt("could not append LSF sample list");
  }
}
