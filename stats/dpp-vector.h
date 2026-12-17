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

#ifndef __LUNA_DPP_VECTOR_H__
#define __LUNA_DPP_VECTOR_H__

#include <string>
#include <vector>

struct edf_t;
struct param_t;

// Separate low-rate/vector path for DPP.  Input channels are already
// window-level observations (e.g. SleepFM tokens), so this path does not
// apply raw-signal DSP or assume Fs >= 1 Hz.
namespace dpp_vector {
struct layout_t {
  int embedding_dim;
  int raw_offset;
  int context_offset;
  int geom_offset;
  int dyn_offset;
  bool raw;
  bool context;
  bool geom;
  bool dyn;
};

bool enabled(const param_t &);

// Column layout shared by vector extraction and the two-level subject
// summarizer.  The corpus format is intentionally numeric-only, so the
// fit side reconstructs this layout from embedding-dim= and
// vector-features=.
layout_t layout(int embedding_dim, const param_t &);

// Extract vector rows, optionally write a DPP corpus, and optionally apply
// a fitted DPP bundle.  Returns true when vector mode was selected.
bool run(edf_t &, param_t &);

// Generic labels used by the cohort fit/apply manifest.  The vector input
// channel names are deliberately not baked into the binary corpus format;
// channel ordering is validated at extraction time and the feature count
// is validated by the fitted bundle.
std::vector<std::string> labels(int n_channels, const param_t &);
} // namespace dpp_vector

#endif
