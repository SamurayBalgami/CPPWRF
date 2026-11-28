// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// WRF's time series at tslist locations (share/wrf_tsin.F, share/wrf_timeseries.F): the stations of the file
// `tslist` (lat / lon or i / j), each at its nearest grid point (calc_ts_locations: Lambert conformal map_set with
// the domain's point (1, 1), latlon_to_ij, NINT), sampled after every step (calc_ts: the time at the step's end) and
// written to PREFIX.dNN.TS (the surface values) and PREFIX.dNN.{UU,VV,WW,PH,TH,QV,PR} (profiles of the lowest
// max_ts_level levels) as WRF writes them, character for character (process_time_series = 1).
#include <memory>
#include <string>
#include <vector>

#include "core/field.hpp"

namespace cppwrf::dyn {
struct State;
struct BaseState;
}  // namespace cppwrf::dyn
namespace cppwrf::phys::driver {
class PhysicsSuite;
}

namespace cppwrf::cases {

struct TsOptions {
  std::string tslist;      // the tslist file (WRF: ./tslist); empty: no time series
  int max_ts_locs = 5;     // namelist &domains max_ts_locs (WRF reads at most this many)
  int ts_buf_size = 200;   // steps buffered before a write (the files' content does not depend on it)
  int max_ts_level = 15;   // profile levels
  bool unstagger = false;  // tslist_unstagger_winds
};

struct TsStation {
  std::string desc;  // A25 (as read, trailing blanks kept)
  std::string name;  // A5
  real lat = 0, lon = 0;
  int i = 0, j = 0;  // the tslist's i, j (an ij file)
};

// wrf_tsin: the stations of a tslist file; ij: the file gives I J (else LAT LON); map_proj 0 (ideal) reads i, j
std::vector<TsStation> read_tslist(const std::string& path, int max_ts_locs, int map_proj, bool& ij);

class TimeSeries {
 public:
  struct Domain {
    int id = 1;             // grid%id
    int nx = 0, ny = 0;     // mass points
    int nz = 0;
    int map_proj = 0;
    double truelat1 = 0, truelat2 = 0, stand_lon = 0, dx = 0;
    std::vector<double> xlat, xlong, hgt;  // mass points, (i, j) i fastest
    std::string start_date;                // simulation start, YYYY-MM-DD_HH:MM:SS
    std::string out_dir;
  };
  // calc_ts_locations: the stations of this domain and the files' headers (the files are replaced)
  TimeSeries(const TsOptions& o, const Domain& d);
  ~TimeSeries();
  int stations() const { return int(st_.size()); }
  // calc_ts after a step (minutes: minutesSinceSimulationStart at the step's end); rainnc: the microphysics'
  // accumulation (null: 0)
  void sample(const dyn::State& s, const dyn::BaseState& b, const phys::driver::PhysicsSuite* su, const Field2* rainnc,
              double minutes);
  // write_ts: the buffered lines appended to the files
  void flush();

 private:
  struct Loc {
    int k;       // the station's number in the tslist (1-based)
    int ix, iy;  // its grid point (Fortran, 1-based)
    std::string name;
  };
  TsOptions o_;
  Domain d_;
  std::vector<Loc> st_;
  int nval_ = 0;              // values per station and sample
  std::vector<std::vector<real>> buf_;  // per buffered sample: stations x nval
  std::vector<real> hours_;
  Buffer dev_;                // the device buffer of one sample
  std::string file(const Loc& l, const char* ending) const;
};

}  // namespace cppwrf::cases
