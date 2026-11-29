// SPDX-License-Identifier: GPL-3.0-or-later
#include "cases/time_series.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "core/backend.hpp"
#include "core/constants.hpp"
#include "core/libm.hpp"
#include "core/llxy.hpp"
#include "core/parse_real.hpp"
#include "dyn/state.hpp"
#include "io/fortran_format.hpp"
#include "phys/driver/suite.hpp"

namespace cppwrf::cases {

namespace {

namespace ff = io::fortran;

// Fortran formatted input of one field (blanks are null: BLANK='NULL', OPEN's default)
std::string field(const std::string& line, std::size_t at, std::size_t w) {
  std::string f = at < line.size() ? line.substr(at, w) : std::string();
  f.erase(std::remove(f.begin(), f.end(), ' '), f.end());
  return f;
}
// Fw.d input: without a decimal point (and exponent) the last d digits are the fraction
real read_f(const std::string& line, std::size_t at, std::size_t w, int d, const std::string& what) {
  std::string f = field(line, at, w);
  if (f.empty()) return real(0);
  if (f.find_first_of(".eEdD") == std::string::npos) {
    std::string sign;
    if (f[0] == '+' || f[0] == '-') {
      sign = f.substr(0, 1);
      f.erase(0, 1);
    }
    if (int(f.size()) <= d) f = std::string(std::size_t(d + 1) - f.size(), '0') + f;
    f = sign + f.substr(0, f.size() - std::size_t(d)) + "." + f.substr(f.size() - std::size_t(d));
  }
  for (char& c : f)
    if (c == 'd' || c == 'D') c = 'e';
  try {
    std::size_t used = 0;
    (void)std::stod(f, &used);
    if (used != f.size()) throw std::invalid_argument(f);
    return sto_kind<real>(f);
  } catch (const std::exception&) {
    throw std::runtime_error("tslist: '" + line + "': " + what + " is not a number (Error --- Maybe check that the "
                             "header (I,J) vs (LAT,LON) matches the provided information)");
  }
}
long read_i(const std::string& line, std::size_t at, std::size_t w, const std::string& what) {
  const std::string f = field(line, at, w);
  if (f.empty()) return 0;
  std::size_t used = 0;
  long v = 0;
  try {
    v = std::stol(f, &used);
  } catch (const std::exception&) {
    used = 0;
  }
  if (used != f.size())
    throw std::runtime_error("tslist: '" + line + "': " + what + " is not an integer (Error --- Maybe check that the "
                             "header (I,J) vs (LAT,LON) matches the provided information)");
  return v;
}

constexpr int kMaxStations = 256;  // the gather kernel's station table (its arguments)

// calc_ts for the stations: the 14 values of the TS line, then max_ts_level values of u, v, w, geopotential height,
// theta, qv and p, per station (out: station s at s * nval)
struct KTsGather {
  View3<const real> u, v, w, ph, t, p, qv, tslb, q[5];
  BView3<const real> phb, pb;
  BView2<const real> cosa, sina;
  View2<const real> u10, v10, t2, q2, psfc, glw, gsw, hfx, lh, tsk, rainc, rainnc;
  View1<const real> fnm, fnp;
  View1<real> out;
  int ix[kMaxStations], iy[kMaxStations];
  int nq, nz, levels, nval;
  bool has_tslb, has_rainnc, unstagger;
  // calc_p8w of the column at w level k
  CPPWRF_HD real zw(int i, int j, int k) const { return (phb(i, j, k) + ph(i, j, k)) / real(cst::g); }
  CPPWRF_HD real zm(int i, int j, int k) const { return real(0.5) * (zw(i, j, k) + zw(i, j, k + 1)); }
  CPPWRF_HD real pf(int i, int j, int k) const { return p(i, j, k) + pb(i, j, k); }
  CPPWRF_HD real p8w(int i, int j, int k) const {
    if (k == 0) {
      const real z0 = zw(i, j, 0), z1 = zm(i, j, 0), z2 = zm(i, j, 1);
      const real w1 = (z0 - z2) / (z1 - z2), w2 = real(1.) - w1;
      return w1 * pf(i, j, 0) + w2 * pf(i, j, 1);
    }
    if (k == nz) {
      const real z0 = zw(i, j, nz), z1 = zm(i, j, nz - 1), z2 = zm(i, j, nz - 2);
      const real w1 = (z0 - z2) / (z1 - z2), w2 = real(1.) - w1;
      return rexp(w1 * rlog(pf(i, j, nz - 1)) + w2 * rlog(pf(i, j, nz - 2)));
    }
    return fnm(k) * pf(i, j, k) + fnp(k) * pf(i, j, k - 1);
  }
  CPPWRF_HD void operator()(int s, int, int) const {
    const int i = ix[s] - 1, j = iy[s] - 1;
    real* o = &out(s * nval);
    const real ca = cosa(i, j), sa = sina(i, j);
    o[0] = t2(i, j);
    o[1] = q2(i, j);
    o[2] = u10(i, j) * ca - v10(i, j) * sa;
    o[3] = v10(i, j) * ca + u10(i, j) * sa;
    o[4] = psfc(i, j);
    o[5] = glw(i, j);
    o[6] = gsw(i, j);
    o[7] = hfx(i, j);
    o[8] = lh(i, j);
    o[9] = tsk(i, j);
    o[10] = has_tslb ? tslb(i, j, 0) : real(0);
    o[11] = rainc(i, j);
    o[12] = has_rainnc ? rainnc(i, j) : real(0);
    real clw = 0;
    for (int m = 0; m < nq; ++m)
      for (int k = 0; k < nz; ++k) clw = clw + q[m](i, j, k) * (p8w(i, j, k) - p8w(i, j, k + 1));
    o[13] = clw / real(cst::g);
    const real rvrd = real(cst::r_v) / real(cst::r_d);
    real* pr = o + 14;
    for (int k = 0; k < levels; ++k) {
      if (unstagger) {
        pr[k] = ((u(i, j, k) * ca - v(i, j, k) * sa) + (u(i + 1, j, k) * cosa(i + 1, j) - v(i + 1, j, k) * sina(i + 1, j))) /
                real(2.0);
        pr[levels + k] = ((v(i, j, k) * ca + u(i, j, k) * sa) +
                          (v(i, j + 1, k) * cosa(i, j + 1) + u(i, j + 1, k) * sina(i, j + 1))) / real(2.0);
      } else {
        pr[k] = u(i, j, k) * ca - v(i, j, k) * sa;
        pr[levels + k] = v(i, j, k) * ca + u(i, j, k) * sa;
      }
      pr[2 * levels + k] = (w(i, j, k) + w(i, j, k + 1)) / real(2.0);
      pr[3 * levels + k] = real(0.5) * ((phb(i, j, k) + ph(i, j, k)) + (phb(i, j, k + 1) + ph(i, j, k + 1))) / real(9.81);
      pr[4 * levels + k] = (t(i, j, k) + real(cst::t0)) / (real(1.) + rvrd * qv(i, j, k));
      pr[5 * levels + k] = qv(i, j, k);
      pr[6 * levels + k] = pb(i, j, k) + p(i, j, k);
    }
  }
};

const char* const kEndings[] = {"UU", "VV", "WW", "PH", "TH", "QV", "PR"};  // write_ts' order

}  // namespace

std::vector<TsStation> read_tslist(const std::string& path, int max_ts_locs, int map_proj, bool& ij) {
  std::vector<TsStation> v;
  ij = false;
  if (max_ts_locs <= 0) return v;
  std::ifstream in(path);
  if (!in) throw std::runtime_error("tslist: cannot open " + path);
  std::string l1, l2, l3;
  if (!std::getline(in, l1) || !std::getline(in, l2) || !std::getline(in, l3))
    throw std::runtime_error("tslist: " + path + ": the three header lines are missing");
  auto cap = [](std::string s) {
    for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
    return s;
  };
  const std::string a = cap(l2.size() > 32 ? l2.substr(32, 7) : ""), b = cap(l2.size() > 41 ? l2.substr(41, 7) : "");
  if (a.find("LAT") != std::string::npos && b.find("LON") != std::string::npos) ij = false;
  else if (a.find('I') != std::string::npos && b.find('J') != std::string::npos) ij = true;
  else throw std::runtime_error("tslist: " + path + ": Error in wrf_tsin: Header line requires either LAT LON or I J");
  std::string line;
  while (int(v.size()) < max_ts_locs && std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    TsStation s;
    s.desc = line.substr(0, std::min<std::size_t>(25, line.size()));
    s.desc.resize(25, ' ');
    s.name = line.size() > 26 ? line.substr(26, 5) : "";
    s.name.resize(5, ' ');
    if (map_proj == 0 || ij) {
      s.i = int(read_i(line, 32, 7, "I"));
      s.j = int(read_i(line, 40, 8, "J"));
    } else {
      s.lat = read_f(line, 32, 7, 3, "LAT");
      s.lon = read_f(line, 40, 8, 3, "LON");
    }
    v.push_back(s);
  }
  return v;
}

std::string TimeSeries::file(const Loc& l, const char* ending) const {
  // TRIM(name)//'.d00.TS', the domain's number over the 00, the ending over TS
  std::string n = l.name;
  while (!n.empty() && n.back() == ' ') n.pop_back();
  return d_.out_dir + "/" + n + ".d" + ff::I(d_.id, 2, 2) + "." + ending;
}

TimeSeries::TimeSeries(const TsOptions& o, const Domain& d) : o_(o), d_(d) {
  bool ij = false;
  const std::vector<TsStation> sl = read_tslist(o.tslist, o.max_ts_locs, d.map_proj, ij);
  if (o.max_ts_level < 1 || o.max_ts_level > d.nz - 1)
    throw std::runtime_error("tslist: max_ts_level = " + std::to_string(o.max_ts_level) + " must be 1 .. " +
                             std::to_string(d.nz - 1) + " (WRF reads the levels above max_ts_level's w level)");
  llxy::LcProj proj;
  if (!(d.map_proj == 0 || ij)) {
    if (d.map_proj != 1)
      throw std::runtime_error("tslist: stations by LAT LON with map_proj = " + std::to_string(d.map_proj) +
                               " are not supported (Lambert conformal, 1, only; or give I J)");
    proj.set(real(d.truelat1), real(d.truelat2), real(d.stand_lon), real(d.xlat.at(0)), real(d.xlong.at(0)), real(1.),
             real(1.), real(d.dx));
  }
  const int ide = d.nx + 1, jde = d.ny + 1;
  std::vector<real> lat, lon;
  for (std::size_t k = 0; k < sl.size(); ++k) {
    real rx, ry;
    if (d.map_proj == 0 || ij) {
      rx = real(sl[k].i);
      ry = real(sl[k].j);
    } else {
      proj.latlon_to_ij(sl[k].lat, sl[k].lon, rx, ry);
    }
    const int ix = int(std::lround(rx)), iy = int(std::lround(ry));
    if (ix < 1 || ix > ide || iy < 1 || iy > jde) continue;  // outside the domain: dropped
    if (ix == ide || iy == jde)
      throw std::runtime_error("tslist: station " + std::to_string(k + 1) + " lies on the domain's staggered end (i = " +
                               std::to_string(ix) + ", j = " + std::to_string(iy) +
                               "): WRF samples outside the mass grid there; not supported");
    if (o.unstagger && (ix >= d.nx || iy >= d.ny))
      throw std::runtime_error("tslist: station " + std::to_string(k + 1) + " with tslist_unstagger_winds on the east / "
                               "north edge (WRF averages with the points beyond it); not supported");
    st_.push_back(Loc{int(k) + 1, ix, iy, sl[k].name});
    lat.push_back(ij || d.map_proj == 0 ? real(0) : sl[k].lat);
    lon.push_back(ij || d.map_proj == 0 ? real(0) : sl[k].lon);
  }
  if (int(st_.size()) > kMaxStations)
    throw std::runtime_error("tslist: more than " + std::to_string(kMaxStations) + " stations in one domain");
  // the headers (calc_ts_locations): every file replaced
  for (std::size_t n = 0; n < st_.size(); ++n) {
    const Loc& l = st_[n];
    const TsStation& s = sl[std::size_t(l.k - 1)];
    const std::size_t at = std::size_t(l.ix - 1) + std::size_t(l.iy - 1) * std::size_t(d.nx);
    const real xlat = real(d.xlat.at(at)), xlong = real(d.xlong.at(at)), hgt = real(d.hgt.at(at));
    const bool from_file = !(ij || d.map_proj == 0);
    const real hlat = from_file ? lat[n] : xlat, hlon = from_file ? lon[n] : xlong;
    std::string h = ff::A(s.desc + " ", 26) + ff::I(d.id, 2) + ff::I(l.k, 3) + ff::A(" " + s.name, 6) + ff::A(" (", 2) +
                    ff::F(hlat, 7, 3) + ff::A(",", 1) + ff::F(hlon, 8, 3) + ff::A(") (", 3) + ff::I(l.ix, 4) +
                    ff::A(",", 1) + ff::I(l.iy, 4) + ff::A(") (", 3) + ff::F(xlat, 7, 3) + ff::A(",", 1) +
                    ff::F(xlong, 8, 3) + ff::A(") ", 2) + ff::F(hgt, 6, 1) + ff::A(" meters", 7) + ff::A("  ", 2) +
                    ff::A(d.start_date, 19);
    // (Fortran output drops trailing blanks of nothing; the header ends with the date)
    std::filesystem::create_directories(d.out_dir);
    for (const char* e : {"TS", "UU", "VV", "PH", "TH", "QV", "WW", "PR"}) {
      std::ofstream f(file(l, e), std::ios::trunc);
      if (!f) throw std::runtime_error("tslist: cannot write " + file(l, e));
      f << h << "\n";
    }
  }
  nval_ = 14 + 7 * o.max_ts_level;
  if (!st_.empty()) dev_ = Buffer(std::size_t(nval_) * st_.size());
}

TimeSeries::~TimeSeries() {
  try {
    flush();
  } catch (...) {
  }
}

void TimeSeries::sample(const dyn::State& s, const dyn::BaseState& b, const phys::driver::PhysicsSuite* su,
                        const Field2* rainnc, double minutes) {
  if (st_.empty()) return;
  if (!su) throw std::runtime_error("tslist: the time series need the column physics (T2, Q2, U10, ...)");
  KTsGather k{};
  k.u = s.u_2.cview(); k.v = s.v_2.cview(); k.w = s.w_2.cview(); k.ph = s.ph_2.cview(); k.t = s.t_2.cview();
  k.p = s.p.cview(); k.qv = s.q_2[std::size_t(s.P_QV)].cview();
  k.has_tslb = su->tslb.base() != nullptr;
  if (k.has_tslb) k.tslb = su->tslb.cview();
  int nq = 0;
  std::vector<int> qi;
  for (int idx : {s.P_QC, s.P_QR, s.P_QI, s.P_QS, s.P_QG})
    if (idx >= 0) qi.push_back(idx);
  std::sort(qi.begin(), qi.end());  // calc_ts: DO mm = 1, num_moist (the moist array's order)
  for (int idx : qi) k.q[nq++] = s.q_2[std::size_t(idx)].cview();
  k.nq = nq;
  k.phb = b.phb.view(); k.pb = b.pb.view(); k.cosa = b.cosa.view(); k.sina = b.sina.view();
  k.u10 = su->u10.cview(); k.v10 = su->v10.cview(); k.t2 = su->t2.cview(); k.q2 = su->q2.cview();
  k.psfc = su->psfc.cview(); k.glw = su->glw.cview(); k.gsw = su->gsw.cview(); k.hfx = su->hfx.cview();
  k.lh = su->lh.cview(); k.tsk = su->tsk.cview(); k.rainc = su->rainc.cview();
  k.has_rainnc = rainnc && rainnc->base();
  if (k.has_rainnc) k.rainnc = rainnc->cview();
  k.fnm = b.fnm.view(); k.fnp = b.fnp.view();
  k.out = View1<real>{dev_.get()};
  for (std::size_t n = 0; n < st_.size(); ++n) {
    k.ix[n] = st_[n].ix;
    k.iy[n] = st_[n].iy;
  }
  k.nz = d_.nz;
  k.levels = o_.max_ts_level;
  k.nval = nval_;
  k.unstagger = o_.unstagger;
  {
    const tile::Whole whole;
    parallel_for(Range3D{0, int(st_.size()), 0, 1, 0, 1}, k);
  }
  std::vector<real> h(std::size_t(nval_) * st_.size());
  copy_to_host(h.data(), dev_.get(), h.size() * sizeof(real));
  buf_.push_back(std::move(h));
  hours_.push_back(real(real(minutes) / real(60.)));  // ts_hour = xtime_minutes / 60.
  if (int(buf_.size()) >= o_.ts_buf_size) flush();
}

void TimeSeries::flush() {
  if (buf_.empty()) return;
  const int L = o_.max_ts_level;
  for (std::size_t n = 0; n < st_.size(); ++n) {
    const Loc& l = st_[n];
    {
      std::ofstream f(file(l, "TS"), std::ios::app);
      for (std::size_t t = 0; t < buf_.size(); ++t) {
        const real* v = &buf_[t][n * std::size_t(nval_)];
        // '(i2,f13.6,i5,i5,i5,1x,14(f13.5,1x))' (the last 1x writes nothing at the record's end)
        std::string line = ff::I(d_.id, 2) + ff::F(hours_[t], 13, 6) + ff::I(l.k, 5) + ff::I(l.ix, 5) + ff::I(l.iy, 5) + " ";
        for (int m = 0; m < 14; ++m) line += (m ? " " : "") + ff::F(v[m], 13, 5);
        f << line << "\n";
      }
    }
    for (int e = 0; e < 7; ++e) {
      std::ofstream f(file(l, kEndings[e]), std::ios::app);
      for (std::size_t t = 0; t < buf_.size(); ++t) {
        const real* v = &buf_[t][n * std::size_t(nval_) + 14 + std::size_t(e) * std::size_t(L)];
        // profile_format = '(f13.6,1x,000(f13.5,1x))' with (12:14) = I3.3 max_ts_level overwrites "00(":
        // '(f13.6,1x,0NNNf13.5,1x))', the values with no blank between them (the last 1x writes nothing)
        std::string line = ff::F(hours_[t], 13, 6) + " ";
        for (int k = 0; k < L; ++k) line += ff::F(v[k], 13, 5);
        f << line << "\n";
      }
    }
  }
  buf_.clear();
  hours_.clear();
}

}  // namespace cppwrf::cases
