// SPDX-License-Identifier: GPL-3.0-or-later
#include "cases/nest_driver.hpp"
#include "cases/nest_move.hpp"

#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iterator>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <type_traits>

#include "core/backend.hpp"
#include "core/constants.hpp"
#include "core/halo.hpp"
#include "io/option_tiers.hpp"
#include "core/tiles.hpp"
#include "nest/nest_bdy.hpp"
#include "nest/nest_couple.hpp"
#include "nest/nest_feedback.hpp"
#include "nest/nest_init.hpp"
#include "nest/nest_interp.hpp"

#ifdef CPPWRF_HAVE_NETCDF
#include "io_netcdf/wrf_readers.hpp"
#include "wrf_io/output_queue.hpp"
#include <netcdf.h>
#endif

namespace cppwrf::cases {

namespace {

std::string make_dom_tag(int dom_id) {
  char buf[16];
  std::snprintf(buf, sizeof(buf), "d%02d", dom_id);
  return std::string(buf);
}

// The scalars of a parent and its nest that WRF's nest functions pair: the generated nest_forcedown / feedbackup
// code loops over the moist, scalar and tracer 4D arrays by index, the same on both domains (check_a_mundo and
// module_configure give every domain the same packages). WRF's tke_2 is a 3D state array without nest functions,
// not one of these scalars; CPPWRF's tke scalar exists on a domain with km_opt = 2 only (a nest may have another
// km_opt than its parent), so the pairs are by name without it: (parent index, nest index).
std::vector<std::pair<int, int>> nest_scalar_pairs(const dyn::State& p, const dyn::State& c) {
  std::vector<int> pi, ci;
  for (int s = 0; s < p.n_scalars(); ++s)
    if (s != p.P_TKE) pi.push_back(s);
  for (int s = 0; s < c.n_scalars(); ++s)
    if (s != c.P_TKE) ci.push_back(s);
  bool same = pi.size() == ci.size();
  for (std::size_t n = 0; same && n < pi.size(); ++n)
    same = p.q_names[std::size_t(pi[n])] == c.q_names[std::size_t(ci[n])];
  if (!same) {
    auto list = [](const dyn::State& st, const std::vector<int>& ix) {
      std::string r;
      for (int s : ix) r += (r.empty() ? "" : ",") + st.q_names[std::size_t(s)];
      return r;
    };
    throw std::runtime_error("a nest's moist species / scalars (" + list(c, ci) + ") differ from its parent's (" +
                             list(p, pi) + "): WRF runs the same packages on every domain");
  }
  std::vector<std::pair<int, int>> r;
  for (std::size_t n = 0; n < pi.size(); ++n) r.emplace_back(pi[n], ci[n]);
  return r;
}

#ifdef CPPWRF_HAVE_NETCDF
struct BaseParams {
  double t00, p00, a, tiso, a_strat, p_strat;
};

BaseParams read_base_params_nc(const std::string& path) {
  // read once per file (a moving nest's start_domain runs at every move)
  static std::mutex mu;
  static std::map<std::string, BaseParams> cache;
  {
    const std::lock_guard<std::mutex> lk(mu);
    auto it = cache.find(path);
    if (it != cache.end()) return it->second;
  }
  int nc = 0;
  if (nc_open(path.c_str(), NC_NOWRITE, &nc) != NC_NOERR)
    throw std::runtime_error("nest_driver: cannot open " + path);
  auto get = [&](const char* name) {
    int v = 0;
    double x = 0;
    if (nc_inq_varid(nc, name, &v) != NC_NOERR || nc_get_var_double(nc, v, &x) != NC_NOERR) {
      nc_close(nc);
      throw std::runtime_error(std::string("nest_driver: wrfinput lacks base-state parameter ") + name);
    }
    return x;
  };
  BaseParams b{get("T00"), get("P00"), get("TLP"), get("TISO"), get("TLP_STRAT"), get("P_STRAT")};
  nc_close(nc);
  const std::lock_guard<std::mutex> lk(mu);
  cache.emplace(path, b);
  return b;
}

// Re-run WRF start_em base-state, hydrostatic al/p, optional press_adj on mu_2, halo fills,
// and surface w initialization after terrain blending (child, press_adj=true) or feedback (parent, press_adj=false).
// start_em's base state from the terrain height (dyn_em/start_em.F:569-654 and, with max_dom > 1, 698-737): pb,
// t_init, alb, mub, phb over the domain's points (k, j, i), the base fields' halos filled from the edge points
struct StartEmBase {
  BaseParams bp;
  std::vector<double> ht_2d, pb, alb, t_init, mub, phb;
};
StartEmBase start_em_base(const io::Config& cfg, Model& m) {
  const std::string dir = cfg.get_string("real.dir");
  const std::string wi = dir + "/" + cfg.get_string("real.wrfinput", "wrfinput_d01");
  const BaseParams bp = read_base_params_nc(wi);
  const Grid& g = m.g;
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  const int hypso = m.ap.hypsometric_opt;
  dyn::BaseState& b = *m.base;

  // A decomposed run: the worker's buffers laid out as whole fields (tile::local_whole; the points it does not hold
  // are 0 and their columns' results are not used: every column is computed from its own values, and the fills
  // below store the points the worker holds)
  std::vector<real> h_ht;
  const Layout Lht = tile::local_whole(b.ht, h_ht);

  StartEmBase out;
  out.bp = bp;
  std::vector<double>& ht_2d = out.ht_2d;
  ht_2d.assign(std::size_t(nx) * ny, 0.0);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      ht_2d[std::size_t(j) * nx + i] = static_cast<double>(h_ht[Lht.index(i, j, 0)]);

  std::vector<double>&pb = out.pb, &alb = out.alb, &t_init = out.t_init, &mub = out.mub, &phb = out.phb;
  pb.assign(std::size_t(nx) * ny * nz, 0.0);
  alb.assign(pb.size(), 0.0);
  t_init.assign(pb.size(), 0.0);
  mub.assign(std::size_t(nx) * ny, 0.0);
  phb.assign(std::size_t(nx) * ny * (nz + 1), 0.0);
  if constexpr (std::is_same_v<real, float>) {
    // WRF real*4: start_em's locals and the base-state fields are REAL (every operation rounded to binary32, each
    // stored value read back as stored; the vectors hold the binary32 values exactly), as real_case.cpp's start.
    // With max_dom > 1 start_em recomputes pb, t_init and alb from MUB (rebalance = 0: phb is the first pass's);
    // in REAL c3h*MUB + c4h + p_top is c3h*(p_surf - p_top) + c4h + p_top, so the values are the first pass's.
    constexpr float g = 9.81f, r_d = 287.f, cp = 7.f * r_d / 2.f, cv = cp - r_d, cvpm = -cv / cp, rcp = r_d / cp;
    constexpr float p1000mb = 100000.f, t0 = 300.f;
    const float t00 = float(bp.t00), p00 = float(bp.p00), a = float(bp.a), tiso = float(bp.tiso),
                a_strat = float(bp.a_strat), p_strat = float(bp.p_strat), p_top = float(b.p_top);
    auto f = [](double x) { return float(x); };
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t ij = std::size_t(j) * nx + i;
        const float ht = f(ht_2d[ij]);
        const float p_surf = p00 * libm::exp(-t00 / a + libm::pow((t00 / a) * (t00 / a) - 2.f * g * ht / a / r_d, 0.5f));
        for (int k = 0; k < nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i;
          const float pbk = f(b.c3h[k]) * (p_surf - p_top) + f(b.c4h[k]) + p_top;
          float temp = std::max(tiso, t00 + a * libm::log(pbk / p00));
          if (pbk < p_strat) temp = tiso + a_strat * libm::log(pbk / p_strat);
          const float ti = temp * libm::pow(p00 / pbk, rcp) - t0;
          pb[n] = pbk;
          t_init[n] = ti;
          alb[n] = (r_d / p1000mb) * (ti + t0) * libm::pow(pbk / p1000mb, cvpm);
        }
        const float mb = p_surf - p_top;
        mub[ij] = mb;
        phb[ij] = ht * g;
        for (int k = 1; k <= nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i, nm = (std::size_t(k - 1) * ny + j) * nx + i;
          if (hypso == 1) {
            phb[n] = f(phb[nm]) - f(b.dnw[k - 1]) * (f(b.c1h[k - 1]) * mb + f(b.c2h[k - 1])) * f(alb[nm]);
          } else {
            const float pfu = f(b.c3f[k]) * mb + f(b.c4f[k]) + p_top;
            const float pfd = f(b.c3f[k - 1]) * mb + f(b.c4f[k - 1]) + p_top;
            const float phm = f(b.c3h[k - 1]) * mb + f(b.c4h[k - 1]) + p_top;
            phb[n] = f(phb[nm]) + f(alb[nm]) * phm * libm::log(pfd / pfu);
          }
        }
        for (int k = 0; k < nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i;
          const float pbk = f(b.c3h[k]) * mb + f(b.c4h[k]) + p_top;
          float temp = std::max(tiso, t00 + a * libm::log(pbk / p00));
          if (pbk < p_strat) temp = tiso + a_strat * libm::log(pbk / p_strat);
          const float ti = temp * libm::pow(p00 / pbk, rcp) - t0;
          pb[n] = pbk;
          t_init[n] = ti;
          alb[n] = (r_d / p1000mb) * (ti + t0) * libm::pow(pbk / p1000mb, cvpm);
        }
      }
  } else {
    const double t00 = bp.t00, p00 = bp.p00, a = bp.a, tiso = bp.tiso, a_strat = bp.a_strat, p_strat = bp.p_strat;
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t ij = std::size_t(j) * nx + i;
        const double ht = ht_2d[ij];
        const double p_surf =
            p00 * libm::exp(-t00 / a + libm::pow((t00 / a) * (t00 / a) - 2. * cst::g * ht / a / cst::r_d, 0.5));  // **0.5
        for (int k = 0; k < nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i;
          pb[n] = double(b.c3h[k]) * (p_surf - b.p_top) + double(b.c4h[k]) + b.p_top;
          double temp = std::max(tiso, t00 + a * libm::log(pb[n] / p00));
          if (pb[n] < p_strat) temp = tiso + a_strat * libm::log(pb[n] / p_strat);
          t_init[n] = temp * libm::pow(p00 / pb[n], cst::r_d / cst::cp) - cst::t0;
          alb[n] = (cst::r_d / cst::p1000mb) * (t_init[n] + cst::t0) * libm::pow(pb[n] / cst::p1000mb, cst::cvpm);
        }
        mub[ij] = p_surf - b.p_top;
        phb[ij] = ht * cst::g;
        for (int k = 1; k <= nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i;
          const std::size_t nm = (std::size_t(k - 1) * ny + j) * nx + i;
          if (hypso == 1) {
            phb[n] = phb[nm] - double(b.dnw[k - 1]) * (double(b.c1h[k - 1]) * mub[ij] + double(b.c2h[k - 1])) * alb[nm];
          } else {
            const double pfu = double(b.c3f[k]) * mub[ij] + double(b.c4f[k]) + b.p_top;
            const double pfd = double(b.c3f[k - 1]) * mub[ij] + double(b.c4f[k - 1]) + b.p_top;
            const double phm = double(b.c3h[k - 1]) * mub[ij] + double(b.c4h[k - 1]) + b.p_top;
            phb[n] = phb[nm] + alb[nm] * phm * libm::log(pfd / pfu);
          }
        }
        for (int k = 0; k < nz; ++k) {
          const std::size_t n = (std::size_t(k) * ny + j) * nx + i;
          pb[n] = double(b.c3h[k]) * mub[ij] + double(b.c4h[k]) + b.p_top;
          alb[n] = (cst::r_d / cst::p1000mb) * (t_init[n] + cst::t0) * libm::pow(pb[n] / cst::p1000mb, cst::cvpm);
        }
      }
  }

  auto cl = [](int a, int lo, int hi) { return a < lo ? lo : (a > hi ? hi : a); };
  auto m2 = [&](const std::vector<double>& v) {
    return [&v, nx, ny, cl](int i, int j, int) { return v[std::size_t(cl(j, 0, ny - 1)) * nx + cl(i, 0, nx - 1)]; };
  };
  auto m3 = [&](const std::vector<double>& v, int nk) {
    return [&v, nx, ny, nk, cl](int i, int j, int k) {
      return v[(std::size_t(cl(k, 0, nk - 1)) * ny + cl(j, 0, ny - 1)) * nx + cl(i, 0, nx - 1)];
    };
  };

  b.ht.fill_host_halo(m2(ht_2d));
  b.mub.fill_host_halo(m2(mub));
  b.pb.fill_host_halo(m3(pb, nz));
  b.alb.fill_host_halo(m3(alb, nz));
  b.t_init.fill_host_halo(m3(t_init, nz));
  b.phb.fill_host_halo(m3(phb, nz + 1));
  return out;
}

void recompute_start_domain(const io::Config& cfg, Model& m, const BaseField2* ht_fine_for_press_adj) {
  const Grid& g = m.g;
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  const int hypso = m.ap.hypsometric_opt;
  dyn::BaseState& b = *m.base;
  dyn::State& s = *m.st;
  const StartEmBase sb = start_em_base(cfg, m);
  const std::vector<double>&ht_2d = sb.ht_2d, &pb = sb.pb, &alb = sb.alb, &mub = sb.mub, &phb = sb.phb;

  std::vector<real> h_ph, h_mu, h_thm;
  const Layout Lph = tile::local_whole(s.ph_2, h_ph);
  const Layout Lmu = tile::local_whole(s.mu_2, h_mu);
  const Layout Lm = tile::local_whole(s.t_2, h_thm);

  auto idx3 = [&](int i, int j, int k) { return (std::size_t(k) * ny + j) * nx + i; };
  std::vector<double> al(pb.size()), p(pb.size());
  if constexpr (std::is_same_v<real, float>) {  // start_em.F 808-853 in REAL, as real_case.cpp
    constexpr float r_d = 287.f, cp = 7.f * r_d / 2.f, cpovcv = cp / (cp - r_d), p1000mb = 100000.f, t0 = 300.f;
    const float p_top = float(b.p_top);
    auto f = [](double x) { return float(x); };
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const std::size_t n = idx3(i, j, k), n1 = idx3(i, j, k + 1);
          const float mu = h_mu[Lmu.index(i, j, 0)], mb = f(mub[std::size_t(j) * nx + i]);
          const float ph0 = h_ph[Lph.index(i, j, k)], ph1 = h_ph[Lph.index(i, j, k + 1)];
          const float thm = h_thm[Lm.index(i, j, k)], albk = f(alb[n]);
          float a;
          if (hypso == 2) {
            const float pfu = f(b.c3f[k + 1]) * (mb + mu) + f(b.c4f[k + 1]) + p_top;
            const float pfd = f(b.c3f[k]) * (mb + mu) + f(b.c4f[k]) + p_top;
            const float phm = f(b.c3h[k]) * (mb + mu) + f(b.c4h[k]) + p_top;
            a = (ph1 - ph0 + f(phb[n1]) - f(phb[n])) / phm / libm::log(pfd / pfu) - albk;
          } else {
            const float c1 = f(b.c1h[k]);
            a = -1.f / ((c1 * mb + f(b.c2h[k])) + c1 * mu) * (albk * (c1 * mu) + f(b.rdnw[k]) * (ph1 - ph0));
          }
          al[n] = a;
          p[n] = p1000mb * libm::pow((r_d * (t0 + thm)) / (p1000mb * (a + albk)), cpovcv) - f(pb[n]);
        }
  } else
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t n = idx3(i, j, k), n1 = idx3(i, j, k + 1);
        const double mu = static_cast<double>(h_mu[Lmu.index(i, j, 0)]);
        const double mt = mub[std::size_t(j) * nx + i] + mu;
        const double ph0 = static_cast<double>(h_ph[Lph.index(i, j, k)]);
        const double ph1 = static_cast<double>(h_ph[Lph.index(i, j, k + 1)]);
        const double thm = static_cast<double>(h_thm[Lm.index(i, j, k)]);
        double a;
        if (hypso == 2) {
          const double pfu = double(b.c3f[k + 1]) * mt + double(b.c4f[k + 1]) + b.p_top;
          const double pfd = double(b.c3f[k]) * mt + double(b.c4f[k]) + b.p_top;
          const double phm = double(b.c3h[k]) * mt + double(b.c4h[k]) + b.p_top;
          a = (ph1 - ph0 + phb[n1] - phb[n]) / phm / libm::log(pfd / pfu) - alb[n];
        } else {
          // start_em.F:812: (c1h mub + c2h) + c1h mu_1, not c1h (mub + mu_1) + c2h
          const double mb = mub[std::size_t(j) * nx + i];
          a = -1.0 / ((double(b.c1h[k]) * mb + double(b.c2h[k])) + double(b.c1h[k]) * mu) *
              (alb[n] * (double(b.c1h[k]) * mu) + double(b.rdnw[k]) * (ph1 - ph0));
        }
        al[n] = a;
        p[n] = cst::p1000mb * libm::pow((cst::r_d * (cst::t0 + thm)) / (cst::p1000mb * (a + alb[n])), cst::cpovcv) -
               pb[n];
      }

  s.al.fill_host([&](int i, int j, int k) { return al[idx3(i, j, k)]; });
  s.p.fill_host([&](int i, int j, int k) { return p[idx3(i, j, k)]; });

  // start_em.F lines 988-996: IF (press_adj) mu_2(i,j) += al(i,1,j) / (alt(i,1,j) * alb(i,1,j)) * g * (ht - ht_fine)
  if (ht_fine_for_press_adj != nullptr) {
    std::vector<real> h_ht_fine;
    const Layout Lhf = tile::local_whole(*ht_fine_for_press_adj, h_ht_fine);
    std::vector<double> mu_adj(std::size_t(nx) * ny);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t ij = std::size_t(j) * nx + i;
        const std::size_t n0 = idx3(i, j, 0);
        const double mu = static_cast<double>(h_mu[Lmu.index(i, j, 0)]);
        const double htf = static_cast<double>(h_ht_fine[Lhf.index(i, j, 0)]);
        const double alt0 = al[n0] + alb[n0];
        if constexpr (std::is_same_v<real, float>) {  // REAL: alt = al + alb rounded, g = 9.81
          const float a0 = float(al[n0]), b0 = float(alb[n0]), alt0f = a0 + b0;
          mu_adj[ij] = float(mu) + a0 / (alt0f * b0) * 9.81f * (float(ht_2d[ij]) - float(htf));
        } else {
          mu_adj[ij] = mu + al[n0] / (alt0 * alb[n0]) * cst::g * (ht_2d[ij] - htf);
        }
      }
    s.mu_2.fill_host([&](int i, int j, int) { return mu_adj[std::size_t(j) * nx + i]; });
  }

  // a decomposed run: the points of the other workers inside this worker's allocation (the host fills above set
  // them from the worker's own copies of the neighbours' columns, which the nest's start has left behind)
  tile::exchange_all();
  fill_halos({&s.u_2, &s.v_2, &s.w_2, &s.t_2, &s.ph_2, &s.al, &s.p}, g);
  fill_halo(s.mu_2, g);
  for (int q = 0; q < s.n_scalars(); ++q) {
    fill_halo(s.q_2[q], g);
    s.q_1[q].copy_from(s.q_2[q]);
  }
  s.u_1.copy_from(s.u_2);
  s.v_1.copy_from(s.v_2);
  s.t_1.copy_from(s.t_2);
  s.ph_1.copy_from(s.ph_2);
  s.mu_1.copy_from(s.mu_2);
  dyn::set_w_surface(s.w_1, s.u_1, s.v_1, b, g, true);
  dyn::set_w_surface(s.w_2, s.u_2, s.v_2, b, g, true);
  tile::exchange_all();  // w's surface values
}

}  // namespace

namespace nestmove {

// start_domain(nest, .FALSE.) after a move (share/mediation_nest_move.F:264-271, DM_PARALLEL without STUBMPI: WRF
// dmpar, the reference build; grid%moved = .TRUE., not a restart, first_trip_for_this_domain = .TRUE.), the
// dynamics' part of dyn_em/start_em.F over the domain's points:
//  - 569-654 and 698-737: the base state from HGT over the whole patch (the points that kept their values get their
//    values again; the new points from their interpolated HGT);
//  - 655-683: t_1 = t_2 and mu_1 = mu_2 where imask_nostag = 1, ph_1 = ph_2 everywhere;
//  - 809-856: al from ph_1, mu_1 (hypsometric_opt), p from t_1 (use_theta_m = 1: qvf = 1), p_hyd = p + pb,
//    alt = al + alb; 861-871: p_hyd_w from p_surf of HGT (a real run);
//  - press_adj is .FALSE. for a moved nest, set_w_surface runs only at the start of the simulation.
// These compute the patch's points; then set_physical_bc2d / 3d fill the halo of the fields start_em lists (below).
StartMoved start_domain_moved(const io::Config& cfg, Model& m, const std::vector<unsigned char>& strip) {
  const Grid& g = m.g;
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  const int hypso = m.ap.hypsometric_opt;
  dyn::BaseState& b = *m.base;
  dyn::State& s = *m.st;
  if (strip.size() != std::size_t(nx) * ny) throw std::logic_error("start_domain_moved: the mask's size");
  const StartEmBase sb = start_em_base(cfg, m);
  const std::vector<double>&ht_2d = sb.ht_2d, &pb = sb.pb, &alb = sb.alb, &mub = sb.mub, &phb = sb.phb;
  const BaseParams& bp = sb.bp;

  std::vector<real> t1, t2, ph1, ph2, mu1, mu2, hal, hp, halt;
  s.t_1.download(t1); s.t_2.download(t2);
  s.ph_1.download(ph1); s.ph_2.download(ph2);
  s.mu_1.download(mu1); s.mu_2.download(mu2);
  s.al.download(hal); s.p.download(hp); s.alt.download(halt);
  const Layout &Lt = s.t_1.layout(), &Lph = s.ph_1.layout(), &Lmu = s.mu_1.layout(), &Lal = s.al.layout(),
               &Lp = s.p.layout(), &Lalt = s.alt.layout();
  auto in_strip = [&](int i, int j) { return strip[std::size_t(j) * nx + i] != 0; };
  // 655-683
  for (int j = 0; j < ny; ++j)
    for (int k = 0; k < nz; ++k)
      for (int i = 0; i < nx; ++i)
        if (in_strip(i, j)) t1[Lt.index(i, j, k)] = t2[Lt.index(i, j, k)];
  for (int j = 0; j < ny; ++j)
    for (int k = 0; k <= nz; ++k)
      for (int i = 0; i < nx; ++i) ph1[Lph.index(i, j, k)] = ph2[Lph.index(i, j, k)];
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      if (in_strip(i, j)) mu1[Lmu.index(i, j, 0)] = mu2[Lmu.index(i, j, 0)];

  auto idx3 = [&](int i, int j, int k) { return (std::size_t(k) * ny + j) * nx + i; };
  StartMoved r;
  r.p_hyd.assign(std::size_t(nx) * ny * nz, 0.0);
  r.p_hyd_w.assign(std::size_t(nx) * ny * (nz + 1), 0.0);
  if constexpr (std::is_same_v<real, float>) {  // WRF real*4: every operation in REAL, as recompute_start_domain
    constexpr float gr = 9.81f, r_d = 287.f, cp = 7.f * r_d / 2.f, cpovcv = cp / (cp - r_d), p1000mb = 100000.f,
                    t0 = 300.f;
    const float p_top = float(b.p_top);
    const float t00 = float(bp.t00), p00 = float(bp.p00), a = float(bp.a);
    auto f = [](double x) { return float(x); };
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const std::size_t n = idx3(i, j, k), n1 = idx3(i, j, k + 1);
          const float mu = mu1[Lmu.index(i, j, 0)], mb = f(mub[std::size_t(j) * nx + i]);
          const float ph0 = ph1[Lph.index(i, j, k)], phu = ph1[Lph.index(i, j, k + 1)];
          const float thm = t1[Lt.index(i, j, k)], albk = f(alb[n]);
          float al;
          if (hypso == 2) {
            const float pfu = f(b.c3f[k + 1]) * (mb + mu) + f(b.c4f[k + 1]) + p_top;
            const float pfd = f(b.c3f[k]) * (mb + mu) + f(b.c4f[k]) + p_top;
            const float phm = f(b.c3h[k]) * (mb + mu) + f(b.c4h[k]) + p_top;
            al = (phu - ph0 + f(phb[n1]) - f(phb[n])) / phm / libm::log(pfd / pfu) - albk;
          } else {
            const float c1 = f(b.c1h[k]);
            al = -1.f / ((c1 * mb + f(b.c2h[k])) + c1 * mu) * (albk * (c1 * mu) + f(b.rdnw[k]) * (phu - ph0));
          }
          const float p = p1000mb * libm::pow((r_d * (t0 + thm)) / (p1000mb * (al + albk)), cpovcv) - f(pb[n]);
          hal[Lal.index(i, j, k)] = al;
          hp[Lp.index(i, j, k)] = p;
          r.p_hyd[n] = double(p + f(pb[n]));
          halt[Lalt.index(i, j, k)] = al + albk;
        }
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const float ht = f(ht_2d[std::size_t(j) * nx + i]);
        const float p_surf = p00 * libm::exp(-t00 / a + libm::pow((t00 / a) * (t00 / a) - 2.f * gr * ht / a / r_d, 0.5f));
        float w = hp[Lp.index(i, j, 0)] + f(b.c3f[0]) * (p_surf - p_top) + f(b.c4f[0]) + p_top;
        r.p_hyd_w[idx3(i, j, 0)] = w;
        for (int k = 1; k <= nz; ++k) {
          w = 2.f * (hp[Lp.index(i, j, k - 1)] + f(pb[idx3(i, j, k - 1)])) - w;
          r.p_hyd_w[idx3(i, j, k)] = w;
        }
      }
  } else {
    const double t00 = bp.t00, p00 = bp.p00, a = bp.a;
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const std::size_t n = idx3(i, j, k), n1 = idx3(i, j, k + 1);
          const double mu = double(mu1[Lmu.index(i, j, 0)]);
          const double mt = mub[std::size_t(j) * nx + i] + mu;
          const double ph0 = double(ph1[Lph.index(i, j, k)]), phu = double(ph1[Lph.index(i, j, k + 1)]);
          const double thm = double(t1[Lt.index(i, j, k)]);
          double al;
          if (hypso == 2) {
            const double pfu = double(b.c3f[k + 1]) * mt + double(b.c4f[k + 1]) + b.p_top;
            const double pfd = double(b.c3f[k]) * mt + double(b.c4f[k]) + b.p_top;
            const double phm = double(b.c3h[k]) * mt + double(b.c4h[k]) + b.p_top;
            al = (phu - ph0 + phb[n1] - phb[n]) / phm / libm::log(pfd / pfu) - alb[n];
          } else {  // start_em.F:812: (c1h mub + c2h) + c1h mu_1
            const double mb = mub[std::size_t(j) * nx + i];
            al = -1.0 / ((double(b.c1h[k]) * mb + double(b.c2h[k])) + double(b.c1h[k]) * mu) *
                 (alb[n] * (double(b.c1h[k]) * mu) + double(b.rdnw[k]) * (phu - ph0));
          }
          const double p =
              cst::p1000mb * libm::pow((cst::r_d * (cst::t0 + thm)) / (cst::p1000mb * (al + alb[n])), cst::cpovcv) - pb[n];
          hal[Lal.index(i, j, k)] = real(al);
          hp[Lp.index(i, j, k)] = real(p);
          r.p_hyd[n] = p + pb[n];
          halt[Lalt.index(i, j, k)] = real(al + alb[n]);
        }
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const double ht = ht_2d[std::size_t(j) * nx + i];
        const double p_surf =
            p00 * libm::exp(-t00 / a + libm::pow((t00 / a) * (t00 / a) - 2. * cst::g * ht / a / cst::r_d, 0.5));
        double w = double(hp[Lp.index(i, j, 0)]) + double(b.c3f[0]) * (p_surf - b.p_top) + double(b.c4f[0]) + b.p_top;
        r.p_hyd_w[idx3(i, j, 0)] = w;
        for (int k = 1; k <= nz; ++k) {
          w = 2. * (double(hp[Lp.index(i, j, k - 1)]) + pb[idx3(i, j, k - 1)]) - w;
          r.p_hyd_w[idx3(i, j, k)] = w;
        }
      }
  }
  copy_to_dev(const_cast<void*>(s.t_1.base()), t1.data(), s.t_1.bytes());
  copy_to_dev(const_cast<void*>(s.ph_1.base()), ph1.data(), s.ph_1.bytes());
  copy_to_dev(const_cast<void*>(s.mu_1.base()), mu1.data(), s.mu_1.bytes());
  copy_to_dev(const_cast<void*>(s.al.base()), hal.data(), s.al.bytes());
  copy_to_dev(const_cast<void*>(s.p.base()), hp.data(), s.p.bytes());
  copy_to_dev(const_cast<void*>(s.alt.base()), halt.data(), s.alt.bytes());

  // start_em.F:1479-1507, 1669-1785, 1822-1829, 1975-2024: set_physical_bc3d / 2d over the whole patch (its = ips,
  // ite = ipe: start_em.F:163) of the fields below; config_flags%nested: open_xs / xe / ys / ye copy the edge points
  // outward into the halo (share/module_bc.F:388-427, 867-923; x, then y over the whole memory row). The base
  // state's ht, mub, phb, pb, alb, t_init got theirs in start_em_base. p, ph0 and the other fields keep their halo
  // (shifted) values. moist (1..num_moist), scalar (1..num_scalar) and tke_2: q_2's moist species, WRF scalars and
  // TKE (not the tracers, which start_em does not touch).
  {
    if (!g.flat_x() || !g.flat_y()) throw std::logic_error("start_domain_moved: a nest without specified boundaries");
    std::vector<HaloField> hf;
    for (Field3* f : {&s.u_1, &s.u_2, &s.v_1, &s.v_2, &s.w_1, &s.w_2, &s.ph_1, &s.ph_2, &s.t_1, &s.t_2})
      hf.emplace_back(*f);
    hf.emplace_back(s.mu_1);
    hf.emplace_back(s.mu_2);
    for (Field3* f : {&s.php, &s.al, &s.alt})
      if (f->layout().total > 0) hf.emplace_back(*f);
    for (int q = 0; q < s.n_scalars(); ++q)
      if ((q < s.n_moist || s.wrf_scalar(q) || q == s.P_TKE) && s.q_2[std::size_t(q)].layout().total > 0)
        hf.emplace_back(s.q_2[std::size_t(q)]);
    for (BaseField2* f : {&b.msftx, &b.msfty, &b.msfux, &b.msfuy, &b.msfvx, &b.msfvy, &b.sina, &b.cosa, &b.e, &b.f})
      if (!f->uniform() && f->layout().total > 0) hf.emplace_back(*f);
    fill_halos(hf, g);
  }
  return r;
}

}  // namespace nestmove

namespace {
#endif

}  // namespace

bool has_nests(const io::Config& root_cfg) {
  return root_cfg.get_int("domains.max_dom", 1) > 1;
}

std::vector<NestDomainSpec> parse_nest_specs(const io::Config& root_cfg) {
  const int max_dom = static_cast<int>(root_cfg.get_int("domains.max_dom", 1));
  if (max_dom < 1) throw std::runtime_error("domains.max_dom must be >= 1");

  // Mark all [domains] and [d0N] keys accessed on root_cfg (a [d0N] key reaches the domain's configuration below,
  // whose DomainRunner::start() rejects an unknown one); a [domains] key must be one of those read here
  static const char* const kDomainsKeys[] = {"max_dom", "feedback", "smooth_option", "spec_bdy_width", "blend_width",
                                             "parent_id", "i_parent_start", "j_parent_start", "parent_grid_ratio",
                                             "parent_time_step_ratio", "num_moves", "move_id", "move_interval",
                                             "move_cd_x", "move_cd_y", "vortex_following", "track_level"};
  for (const std::string& k : root_cfg.keys()) {
    if (k.rfind("domains.", 0) == 0) {
      const std::string n = k.substr(8);
      const bool dom = n.size() > 4 && n[0] == 'd' && std::isdigit(n[1]) && std::isdigit(n[2]) && n[3] == '_';
      if (!dom && std::find(std::begin(kDomainsKeys), std::end(kDomainsKeys), n) == std::end(kDomainsKeys))
        throw std::runtime_error("unknown configuration key '" + k + "'");
    }
    if (k.rfind("domains.", 0) == 0 || (k.size() >= 4 && k[0] == 'd' && std::isdigit(k[1]) && std::isdigit(k[2]) && k[3] == '.')) {
      root_cfg.mark_accessed(k);
    }
  }

  // Noah-MP with nests: stock WRF 4.8.0 -r8 aborts at the nest's start (med_nest_initial's interp_mask_field writes
  // the INTEGER cropcat, pgsxy, IRNUMSI / MI / FI through a REAL dummy: 8 bytes a point into 4-byte integers). The
  // FP64 build matches WRF with the Registry fix (interp_fcni / copy_fcni for those fields, docs/STATUS.md). Stock
  // real*4 passes them through the same REAL arguments (4 bytes: no overrun); with opt_crop = opt_irr = 0 its wrfout
  // and wrfrst equal the fixed build's, and the FP32 build matches WRF real*4 (suite cases NMPN3 / NMPN3R FP32).
  // With crops or irrigation real*4 interpolates the integers' bit patterns as REAL: not proven, refused
  if (std::is_same_v<real, float> && max_dom > 1)
    for (const std::string& k : root_cfg.keys()) {
      const bool crop_irr = (k.size() >= 9 && k.compare(k.size() - 9, 9, ".opt_crop") == 0) ||
                            (k.size() >= 8 && k.compare(k.size() - 8, 8, ".opt_irr") == 0);
      if (crop_irr && root_cfg.get_int(k, 0) != 0)
        throw std::runtime_error("nested runs with Noah-MP crops or irrigation (opt_crop / opt_irr != 0) are supported "
                                 "in FP64 only (WRF real*4 interpolates those integer fields' bits as REAL; no real*4 "
                                 "reference)");
    }
  // RUC LSM with nests: proven in FP64 against WRF -r8 (suite case RUCN3); no real*4 reference
  if (std::is_same_v<real, float>)
    for (const std::string& k : root_cfg.keys())
      if ((k == "phys.sf_surface_physics" || (k.size() > 18 && k.compare(k.size() - 18, 18, "sf_surface_physics") == 0)) &&
          root_cfg.get_int(k, 0) == 3)
        throw std::runtime_error("nested runs with the RUC LSM (sf_surface_physics = 3) are supported in FP64 only (no "
                                 "real*4 reference)");
  // the proven RUC nest: 9 soil levels with the revised MM5 surface layer (RUCN3); MYJSFC / the MYJ PBL and 6 levels
  // are not proven on nests
  if (max_dom > 1 && root_cfg.get_int("phys.sf_surface_physics", 0) == 3 &&
      (root_cfg.get_int("phys.num_soil_layers", 0) != 9 || root_cfg.get_int("phys.sf_sfclay_physics", 0) != 1 ||
       root_cfg.get_int("phys.bl_pbl_physics", 0) == 2))
    throw std::runtime_error("nested runs with the RUC LSM (sf_surface_physics = 3) are supported with 9 soil levels "
                             "and sf_sfclay_physics = 1 only (not MYJSFC / the MYJ PBL or 6 levels: not proven on nests)");
  // the Pleim-Xiu LSM is proven on one domain only (no nested reference: the nest interpolation of LANDUSEF,
  // SOILCTOP / SOILCBOT, IMPERV and CANFRA and their feedback are not ported)
  if (max_dom > 1)
    for (const std::string& k : root_cfg.keys())
      if ((k == "phys.sf_surface_physics" || (k.size() > 18 && k.compare(k.size() - 18, 18, "sf_surface_physics") == 0)) &&
          root_cfg.get_int(k, 0) == 7)
        throw std::runtime_error("nested runs with the Pleim-Xiu LSM (sf_surface_physics = 7) are not supported (proven "
                                 "on one domain only)");
  // the Ferrier-Aligo microphysics is proven on one domain only: its RHgrd depends on grid%id (GID) and
  // fer_hires_init's module constants (CBFR from DTPH) are the last initialised domain's in WRF
  // the Goddard 4-ice microphysics is proven on one domain only (its RE_*_GSFC, ACPHYS*: no nest interpolation or
  // feedback in WRF's Registry; not proven)
  if (max_dom > 1 && root_cfg.get_int("phys.mp_physics", 0) == 7)
    throw std::runtime_error("nested runs with the Goddard 4-ice microphysics (mp_physics = 7) are not supported "
                             "(proven on one domain only)");
  if (max_dom > 1 && root_cfg.get_int("phys.mp_physics", 0) == 5)
    throw std::runtime_error("nested runs with the Ferrier-Aligo microphysics (mp_physics = 5) are not supported "
                             "(proven on one domain only)");
  const int def_feedback = static_cast<int>(root_cfg.get_int("domains.feedback", 1));
  const int def_smooth = static_cast<int>(root_cfg.get_int("domains.smooth_option", 2));  // WRF Registry default
  const int def_spec_bdy = static_cast<int>(root_cfg.get_int("domains.spec_bdy_width", 5));
  const int def_blend = static_cast<int>(root_cfg.get_int("domains.blend_width", 5));

  std::vector<NestDomainSpec> specs(max_dom);
  // WRF's REAL grid%dt of each domain (set_timekeeping.F: a nest's = its parent's grid%dt / parent_time_step_ratio)
  std::vector<real> wrf_dt(max_dom, real(0));

  for (int id = 1; id <= max_dom; ++id) {
    NestDomainSpec& sp = specs[id - 1];
    sp.dom_id = id;
    sp.tag = make_dom_tag(id);
    const std::string pfx = sp.tag + ".";
    const std::string dpfx = "domains." + sp.tag + "_";

    auto get_int_dom = [&](const std::string& name, int def_val) -> int {
      if (root_cfg.has(pfx + name)) return static_cast<int>(root_cfg.get_int(pfx + name));
      if (root_cfg.has(dpfx + name)) return static_cast<int>(root_cfg.get_int(dpfx + name));
      if (id == 2 && root_cfg.has("domains." + name)) return static_cast<int>(root_cfg.get_int("domains." + name));
      return def_val;
    };

    if (id == 1) {
      sp.parent_id = 0;
      sp.i_parent_start = 1;
      sp.j_parent_start = 1;
      sp.parent_grid_ratio = 1;
      sp.parent_time_step_ratio = 1;
      sp.feedback = def_feedback;
      sp.smooth_option = def_smooth;
    } else {
      sp.parent_id = get_int_dom("parent_id", id - 1);
      if (sp.parent_id < 1 || sp.parent_id >= id)
        throw std::runtime_error("invalid parent_id for domain " + sp.tag);
      sp.i_parent_start = get_int_dom("i_parent_start", 1);
      sp.j_parent_start = get_int_dom("j_parent_start", 1);
      sp.parent_grid_ratio = get_int_dom("parent_grid_ratio", 1);  // Registry defaults
      sp.parent_time_step_ratio = get_int_dom("parent_time_step_ratio", 1);
      sp.feedback = get_int_dom("feedback", def_feedback);
      sp.smooth_option = get_int_dom("smooth_option", def_smooth);
      sp.spec_bdy_width = get_int_dom("spec_bdy_width", def_spec_bdy);
      sp.blend_width = get_int_dom("blend_width", def_blend);
    }

    // Build per-domain io::Config
    std::string ext_cfg_path;
    if (root_cfg.has(pfx + "config")) ext_cfg_path = root_cfg.get_string(pfx + "config");
    else if (root_cfg.has(dpfx + "config")) ext_cfg_path = root_cfg.get_string(dpfx + "config");

    std::vector<std::string> ov;
    double child_dt = 0.0;
    if (id >= 2) {
      const NestDomainSpec& parent_sp = specs[sp.parent_id - 1];
      const double parent_dt = parent_sp.cfg.get_double("time.dt", 60.0);
      child_dt = parent_dt / sp.parent_time_step_ratio;
      // The FP32 build keeps the exact dt (the clock, alarms and step counts) and rounds it to real where WRF uses
      // grid%dt. That equals WRF's real*4 grid%dt when the parent's dt is a real*4 value (domain 1, a nest of domain
      // 1); a deeper nest under a parent whose dt is not (d01 20 s, ratios 3, 3: real(20 / 9) != real(real(20 / 3) /
      // 3)) would run with a dt 1 ulp off WRF's in every scheme
      wrf_dt[id - 1] = (sp.parent_id == 1 ? real(parent_dt) : wrf_dt[sp.parent_id - 1]) / real(sp.parent_time_step_ratio);
      if (std::is_same_v<real, float> && wrf_dt[id - 1] != real(child_dt)) {  // the FP64 build keeps the exact dt
        if (!root_cfg.get_bool("cppwrf.allow_unverified", false))
          throw std::runtime_error(sp.tag + ": the FP32 build's time step (" + std::to_string(child_dt) +
                                   " s rounded to real) differs from WRF real*4's (the parent's real dt / "
                                   "parent_time_step_ratio) in the last bit; unverified, set cppwrf.allow_unverified = "
                                   "true to run it anyway (or choose time steps the parent's dt divides into a "
                                   "real*4 value, e.g. d01 dt a multiple of 9 s for ratios 3, 3)");
        std::fprintf(stderr, "cppwrf: warning: %s: FP32 time step differs from WRF real*4's in the last bit "
                             "(unverified), run because cppwrf.allow_unverified is set\n", sp.tag.c_str());
      }
      const long long parent_out_iv = parent_sp.cfg.get_int("output.out_interval", 1);
      const long long parent_diag_iv = parent_sp.cfg.get_int("output.diag_interval", 10);

      ov.push_back("real.wrfinput=wrfinput_" + sp.tag);
      ov.push_back("real.nested=true");
      // input_wrf.F compares them with the nest's wrfinput (I_PARENT_START, J_PARENT_START)
      ov.push_back("real.i_parent_start=" + std::to_string(sp.i_parent_start));
      ov.push_back("real.j_parent_start=" + std::to_string(sp.j_parent_start));
      ov.push_back("real.spec_bdy_width=" + std::to_string(sp.spec_bdy_width));
      // obs nudging: the domain's id (OBS_DOMAIN<id>01, nudob's INEST), nest level (fddaobs_init's levidn), ratio to its
      // parent and domain 1's obs_twindo (a nest's window when its own obs_twindo is 0); only for a nest that nudges
      const std::string obs_on = root_cfg.has(pfx + "fdda_obs_nudge_opt")    ? root_cfg.get_string(pfx + "fdda_obs_nudge_opt")
                                 : root_cfg.has(dpfx + "fdda_obs_nudge_opt") ? root_cfg.get_string(dpfx + "fdda_obs_nudge_opt")
                                 : root_cfg.has("fdda.obs_nudge_opt")         ? root_cfg.get_string("fdda.obs_nudge_opt")
                                                                              : "0";
      if (std::stoi(obs_on) != 0) {
        ov.push_back("fdda.obs_grid_id=" + std::to_string(id));
        int lev = 1;
        for (int p = sp.parent_id; p > 1; p = specs[p - 1].parent_id) ++lev;
        ov.push_back("fdda.obs_levidn=" + std::to_string(lev));
        ov.push_back("fdda.obs_parent_grid_ratio=" + std::to_string(sp.parent_grid_ratio));
        if (root_cfg.has("fdda.obs_twindo")) ov.push_back("fdda.obs_twindo_cg=" + root_cfg.get_string("fdda.obs_twindo"));
      }
      {
        std::ostringstream oss;
        oss.precision(17);
        oss << "time.dt=" << child_dt;
        ov.push_back(oss.str());
        // the clock's step: the parent's / parent_time_step_ratio exactly (set_timekeeping.F:365-367), whose
        // denominator the model reads (Model::dt_clock)
        ov.push_back("time.dt_den=" + std::to_string(parent_sp.cfg.get_int("time.dt_den", 1) * sp.parent_time_step_ratio));
      }
      // check_a_mundo: a nest's namelist dx / dy is dx(1) / dy(1) over the accumulated parent_grid_ratio
      // (get_moad_factor), whatever the namelist gives; input_wrf compares the nest's wrfinput with it
      int factor = sp.parent_grid_ratio;
      for (int p = sp.parent_id; p > 1; p = specs[p - 1].parent_id) factor *= specs[p - 1].parent_grid_ratio;
      for (const char* k : {"real.dx", "real.dy"})
        if (root_cfg.has(k)) {
          std::ostringstream oss;
          oss.precision(17);
          oss << k << "=" << root_cfg.get_double(k) / double(factor);
          ov.push_back(oss.str());
        }
      ov.push_back("output.out_interval=" + std::to_string(parent_out_iv * sp.parent_time_step_ratio));
      ov.push_back("output.diag_interval=" + std::to_string(parent_diag_iv * sp.parent_time_step_ratio));
      // a resumed run: this domain's restart file next to the root's (wrfrst_d01_<date> -> wrfrst_d0N_<date>)
      const std::string rf = root_cfg.get_string("run.restart_file", "");
      const std::string key = "wrfrst_d01_";
      const std::size_t at = rf.rfind(key);
      if (!rf.empty()) {
        if (at == std::string::npos)
          throw std::runtime_error("nested runs resume from WRF restart files (run.restart_file = wrfrst_d01_<date>)");
        ov.push_back("run.restart_file=" + rf.substr(0, at) + "wrfrst_" + sp.tag + "_" + rf.substr(at + key.size()));
      }
    }

    // Map shorthand keys in [d0N] or domains.d0N_* to standard Model/DomainRunner sections
    auto map_key = [&](const std::string& sub, const std::string& val) {
      if (sub == "config" || sub == "parent_id" || sub == "i_parent_start" || sub == "j_parent_start" ||
          sub == "parent_grid_ratio" || sub == "parent_time_step_ratio" || sub == "feedback" ||
          sub == "smooth_option" || sub == "blend_width" || sub == "corral_dist" || sub == "vortex_interval" ||
          sub == "max_vortex_speed" || sub == "time_to_move") {
        return;  // corral_dist, vortex_interval, max_vortex_speed, time_to_move: moving nests (cases/nest_move.cpp)
      }
      if (sub == "spec_bdy_width") ov.push_back("real.spec_bdy_width=" + val);
      else if (sub == "wrfinput" || sub == "wrfbdy" || sub == "dir" || sub == "bdy_interval" || sub == "nested" ||
               sub == "e_we" || sub == "e_sn" || sub == "e_vert" || sub == "wrflowinp" || sub == "wrffdda")
        ov.push_back("real." + sub + "=" + val);
      else if (sub == "dt" && id >= 2 && std::abs(std::stod(val) - child_dt) > 1e-9 * child_dt)
        // WRF: a nest's time step is its parent's divided by parent_time_step_ratio (the namelist value is ignored)
        throw std::runtime_error(sp.tag + ".dt = " + val + " differs from the parent's dt / parent_time_step_ratio");
      else if (sub == "dt" && id >= 2)
        return;  // the same within rounding: the exact parent's dt / ratio (time.dt above) is kept
      else if (sub == "dt" || sub == "time_step_sound")
        ov.push_back("time." + sub + "=" + val);
      else if (sub == "out_interval" || sub == "diag_interval" || sub == "format" || sub == "out_dir" || sub == "restart_interval")
        ov.push_back("output." + (sub == "out_dir" ? std::string("dir") : sub) + "=" + val);
      else if (sub == "nx" || sub == "ny" || sub == "nz" || sub == "dx" || sub == "dy")
        ov.push_back("domain." + sub + "=" + val);
      else if (sub.rfind("phys_", 0) == 0)  // per-domain physics (WRF max_domains options: cu_physics, radt, ...)
        ov.push_back("phys." + sub.substr(5) + "=" + val);
      else if (sub.rfind("fdda_", 0) == 0)  // per-domain grid nudging (&fdda max_domains options)
        ov.push_back("fdda." + sub.substr(5) + "=" + val);
      else if (sub.find('.') != std::string::npos)
        ov.push_back(sub + "=" + val);
      else
        ov.push_back("dyn." + sub + "=" + val);
    };

    for (const std::string& k : root_cfg.keys()) {
      if (k.rfind(pfx, 0) == 0) {
        map_key(k.substr(pfx.size()), root_cfg.get_string(k));
      } else if (k.rfind(dpfx, 0) == 0) {
        map_key(k.substr(dpfx.size()), root_cfg.get_string(k));
      }
    }

    // the moving-nest switches reach every domain's configuration, an external one too: their verification tiers
    // (io::check_option_tiers, the files' CPPWRF_UNVERIFIED_OPTIONS)
    for (const char* k : {"domains.num_moves", "domains.vortex_following"})
      if (root_cfg.has(k)) ov.push_back(std::string(k) + "=" + root_cfg.get_string(k));
    if (!ext_cfg_path.empty()) {
      sp.cfg = io::Config::load(ext_cfg_path, ov);
    } else {
      // Serialize non-domain-specific keys from root_cfg as base INI
      std::ostringstream base_ini;
      for (const std::string& k : root_cfg.keys()) {
        // domains.num_moves and domains.vortex_following stay in every domain's configuration: their verification
        // tier (io::check_option_tiers, the files' CPPWRF_UNVERIFIED_OPTIONS)
        if (k.rfind("domains.", 0) == 0 && k != "domains.num_moves" && k != "domains.vortex_following") continue;
        if (k.size() >= 4 && k[0] == 'd' && std::isdigit(k[1]) && std::isdigit(k[2]) && k[3] == '.') continue;
        if (id >= 2 && (k == "real.wrfbdy" || k == "real.bdy_interval" || k == "real.dx" || k == "real.dy" ||
                        k == "real.e_we" || k == "real.e_sn" || k == "real.e_vert" || k == "real.wrflowinp" ||
                        k == "real.wrffdda"))
          continue;  // domain 1's (a nest's come from its [d0N] section)
        auto dot = k.find('.');
        if (dot != std::string::npos) {
          base_ini << "[" << k.substr(0, dot) << "]\n" << k.substr(dot + 1) << " = " << root_cfg.get_string(k) << "\n";
        }
      }
      sp.cfg = io::Config::from_string(base_ini.str(), ov);
    }
    if (sp.cfg.has("output.dir")) sp.cfg.mark_accessed("output.dir");
    // obs_nudge_opt is a max_domains option: a domain without observation nudging reads none of the [fdda] obs keys
    // that another domain's nudging puts into the shared configuration (WRF ignores them there too)
    if (sp.cfg.get_int("fdda.obs_nudge_opt", 0) == 0)
      for (const std::string& k : sp.cfg.keys())
        if (k.rfind("fdda.obs_", 0) == 0 || k == "fdda.max_obs" || k == "fdda.fdda_end") sp.cfg.mark_accessed(k);
    if (sp.cfg.has("domains.num_moves")) sp.cfg.mark_accessed("domains.num_moves");
    if (sp.cfg.has("domains.vortex_following")) sp.cfg.mark_accessed("domains.vortex_following");
  }

  // med_restart_out writes every domain when d01's restart alarm rings (restart_interval is one value); each
  // domain's own alarm (DomainRunner) rings on its own clock (restart_flag, its WRF_ALARM_SECS_TIL_NEXT_RING_51)
  auto rst_interval = [](const io::Config& c) {
    return c.get_double("restart.interval", c.get_double("output.restart_interval", 0.0));
  };
  const double rst1 = rst_interval(specs[0].cfg);
  for (const NestDomainSpec& sp : specs)
    if (rst_interval(sp.cfg) != rst1)
      throw std::runtime_error(sp.tag + ": the restart interval differs from d01's (WRF's restart_interval is one value)");

  return specs;
}

void med_nest_initial(const io::Config& parent_cfg, Model& parent,
                      const NestDomainSpec& child_spec, Model& child) {
#ifndef CPPWRF_HAVE_NETCDF
  (void)parent_cfg; (void)parent; (void)child_spec; (void)child;
  throw std::runtime_error("med_nest_initial requires NetCDF support");
#else
  const Grid& cg = child.g;
  const int nx = cg.nx, ny = cg.ny, nz = cg.nz;
  const int ipos = child_spec.i_parent_start;
  const int jpos = child_spec.j_parent_start;
  const int nri = child_spec.parent_grid_ratio;
  const int nrj = child_spec.parent_grid_ratio;

  // 1. med_interp_domain(parent, child): SINT-interpolate parent ht, mub, phb onto child
  BaseField2 ht_int(cg, Stagger::M, "ht_int", false), mub_int(cg, Stagger::M, "mub_int", false);
  BaseField3 phb_int(cg, Stagger::W, "phb_int", false);
  {
    const tile::Use use(cg);  // the nest's patch; the parent's fields as wholes
    const nest::WholeField<2> p_ht(parent.base->ht), p_mub(parent.base->mub);
    const nest::WholeField<3> p_phb(parent.base->phb);
    auto c_ht = nest::const_view2(p_ht);
    auto n_ht = nest::mut_view2(ht_int);
    parallel_for(Range3D{0, nx, 0, ny, 0, 1},
                 nest::KSintView2D<decltype(c_ht), decltype(n_ht)>{c_ht, n_ht, ipos, jpos, nri, nrj, false, false});

    auto c_mub = nest::const_view2(p_mub);
    auto n_mub = nest::mut_view2(mub_int);
    parallel_for(Range3D{0, nx, 0, ny, 0, 1},
                 nest::KSintView2D<decltype(c_mub), decltype(n_mub)>{c_mub, n_mub, ipos, jpos, nri, nrj, false, false});

    auto c_phb = nest::const_view3(p_phb);
    auto n_phb = nest::mut_view3(phb_int);
    parallel_for(Range3D{0, nx, 0, ny, 0, nz + 1},
                 nest::KSintView3D<decltype(c_phb), decltype(n_phb)>{c_phb, n_phb, ipos, jpos, nri, nrj, false, false});
  }

  // 2. Load raw wrfinput_d0N fields (before start_domain(child) recomputes base state / w)
  const std::string dir = child_spec.cfg.get_string("real.dir");
  const std::string wi = dir + "/" + child_spec.cfg.get_string("real.wrfinput", "wrfinput_" + child_spec.tag);
  // a decomposed run reads the worker's patch and halo of the 3-D variables
  const io_netcdf::WrfInputData d = io_netcdf::read_wrfinput(wi, [](int fnx, int fny) {
    if (!tile::tiled()) return io_netcdf::Window{};
    const tile::PatchBox w = tile::input_window(fnx, fny);
    return io_netcdf::Window{w.i0, w.i1, w.j0, w.j1};
  });

  auto cl = [](int a, int lo, int hi) { return a < lo ? lo : (a > hi ? hi : a); };
  auto m2 = [&](const std::vector<double>& v) {
    return [&v, nx, ny, cl](int i, int j, int) { return v[std::size_t(cl(j, 0, ny - 1)) * nx + cl(i, 0, nx - 1)]; };
  };
  auto m3 = [&](const io_netcdf::WArray& v, int nk) {
    return [&v, nx, ny, nk, cl](int i, int j, int k) {
      return v[(std::size_t(cl(k, 0, nk - 1)) * ny + cl(j, 0, ny - 1)) * nx + cl(i, 0, nx - 1)];
    };
  };

  BaseField2 ht_fine(cg, Stagger::M, "ht_fine", false), save_mub(cg, Stagger::M, "save_mub", false);
  ht_fine.fill_host_halo(m2(d.hgt));
  save_mub.fill_host_halo(m2(d.mub));

  child.base->ht.fill_host_halo(m2(d.hgt));
  child.base->mub.fill_host_halo(m2(d.mub));
  child.base->phb.fill_host_halo(m3(d.phb, nz + 1));
  child.base->pb.fill_host_halo(m3(d.pb, nz));
  child.base->alb.fill_host_halo(m3(d.alb, nz));

  // p: kept from the child's own start (WRF: med_initialdata_input runs start_domain(nest) after reading
  // wrfinput, which recomputes p from theta_m and al before adjust_tempqv)
  child.st->w_2.fill_host([](int, int, int) { return 0.0; });
  child.st->w_1.fill_host([](int, int, int) { return 0.0; });

  // 3. blend_terrain(ht, mub, phb) when the nest's input says save_topo_from_real = 1 (Registry i02: read from
  // wrfinput_d0N; 0 when the variable is missing; real.exe writes 1, wrf.exe 0)
  int save_topo_from_real = 0;
  {
    int nc = 0, v = 0;
    if (nc_open(wi.c_str(), NC_NOWRITE, &nc) == NC_NOERR) {
      if (nc_inq_varid(nc, "SAVE_TOPO_FROM_REAL", &v) == NC_NOERR) nc_get_var_int(nc, v, &save_topo_from_real);
      nc_close(nc);
    }
  }
  const tile::Use use_child(cg);
  if (save_topo_from_real == 1) {
    nest::blend_terrain_field2(ht_int, child.base->ht, nx, ny, child_spec.spec_bdy_width, child_spec.blend_width);
    nest::blend_terrain_field2(mub_int, child.base->mub, nx, ny, child_spec.spec_bdy_width, child_spec.blend_width);
    nest::blend_terrain_field3(phb_int, child.base->phb, nx, ny, nz + 1, child_spec.spec_bdy_width,
                               child_spec.blend_width);
  }

  // 3b. aerosol-aware Thompson (mp_physics 28): med_interp_domain gives the nest the parent's QNWFA, QNIFA, QNBCA
  // (scalars, Registry i0rhusdf: interp_fcn) and QNWFA2D / QNIFA2D (i01rhdu: interp_fcn); the nest's input then
  // replaces the variables wrfinput_d0N holds, and the nest's thompson_init (start_domain) keeps nonzero aerosols
  // (MAXVAL(nwfa) >= eps). The child's own init (init_real_aerosols) made its profiles from its input: the
  // variables missing from wrfinput_d0N come from the parent instead, and a present QNWFA2D / QNIFA2D is the file's
  // (the child's init may have replaced it with the emission of its own profile)
  if (dyn::PhysicsCoupling* cpc = child.rk->physics(); cpc && cpc->params().mp_physics == 28) {
    dyn::PhysicsCoupling* ppc = parent.rk->physics();
    if (!ppc || ppc->params().mp_physics != 28)
      throw std::runtime_error(child_spec.tag + ": mp_physics = 28 on a nest needs it on the parent");
    int nc = -1;
    const bool open = nc_open(wi.c_str(), NC_NOWRITE, &nc) == NC_NOERR;
    auto in_file = [&](const char* name) {
      int v = 0;
      return open && nc_inq_varid(nc, name, &v) == NC_NOERR;
    };
    const tile::Use use(cg);
    for (auto [pq, cq, name] : {std::tuple{parent.st->P_QNWFA, child.st->P_QNWFA, "QNWFA"},
                                std::tuple{parent.st->P_QNIFA, child.st->P_QNIFA, "QNIFA"},
                                std::tuple{parent.st->P_QNBCA, child.st->P_QNBCA, "QNBCA"}}) {
      if (pq < 0 || cq < 0 || in_file(name)) continue;
      const nest::WholeField<3> P(parent.st->q_2[std::size_t(pq)]);
      auto c = nest::const_view3(P);
      auto n = nest::mut_view3(child.st->q_2[std::size_t(cq)]);
      parallel_for(Range3D{0, nx, 0, ny, 0, nz},
                   nest::KSintView3D<decltype(c), decltype(n)>{c, n, ipos, jpos, nri, nrj, false, false});
      nest::exchange_field(child.st->q_2[std::size_t(cq)]);
    }
    for (auto [pf, cf, name] : {std::tuple{&ppc->qnwfa2d, &cpc->qnwfa2d, "QNWFA2D"},
                                std::tuple{&ppc->qnifa2d, &cpc->qnifa2d, "QNIFA2D"}}) {
      if (in_file(name)) {
        if (tile::tiled())
          throw std::runtime_error(child_spec.tag + ": mp_physics = 28 with " + name + " in the nest's input is not "
                                   "supported in a decomposed run");
        std::vector<double> v(std::size_t(nx) * ny, 0.0);
        int id = 0;
        nc_inq_varid(nc, name, &id);
        nc_get_var_double(nc, id, v.data());
        cf->fill_host([&v, nx](int i, int j, int) { return v[std::size_t(j) * nx + i]; });
        continue;
      }
      const nest::WholeField<2> P(*pf);
      auto c = nest::const_view2(P);
      auto n = nest::mut_view2(*cf);
      parallel_for(Range3D{0, nx, 0, ny, 0, 1},
                   nest::KSintView2D<decltype(c), decltype(n)>{c, n, ipos, jpos, nri, nrj, false, false});
      nest::exchange_field(*cf);
    }
    if (open) nc_close(nc);
  }

  // 3c. the lake model: med_interp_domain gives the nest the parent's lake state (Registry i012rhd
  // interp_mask_water_field with LU_INDEX and ISLAKE). With LAKEFLAG = 1 inputs no LU_INDEX is ISLAKE (real.exe moves
  // the lakes to LAKEMASK), so every nest point takes the parent's value at the coarse point equal to or below / left
  // of it. The nest's lakeini (start_domain, not a restart) then sets its lake points and the defval fields; at the
  // other points SAVEDTKE12D, T_GRND2D, WATSAT3D, CSOL3D, TKMG3D, TKDRY3D, TKSATU3D, ZI3D and H2OSOI_VOL3D keep the
  // parent's values. The child's own init ran lakeini already (init_lake keeps those fields off the lakes), so they
  // are set here at the nest's non-lake points
  if (child.suite && child.suite->lake_) {
    if (!parent.suite || !parent.suite->lake_)
      throw std::runtime_error(child_spec.tag + ": sf_lake_physics = 1 on a nest needs it on the parent");
    if (tile::tiled())
      throw std::runtime_error(child_spec.tag + ": the lake model on a nest is not supported in a decomposed run");
    {  // the interp_mask_water_field branches with nest points of category ISLAKE are not proven
      int nc = -1, v = 0, islake = -1;
      std::vector<double> lu(std::size_t(nx) * ny, 0.0);
      bool has = false;
      if (nc_open(wi.c_str(), NC_NOWRITE, &nc) == NC_NOERR) {
        if (nc_get_att_int(nc, NC_GLOBAL, "ISLAKE", &islake) == NC_NOERR && nc_inq_varid(nc, "LU_INDEX", &v) == NC_NOERR)
          has = nc_get_var_double(nc, v, lu.data()) == NC_NOERR;
        nc_close(nc);
      }
      if (!has)
        throw std::runtime_error(child_spec.tag + ": the lake model on a nest needs LU_INDEX and ISLAKE in " + wi);
      for (double x : lu)
        if (std::lround(x) == islake)
          throw std::runtime_error(child_spec.tag + ": the lake model on a nest with LU_INDEX = ISLAKE points is not "
                                   "supported (interp_mask_water_field's lake branches are not proven)");
    }
    const phys::driver::PhysicsSuite::LakeFields& pl = *parent.suite->lake_;
    phys::driver::PhysicsSuite::LakeFields& cl_ = *child.suite->lake_;
    std::vector<real> mask;
    child.suite->lakemask.download(mask);
    const Layout& LM = child.suite->lakemask.layout();
    // WRF's coarse point of nest point n (1-based) for the ratio r and the nest's start pos (1-based); 0-based here
    auto coarse = [](int n0, int r, int pos) {
      const int n = n0 + 1;
      return ((r % 2 == 0) ? (n + r / 2 - 1) / r : (n + (r - 1) / 2) / r) + pos - 2;
    };
    auto copy = [&](const auto& pf, auto& cf) {
      std::vector<real> ph, ch;
      pf.download(ph);
      cf.download(ch);
      const Layout& PL = pf.layout();
      const Layout& CL = cf.layout();
      const int nk = std::max(1, CL.nz);
      for (int j = CL.j0(); j < CL.j1(); ++j)
        for (int i = CL.i0(); i < CL.i1(); ++i) {
          if (mask[LM.index(i, j, 0)] == real(1)) continue;  // lakeini's lake point
          const int ci = coarse(i, nri, ipos), cj = coarse(j, nrj, jpos);
          for (int k = 0; k < nk; ++k) ch[CL.index(i, j, k)] = ph[PL.index(ci, cj, k)];
        }
      copy_to_dev(cf.data() - CL.offset, ch.data(), cf.bytes());
    };
    copy(pl.savedtke12d, cl_.savedtke12d);
    copy(pl.t_grnd2d, cl_.t_grnd2d);
    copy(pl.watsat3d, cl_.watsat3d);
    copy(pl.csol3d, cl_.csol3d);
    copy(pl.tkmg3d, cl_.tkmg3d);
    copy(pl.tkdry3d, cl_.tkdry3d);
    copy(pl.tksatu3d, cl_.tksatu3d);
    copy(pl.zi3d, cl_.zi3d);
    copy(pl.h2osoi_vol3d, cl_.h2osoi_vol3d);
  }

  // 4. adjust_tempqv on child t_2 and qv
  const int use_theta_m = child.st->P_QV >= 0 ? 1 : 0;
  if (child.st->P_QV >= 0) {
    nest::adjust_tempqv_fields(child.base->mub, save_mub, child.base->c3h, child.base->c4h, child.base->p_top,
                               child.st->t_2, child.st->p, child.st->q_2[child.st->P_QV], use_theta_m, nx, ny, nz);
  }

  // 5. If feedback != 0, med_nest_feedback(parent, child) runs BEFORE start_domain(child) and start_domain(parent)
  if (child_spec.feedback != 0) {
    med_nest_feedback(parent, child, child_spec);
  }

  // 6. start_domain(child) with press_adj = true; start_em's terrain part on the blended terrain (topo_wind)
  recompute_start_domain(child_spec.cfg, child, &ht_fine);
  phy_init_topo(child_spec.cfg, child);

  // 7. start_domain(parent) with press_adj = false
  {
    const tile::Use use_parent(parent.g);
    recompute_start_domain(parent_cfg, parent, nullptr);
  }
  dev_sync();
#endif
}

namespace {
// u, v, w, ph, t and the scalars of a domain, batched (one launch per direction for 8 fields; the same values as
// filling them one by one)
void fill_state_halos(dyn::State& st, const Grid& g) {
  std::vector<Field3*> fs{&st.u_2, &st.v_2, &st.w_2, &st.ph_2, &st.t_2};
  for (int s = 0; s < st.n_scalars(); ++s) fs.push_back(&st.q_2[s]);
  fill_halos(fs, g);
}
}  // namespace

void med_nest_force(Model& parent, Model& child, const NestDomainSpec& child_spec) {
  const Grid& pg = parent.g;
  const Grid& cg = child.g;
  const int ipos = child_spec.i_parent_start;
  const int jpos = child_spec.j_parent_start;
  const int nri = child_spec.parent_grid_ratio;
  const int nrj = child_spec.parent_grid_ratio;
  const double cdt = double(real(pg.dt));  // bdy_interp's REAL cdt (rdt = 1.D0 / cdt): the parent's dt as real

  // A decomposed run (nest/nest_whole.hpp): each domain's kernels run on its own patch (tile::Use). Of the boundary
  // slabs (whole edges on every worker) a worker computes the entries of the nest's points it holds (its patch and
  // halo: the boundary kernels read the entries of a point's neighbours), from the nest's own field, whose halo is
  // exchanged first, and from the box of the parent's field under those points (the 5 x 5 stencil included).
  const int cdom = cg.dom, cnx = cg.nx, cny = cg.ny;
  const std::function<tile::PatchBox(int)> pbox = [=](int t) {
    const tile::PatchBox c = tile::patch(cdom, t);
    const int h = Grid::halo;
    const int i0 = std::max(0, c.i0 - h), i1 = std::min(cnx + 1, c.i1 + h + 1);
    const int j0 = std::max(0, c.j0 - h), j1 = std::min(cny + 1, c.j1 + h + 1);
    return tile::PatchBox{(ipos - 1) + i0 / nri - 3, (ipos - 1) + (i1 + nri) / nri + 4, (jpos - 1) + j0 / nrj - 3,
                          (jpos - 1) + (j1 + nrj) / nrj + 4};
  };
  // 1. Couple parent in-place
  {
    const tile::Use use(pg);
    // mu_2's halo is left as the dycore's halo schedule had it (WRF's uncouple reads it at ids/jds); the points of
    // it that another worker owns are that worker's values, as in a run with one patch (the staggered couplings
    // average mu_2 across the patch's edge)
    nest::exchange_field(parent.st->mu_2);
    nest::couple_or_uncouple_state(pg, *parent.st, *parent.base, true);
    fill_state_halos(*parent.st, pg);
  }

  // 2. Couple child in-place
  {
    const tile::Use use(cg);
    nest::exchange_field(child.st->mu_2);
    nest::couple_or_uncouple_state(cg, *child.st, *child.base, true);
  }

  // 3. Interpolate parent -> child LateralBC slabs (bdy_interp1 / KBdySlabView3D / KBdySlabView2D)
  dyn::LateralBC& lbc = *child.bc;
  {
    const tile::Whole whole;
    auto force3 = [&](dyn::LateralBC::Var v, const Field3& pf, const Field3& cf) {
      nest::exchange_field(cf);
      const nest::WholeField<3> P(pf, pbox);
      nest::force_nest_bdy_field3(lbc, v, P, cf, cg.nx, cg.ny, ipos, jpos, nri, nrj, cdt);
    };
    force3(dyn::LateralBC::U, parent.st->u_2, child.st->u_2);
    force3(dyn::LateralBC::V, parent.st->v_2, child.st->v_2);
    force3(dyn::LateralBC::W, parent.st->w_2, child.st->w_2);
    force3(dyn::LateralBC::PH, parent.st->ph_2, child.st->ph_2);
    force3(dyn::LateralBC::T, parent.st->t_2, child.st->t_2);
    {
      const nest::WholeField<2> P(parent.st->mu_2, pbox);  // the nest's mu_2: exchanged before the coupling
      nest::force_nest_bdy_field2(lbc, dyn::LateralBC::MU, P, child.st->mu_2, cg.nx, cg.ny, ipos, jpos, nri, nrj, cdt);
    }
    // Registry: tke has no f (force) flag - the nest keeps flow-dependent boundaries for it (solve_em)
    for (const auto& [ps, cs] : nest_scalar_pairs(*parent.st, *child.st)) {
      nest::exchange_field(child.st->q_2[cs]);
      const nest::WholeField<3> P(parent.st->q_2[ps], pbox);
      nest::force_nest_bdy_scalar_field3(lbc, cs, P, child.st->q_2[cs], cg.nx, cg.ny, cg.nz, ipos, jpos, nri, nrj, cdt);
    }
  }
  lbc.dtbc = 0.0;

  // topo_shading: HT_SHAD_B* = the nest's HT_SHAD (bdy_interp1 stores nfld; the parent's value only enters the
  // tendency, which spec_bdyfield does not use); the nest's toposhad then keeps them at its boundary
  if (child.suite && child.suite->topo_) {
    const tile::Use use(cg);
    child.suite->topo_nested = true;
    child.suite->topo_shading_force();
  }

  // o3rad (Registry rdf=(p2c)): the child's whole field from the parent's, which only domain 1 computes
  if (parent.suite && child.suite && parent.suite->radiation() && child.suite->radiation()) {
    {
      const tile::Use use(pg);
      fill_halo(parent.suite->o3rad, pg);
    }
    const tile::Use use(cg);
    const nest::WholeField<3> p_o3(parent.suite->o3rad, pbox);
    auto c_o3 = nest::const_view3(p_o3);
    auto n_o3 = nest::mut_view3(child.suite->o3rad);
    parallel_for(Range3D{0, cg.nx, 0, cg.ny, 0, cg.nz},
                 nest::KSintView3D<decltype(c_o3), decltype(n_o3)>{c_o3, n_o3, ipos, jpos, nri, nrj, false, false});
    nest::exchange_field(child.suite->o3rad);
  }

  // 4. Uncouple child and parent in-place (preserving exact reciprocal-multiply roundoff)
  {
    const tile::Use use(cg);
    nest::couple_or_uncouple_state(cg, *child.st, *child.base, false);
  }
  {
    const tile::Use use(pg);
    nest::couple_or_uncouple_state(pg, *parent.st, *parent.base, false);
  }
  {
    const tile::Use use(cg);
    fill_state_halos(*child.st, cg);
  }
  const tile::Use use(pg);
  fill_state_halos(*parent.st, pg);
}

void med_nest_feedback(Model& parent, const Model& child, const NestDomainSpec& child_spec,
                       nest::FeedbackScratch* scratch) {
  const Grid& pg = parent.g;
  const Grid& cg = child.g;
  const int n_nx = cg.nx, n_ny = cg.ny, n_nz = cg.nz;
  const int ipos = child_spec.i_parent_start;
  const int jpos = child_spec.j_parent_start;
  const int nri = child_spec.parent_grid_ratio;
  const int nrj = child_spec.parent_grid_ratio;
  const int sm = child_spec.smooth_option;

  // a decomposed run: the parent's patch; of each nest field the box over that patch (nest/nest_whole.hpp): the
  // nest's points inside the parent's cells of the patch and two cells around it
  const tile::Use use(pg);
  const int pdom = pg.dom;
  const std::function<tile::PatchBox(int)> cbox = [=](int t) {
    const tile::PatchBox p = tile::patch(pdom, t);
    return tile::PatchBox{(p.i0 - (ipos - 1) - 2) * nri, (p.i1 - (ipos - 1) + 2) * nri, (p.j0 - (jpos - 1) - 2) * nrj,
                          (p.j1 - (jpos - 1) + 2) * nrj};
  };
  auto W3 = [&](const auto& f) { return nest::WholeField<3>(f, cbox); };
  auto W2 = [&](const auto& f) { return nest::WholeField<2>(f, cbox); };
  // Note: WRF med_feedback_domain operates directly on UNCOUPLED fields (no couple_or_uncouple_em call)
  nest::feedback_field3(pg, parent.st->u_2, W3(child.st->u_2), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, true, false, sm, 1, scratch);
  nest::feedback_field3(pg, parent.st->v_2, W3(child.st->v_2), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, true, sm, 1, scratch);
  nest::feedback_field3(pg, parent.st->w_2, W3(child.st->w_2), n_nx, n_ny, n_nz + 1, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field3(pg, parent.st->ph_2, W3(child.st->ph_2), n_nx, n_ny, n_nz + 1, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field3(pg, parent.st->t_2, W3(child.st->t_2), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field2(pg, parent.st->mu_2, W2(child.st->mu_2), n_nx, n_ny, ipos, jpos, nri, nrj, sm, 1, scratch);

  for (const auto& [ps, cs] : nest_scalar_pairs(*parent.st, *child.st))  // tke is not fed back (Registry: no u flag)
    nest::feedback_field3(pg, parent.st->q_2[ps], W3(child.st->q_2[cs]), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);

  // P3's TH_OLD / QV_OLD (Registry rusd: copy_fcn feedback, then smoothed like the state; WrfHistory::feedback_physics
  // leaves them to this function)
  if (parent.rk && child.rk && parent.rk->physics() && child.rk->physics() && parent.rk->physics()->p3() &&
      child.rk->physics()->p3()) {
    dyn::PhysicsCoupling& ppc = *parent.rk->physics();
    const dyn::PhysicsCoupling& cpc = *child.rk->physics();
    nest::feedback_field3(pg, ppc.th_old, W3(cpc.th_old), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
    nest::feedback_field3(pg, ppc.qv_old, W3(cpc.qv_old), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  }

  // Base-state fields fed back in inc/nest_feedbackup_interp.inc; inc/nest_feedbackup_smooth.inc smooths them
  // and ht as well (map factors, f, e, sina, cosa are fed back without smoothing)
  nest::feedback_field3(pg, parent.base->phb, W3(child.base->phb), n_nx, n_ny, n_nz + 1, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field2(pg, parent.base->mub, W2(child.base->mub), n_nx, n_ny, ipos, jpos, nri, nrj, sm, 1, scratch);
  nest::feedback_field3(pg, parent.base->alb, W3(child.base->alb), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field3(pg, parent.base->pb, W3(child.base->pb), n_nx, n_ny, n_nz, ipos, jpos, nri, nrj, false, false, sm, 1, scratch);
  nest::feedback_field2(pg, parent.base->ht, W2(child.base->ht), n_nx, n_ny, ipos, jpos, nri, nrj, sm, 1, scratch);

  if (parent.base->mapped && child.base->mapped) {
    nest::feedback_field2_fcnm(parent.base->msftx, W2(child.base->msftx), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
    nest::feedback_field2_fcnm(parent.base->msfty, W2(child.base->msfty), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
    nest::feedback_field2_fcnm(parent.base->msfux, W2(child.base->msfux), n_nx, n_ny, ipos, jpos, nri, nrj, true, false);
    nest::feedback_field2_fcnm(parent.base->msfuy, W2(child.base->msfuy), n_nx, n_ny, ipos, jpos, nri, nrj, true, false);
    nest::feedback_field2_fcnm(parent.base->msfvx, W2(child.base->msfvx), n_nx, n_ny, ipos, jpos, nri, nrj, false, true);
    nest::feedback_field2_fcnm(parent.base->msfvx_inv, W2(child.base->msfvx_inv), n_nx, n_ny, ipos, jpos, nri, nrj, false, true);
    nest::feedback_field2_fcnm(parent.base->msfvy, W2(child.base->msfvy), n_nx, n_ny, ipos, jpos, nri, nrj, false, true);
    nest::feedback_field2_fcnm(parent.base->f, W2(child.base->f), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
    nest::feedback_field2_fcnm(parent.base->e, W2(child.base->e), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
    nest::feedback_field2_fcnm(parent.base->sina, W2(child.base->sina), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
    nest::feedback_field2_fcnm(parent.base->cosa, W2(child.base->cosa), n_nx, n_ny, ipos, jpos, nri, nrj, false, false);
  }

  // update_after_feedback_em: only a DM halo exchange in WRF (no-op on one task): the parent's halos
  // keep their values (the dycore refreshes them on WRF's schedule)
}

int run_nested(const io::Config& root_cfg, const std::string& out_dir) {
  // A decomposed run: a domain's launches are clipped to the worker's patch of that domain (tile::Use); tiles run
  // the host code one at a time (tile::Serial), released for the time steps.
  tile::Serial serial;
  // adapt_timestep's nest branches (the child's dt from the parent's, adaptation_domain) are not ported
  if (root_cfg.get_bool("time.adaptive", false))
    throw std::runtime_error("time.adaptive (WRF use_adaptive_time_step) with nests is not supported");
  std::vector<NestDomainSpec> specs = parse_nest_specs(root_cfg);
  const int max_dom = static_cast<int>(specs.size());
  // moving nests with prescribed moves (WRF built with -DMOVE_NESTS, cases/nest_move.hpp)
  nestmove::Moves moves = nestmove::parse_moves(root_cfg, max_dom);
  // verification tiers (io/option_tiers.hpp) of every domain's options, before any domain is built
  if (root_cfg.has("cppwrf.allow_unverified")) root_cfg.mark_accessed("cppwrf.allow_unverified");
  for (const NestDomainSpec& sp : specs) io::check_option_tiers(sp.cfg, sp.tag + ": ");
  for (const NestDomainSpec& sp : specs) {
    const long mp = sp.cfg.get_int("phys.mp_physics", 0);
    // P3 in a nest: proven in FP64 against WRF -r8d8 (suite case P3N3); no real*4 reference
    if ((mp == 50 || mp == 51) && std::is_same_v<real, float>)
      throw std::runtime_error(sp.tag + ": phys.mp_physics = " + std::to_string(mp) + " (P3) with nests is supported in "
                               "FP64 only (no real*4 reference)");
    // Lin, WDM5 / WDM6, the aerosol-aware Thompson and Noah-MP on nests: FP64 against WRF -r8 / -r8d8 (LINN3, D6N3,
    // D5N3, TAN3, NMPN3), FP32 against WRF real*4 (the same cases' FP32 ones)
    // NSSL in a nest: proven in FP64 against WRF -r8d8 (suite cases NSN3, NSN3R); no real*4 reference
    if (mp == 18 && std::is_same_v<real, float>)
      throw std::runtime_error(sp.tag + ": phys.mp_physics = 18 (NSSL) with nests is supported in FP64 only (no real*4 "
                               "reference)");
    // the lake model: proven in FP64 with the same lake options on every domain (lakeini on the parent after the
    // feedback); the lake on some domains only, other per-domain lake options and FP32 are not proven
    {
      const io::Config& c0 = specs[0].cfg;
      const bool lake = sp.cfg.get_int("phys.sf_lake_physics", 0) != 0 || c0.get_int("phys.sf_lake_physics", 0) != 0;
      if (lake && std::is_same_v<real, float>)
        throw std::runtime_error(sp.tag + ": the lake model (sf_lake_physics = 1) with nests is supported in FP64 only");
      if (lake && (sp.cfg.get_int("phys.sf_lake_physics", 0) != c0.get_int("phys.sf_lake_physics", 0) ||
                   sp.cfg.get_int("phys.use_lakedepth", 1) != c0.get_int("phys.use_lakedepth", 1) ||
                   sp.cfg.get_double("phys.lakedepth_default", 50.) != c0.get_double("phys.lakedepth_default", 50.) ||
                   sp.cfg.get_double("phys.lake_min_elev", 5.) != c0.get_double("phys.lake_min_elev", 5.)))
        throw std::runtime_error(sp.tag + ": the lake options (sf_lake_physics, use_lakedepth, lakedepth_default, "
                                 "lake_min_elev) with nests are supported the same on every domain only");
    }
    // the single-layer UCM on nests: proven in FP64 with the old URBPARM.TBL classes (suite case UCN3); the LCZ
    // classes (the nest's FRC_URB2D is the parent cell's, interp_fcnm, which urban_var_init keeps where nonzero) and
    // FP32 are not
    if (sp.cfg.get_int("phys.sf_urban_physics", 0) != 0 &&
        (std::is_same_v<real, float> || sp.cfg.get_int("phys.use_wudapt_lcz", 0) != 0))
      throw std::runtime_error(sp.tag + ": phys.sf_urban_physics with nests is supported in FP64 without "
                               "use_wudapt_lcz only");
    // terrain options on nests: proven in FP64 with the same values on every domain (suite cases TWN3, TW2N3, SRN3,
    // TSN3: start_em's arrays on the nest's blended and the parent's fed-back terrain, toposhad's nested branches)
    {
      const io::Config& c0 = specs[0].cfg;
      bool any = false, same = true;
      for (const char* k : {"phys.topo_wind", "phys.slope_rad", "phys.topo_shading"}) {
        any = any || sp.cfg.get_int(k, 0) != 0 || c0.get_int(k, 0) != 0;
        same = same && sp.cfg.get_int(k, 0) == c0.get_int(k, 0);
      }
      same = same && sp.cfg.get_double("phys.shadlen", 25000.) == c0.get_double("phys.shadlen", 25000.);
      if (any && std::is_same_v<real, float>)
        throw std::runtime_error(sp.tag + ": phys.topo_wind / slope_rad / topo_shading with nests are supported in "
                                 "FP64 only (no real*4 reference)");
      if (any && !same)
        throw std::runtime_error(sp.tag + ": phys.topo_wind / slope_rad / topo_shading / shadlen with nests are "
                                 "supported the same on every domain only");
    }
  }
  // module_configure.F / module_check_a_mundo.F: every domain runs one mp_physics (WRF takes the innermost
  // domain's), sf_surface_physics, sf_sfclay_physics, ra_lw_physics and ra_sw_physics; a nest's cu_physics and
  // bl_pbl_physics are domain 1's or 0 (CPPWRF: bl_pbl_physics domain 1's only). The nest functions pair the
  // fields of the same packages on both domains (nest_scalar_pairs, WrfHistory::feedback_physics).
  for (const NestDomainSpec& sp : specs) {
    const io::Config& c1 = specs[0].cfg;
    for (const char* k : {"phys.mp_physics", "phys.sf_surface_physics", "phys.sf_sfclay_physics", "phys.ra_lw_physics",
                          "phys.ra_sw_physics", "phys.bl_pbl_physics"})
      if (sp.cfg.get_int(k, 0) != c1.get_int(k, 0))
        throw std::runtime_error(sp.tag + ": " + k + " = " + std::to_string(sp.cfg.get_int(k, 0)) + " differs from d01's " +
                                 std::to_string(c1.get_int(k, 0)) + " (WRF runs one value on every domain)");
    const long cu = sp.cfg.get_int("phys.cu_physics", 0);
    if (cu != 0 && cu != c1.get_int("phys.cu_physics", 0))
      throw std::runtime_error(sp.tag + ": phys.cu_physics must be d01's or 0 (check_a_mundo)");
    // check_a_mundo (module_check_a_mundo.F:1390-1398): MSKF on any domain sets the single icloud to 1, also for a
    // nest without cumulus (real_physics forces it only where the domain itself runs cu_physics 11)
    if (c1.get_int("phys.cu_physics", 0) == 11 && sp.cfg.get_int("phys.icloud", 1) != 1)
      throw std::runtime_error(sp.tag + ": phys.icloud must be 1 with cu_physics = 11 (WRF sets icloud = 1 on every "
                               "domain)");
    // a parent with column physics for its cumulus scheme alone and a nest without (cu_physics = N, 0 and no surface
    // layer, LSM or PBL): WRF feeds the nest's state arrays RAINC, TSK, XLAND, ... back (every domain allocates
    // them); CPPWRF's nest without column physics does not carry them
    if (sp.parent_id > 0 && wants_column_physics(sp.cfg) != wants_column_physics(specs[sp.parent_id - 1].cfg))
      throw std::runtime_error(sp.tag + ": a nest without column physics under a parent with column physics (cu_physics "
                               "on the parent only, no surface layer, LSM or PBL) is not supported");
  }

  struct DomInstance {
    NestDomainSpec spec;
    Model model;
    std::unique_ptr<DomainRunner> runner;
    std::vector<int> children;  // 0-based indices into doms
    nest::FeedbackScratch fb_scratch;  // the feedback smoothers' temporaries on this domain (a parent) grid
    // CUDA graphs (StepScope keys) of med_nest_force into this nest and of this nest's feedback to its parent
    char force_graph = 0, feedback_graph = 0, feedback_physics_graph = 0;
    long step = 0;
    bool started = false;
  };

  std::vector<DomInstance> doms(max_dom);
  for (int i = 0; i < max_dom; ++i) {
    doms[i].spec = std::move(specs[i]);
    if (doms[i].spec.parent_id > 0) {
      doms[doms[i].spec.parent_id - 1].children.push_back(i);
    }
  }
  // moving nests: the nests a move names (time_for_move's innermost-nest branch with domain 1 as the parent; the
  // until loop over moving parents is not ported), a run without a decomposition; every field of every domain is
  // tracked from here on (nestmove::FieldRegistry)
  std::unique_ptr<nestmove::Install> move_install;
  std::vector<std::unique_ptr<nestmove::FieldRegistry>> move_regs;
  auto move_scope = [&](int i) {
    return std::make_unique<nestmove::Scope>(move_regs.empty() ? nullptr : move_regs[std::size_t(i)].get());
  };
  if (moves.any()) {
    if (tile::tiled() || tile::options(root_cfg.get_string("run.tiles", "1")).on())
      throw std::runtime_error("moving nests (domains.num_moves > 0, domains.vortex_following) in a decomposed run "
                               "(run.tiles, MPI ranks) are not supported");
    // vortex following moves every nest (med_nest_move after each kid's feedback)
    std::vector<int> moving_ids;
    for (int k = 0; k < moves.num_moves; ++k) {
      const int id = moves.move_id[std::size_t(k)];
      if (id < 2 || id > max_dom || moves.move_interval[std::size_t(k)] >= 999999999) continue;
      moving_ids.push_back(id);
    }
    if (moves.vortex)
      for (int id = 2; id <= max_dom; ++id) moving_ids.push_back(id);
    for (const int id : moving_ids) {
      const DomInstance& d = doms[std::size_t(id - 1)];
      if (d.spec.parent_id != 1 || !d.children.empty())
        throw std::runtime_error(d.spec.tag + ": moving nests are supported for a nest of domain 1 without nests of its "
                                 "own (move_id)");
      if (doms[0].children.size() > 1)
        throw std::runtime_error("moving nests with sibling nests are not supported");
    }
    // a resumed run: WRF dmpar's wrfrst holds the moved nest (I/J_PARENT_START read back by input_wrf.F:887-903 and
    // the moved arrays); CPPWRF's restart reading does not restore a moved nest's position and history fields
    if (!root_cfg.get_string("run.restart_file", "").empty())
      throw std::runtime_error("moving nests (domains.num_moves > 0, domains.vortex_following) in a resumed run "
                               "(run.restart_file) are not supported");
    // writing wrfrst with vortex following: WRF's restart stream holds the vortex state (Registry XI, XJ, VC_I, VC_J,
    // io "r") and the COMPUTE_VORTEX_CENTER_ALARM, which CPPWRF does not write
    if (moves.vortex) {
      const double ri = root_cfg.get_double("restart.interval", root_cfg.get_double("output.restart_interval", 0.0));
      const double rt = root_cfg.get_double("run.run_time", 0.0);
      if (ri > 0.0 && (rt <= 0.0 || ri <= rt))
        throw std::runtime_error("vortex following (domains.vortex_following) with restart files (restart.interval = " +
                                 std::to_string(ri) + " s within the run) is not supported: WRF's wrfrst holds the "
                                 "vortex centre (XI, XJ, VC_I, VC_J), CPPWRF's does not");
    }
    // writing wrfrst with prescribed moves: wrfrst_d02 after med_nest_move as WRF's (the moved prognostic and history
    // fields), but not yet the restart-only fields of a moved nest (start_domain's RHO and the new strip's WW,
    // RUBLTEN / RVBLTEN; DEFOR11 / DEFOR22 / DIV at the top level) nor what a "preset moves"
    // build adds to the restart stream (XI, XJ, VC_I, VC_J = -1, COMPUTE_VORTEX_CENTER_ALARM as alarm 55)
    if (!moves.vortex) {
      const double ri = root_cfg.get_double("restart.interval", root_cfg.get_double("output.restart_interval", 0.0));
      const double rt = root_cfg.get_double("run.run_time", 0.0);
      if (ri > 0.0 && (rt <= 0.0 || ri <= rt)) {
        if (!root_cfg.get_bool("cppwrf.allow_unverified", false))
          throw std::runtime_error("moving nests (domains.num_moves > 0) with restart files (restart.interval = " +
                                   std::to_string(ri) + " s within the run) are unverified: the moved nest's wrfrst "
                                   "files differ from WRF's in restart-only fields (RHO, WW, RUBLTEN, RVBLTEN, DEFOR, "
                                   "DIV, XI / XJ / VC_I / VC_J, alarm 55); set cppwrf.allow_unverified = true "
                                   "to write them");
        std::fprintf(stderr, "cppwrf: warning: moving nests with restart files: the moved nest's wrfrst files are "
                             "unverified (restart-only fields differ from WRF's), run because cppwrf.allow_unverified "
                             "is set\n");
      }
    }
    move_install = std::make_unique<nestmove::Install>();
    for (int i = 0; i < max_dom; ++i) move_regs.push_back(std::make_unique<nestmove::FieldRegistry>());
  }

  // 1. Build all domains; med_nest_initial of domain 1's children (WRF nests_to_open at the top of domain 1's
  // first step, before its t = 0 output). Deeper nests open at their parent's first step (open_children below).
  for (int i = 0; i < max_dom; ++i) {
    const auto scope = move_scope(i);
    doms[i].model = Model::build(doms[i].spec.cfg);
  }
  for (int i = 0; i < max_dom && moves.any(); ++i)
    if (doms[i].model.adapt) throw std::runtime_error("moving nests with the adaptive time step are not supported");
  // module_convtrans_prep.F's SAVE stepave_count: one counter for every domain of the run (the first suite's)
  for (int i = 0, first = -1; i < max_dom; ++i)
    if (doms[i].model.suite) {
      if (first < 0) first = i;
      else doms[i].model.suite->share_convtrans_counter(*doms[first].model.suite);
    }
  for (int i = 1; i < max_dom; ++i) {
    const DomInstance& p = doms[doms[i].spec.parent_id - 1];
    // a nest whose wrfinput starts later (WRF: nests_to_open opens it at its start_* time) is not ported: every nest
    // opens at its parent's first step
    if (!p.model.start_date.empty() && !doms[i].model.start_date.empty() &&
        p.model.start_date.substr(0, 19) != doms[i].model.start_date.substr(0, 19))
      throw std::runtime_error(doms[i].spec.tag + ": wrfinput_" + doms[i].spec.tag + " starts at " +
                               doms[i].model.start_date + ", its parent at " + p.model.start_date +
                               ": a nest's delayed start (start_* per domain) is not ported");
    nest_scalar_pairs(*p.model.st, *doms[i].model.st);  // the same moist species and scalars (throws)
    // the nest's geometry (the translator checks it too; an INI may not): check_a_mundo's equal e_vert, start_em's
    // e_we - s_we and e_sn - s_sn divisible by parent_grid_ratio, and the nest inside its parent (the interpolation,
    // forcing and feedback index the parent's fields there)
    const Grid &pg = p.model.g, &cg = doms[i].model.g;
    const NestDomainSpec& cs = doms[i].spec;
    const int r = cs.parent_grid_ratio;
    if (cg.nz != pg.nz)
      throw std::runtime_error(cs.tag + ": e_vert must be the same for all domains (" + std::to_string(cg.nz + 1) +
                               ", parent " + std::to_string(pg.nz + 1) + ")");
    // as the translator: parent_grid_ratio >= 2 (the boundary interpolation of a ratio of 1 at the parent's edge
    // reads the parent's fields beyond their halo), and the nest from parent cell 3 to 2 cells inside the parent's
    // edge (SINT's stencil reaches 2 parent cells beyond the nest)
    if (r < 2 || cg.nx % r != 0 || cg.ny % r != 0)
      throw std::runtime_error(cs.tag + ": parent_grid_ratio (" + std::to_string(r) + ") must be >= 2 and divide "
                               "e_we - s_we (" + std::to_string(cg.nx) + ") and e_sn - s_sn (" +
                               std::to_string(cg.ny) + ")");
    if (cs.i_parent_start < 3 || cs.j_parent_start < 3 || cs.i_parent_start - 1 + cg.nx / r > pg.nx - 2 ||
        cs.j_parent_start - 1 + cg.ny / r > pg.ny - 2)
      throw std::runtime_error(cs.tag + ": the nest (i_parent_start " + std::to_string(cs.i_parent_start) +
                               ", j_parent_start " + std::to_string(cs.j_parent_start) + ", " + std::to_string(cg.nx) +
                               " x " + std::to_string(cg.ny) + " points, ratio " + std::to_string(r) +
                               ") does not lie 2 cells inside its parent (" + std::to_string(pg.nx) + " x " +
                               std::to_string(pg.ny) + "): i_parent_start, j_parent_start >= 3 and 2 parent cells "
                               "beyond its east and north edges are supported");
    // a nest a move names: the shift's width within the halo, the interpolation's window inside domain 1
    bool moving = moves.vortex;
    for (int k = 0; k < moves.num_moves; ++k)
      moving = moving || (moves.move_id[std::size_t(k)] == cs.dom_id && moves.move_interval[std::size_t(k)] < 999999999);
    if (moving) {
      if (r > Grid::halo)
        throw std::runtime_error(cs.tag + ": a moving nest's parent_grid_ratio " + std::to_string(r) + " > " +
                                 std::to_string(Grid::halo) + " is not supported");
      nestmove::check_window(pg, cg, r, cs.i_parent_start, cs.j_parent_start, cs.tag);
      // start_domain's phy_init on the new points at every move: its options checked before the first step
      check_phy_init_moved(cs.cfg, doms[i].model, cs.tag);
    }
  }
  // A resumed run opens every nest before the restart files are read (they overwrite the initial state).
  const bool resumed = !root_cfg.get_string("run.restart_file", "").empty();
  std::vector<bool> opened(max_dom, false);
  for (int i = 0; i < max_dom; ++i)
    if (i == 0 || resumed)
      for (int c_idx : doms[i].children) {
        const auto scope = move_scope(c_idx);
        med_nest_initial(doms[i].spec.cfg, doms[i].model, doms[c_idx].spec, doms[c_idx].model);
        opened[c_idx] = true;
      }

  // 2. Create DomainRunner per domain (out_dir/d01, out_dir/d02, ...)
  for (int i = 0; i < max_dom; ++i) {
    std::string dom_out = out_dir + "/" + doms[i].spec.tag;
    const tile::Use use(doms[i].model.g);
    const auto scope = move_scope(i);
    doms[i].runner = std::make_unique<DomainRunner>(doms[i].spec.cfg, doms[i].model, dom_out, doms[i].spec.tag);
    if (doms[i].spec.parent_id > 0) {
      doms[i].runner->set_defer_output(true);
      // med_restart_out: domain 1's restart alarm writes every domain's restart files, after the nests' feedback and
      // moves (advance_domain); this nest's step n ends at domain 1's step m when n * dt = m * dt1
      doms[i].runner->set_restart_by_parent([&doms, i](long n) {
        const double t = double(n) * doms[i].model.g.dt, dt1 = doms[0].model.g.dt;
        const long m = std::lround(t / dt1);
        return std::abs(double(m) * dt1 - t) <= 1e-6 * doms[i].model.g.dt && doms[0].runner->restart_files_due(m);
      });
    }
    // moving nests: the history fields the model does not carry move with the nest (WrfHistory's move arrays)
    if (moves.any()) doms[i].runner->set_need_history(true);
  }

#ifdef CPPWRF_HAVE_NETCDF
  // med_nest_initial's feedback (feedback != 0) of the history fields the model does not carry
  for (int i = 0; i < max_dom; ++i)
    for (int c_idx : doms[i].children)
      if (doms[c_idx].spec.feedback != 0) {
        doms[i].runner->set_need_history(true);
        doms[c_idx].runner->set_need_history(true);
      }
  for (int i = 0; i < max_dom; ++i) {
    const tile::Use use(doms[i].model.g);
    const auto scope = move_scope(i);
    doms[i].runner->prepare_output();
    if (moves.any() && doms[i].runner->history()) doms[i].runner->history()->set_move_build(true);
  }
#endif
  // med_nest_initial: parent%ht_coarse = parent%ht; its feedback (feedback != 0) of the history fields the model
  // does not carry, then start_domain(parent) (start_em, topo_wind = 0): CTOPO = CTOPO2 = 1 again (the fed-back
  // average of ones is 1 + 1 ulp)
  auto initial_history_feedback = [&](int i, int c_idx) {
#ifdef CPPWRF_HAVE_NETCDF
    if (doms[i].runner->history()) doms[i].runner->history()->keep_ht_coarse();
#endif
    if (doms[c_idx].spec.feedback == 0) return;
#ifdef CPPWRF_HAVE_NETCDF
    if (doms[i].runner->history() && doms[c_idx].runner->history()) {
      const NestDomainSpec& cs = doms[c_idx].spec;
      doms[i].runner->history()->feedback_physics(*doms[c_idx].runner->history(), cs.i_parent_start,
                                                  cs.j_parent_start, cs.parent_grid_ratio);
      doms[i].runner->history()->feedback_from(*doms[c_idx].runner->history(), cs.i_parent_start,
                                               cs.j_parent_start, cs.parent_grid_ratio);
    }
    // start_domain(parent) at the parent's first step (itimestep = 0): phy_init again on the fed-back fields
    // (a resumed run reads them from its restart files)
    if (!resumed) {
      {
        const tile::Use use(doms[i].model.g);
        phy_init_after_feedback(doms[i].spec.cfg, doms[i].model);
      }
      if (doms[i].runner->history()) doms[i].runner->history()->phy_init_after_feedback();
    }
#endif
    // (topo_wind /= 0: phy_init_after_feedback's phy_init_topo set them from the fed-back terrain)
    if (doms[i].model.suite && doms[i].model.suite->options().topo_wind == 0) {
      doms[i].model.suite->ctopo.fill_host([](int, int, int) { return 1.0; });
      doms[i].model.suite->ctopo2.fill_host([](int, int, int) { return 1.0; });
    }
#ifdef CPPWRF_HAVE_NETCDF
    // without column physics the history holds CTOPO / CTOPO2 (the feedback's values until start_domain)
    if (doms[i].runner->history()) doms[i].runner->history()->start_domain_ctopo();
#endif
  };
  for (int i = 0; i < max_dom; ++i)
    for (int c_idx : doms[i].children)
      if (opened[c_idx]) initial_history_feedback(i, c_idx);
  // nests_to_open(grid) at the top of grid's first step: after med_nest_force(parent, grid), before grid's t = 0
  // output and its first solve
  auto open_children = [&](int idx) {
    for (int c_idx : doms[idx].children)
      if (!opened[c_idx]) {
        const auto scope = move_scope(c_idx);
        med_nest_initial(doms[idx].spec.cfg, doms[idx].model, doms[c_idx].spec, doms[c_idx].model);
        initial_history_feedback(idx, c_idx);
#ifdef CPPWRF_HAVE_NETCDF
        for (int d : {c_idx, idx})
          if (doms[d].runner->history()) doms[d].runner->history()->restart_slopes();
#endif
        opened[c_idx] = true;
      }
  };

  // a domain's start in its patch; then every field's halo from the other workers (the start sets fields on the host)
  auto start = [&](int i) {
    const tile::Use use(doms[i].model.g);
    const auto scope = move_scope(i);
    const bool ok = doms[i].runner->start();
    tile::exchange_all();
    return ok;
  };
  // 3. Root domain (d01) writes its t=0 initial frame before its first step
  if (!start(0)) return 3;
  doms[0].started = true;
  doms[0].step = doms[0].runner->start_step;
  // a resumed run: the nests read their restart files before the first med_nest_force, which takes the
  // nest's boundary tendencies from its current state (no initial frames are written)
  if (doms[0].step > 0)
    for (int i = 1; i < max_dom; ++i) {
      if (!start(i)) return 3;
      doms[i].started = true;
      doms[i].step = doms[i].runner->start_step;
    }

  auto feedback = [&](DomInstance& d, DomInstance& c) {
    if (c.spec.feedback == 0) return;
#ifdef CPPWRF_HAVE_NETCDF
    // med_feedback_domain: parent%ht_coarse = parent%ht before the feedback overwrites ht. A stationary nest feeds
    // back the same terrain at every step, so HT_COARSE after the feedback (WrfHistory::feedback_from) is that value;
    // after a move the newly covered points still hold the parent's own terrain here
    if (d.runner->history() && d.runner->history()->move_build()) d.runner->history()->keep_ht_coarse();
#endif
    {
      StepScope graph(&c.feedback_graph);  // CUDA: as graphs, like a time step's launches
      med_nest_feedback(d.model, c.model, c.spec, &d.fb_scratch);
      graph.end();
    }
    // as after the solve and med_nest_force (advance_domain): with CUDA graphs one stream orders the work and every
    // read of device data waits for it; the run's last root step ends with the device's work
    if (!step_graphs_on() || doms[0].step == doms[0].model.nsteps) dev_sync();
#ifdef CPPWRF_HAVE_NETCDF
    if (d.runner->history() && c.runner->history()) {  // the physics state, then history-only fields (Registry u=)
      {
        StepScope graph(&c.feedback_physics_graph);
        d.runner->history()->feedback_physics(*c.runner->history(), c.spec.i_parent_start, c.spec.j_parent_start,
                                              c.spec.parent_grid_ratio);
        graph.end();
      }
      // run when the parent next reads them (an output)
      d.runner->history()->queue_feedback_from(*c.runner->history(), c.spec.i_parent_start, c.spec.j_parent_start,
                                               c.spec.parent_grid_ratio);
    }
#endif
  };

  // Recursive WRF integrate (frame/module_integrate.F), one step of dom_idx:
  //   - solve dom_idx
  //   - med_nest_force(dom_idx, c) for every child c
  //   - for every child c: c's first step opens c's own children (nests_to_open) and writes c's t = 0 frame
  //     (after the first med_nest_force, as in WRF); parent_time_step_ratio steps of c
  //   - med_nest_feedback(dom_idx, c) for every child c. In the run's last step (domain 1 at its stop time) WRF
  //     skips this loop and each nest feeds back at the end of its own integrate (should_do_last_io), i.e. before
  //     its next sibling is integrated.
  //   - dom_idx.runner->after_step(step) (writes the parent's history frame after the feedback, as in WRF)
  // med_nest_move (frame/module_integrate.F:446-452): after the nest's feedback, when domain 1 is not at its stop
  // time; a move changes the nest's i_parent_start / j_parent_start of the forcing, the feedback and the output
  // attributes (WRF dmpar's nl_set_i/j_parent_start)
  auto nest_move = [&](DomInstance& d, DomInstance& c) {
    if (!moves.any()) return;
    nestmove::Domain P, N;
    const int pi = c.spec.parent_id - 1, ci = c.spec.dom_id - 1;
    P.m = &d.model;
    P.reg = move_regs[std::size_t(pi)].get();
    P.hist = d.runner->history();
    P.cfg = &d.spec.cfg;
    P.id = d.spec.dom_id;
    N.m = &c.model;
    N.reg = move_regs[std::size_t(ci)].get();
    N.hist = c.runner->history();
    N.cfg = &c.spec.cfg;
    N.id = c.spec.dom_id;
    N.i_parent_start = c.spec.i_parent_start;
    N.j_parent_start = c.spec.j_parent_start;
    N.ratio = c.spec.parent_grid_ratio;
    int dx = 0, dy = 0;
    // the nest's clock since the clock's start time (a resumed run: the restart time), at the end of its last step
    const long nsteps = c.step - c.runner->start_step;
    if (!nestmove::time_for_move(moves, P, N, c.model.dt_clock, nsteps, dx, dy)) return;
    const auto scope = move_scope(ci);
    nestmove::move_nest(P, N, dx, dy);
    // start_domain(nest) after the move: start_em sets dtbc = 0 for a nested domain (the next med_nest_force does too;
    // a restart file of this time has it)
    if (c.model.bc) c.model.bc->dtbc = 0;
    c.spec.i_parent_start = N.i_parent_start;
    c.spec.j_parent_start = N.j_parent_start;
  };

  std::function<bool(int)> advance_domain = [&](int idx) -> bool {
    DomInstance& d = doms[idx];
    const auto scope = move_scope(idx);
    const long n = ++d.step;
    {
      const tile::Use use(d.model.g);
      d.runner->before_step(n);
      serial.unlock();
      {
#ifdef CPPWRF_HAVE_NETCDF
        const wrf_io::NcReleased io;  // the time step makes no NetCDF call: the output writer thread may (output_queue)
#endif
        d.model.rk->step(*d.model.st, *d.model.tend, *d.model.base);
      }
      serial.lock();
      d.runner->after_solve(n);
    }
    // CUDA graphs: no wait per step (one stream; every read of device data waits), except in the run's last
    // root step (the stepping times end with the device's work)
    const bool wait = !step_graphs_on() || doms[0].step == doms[0].model.nsteps;
    if (wait) dev_sync();

    for (int c_idx : d.children) {
      {
        StepScope graph(&doms[c_idx].force_graph);  // CUDA: as graphs, like a time step's launches
        med_nest_force(d.model, doms[c_idx].model, doms[c_idx].spec);
        graph.end();
      }
      if (wait) dev_sync();
    }
    const bool stop_time = doms[0].step == doms[0].model.nsteps;
    for (int c_idx : d.children) {
      DomInstance& c = doms[c_idx];
      if (!c.started) {
        open_children(c_idx);
        if (!start(c_idx)) return false;
        c.started = true;
        c.step = c.runner->start_step;
      }
      const int ratio = c.spec.parent_time_step_ratio;
      for (int sub = 0; sub < ratio; ++sub) {
        if (!advance_domain(c_idx)) return false;
      }
      if (stop_time) feedback(d, c);
      // integrate.F's should_do_last_io: domain 1 is at its stop time, so a nest of a nest runs med_nest_feedback and
      // med_last_solve_io at the end of every one of its parent's steps; at one that is not its last, the ringing
      // history / auxhist3 frame is written now, before the parent's next med_nest_force, and again by the next
      // med_before_solve_io (the deferred frame: med_last_solve_io leaves the ringer on)
      if (stop_time && c.step != c.model.nsteps) {
        const tile::Use use(c.model.g);
        const auto s = move_scope(c_idx);
        c.runner->last_solve_io(c.step);
      }
    }
    if (!stop_time)
      for (int c_idx : d.children) {
        feedback(d, doms[c_idx]);
        nest_move(d, doms[c_idx]);
      }

    {
      const tile::Use use(d.model.g);
      if (!d.runner->after_step(n)) return false;
    }
    // med_restart_out (domain 1's alarm, at the start of its next step): then every nest's files of this time
    if (idx == 0 && d.runner->restart_written_step() == n)
      for (int i = 1; i < max_dom; ++i)
        if (doms[i].started) {
          const tile::Use use(doms[i].model.g);
          const auto s = move_scope(i);
          doms[i].runner->write_restart_by_parent(d.runner->restart_written_ring());
        }
    return true;
  };

  // If run_time == 0 (0 steps), still start child runners after an initial force so t=0 snapshots exist
  if (doms[0].model.nsteps == doms[0].runner->start_step) {
    for (int i = 0; i < max_dom; ++i) {
      for (int c_idx : doms[i].children) {
        DomInstance& c = doms[c_idx];
        med_nest_force(doms[i].model, c.model, c.spec);
        dev_sync();
        if (!c.started) {
          open_children(c_idx);
          if (!start(c_idx)) return 3;
          c.started = true;
        }
      }
    }
  } else {
    const long total_root_steps = doms[0].model.nsteps;
    while (doms[0].step < total_root_steps) {
      if (!advance_domain(0)) return 3;
    }
  }

  for (int i = 0; i < max_dom; ++i) {
    const tile::Use use(doms[i].model.g);
    if (doms[i].started) doms[i].runner->finish();
  }

  return 0;
}

}  // namespace cppwrf::cases
