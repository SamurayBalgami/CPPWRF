// SPDX-License-Identifier: GPL-3.0-or-later
#include "cases/plz_diags.hpp"

#include <algorithm>
#include <cmath>

#include "core/constants.hpp"
#include "core/libm.hpp"

namespace cppwrf::cases {

namespace {

// module_model_constants and the routines' PARAMETERs (REAL: double in the -r8 build, float in real*4)
struct K {
  static constexpr real g = real(cst::g), r_d = real(cst::r_d), t0 = real(300.), p1000mb = real(100000.);
  static constexpr real cp = real(7.) * r_d / real(2.);
  static constexpr real rcp = r_d / cp;
  static constexpr real eps = real(0.622), t_kelvin = real(cst::svpt0), s1 = real(243.5), s2 = real(cst::svp2),
                        s3 = real(cst::svp1) * real(10.), s4 = real(611.0), s5 = real(5418.12);
  static constexpr real zshul = real(75.), tvshul = real(290.66);
};

struct Grid3 {
  const PlzInput& in;
  std::size_t nx, ny;
  // mass (k, j, i); u (k, j, i) with nx + 1; v (k, j, i) with ny + 1 rows; w levels (k, j, i)
  real m(const std::vector<double>& f, int i, int k, int j) const { return real(f[(std::size_t(k) * ny + j) * nx + i]); }
  real u(int i, int k, int j) const { return real(in.u[(std::size_t(k) * ny + j) * (nx + 1) + i]); }
  real v(int i, int k, int j) const { return real(in.v[(std::size_t(k) * (ny + 1) + j) * nx + i]); }
};

}  // namespace

void pld(const PlzInput& in, const PlzOptions& o, std::map<std::string, std::vector<double>>& out) {
  using libm::exp;
  using libm::log;
  using libm::pow;
  const int nx = in.nx, ny = in.ny, nz = in.nz, np = int(o.press_levels.size());
  const Grid3 G{in, std::size_t(nx), std::size_t(ny)};
  const std::size_t n2 = std::size_t(nx) * std::size_t(ny), n3 = n2 * std::size_t(np);
  const real missing = real(o.p_lev_missing);
  std::vector<real> p_pl(static_cast<std::size_t>(np));
  for (int kp = 0; kp < np; ++kp) p_pl[std::size_t(kp)] = real(o.press_levels[std::size_t(kp)]);
  std::vector<real> u_pl(n3, missing), v_pl(n3, missing), t_pl(n3, missing), rh_pl(n3, missing), ght_pl(n3, missing),
      s_pl(n3, missing), td_pl(n3, missing), q_pl(n3, missing);
  const real g = K::g, t0 = K::t0, p1000mb = K::p1000mb, rcp = K::rcp, r_d = K::r_d, eps = K::eps,
             t_kelvin = K::t_kelvin, s1 = K::s1, s2 = K::s2, s3 = K::s3, s4 = K::s4, s5 = K::s5;
  // Fortran ke = 1 .. kte - 2 (kte = kde = nz + 1): 0-based mass levels ke, ke + 1 for ke = 0 .. nz - 2; the full
  // levels ke, ke + 1 for ke = 0 .. nz - 1
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      int ke_h = 0, ke_f = 0;
      for (int kp = 0; kp < np; ++kp) {
        const std::size_t at = (std::size_t(kp) * ny + j) * nx + i;
        for (int ke = ke_h; ke <= nz - 2; ++ke) {
          real pu, pd;
          if (o.use_tot_or_hyd_p == 1) {
            pu = G.m(in.pp, i, ke + 1, j) + G.m(in.pb, i, ke + 1, j);
            pd = G.m(in.pp, i, ke, j) + G.m(in.pb, i, ke, j);
          } else {
            pu = G.m(in.p, i, ke + 1, j);
            pd = G.m(in.p, i, ke, j);
          }
          const real pm = p_pl[std::size_t(kp)];
          if (o.extrap_below_grnd == 2 && ke == ke_h && pm > pd) {
            const real zu = real(0.5) * (G.m(in.zp, i, ke, j) + G.m(in.zb, i, ke, j) + G.m(in.zp, i, ke + 1, j) +
                                         G.m(in.zb, i, ke + 1, j)) / g;
            const real tu = (G.m(in.t, i, ke, j) + t0) * pow(pd / p1000mb, rcp);
            const real qu = std::max(G.m(in.qv, i, ke, j), real(0.));
            const real tvu = tu * (real(1.) + real(0.608) * qu);
            real gammas;
            if (zu > K::zshul) {
              real tvd = tvu + zu * real(6.5E-3);
              if (tvd > K::tvshul) {
                if (tvu > K::tvshul) tvd = K::tvshul - real(5.E-3) * ((tvu - K::tvshul) * (tvu - K::tvshul));
                else tvd = K::tvshul;
              }
              gammas = (tvu - tvd) / zu;
            } else {
              gammas = real(0.);
            }
            const real part = (r_d / g) * (log(pm) - log(pd));
            ght_pl[at] = zu - tvu * part / (real(1.) + real(0.5) * gammas * part);
            t_pl[at] = tu + (zu - ght_pl[at]) * real(6.5E-3);
            const real ua = G.u(i, ke, j) + G.u(i + 1, ke, j), va = G.v(i, ke, j) + G.v(i, ke, j + 1);
            s_pl[at] = real(0.5) * std::sqrt(ua * ua + va * va);
            u_pl[at] = real(0.5) * (G.u(i, ke, j) + G.u(i + 1, ke, j));
            v_pl[at] = real(0.5) * (G.v(i, ke, j) + G.v(i, ke, j + 1));
            real es = s4 * exp(s5 * (real(1.0) / real(273.0) - real(1.0) / tu));
            real qs = eps * es / (pd - es);
            rh_pl[at] = std::max(G.m(in.qv, i, ke, j), real(0.)) / qs * real(100.);
            es = s4 * exp(s5 * (real(1.0) / real(273.0) - real(1.0) / t_pl[at]));
            qs = eps * es / (pm - es);
            q_pl[at] = rh_pl[at] * qs / real(100.);
            real ed = q_pl[at] * pm * real(0.01) / (eps + q_pl[at]);
            ed = std::max(ed, real(0.001));
            td_pl[at] = t_kelvin + (s1 / ((s2 / log(ed / s3)) - real(1.0)));
            break;
          } else if (pd >= pm && pu < pm) {
            const real tu = (G.m(in.t, i, ke + 1, j) + t0) * pow(pu / p1000mb, rcp);
            const real td = (G.m(in.t, i, ke, j) + t0) * pow(pd / p1000mb, rcp);
            t_pl[at] = (tu * (pm - pd) + td * (pu - pm)) / (pu - pd);
            const real uau = G.u(i, ke + 1, j) + G.u(i + 1, ke + 1, j), vau = G.v(i, ke + 1, j) + G.v(i, ke + 1, j + 1);
            const real uad = G.u(i, ke, j) + G.u(i + 1, ke, j), vad = G.v(i, ke, j) + G.v(i, ke, j + 1);
            const real su = real(0.5) * std::sqrt(uau * uau + vau * vau);
            const real sd = real(0.5) * std::sqrt(uad * uad + vad * vad);
            s_pl[at] = (su * (pm - pd) + sd * (pu - pm)) / (pu - pd);
            const real uu = real(0.5) * (G.u(i, ke + 1, j) + G.u(i + 1, ke + 1, j));
            const real ud = real(0.5) * (G.u(i, ke, j) + G.u(i + 1, ke, j));
            u_pl[at] = (uu * (pm - pd) + ud * (pu - pm)) / (pu - pd);
            const real vu = real(0.5) * (G.v(i, ke + 1, j) + G.v(i, ke + 1, j + 1));
            const real vd = real(0.5) * (G.v(i, ke, j) + G.v(i, ke, j + 1));
            v_pl[at] = (vu * (pm - pd) + vd * (pu - pm)) / (pu - pd);
            const real qu = std::max(G.m(in.qv, i, ke + 1, j), real(0.));
            const real qd = std::max(G.m(in.qv, i, ke, j), real(0.));
            q_pl[at] = (qu * (pm - pd) + qd * (pu - pm)) / (pu - pd);
            real eu = qu * pu * real(0.01) / (eps + qu);
            real ed = qd * pd * real(0.01) / (eps + qd);
            eu = std::max(eu, real(0.001));
            ed = std::max(ed, real(0.001));
            const real du = t_kelvin + (s1 / ((s2 / log(eu / s3)) - real(1.0)));
            const real dd = t_kelvin + (s1 / ((s2 / log(ed / s3)) - real(1.0)));
            td_pl[at] = (du * (pm - pd) + dd * (pu - pm)) / (pu - pd);
            const real es = s4 * exp(s5 * (real(1.0) / real(273.0) - real(1.0) / t_pl[at]));
            const real qs = eps * es / (pm - es);
            rh_pl[at] = q_pl[at] / qs * real(100.);
            ke_h = ke;
            break;
          }
        }
        for (int ke = ke_f; ke <= nz - 1; ++ke) {
          if (G.m(in.pw, i, ke, j) >= p_pl[std::size_t(kp)] && G.m(in.pw, i, ke + 1, j) < p_pl[std::size_t(kp)]) {
            const real pu = log(G.m(in.pw, i, ke + 1, j));
            const real pm = log(p_pl[std::size_t(kp)]);
            const real pd = log(G.m(in.pw, i, ke, j));
            const real zu = (G.m(in.zp, i, ke + 1, j) + G.m(in.zb, i, ke + 1, j)) / g;
            const real zd = (G.m(in.zp, i, ke, j) + G.m(in.zb, i, ke, j)) / g;
            ght_pl[at] = (zu * (pm - pd) + zd * (pu - pm)) / (pu - pd);
            ke_f = ke;
            break;
          }
        }
      }
    }
  auto put = [&](const char* name, const std::vector<real>& f) {
    std::vector<double>& d = out[name];
    d.assign(f.begin(), f.end());
  };
  put("P_PL", p_pl);
  put("U_PL", u_pl); put("V_PL", v_pl); put("T_PL", t_pl); put("RH_PL", rh_pl); put("GHT_PL", ght_pl);
  put("S_PL", s_pl); put("TD_PL", td_pl); put("Q_PL", q_pl);
}

void zld(const PlzInput& in, const PlzOptions& o, std::map<std::string, std::vector<double>>& out) {
  using libm::exp;
  using libm::log;
  using libm::pow;
  const int nx = in.nx, ny = in.ny, nz = in.nz, nzl = int(o.z_levels.size());
  const Grid3 G{in, std::size_t(nx), std::size_t(ny)};
  const std::size_t n3 = std::size_t(nx) * std::size_t(ny) * std::size_t(nzl);
  const real missing = real(o.z_lev_missing);
  std::vector<real> z_zl(static_cast<std::size_t>(nzl));
  for (int kz = 0; kz < nzl; ++kz) z_zl[std::size_t(kz)] = real(o.z_levels[std::size_t(kz)]);
  std::vector<real> u_zl(n3, missing), v_zl(n3, missing), t_zl(n3, missing), rh_zl(n3, missing), ght_zl(n3, missing),
      s_zl(n3, missing), td_zl(n3, missing), q_zl(n3, missing), p_zl(n3, missing);
  const real g = K::g, t0 = K::t0, p1000mb = K::p1000mb, rcp = K::rcp, eps = K::eps, t_kelvin = K::t_kelvin,
             s1 = K::s1, s2 = K::s2, s3 = K::s3, s4 = K::s4, s5 = K::s5;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      int ke_h = 0, ke_f = 0;
      const real ht = real(in.ht[std::size_t(j) * nx + i]);
      for (int kz = 0; kz < nzl; ++kz) {
        const std::size_t at = (std::size_t(kz) * ny + j) * nx + i;
        const real zl = z_zl[std::size_t(kz)];
        for (int ke = ke_h; ke <= nz - 2; ++ke) {
          const real zu = (G.m(in.zp, i, ke + 1, j) + G.m(in.zb, i, ke + 1, j) + G.m(in.zp, i, ke + 2, j) +
                           G.m(in.zb, i, ke + 2, j)) / real(2.0) / g;
          const real zd = (G.m(in.zp, i, ke, j) + G.m(in.zb, i, ke, j) + G.m(in.zp, i, ke + 1, j) +
                           G.m(in.zb, i, ke + 1, j)) / real(2.0) / g;
          const real zm = zl < real(1) ? std::abs(zl) + ht : zl;
          if (zd <= zm && zu > zm) {
            const real pu = G.m(in.pp, i, ke + 1, j) + G.m(in.pb, i, ke + 1, j);
            const real pd = G.m(in.pp, i, ke, j) + G.m(in.pb, i, ke, j);
            const real pm = exp((log(pu) * (zm - zd) + log(pd) * (zu - zm)) / (zu - zd));
            p_zl[at] = pm;
            const real tu = (G.m(in.t, i, ke + 1, j) + t0) * pow(pu / p1000mb, rcp);
            const real td = (G.m(in.t, i, ke, j) + t0) * pow(pd / p1000mb, rcp);
            t_zl[at] = (tu * (zm - zd) + td * (zu - zm)) / (zu - zd);
            const real uau = G.u(i, ke + 1, j) + G.u(i + 1, ke + 1, j), vau = G.v(i, ke + 1, j) + G.v(i, ke + 1, j + 1);
            const real uad = G.u(i, ke, j) + G.u(i + 1, ke, j), vad = G.v(i, ke, j) + G.v(i, ke, j + 1);
            const real su = real(0.5) * std::sqrt(uau * uau + vau * vau);
            const real sd = real(0.5) * std::sqrt(uad * uad + vad * vad);
            s_zl[at] = (su * (zm - zd) + sd * (zu - zm)) / (zu - zd);
            const real uu = real(0.5) * (G.u(i, ke + 1, j) + G.u(i + 1, ke + 1, j));
            const real ud = real(0.5) * (G.u(i, ke, j) + G.u(i + 1, ke, j));
            u_zl[at] = (uu * (zm - zd) + ud * (zu - zm)) / (zu - zd);
            const real vu = real(0.5) * (G.v(i, ke + 1, j) + G.v(i, ke + 1, j + 1));
            const real vd = real(0.5) * (G.v(i, ke, j) + G.v(i, ke, j + 1));
            v_zl[at] = (vu * (zm - zd) + vd * (zu - zm)) / (zu - zd);
            const real qu = std::max(G.m(in.qv, i, ke + 1, j), real(0.));
            const real qd = std::max(G.m(in.qv, i, ke, j), real(0.));
            q_zl[at] = (qu * (zm - zd) + qd * (zu - zm)) / (zu - zd);
            real eu = qu * pu * real(0.01) / (eps + qu);
            real ed = qd * pd * real(0.01) / (eps + qd);
            eu = std::max(eu, real(0.001));
            ed = std::max(ed, real(0.001));
            const real du = t_kelvin + (s1 / ((s2 / log(eu / s3)) - real(1.0)));
            const real dd = t_kelvin + (s1 / ((s2 / log(ed / s3)) - real(1.0)));
            td_zl[at] = (du * (zm - zd) + dd * (zu - zm)) / (zu - zd);
            const real es = s4 * exp(s5 * (real(1.0) / real(273.0) - real(1.0) / t_zl[at]));
            const real qs = eps * es / (pm - es);
            rh_zl[at] = q_zl[at] / qs * real(100.);
            ke_h = ke;
            break;
          }
        }
        for (int ke = ke_f; ke <= nz - 1; ++ke) {
          const real zu = (G.m(in.zp, i, ke + 1, j) + G.m(in.zb, i, ke + 1, j)) / g;
          const real zd = (G.m(in.zp, i, ke, j) + G.m(in.zb, i, ke, j)) / g;
          const real zm = zl < real(1) ? std::abs(zl) + ht : zl;
          if (zd <= zm && zu > zm) {
            ght_zl[at] = (zu * (zm - zd) + zd * (zu - zm)) / (zu - zd);
            ke_f = ke;
            break;
          }
        }
      }
    }
  auto put = [&](const char* name, const std::vector<real>& f) {
    std::vector<double>& d = out[name];
    d.assign(f.begin(), f.end());
  };
  put("Z_ZL", z_zl);
  put("U_ZL", u_zl); put("V_ZL", v_zl); put("T_ZL", t_zl); put("RH_ZL", rh_zl); put("GHT_ZL", ght_zl);
  put("S_ZL", s_zl); put("TD_ZL", td_zl); put("Q_ZL", q_zl); put("P_ZL", p_zl);
}

}  // namespace cppwrf::cases
