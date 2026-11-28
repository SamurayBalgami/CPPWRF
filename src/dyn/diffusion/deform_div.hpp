// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "core/backend.hpp"
#include "core/field.hpp"
#include "dyn/diffusion/diffusion_params.hpp"

namespace cppwrf::dyn::diffusion {

// Ported from WRF v4.8.0 dyn_em/module_diffusion_em.F: cal_deform_and_div (lines 17-1190)
// Calculates deformation tensor components and 3-d divergence:
//   defor11 = 2 * du/dx (mass points)
//   defor22 = 2 * dv/dy (mass points)
//   defor33 = 2 * dw/dz (mass points)
//   div     = du/dx + dv/dy + dw/dz (mass points)
//   defor12 = du/dy + dv/dx (vorticity points: i=0..nx, j=0..ny)
//   defor13 = dw/dx + du/dz (u-w points: i=0..nx, j=0..ny-1, k=0..nz)
//   defor23 = dw/dy + dv/dz (v-w points: i=0..nx-1, j=0..ny, k=0..nz)

struct KDeformDiagAndDiv {
  View3<const real> u, v, w, zx, zy, rdzw;
  BView2<const real> msftx, msfty, msfuy, msfvx;
  View1<const real> fnm, fnp, dn, dnw;
  real cf1, cf2, cf3;
  View3<real> defor11, defor22, defor33, div;
  real rdx, rdy;
  int nz;

  CPPWRF_HD void operator()(int i, int j) const {
    const real mm = msftx(i, j) * msfty(i, j);
    const int ktes1 = nz - 1;
    const real cft2 = -real(0.5) * dnw(ktes1) / dn(ktes1);
    const real cft1 = real(1.0) - cft2;

    // --- du/dx ---
    real hat_u0[128], hat_u1[128], hatavg_u[128];
    for (int k = 0; k < nz; ++k) {
      hat_u0[k] = u(i, j, k) / msfuy(i, j);
      hat_u1[k] = u(i + 1, j, k) / msfuy(i + 1, j);
    }
    for (int k = 1; k < nz; ++k) {
      hatavg_u[k] = real(0.5) * (fnm(k) * (hat_u0[k] + hat_u1[k]) +
                                 fnp(k) * (hat_u0[k - 1] + hat_u1[k - 1]));
    }
    hatavg_u[0] = real(0.5) * (cf1 * hat_u0[0] + cf2 * hat_u0[1] + cf3 * hat_u0[2] +
                               cf1 * hat_u1[0] + cf2 * hat_u1[1] + cf3 * hat_u1[2]);
    hatavg_u[nz] = real(0.5) * (cft1 * (hat_u0[nz - 1] + hat_u1[nz - 1]) +
                                cft2 * (hat_u0[nz - 2] + hat_u1[nz - 2]));

    // --- dv/dy ---
    real hat_v0[128], hat_v1[128], hatavg_v[128];
    for (int k = 0; k < nz; ++k) {
      hat_v0[k] = v(i, j, k) / msfvx(i, j);
      hat_v1[k] = v(i, j + 1, k) / msfvx(i, j + 1);
    }
    for (int k = 1; k < nz; ++k) {
      hatavg_v[k] = real(0.5) * (fnm(k) * (hat_v0[k] + hat_v1[k]) +
                                 fnp(k) * (hat_v0[k - 1] + hat_v1[k - 1]));
    }
    hatavg_v[0] = real(0.5) * (cf1 * hat_v0[0] + cf2 * hat_v0[1] + cf3 * hat_v0[2] +
                               cf1 * hat_v1[0] + cf2 * hat_v1[1] + cf3 * hat_v1[2]);
    hatavg_v[nz] = real(0.5) * (cft1 * (hat_v0[nz - 1] + hat_v1[nz - 1]) +
                                cft2 * (hat_v0[nz - 2] + hat_v1[nz - 2]));

    for (int k = 0; k < nz; ++k) {
      real tmpzx = real(0.25) * (zx(i, j, k) + zx(i + 1, j, k) +
                                 zx(i, j, k + 1) + zx(i + 1, j, k + 1));
      real tmp1_u = (hatavg_u[k + 1] - hatavg_u[k]) * tmpzx * rdzw(i, j, k);
      real dudx = mm * (rdx * (hat_u1[k] - hat_u0[k]) - tmp1_u);
      defor11(i, j, k) = real(2.0) * dudx;

      real tmpzy = real(0.25) * (zy(i, j, k) + zy(i, j + 1, k) +
                                 zy(i, j, k + 1) + zy(i, j + 1, k + 1));
      real tmp1_v = (hatavg_v[k + 1] - hatavg_v[k]) * tmpzy * rdzw(i, j, k);
      real dvdy = mm * (rdy * (hat_v1[k] - hat_v0[k]) - tmp1_v);
      defor22(i, j, k) = real(2.0) * dvdy;

      real dwdz = (w(i, j, k + 1) - w(i, j, k)) * rdzw(i, j, k);
      defor33(i, j, k) = real(2.0) * dwdz;

      div(i, j, k) = dudx + dvdy + dwdz;
    }
  }
};

struct KDeform12 {
  View3<const real> u, v, zx, zy, rdzw;
  BView2<const real> msfux, msfvy;
  View1<const real> fnm, fnp, dn, dnw;
  real cf1, cf2, cf3;
  View3<real> defor12;
  real rdx, rdy;
  int nx, ny, nz;
  // 0: not periodic; 1: periodic, the points across the boundary by their own indices; 2: by the halo (a
  // decomposed run with several patches along the direction: the halo holds the same values)
  int periodic_x, periodic_y;

  CPPWRF_HD void operator()(int i, int j) const {
    int im1 = (i == 0) ? (periodic_x ? (periodic_x == 2 ? -1 : nx - 1) : 0) : i - 1;
    int i0  = (i == nx) ? (periodic_x ? (periodic_x == 2 ? nx : 0) : nx - 1) : i;
    int jm1 = (j == 0) ? (periodic_y ? (periodic_y == 2 ? -1 : ny - 1) : 0) : j - 1;
    int j0  = (j == ny) ? (periodic_y ? (periodic_y == 2 ? ny : 0) : ny - 1) : j;

    const real mm = real(0.25) * (msfux(i, jm1) + msfux(i, j0)) * (msfvy(im1, j) + msfvy(i0, j));
    const int ktes1 = nz - 1;
    const real cft2 = -real(0.5) * dnw(ktes1) / dn(ktes1);
    const real cft1 = real(1.0) - cft2;

    // --- u / msfux at u points (jm1 and j0) ---
    real hat_um[128], hat_up[128], hatavg_u[128];
    for (int k = 0; k < nz; ++k) {
      hat_um[k] = u(i, jm1, k) / msfux(i, jm1);
      hat_up[k] = u(i, j0, k) / msfux(i, j0);
    }
    for (int k = 1; k < nz; ++k) {
      hatavg_u[k] = real(0.5) * (fnm(k) * (hat_um[k] + hat_up[k]) +
                                 fnp(k) * (hat_um[k - 1] + hat_up[k - 1]));
    }
    hatavg_u[0] = real(0.5) * (cf1 * hat_um[0] + cf2 * hat_um[1] + cf3 * hat_um[2] +
                               cf1 * hat_up[0] + cf2 * hat_up[1] + cf3 * hat_up[2]);
    hatavg_u[nz] = real(0.5) * (cft1 * (hat_um[nz - 1] + hat_up[nz - 1]) +
                                cft2 * (hat_um[nz - 2] + hat_up[nz - 2]));

    // --- v / msfvy at v points (im1 and i0) ---
    real hat_vm[128], hat_vp[128], hatavg_v[128];
    for (int k = 0; k < nz; ++k) {
      hat_vm[k] = v(im1, j, k) / msfvy(im1, j);
      hat_vp[k] = v(i0, j, k) / msfvy(i0, j);
    }
    for (int k = 1; k < nz; ++k) {
      hatavg_v[k] = real(0.5) * (fnm(k) * (hat_vm[k] + hat_vp[k]) +
                                 fnp(k) * (hat_vm[k - 1] + hat_vp[k - 1]));
    }
    hatavg_v[0] = real(0.5) * (cf1 * hat_vm[0] + cf2 * hat_vm[1] + cf3 * hat_vm[2] +
                               cf1 * hat_vp[0] + cf2 * hat_vp[1] + cf3 * hat_vp[2]);
    hatavg_v[nz] = real(0.5) * (cft1 * (hat_vm[nz - 1] + hat_vp[nz - 1]) +
                                cft2 * (hat_vm[nz - 2] + hat_vp[nz - 2]));

    for (int k = 0; k < nz; ++k) {
      real tmpzy = real(0.25) * (zy(im1, j, k) + zy(i0, j, k) +
                                 zy(im1, j, k + 1) + zy(i0, j, k + 1));
      // WRF: (dhat * 0.25 * tmpz * (sum of the four rdzw)), each term with its own sum order
      real tmp1_u = (hatavg_u[k + 1] - hatavg_u[k]) * real(0.25) * tmpzy *
                    (rdzw(i0, j0, k) + rdzw(im1, j0, k) + rdzw(im1, jm1, k) + rdzw(i0, jm1, k));
      real term_u = mm * (rdy * (hat_up[k] - hat_um[k]) - tmp1_u);

      real tmpzx = real(0.25) * (zx(i, jm1, k) + zx(i, j0, k) +
                                 zx(i, jm1, k + 1) + zx(i, j0, k + 1));
      real tmp1_v = (hatavg_v[k + 1] - hatavg_v[k]) * real(0.25) * tmpzx *
                    (rdzw(i0, j0, k) + rdzw(i0, jm1, k) + rdzw(im1, jm1, k) + rdzw(im1, j0, k));
      real term_v = mm * (rdx * (hat_vp[k] - hat_vm[k]) - tmp1_v);

      defor12(i, j, k) = term_u + term_v;
    }
  }
};

struct KDeform13 {
  View3<const real> u, w, zx, rdz;
  BView2<const real> msfux, msfuy, msfty;
  View1<const real> u_base;
  View3<real> defor13;
  real rdx;
  int nx, nz;
  int periodic_x;  // as KDeform12
  bool mix_full_fields;

  CPPWRF_HD void operator()(int i, int j) const {
    const real mm = msfux(i, j) * msfuy(i, j);
    int im1 = (i == 0) ? (periodic_x ? (periodic_x == 2 ? -1 : nx - 1) : 0) : i - 1;
    int i0  = (i == nx) ? (periodic_x ? (periodic_x == 2 ? nx : 0) : nx - 1) : i;

    real hat_wm[128], hat_wp[128], hatavg[128];
    for (int k = 0; k <= nz; ++k) {
      hat_wm[k] = w(im1, j, k) / msfty(im1, j);
      hat_wp[k] = w(i0, j, k) / msfty(i0, j);
    }
    for (int k = 0; k < nz; ++k) {
      hatavg[k] = real(0.25) * (hat_wp[k] + hat_wp[k + 1] + hat_wm[k] + hat_wm[k + 1]);
    }

    defor13(i, j, 0) = real(0);
    for (int k = 1; k < nz; ++k) {
      const real rdz_sum = rdz(i0, j, k) + rdz(im1, j, k);
      real tmp1_w = (hatavg[k] - hatavg[k - 1]) * zx(i, j, k) * real(0.5) * rdz_sum;
      real dwdx = mm * (rdx * (hat_wp[k] - hat_wm[k]) - tmp1_w);
      // WRF: (u - u_base(k) - u(k-1) + u_base(k-1)) * 0.5 * (rdz + rdz)
      real dudz = mix_full_fields ? (u(i, j, k) - u(i, j, k - 1)) * real(0.5) * rdz_sum
                                   : (u(i, j, k) - u_base(k) - u(i, j, k - 1) + u_base(k - 1)) * real(0.5) * rdz_sum;
      defor13(i, j, k) = dwdx + dudz;
    }
    defor13(i, j, nz) = real(0);
  }
};

struct KDeform23 {
  View3<const real> v, w, zy, rdz;
  BView2<const real> msfvx, msfvy, msftx;
  View1<const real> v_base;
  View3<real> defor23;
  real rdy;
  int ny, nz;
  int periodic_y;  // as KDeform12
  bool mix_full_fields;

  CPPWRF_HD void operator()(int i, int j) const {
    const real mm = msfvx(i, j) * msfvy(i, j);
    int jm1 = (j == 0) ? (periodic_y ? (periodic_y == 2 ? -1 : ny - 1) : 0) : j - 1;
    int j0  = (j == ny) ? (periodic_y ? (periodic_y == 2 ? ny : 0) : ny - 1) : j;

    real hat_wm[128], hat_wp[128], hatavg[128];
    for (int k = 0; k <= nz; ++k) {
      hat_wm[k] = w(i, jm1, k) / msftx(i, jm1);
      hat_wp[k] = w(i, j0, k) / msftx(i, j0);
    }
    for (int k = 0; k < nz; ++k) {
      hatavg[k] = real(0.25) * (hat_wp[k] + hat_wp[k + 1] + hat_wm[k] + hat_wm[k + 1]);
    }

    defor23(i, j, 0) = real(0);
    for (int k = 1; k < nz; ++k) {
      const real rdz_sum = rdz(i, j0, k) + rdz(i, jm1, k);
      real tmp1_w = (hatavg[k] - hatavg[k - 1]) * zy(i, j, k) * real(0.5) * rdz_sum;
      real dwdy = mm * (rdy * (hat_wp[k] - hat_wm[k]) - tmp1_w);
      // WRF: (u - u_base(k) - u(k-1) + u_base(k-1)) * 0.5 * (rdz + rdz)
      real dvdz = mix_full_fields ? (v(i, j, k) - v(i, j, k - 1)) * real(0.5) * rdz_sum
                                   : (v(i, j, k) - v_base(k) - v(i, j, k - 1) + v_base(k - 1)) * real(0.5) * rdz_sum;
      defor23(i, j, k) = dwdy + dvdz;
    }
    defor23(i, j, nz) = real(0);
  }
};

inline void cal_deform_and_div(const DiffusionParams& p,
                               View3<const real> u,
                               View3<const real> v,
                               View3<const real> w,
                               View1<const real> u_base,
                               View1<const real> v_base,
                               View3<const real> zx,
                               View3<const real> zy,
                               View3<const real> rdz,
                               View3<const real> rdzw,
                               BView2<const real> msftx,
                               BView2<const real> msfty,
                               BView2<const real> msfux,
                               BView2<const real> msfuy,
                               BView2<const real> msfvx,
                               BView2<const real> msfvy,
                               View1<const real> fnm,
                               View1<const real> fnp,
                               View1<const real> dn,
                               View1<const real> dnw,
                               real cf1, real cf2, real cf3,
                               real rdx, real rdy,
                               View3<real> defor11,
                               View3<real> defor22,
                               View3<real> defor33,
                               View3<real> defor12,
                               View3<real> defor13,
                               View3<real> defor23,
                               View3<real> div,
                               int nx, int ny, int nz) {
  // 1. Diagonal deformations and 3D divergence at mass points (0..nx-1, 0..ny-1)
  column_for(Range2D{0, nx, 0, ny},
             KDeformDiagAndDiv{u, v, w, zx, zy, rdzw, msftx, msfty, msfuy, msfvx,
                               fnm, fnp, dn, dnw, cf1, cf2, cf3, defor11, defor22, defor33, div,
                               rdx, rdy, nz});

  // WRF cal_deform_and_div: the outermost faces of a specified / open / nested side are not computed
  // but copied from the next ones (in WRF's order: start sides before end sides)
  const bool bxs = !p.periodic_x && (p.specified || p.open_xs || p.nested);
  const bool bxe = !p.periodic_x && (p.specified || p.open_xe || p.nested);
  const bool bys = !p.periodic_y && (p.specified || p.open_ys || p.nested);
  const bool bye = !p.periodic_y && (p.specified || p.open_ye || p.nested);

  // 2. defor12 at vorticity points (staggered in x and y)
  int i12_s = bxs ? 1 : 0;
  int i12_e = bxe ? nx : nx + 1;
  int j12_s = bys ? 1 : 0;
  // 2-D (p.two_d): row 1 is row 0, the v rows are row 0 once (nyv)
  const int nyv = p.two_d ? ny : ny + 1;
  int j12_e = bye ? ny : nyv;

  column_for(Range2D{i12_s, i12_e, j12_s, j12_e},
             KDeform12{u, v, zx, zy, rdzw, msfux, msfvy,
                       fnm, fnp, dn, dnw, cf1, cf2, cf3, defor12,
                       rdx, rdy, nx, ny, nz, p.wrap_x(), p.wrap_y()});

  // The copies of an edge row or column below: launches over the edge's positions, on the workers at that edge for
  // the positions they own (tile::edge_rows / edge_cols); a periodic copy from the other side of the domain comes
  // from the worker that owns it (tile::wrap_line) when there are several patches along the direction.
  if (p.periodic_x) {
    if (!tile::wrap_line(defor12.p, 0, nx, 0, 0, nyv))
      column_for_whole(tile::edge_rows(tile::Edge::East, 0, nyv), [=] CPPWRF_HD (int, int j) {
        for (int k = 0; k < nz; ++k) defor12(nx, j, k) = defor12(0, j, k);
      });
  } else if (bxs) {
    column_for_whole(tile::edge_rows(tile::Edge::West, 0, nyv), [=] CPPWRF_HD (int, int j) {
      for (int k = 0; k < nz; ++k) defor12(0, j, k) = defor12(1, j, k);
    });
  }

  if (p.periodic_y) {
    if (!tile::wrap_line(defor12.p, 1, ny, 0, 0, nx + 1))
      column_for_whole(tile::edge_cols(tile::Edge::North, 0, nx + 1), [=] CPPWRF_HD (int i, int) {
        for (int k = 0; k < nz; ++k) defor12(i, ny, k) = defor12(i, 0, k);
      });
  } else if (bys) {
    column_for_whole(tile::edge_cols(tile::Edge::South, 0, nx + 1), [=] CPPWRF_HD (int i, int) {
      for (int k = 0; k < nz; ++k) defor12(i, 0, k) = defor12(i, 1, k);
    });
  }

  if (bxe) {
    column_for_whole(tile::edge_rows(tile::Edge::East, 0, nyv), [=] CPPWRF_HD (int, int j) {
      for (int k = 0; k < nz; ++k) defor12(nx, j, k) = defor12(nx - 1, j, k);
    });
  }

  if (bye) {
    column_for_whole(tile::edge_cols(tile::Edge::North, 0, nx + 1), [=] CPPWRF_HD (int i, int) {
      for (int k = 0; k < nz; ++k) defor12(i, ny, k) = defor12(i, ny - 1, k);
    });
  }

  // 3. defor13 at u-w points (staggered in x and z): WRF's dw/dx loop i = its..MIN(ite, ide-1) (to ide when
  // periodic_x), j = jts..MIN(jte, jde-1)
  const int i13_s = bxs ? 1 : 0;
  const int i13_e = p.periodic_x ? nx + 1 : nx;
  const int j13_s = bys ? 1 : 0;
  const int j13_e = ny;

  column_for(Range2D{i13_s, i13_e, j13_s, j13_e},
             KDeform13{u, w, zx, rdz, msfux, msfuy, msfty, u_base, defor13, rdx, nx, nz, p.wrap_x(), p.mix_full_fields});

  if (p.periodic_x && !tile::wrap_line(defor13.p, 0, nx, 0, 0, ny))
    column_for_whole(tile::edge_rows(tile::Edge::East, 0, ny), [=] CPPWRF_HD (int, int j) {
      for (int k = 0; k <= nz; ++k) defor13(nx, j, k) = defor13(0, j, k);
    });

  // 4. defor23 at v-w points (staggered in y and z): WRF's dw/dy loop i = its..MIN(ite, ide-1),
  // j = jts..MIN(jte, jde-1) (to jde when periodic_y)
  const int i23_s = bxs ? 1 : 0;
  const int i23_e = nx;
  const int j23_s = bys ? 1 : 0;
  const int j23_e = p.periodic_y ? nyv : ny;

  column_for(Range2D{i23_s, i23_e, j23_s, j23_e},
             KDeform23{v, w, zy, rdz, msfvx, msfvy, msftx, v_base, defor23, rdy, ny, nz, p.wrap_y(), p.mix_full_fields});

  if (p.periodic_y && !tile::wrap_line(defor23.p, 1, ny, 0, 0, nx))
    column_for_whole(tile::edge_cols(tile::Edge::North, 0, nx), [=] CPPWRF_HD (int i, int) {
      for (int k = 0; k <= nz; ++k) defor23(i, ny, k) = defor23(i, 0, k);
    });

  // WRF's boundary update of defor13 and defor23 (with the dw/dy loop limits): the start faces of an
  // open / specified / nested side and the end faces of every non-periodic side (symmetric too) are copied
  // from the next ones, in the order xs, ys, xe, ye
  const bool exe = !p.periodic_x, eye = !p.periodic_y;
  if (bxs)
    column_for_whole(tile::edge_rows(tile::Edge::West, 0, nyv), [=] CPPWRF_HD (int, int j) {
      for (int k = 0; k <= nz; ++k) {
        defor13(0, j, k) = defor13(1, j, k);
        defor23(0, j, k) = defor23(1, j, k);
      }
    });
  if (bys)
    column_for_whole(tile::edge_cols(tile::Edge::South, 0, nx + 1), [=] CPPWRF_HD (int i, int) {
      for (int k = 0; k <= nz; ++k) {
        defor13(i, 0, k) = defor13(i, 1, k);
        defor23(i, 0, k) = defor23(i, 1, k);
      }
    });
  if (exe)
    column_for_whole(tile::edge_rows(tile::Edge::East, 0, nyv), [=] CPPWRF_HD (int, int j) {
      for (int k = 0; k <= nz; ++k) {
        defor13(nx, j, k) = defor13(nx - 1, j, k);
        defor23(nx, j, k) = defor23(nx - 1, j, k);
      }
    });
  if (eye)
    column_for_whole(tile::edge_cols(tile::Edge::North, 0, nx + 1), [=] CPPWRF_HD (int i, int) {
      for (int k = 0; k <= nz; ++k) {
        defor13(i, ny, k) = defor13(i, ny - 1, k);
        defor23(i, ny, k) = defor23(i, ny - 1, k);
      }
    });
  // tiles: the neighbours' deformations and divergence (WRF's HALO_EM_TKE_D before the eddy viscosities)
  tile::exchange_ptrs({defor11.p, defor22.p, defor33.p, defor12.p, defor13.p, defor23.p, div.p});
}

}  // namespace cppwrf::dyn::diffusion
