// SPDX-License-Identifier: GPL-3.0-or-later
#ifdef CPPWRF_HAVE_NETCDF
#include "cases/wrf_history.hpp"
#include "core/tiles.hpp"
#include "core/strings.hpp"

#include <netcdf.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <set>
#include <stdexcept>
#include <type_traits>

#include "core/constants.hpp"
#include "core/libm.hpp"
#include "dyn/physics_coupling.hpp"
#include "dyn/rk3.hpp"
#include "phys/driver/suite.hpp"
#include "phys/driver/topo.hpp"
#include "wrf_io/global_atts.hpp"
#include "wrf_io/nc_deflate.hpp"
#include "wrf_io/namelist.hpp"
#include "wrf_io/stream_file.hpp"
#include "wrf_io/wrf_schema.hpp"
#include "core/data_dir.hpp"
#include "io/option_tiers.hpp"
#include "nest/nest_move.hpp"


namespace cppwrf::cases {

namespace {

// a device-to-host copy of an output field, timed for CPPWRF_IO_TIMING
// A decomposed run (inside a tile::Service scope, on the writer): the whole field from the workers. Returns the
// layout of h (the field's own without a decomposition).
template <class F, class V>
Layout download_timed(const F& f, V& h) {
  const auto t0 = std::chrono::steady_clock::now();
  Layout L = f.layout();
  if (tile::tiled() && L.si != 0) {
    std::vector<char> b;
    tile::download(f.base(), b, L);
    using T = typename V::value_type;
    h.assign(reinterpret_cast<const T*>(b.data()), reinterpret_cast<const T*>(b.data()) + b.size() / sizeof(T));
  } else {
    f.download(h);
  }
  wrf_io::deflate::add_download(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  return L;
}

std::string str(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.17g", v);
  return b;
}

// field (i, j, k) -> NetCDF order (k, j, i) for dims {nk, nj, ni} / {nj, ni} / {nk}
template <class F>
bool copy_field(const F& f, const std::vector<std::size_t>& dims, std::vector<double>& out) {
  const Layout& L = f.layout();
  std::size_t nk = 1, nj = 1, ni = 1;
  if (dims.size() == 3) { nk = dims[0]; nj = dims[1]; ni = dims[2]; }
  else if (dims.size() == 2) { nj = dims[0]; ni = dims[1]; }
  else return false;
  // a mass-level field written on WRF's kms:kme levels (MYJ TKE_PBL, EL_PBL, EXCH_H, ...): the level above
  // kte stays 0 in WRF
  const bool pad = dims.size() == 3 && L.nz > 1 && int(nk) == L.nz + 1;
  // defor12/13/23: WRF's arrays are mass-sized, ours carry the extra staggered row (same indices)
  const bool sub = f.name() == "defor12" || f.name() == "defor13" || f.name() == "defor23";
  if (sub ? (int(ni) > L.nx || int(nj) > L.ny || int(nk) != L.nz)
          : (int(ni) != L.nx || int(nj) != L.ny || (int(nk) != std::max(1, L.nz) && !pad)))
    return false;
  static thread_local std::vector<real> h;  // kept between fields: no new pages for every copy
  const Layout W = download_timed(f, h);
  out.assign(nk * nj * ni, 0.0);
  for (std::size_t k = 0; k < (pad ? nk - 1 : nk); ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i)
        out[(k * nj + j) * ni + i] = double(h[W.index(int(i), int(j), int(k))]);
  return true;
}

// NetCDF order (k, j, i) -> field (i, j, k), the inverse of copy_field
template <class F>
bool store_field(F& f, const std::vector<std::size_t>& dims, const std::vector<double>& in) {
  const Layout& L = f.layout();
  std::size_t nk = 1, nj = 1, ni = 1;
  if (dims.size() == 3) { nk = dims[0]; nj = dims[1]; ni = dims[2]; }
  else if (dims.size() == 2) { nj = dims[0]; ni = dims[1]; }
  else return false;
  const bool pad = dims.size() == 3 && L.nz > 1 && int(nk) == L.nz + 1;
  if (int(ni) != L.nx || int(nj) != L.ny || (int(nk) != std::max(1, L.nz) && !pad)) return false;
  std::vector<real> h;
  const Layout W = download_timed(f, h);
  for (std::size_t k = 0; k < (pad ? nk - 1 : nk); ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i) h[W.index(int(i), int(j), int(k))] = real(in[(k * nj + j) * ni + i]);
  if (tile::tiled()) tile::upload(f, h, W);  // the points to the workers that hold them (the halos stay)
  else copy_to_dev(f.data() - L.offset, h.data(), L.total * sizeof(real));
  return true;
}

// base-state field (horizontally uniform storage broadcast), dims as copy_field
template <class F>
bool copy_base(const F& f, const std::vector<std::size_t>& dims, int nx, int ny, int nzl, std::vector<double>& out) {
  const Layout& L = f.layout();
  std::size_t nk = 1, nj = 1, ni = 1;
  if (dims.size() == 3) { nk = dims[0]; nj = dims[1]; ni = dims[2]; }
  else if (dims.size() == 2) { nj = dims[0]; ni = dims[1]; }
  else return false;
  if (int(ni) != nx || int(nj) != ny || int(nk) != nzl) return false;
  static thread_local std::vector<real> h;  // kept between fields: no new pages for every copy
  const Layout W = download_timed(f, h);
  const bool u = f.uniform();
  out.resize(nk * nj * ni);
  for (std::size_t k = 0; k < nk; ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i)
        out[(k * nj + j) * ni + i] = double(h[W.index(u ? 0 : int(i), u ? 0 : int(j), int(k))]);
  return true;
}

}  // namespace

WrfHistory::WrfHistory(const io::Config& cfg, const Model& m, std::string out_dir, std::string domain_tag,
                       std::string start_date, std::vector<const Field2*> fields2, std::vector<const Field3*> fields3)
    : m_(m), out_dir_(std::move(out_dir)), domain_tag_(std::move(domain_tag)), start_date_(std::move(start_date)),
      f2_(std::move(fields2)), f3_(std::move(fields3)) {
  // options below the verified tier (run with cppwrf.allow_unverified): CPPWRF_UNVERIFIED_OPTIONS of every file
  unverified_ = io::tier_attribute(io::config_tier_hits(cfg));
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  const std::string real_dir = cfg.get_string("real.dir", "");
  std::string nl_path = cfg.get_string("output.wrf_namelist", real_dir.empty() ? "" : real_dir + "/namelist.input");
  nl_ = std::make_unique<wrf_io::Namelist>(!nl_path.empty() && std::filesystem::exists(nl_path)
                                               ? wrf_io::Namelist::read(nl_path)
                                               : wrf_io::Namelist::parse(""));
  schema_ = std::make_unique<wrf_io::WrfSchema>(wrf_io::WrfSchema::load(
      cfg.get_string("output.wrf_schema", data_dir() + "/wrf_schema/wrf-4.8.0.tsv")));
  // the nest feedback (u= fields) does not depend on the I/O streams: the Registry masks before iofields_filename
  fb_schema_ = std::make_unique<wrf_io::WrfSchema>(*schema_);
  const int dom = domain_tag_.size() == 3 ? std::atoi(domain_tag_.c_str() + 1) : 1;
  wc_ = std::make_unique<wrf_io::WrfConfig>(*nl_, schema_->defaults(), dom, &schema_->entries());
  // the model's options (INI configuration) where namelist.input does not set them
  struct ModelOpts {
    wrf_io::WrfConfig& c;
    const wrf_io::Namelist& nl;
    const std::map<std::string, std::pair<std::string, std::string>>& def;
    int dom;
    const std::map<std::string, std::string>& entries;
    void set(const std::string& k, const std::string& v) {  // unless the namelist has an entry for this domain
      auto it = def.find(k);
      if (it == def.end()) return c.set(k, v);
      auto e = entries.find(k);
      const std::vector<std::string> n = nl.values(it->second.first, k);
      const std::size_t at = e != entries.end() && e->second == "max_domains" ? std::size_t(dom - 1) : 0;
      if (at >= n.size() || n[at].empty()) c.set(k, v);
    }
  } c{*wc_, *nl_, schema_->defaults(), dom, schema_->entries()};
  const Grid& g = m_.g;
  if (real_dir.empty() && g.two_d()) jrep_ = 2;
  c.set("e_we", std::to_string(g.nx + 1)); c.set("e_sn", std::to_string(g.ny * jrep_ + 1));
  c.set("e_vert", std::to_string(g.nz + 1));
  if (dom > 1) {  // check_nml_consistency overwrites a nest's namelist dx / dy with dx(1) / dy(1) over the parent
                  // grid ratios (module_check_a_mundo.F:263-278), the model's spacing (nest_driver.cpp)
    wc_->set("dx", str(g.dx)); wc_->set("dy", str(g.dy));
  } else {
    c.set("dx", str(g.dx)); c.set("dy", str(g.dy));
  }
  c.set("diff_opt", std::to_string(m_.diff_opt)); c.set("km_opt", std::to_string(m_.km_opt));
  c.set("hybrid_opt", std::to_string(m_.hybrid_opt));
  c.set("damp_opt", std::to_string(m_.ap.damp_opt)); c.set("dampcoef", str(double(m_.ap.dampcoef)));
  c.set("zdamp", str(double(m_.ap.zdamp))); c.set("hypsometric_opt", std::to_string(m_.ap.hypsometric_opt));
  c.set("khdif", str(double(m_.lp.khdif))); c.set("kvdif", str(double(m_.lp.kvdif)));
  c.set("w_damping", std::to_string(m_.lp.w_damping));
  c.set("use_theta_m", m_.st->P_QV >= 0 ? "1" : "0");
  c.set("mp_physics", std::to_string(m_.rk && m_.rk->physics() ? m_.rk->physics()->params().mp_physics : 0));
  c.set("do_radar_ref", std::to_string(cfg.get_int("phys.do_radar_ref", 0)));  // REFL_10CM, REFD_MAX
  // interval_seconds without a namelist entry: the configuration's, else the wrfbdy interval (as the model has it;
  // WE_JUST_D01_LBC, DTBC, the boundary alarm), not the Registry default 10800
  if (cfg.has("time.interval_seconds"))
    c.set("interval_seconds", std::to_string(cfg.get_int("time.interval_seconds", 0)));
  else if (m_.bdy_interval_s > 0)
    c.set("interval_seconds", std::to_string(std::lround(m_.bdy_interval_s)));
  // check_a_mundo: num_soil_layers = 5 without a land surface model, whatever the namelist says (the history
  // soil fields are then 5 layers of zeros); Noah / Noah-MP set it below
  if (!m_.suite) wc_->set("num_soil_layers", "5");
  if (m_.suite) {
    const auto& o = m_.suite->options();
    c.set("sf_sfclay_physics", std::to_string(o.sf_sfclay_physics));
    c.set("sf_surface_physics", std::to_string(o.sf_surface_physics));
    c.set("bl_pbl_physics", std::to_string(o.bl_pbl_physics));
    c.set("mfshconv", std::to_string(o.mfshconv));  // the global attribute MFSHCONV
    c.set("cu_physics", std::to_string(o.cu_physics));
    c.set("ra_lw_physics", std::to_string(o.rad.ra_lw_physics));
    c.set("ra_sw_physics", std::to_string(o.rad.ra_sw_physics));
    c.set("sst_skin", std::to_string(o.sst_skin));  // lagday: the levels of wrfrst's TLAG
    c.set("tmn_update", std::to_string(o.tmn_update));
    c.set("lagday", std::to_string(o.lagday));
    c.set("num_soil_layers", std::to_string(o.num_soil_layers));
    c.set("sf_urban_physics", std::to_string(o.sf_urban_physics));  // the UCM fields (feedback), SF_URBAN_PHYSICS
    c.set("use_wudapt_lcz", std::to_string(o.use_wudapt_lcz));
    c.set("sf_lake_physics", std::to_string(o.sf_lake_physics));  // package simple_lake, SF_LAKE_PHYSICS
    c.set("use_lakedepth", std::to_string(o.use_lakedepth));
    c.set("lakedepth_default", str(o.lakedepth_default)); c.set("lake_min_elev", str(o.lake_min_elev));
    c.set("ishallow", std::to_string(o.ishallow)); c.set("isfflx", std::to_string(o.isfflx));
    c.set("convtrans_avglen_m", str(o.convtrans_avglen_m));
    c.set("isftcflx", std::to_string(o.isftcflx)); c.set("iz0tlnd", std::to_string(o.iz0tlnd));
    c.set("ysu_topdown_pblmix", std::to_string(o.ysu_topdown_pblmix));
    if (o.rad.icloud_cu != 0) c.set("cu_rad_feedback", ".true.");  // ICLOUD_CU (derive_config)
    c.set("kim_tofd", o.kim_tofd ? ".true." : ".false.");
    c.set("bucket_mm", str(o.bucket_mm)); c.set("bucket_j", str(o.bucket_j));
    c.set("prec_acc_dt", str(o.prec_acc_dt));
    c.set("output_diagnostics", std::to_string(o.output_diagnostics));
    c.set("nwp_diagnostics", std::to_string(o.nwp_diagnostics));  // package nwp_output (schema: do_radar_ref too)
    c.set("obs_nudge_opt", std::to_string(o.obs.obs_nudge_opt));  // OBS_NUDGE_OPT and the OBS_* attributes
    if (o.obs.obs_nudge_opt == 1) {
      c.set("fdda_end", str(o.obs.fdda_end));
      c.set("obs_nudge_wind", std::to_string(o.obs.nudge_wind)); c.set("obs_coef_wind", str(o.obs.coef_wind));
      c.set("obs_nudge_temp", std::to_string(o.obs.nudge_temp)); c.set("obs_coef_temp", str(o.obs.coef_temp));
      c.set("obs_nudge_mois", std::to_string(o.obs.nudge_mois)); c.set("obs_coef_mois", str(o.obs.coef_mois));
      c.set("obs_nudge_pstr", std::to_string(o.obs.nudge_pstr)); c.set("obs_coef_pstr", str(o.obs.coef_pstr));
      if (dom == 1) c.set("obs_ionf", std::to_string(o.obs.ionf));  // output_wrf.F writes domain 1's
      c.set("obs_idynin", std::to_string(o.obs.idynin)); c.set("obs_dtramp", str(o.obs.dtramp));
    }
    if (o.sf_surface_physics == 4) {
      c.set("dveg", std::to_string(o.noahmp.dveg));
      c.set("opt_crs", std::to_string(o.noahmp.opt_crs));
      c.set("opt_btr", std::to_string(o.noahmp.opt_btr));
      c.set("opt_runsub", std::to_string(o.noahmp.opt_runsub));
      c.set("opt_runsrf", std::to_string(o.noahmp.opt_runsrf));
      c.set("opt_sfc", std::to_string(o.noahmp.opt_sfc));
      c.set("opt_frz", std::to_string(o.noahmp.opt_frz));
      c.set("opt_inf", std::to_string(o.noahmp.opt_inf));
      c.set("opt_rad", std::to_string(o.noahmp.opt_rad));
      c.set("opt_alb", std::to_string(o.noahmp.opt_alb));
      c.set("opt_snf", std::to_string(o.noahmp.opt_snf));
      c.set("opt_tbot", std::to_string(o.noahmp.opt_tbot));
      c.set("opt_stc", std::to_string(o.noahmp.opt_stc));
      c.set("opt_gla", std::to_string(o.noahmp.opt_gla));
      c.set("opt_rsf", std::to_string(o.noahmp.opt_rsf));
      c.set("opt_soil", std::to_string(o.noahmp.opt_soil));
      c.set("opt_pedo", std::to_string(o.noahmp.opt_pedo));
      c.set("opt_crop", std::to_string(o.noahmp.opt_crop));
      c.set("opt_irr", std::to_string(o.noahmp.opt_irr));
      c.set("opt_irrm", std::to_string(o.noahmp.opt_irrm));
      c.set("opt_compact", std::to_string(o.noahmp.opt_compact));
      c.set("opt_tksno", std::to_string(o.noahmp.opt_tksno));
      c.set("opt_scf", std::to_string(o.noahmp.opt_scf));
      c.set("opt_wetland", std::to_string(o.noahmp.opt_wetland));
      c.set("opt_infdv", std::to_string(o.noahmp.opt_infdv));
      c.set("opt_tdrn", std::to_string(o.noahmp.opt_tdrn));
    }
  } else {
    for (const char* p : {"sf_sfclay_physics", "sf_surface_physics", "bl_pbl_physics", "cu_physics", "ra_lw_physics",
                          "ra_sw_physics"})
      c.set(p, "0");
  }
  wrf_io::derive_config(*wc_, std::max(1, wc_->integer("max_dom")), false);
  // iofields_filename (input_wrf / output_wrf: modify_io_masks) for the variables in use in this run; the model
  // reads wrfinput (i:0), wrflowinp (i:4) and wrffdda (i:10, auxinput10: bit 35) whole
  wrf_io::apply_iofields_option(*schema_, *wc_, std::filesystem::path(nl_path).parent_path().string(), {25, 29, 35});
  frames_per_outfile_ = std::max(1, wc_->integer("frames_per_outfile"));
  if (cfg.get_int("phys.sst_update", 0) == 1)
    auxinput4_interval_s_ = cfg.get_double("phys.auxinput4_interval", 0.0) * 60.0;
  hist_outname_ = wc_->get("history_outname");  // the file names of open_hist_w / med_restart_out
  rst_outname_ = wc_->get("rst_outname");
  plz_.p_lev_diags = int(cfg.get_int("diags.p_lev_diags", 0));
  plz_.z_lev_diags = int(cfg.get_int("diags.z_lev_diags", 0));
  if (plz_.p_lev_diags == 1) {
    plz_.press_levels = cfg.get_double_list("diags.press_levels");
    plz_.use_tot_or_hyd_p = int(cfg.get_int("diags.use_tot_or_hyd_p", 2));
    plz_.extrap_below_grnd = int(cfg.get_int("diags.extrap_below_grnd", 1));
    plz_.p_lev_missing = cfg.get_double("diags.p_lev_missing", -999.);
  }
  if (plz_.z_lev_diags == 1) {
    plz_.z_levels = cfg.get_double_list("diags.z_levels");
    plz_.z_lev_missing = cfg.get_double("diags.z_lev_missing", -999.);
  }
  // the stream's variables (P_PL ... and their level dimension) are the namelist's: the two must agree
  if (plz_.p_lev_diags != wc_->integer("p_lev_diags") ||
      (plz_.p_lev_diags == 1 && int(plz_.press_levels.size()) != wc_->integer("num_press_levels")))
    throw std::runtime_error("diags.p_lev_diags / press_levels differ from the namelist's p_lev_diags / num_press_levels");
  if (plz_.z_lev_diags != wc_->integer("z_lev_diags") ||
      (plz_.z_lev_diags == 1 && int(plz_.z_levels.size()) != wc_->integer("num_z_levels")))
    throw std::runtime_error("diags.z_lev_diags / z_levels differ from the namelist's z_lev_diags / num_z_levels");
  if (!real_dir.empty()) {
    wrfinput_ = real_dir + "/" + cfg.get_string("real.wrfinput", "wrfinput_" + domain_tag_);
    if (domain_tag_ != "d01") wrfinput_ = real_dir + "/wrfinput_" + domain_tag_;
    if (!std::filesystem::exists(wrfinput_)) wrfinput_.clear();
  }
  if (!wrfinput_.empty() && nc_open(wrfinput_.c_str(), NC_NOWRITE, &wrfinput_id_) != NC_NOERR) wrfinput_id_ = -1;
  if (wrfinput_id_ >= 0) {  // MAPFAC_M/U/V are the x components of the projection (the model keeps those)
    auto same = [&](const char* a, const char* bname, std::size_t n) {
      std::vector<double> x, y;
      return from_wrfinput(a, n, x) && from_wrfinput(bname, n, y) && x == y;
    };
    same_m_ = same("MAPFAC_M", "MAPFAC_MX", std::size_t(g.nx) * g.ny);
    same_u_ = same("MAPFAC_U", "MAPFAC_UX", std::size_t(g.nx + 1) * g.ny);
    same_v_ = same("MAPFAC_V", "MAPFAC_VX", std::size_t(g.nx) * (g.ny + 1));
  }
  if (wrfinput_id_ >= 0) {  // phy_init: landuse_init (all fields without column physics), UST
    const std::size_t n2 = std::size_t(g.nx) * g.ny;
    std::vector<double> lu, xice, snowc;
    if (from_wrfinput("LU_INDEX", n2, lu) && from_wrfinput("SEAICE", n2, xice)) {
      if (!from_wrfinput("SNOWC", n2, snowc)) snowc.assign(n2, 0.0);
      auto att_i = [&](const char* a, int d) { int v = d; nc_get_att_int(wrfinput_id_, NC_GLOBAL, a, &v); return v; };
      double cen_lat = 0;
      nc_get_att_double(wrfinput_id_, NC_GLOBAL, "CEN_LAT", &cen_lat);
      std::string mminlu;
      std::size_t len = 0;
      if (nc_inq_attlen(wrfinput_id_, NC_GLOBAL, "MMINLU", &len) == NC_NOERR) {
        mminlu.assign(len, ' ');
        nc_get_att_text(wrfinput_id_, NC_GLOBAL, "MMINLU", mminlu.data());
        while (!mminlu.empty() && (mminlu.back() == ' ' || mminlu.back() == '\0')) mminlu.pop_back();
      }
      const std::string tables = cfg.get_string("phys.table_dir", real_dir);
      if (std::filesystem::exists(tables + "/LANDUSE.TBL")) {
        lu_.tables = tables;
        lu_.mminlu = mminlu;
        lu_.julday = att_i("JULDAY", 0);
        lu_.cen_lat = cen_lat;
        lu_.iswater = att_i("ISWATER", 17);
        lu_.isice = att_i("ISICE", 15);
        lu_.fractional_seaice = int(cfg.get_int("phys.fractional_seaice", 0));
        lu_.usemonalb = cfg.get_bool("phys.usemonalb", false);
        std::vector<double> albbck_in, snoalb_in;
        if (lu_.usemonalb && !(from_wrfinput("ALBBCK", n2, albbck_in) && from_wrfinput("SNOALB", n2, snoalb_in)))
          throw std::runtime_error("usemonalb: " + wrfinput_ + " lacks ALBBCK or SNOALB");
        landuse_phy_init(lu, xice, snowc, albbck_in, snoalb_in);
      }
      if (!m_.suite) phy_init_["UST"] = std::vector<double>(n2, double(real(0.0001)));
    }
  }
  if (wrfinput_id_ < 0 && !m_.suite) {  // ideal: phy_init's landuse_init for MMINLU '    ', land (XLAND = 1)
    const std::size_t n2 = std::size_t(g.nx) * g.ny;
    auto c = [&](double v) { return std::vector<double>(n2, double(real(v))); };
    phy_init_["XLAND"] = c(1.0); phy_init_["ALBBCK"] = c(0.2); phy_init_["ALBEDO"] = c(0.2);
    phy_init_["EMBCK"] = c(0.85); phy_init_["EMISS"] = c(0.85); phy_init_["THC"] = c(0.04);
    phy_init_["ZNT"] = c(0.1); phy_init_["Z0"] = c(0.1); phy_init_["MAVAIL"] = c(0.3); phy_init_["UST"] = c(0.0001);
    for (const char* f : {"TSK", "TMN"}) {
      auto it = m_.init_out.find(f);
      if (it != m_.init_out.end()) phy_init_[f] = it->second;
    }
  }
  if (!m_.suite) {  // start_em: ctopo = ctopo2 = 1 (topo_wind = 0)
    phy_init_["CTOPO"] = std::vector<double>(std::size_t(g.nx) * g.ny, 1.0);
    phy_init_["CTOPO2"] = phy_init_["CTOPO"];
  }
  start_em_slopes();
  // integer state of the restart file: physics call intervals (radt = bldt = cudt = 0 -> every step),
  // adaptive time step (off), the serial patch size
  // max(nint(X*60./DT), 1) in WRF's REAL (ra_init, bl_init, cu_init, fg_init; float in a real*4 build)
  auto step_of = [&](double m) { return double(std::max(1L, std::lround(real(m) * real(60.) / real(g.dt)))); };
  auto stepn = [&](const char* opt) { return step_of(wc_->num(opt)); };
  // the configuration's radt / bldt / cudt / fgdt where it has them (a resumed run with another radt: ra_init's STEPRA
  // of that one; a run without column physics: bl_init's and cu_init's of the configured bldt / cudt), else the
  // namelist's
  auto stepc = [&](const char* key, const char* opt) {
    if (!cfg.has(key)) return stepn(opt);
    return step_of(cfg.get_double(key, 0.0));
  };
  phy_init_["STEPRA"] = {stepc("phys.radt", "radt")};
  phy_init_["STEPBL"] = {m_.suite ? double(m_.suite->stepbl) : stepc("phys.bldt", "bldt")};
  phy_init_["STEPCU"] = {m_.suite ? double(m_.suite->stepcu) : stepc("phys.cudt", "cudt")};
  // fg_init (phy_init, every run): STEPFG = max(nint(FGDT*60./DT), 1)
  phy_init_["STEPFG"] = {m_.suite && m_.suite->options().fdda.grid_fdda >= 1 ? double(m_.suite->stepfg)
                                                                              : stepc("fdda.fgdt", "fgdt")};
  phy_init_["LAST_STEP_UPDATED"] = {-1.0};
  phy_init_["MIN_PTCHSZ"] = {double(std::min(g.nx, g.ny * jrep_) + 1)};  // x-z runs: WRF's e_sn = 3
  {  // lbc_fcx_gcx (spec_exp = 0): only specified and nested domains; ideal domains keep the input's zeros
    const int w = std::max(1, wc_->integer("spec_bdy_width")), sz = wc_->integer("spec_zone"),
              rz = wc_->integer("relax_zone");
    std::vector<double> fcx(std::size_t(w), 0.0), gcx(std::size_t(w), 0.0);
    for (int loop = sz + 1; g.bc_x == BC::Specified && loop <= sz + rz - 1 && loop <= w; ++loop) {  // module_bc_em's order
      fcx[std::size_t(loop - 1)] = double(real(0.1) / real(g.dt) * real(sz + rz - loop) / real(rz - 1));
      gcx[std::size_t(loop - 1)] = double(real(1.0) / real(g.dt) / real(50.) * real(sz + rz - loop) / real(rz - 1));
    }
    phy_init_["FCX"] = fcx;
    phy_init_["GCX"] = gcx;
  }
}

void WrfHistory::start_em_slopes() {  // start_em: slope-radiation arrays and the topography laplacian
  const Grid& g = m_.g;
  const dyn::BaseState& b = *m_.base;
  const int nx = g.nx, ny = g.ny;
  std::vector<double> ht, mx, my, sa, ca;
  if (!copy_base(b.ht, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, ht)) return;
  const bool mapped = b.mapped;
  if (mapped) {
    copy_base(b.msftx, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, mx);
    copy_base(b.msfty, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, my);
    copy_base(b.sina, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, sa);
    copy_base(b.cosa, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, ca);
  }
  const bool px = wc_->logical("periodic_x"), py = wc_->logical("periodic_y");
  phys::driver::topo::Slopes t = phys::driver::topo::start_em_slopes(nx, ny, g.dx, g.dy, px, py, ht, mapped ? &mx : nullptr,
                                                                     mapped ? &my : nullptr, mapped ? &sa : nullptr,
                                                                     mapped ? &ca : nullptr);
  phy_init_["TOPOSLPX"] = std::move(t.toposlpx);
  phy_init_["TOPOSLPY"] = std::move(t.toposlpy);
  phy_init_["LAP_HGT"] = std::move(t.lap_hgt);
  phy_init_["SLOPE"] = std::move(t.slope);
  phy_init_["SLP_AZI"] = std::move(t.slp_azi);
}

void WrfHistory::after_solve(long n) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  std::vector<double> t;
  const long saved = step_;
  step_ = -1;  // no snapshot lookup: the current state
  const bool ok = value("T", "th_phy_m_t0", {std::size_t(m_.g.nz), std::size_t(m_.g.ny), std::size_t(m_.g.nx)}, t);
  step_ = saved;
  if (ok && move_build_) {
    t_last_ = t;
    t_last_step_ = n;
  }
  if (ok) t_snap_[n] = std::move(t);
}

void WrfHistory::move_track(long n) {
  std::vector<double> t;
  const long saved = step_;
  step_ = -1;  // no snapshot lookup: the current state
  const bool ok = value("T", "th_phy_m_t0", {std::size_t(m_.g.nz), std::size_t(m_.g.ny), std::size_t(m_.g.nx)}, t);
  step_ = saved;
  if (!ok) throw std::runtime_error("moving nests: no th_phy_m_t0 of the step");
  t_last_ = std::move(t);
  t_last_step_ = n;
}

void WrfHistory::before_step(long n) {
  if (m_.suite) return;
  prep_step_ = n;
}

void WrfHistory::first_rk_prep() {
  if (m_.suite || prep_step_ < 0) return;
  const long n = prep_step_;
  prep_step_ = -1;
  if (!prep_) prep_ = std::make_unique<phys::driver::PhyPrepFields>(m_.g);
  phys::driver::PhyPrepParams pp;
  pp.use_theta_m = m_.st->P_QV >= 0 ? 1 : 0;
  pp.mut_from_mu = true;
  phys::driver::run_phy_prep(*m_.st, *m_.base, *prep_, pp);
  dev_sync();
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  std::vector<double> ph;
  if (copy_field(prep_->p_hyd, {std::size_t(m_.g.nz), std::size_t(m_.g.ny), std::size_t(m_.g.nx)}, ph))
    p_hyd_snap_[n] = std::move(ph);
}

WrfHistory::~WrfHistory() {
  file_.reset();
  if (wrfinput_id_ >= 0) nc_close(wrfinput_id_);
}

bool WrfHistory::from_wrfinput(const std::string& name, std::size_t n, std::vector<double>& out) {
  if (wrfinput_id_ < 0) return false;
  int id;
  if (nc_inq_varid(wrfinput_id_, name.c_str(), &id) != NC_NOERR) return false;
  int nd;
  nc_inq_varndims(wrfinput_id_, id, &nd);
  std::vector<int> dimids(static_cast<std::size_t>(nd));
  nc_inq_vardimid(wrfinput_id_, id, dimids.data());
  std::size_t total = 1;
  std::vector<std::size_t> st(static_cast<std::size_t>(nd), 0), ct(static_cast<std::size_t>(nd), 1);
  for (int d = 1; d < nd; ++d) {
    nc_inq_dimlen(wrfinput_id_, dimids[std::size_t(d)], &ct[std::size_t(d)]);
    total *= ct[std::size_t(d)];
  }
  if (total != n) return false;
  nc_type t;
  nc_inq_vartype(wrfinput_id_, id, &t);
  if (t == NC_CHAR) return false;
  out.resize(n);
  return nc_get_vara_double(wrfinput_id_, id, st.data(), ct.data(), out.data()) == NC_NOERR;
}

bool WrfHistory::out_value(const wrf_io::OutVar& v, std::vector<double>& out) {
  // a member of the fdda3d / fdda2d arrays (U_NDG_OLD, ..., MU_NDG_NEW): the member's name (the suite field's)
  const bool fdda = v.member && (v.member->array == "fdda3d" || v.member->array == "fdda2d");
  const std::string& vn = fdda ? v.member->member : v.var ? v.var->varname : v.name;
  const std::size_t nd = v.dimnames.size();
  if (jrep_ == 1 || nd < 2 || v.dimnames[nd - 2].rfind("south_north", 0) != 0) return value(v.name, vn, v.dimlens, out);
  std::vector<std::size_t> d = v.dimlens;
  const std::size_t nj = d[nd - 2], ni = d[nd - 1];
  d[nd - 2] = std::size_t(m_.g.ny);  // also for south_north_stag: an x-z model has one v row
  std::vector<double> in;
  if (!value(v.name, vn, d, in)) return false;
  const std::size_t sj = d[nd - 2], outer = in.size() / (sj * ni);
  out.resize(outer * nj * ni);
  for (std::size_t o = 0; o < outer; ++o)
    for (std::size_t j = 0; j < nj; ++j)
      std::copy_n(in.begin() + std::ptrdiff_t((o * sj + j % sj) * ni), ni, out.begin() + std::ptrdiff_t((o * nj + j) * ni));
  return true;
}

bool WrfHistory::value(const std::string& name, const std::string& varname, const std::vector<std::size_t>& dims,
                       std::vector<double>& out) {
  run_queued_feedback();
  const dyn::State& s = *m_.st;
  const dyn::BaseState& b = *m_.base;
  std::size_t n = 1;
  for (std::size_t l : dims) n *= l;
  if (plz_value(name, n, out)) return true;
  auto mass3 = [&](auto f) {  // (k, j, i) over dims
    out.resize(n);
    const std::size_t nk = dims[0], nj = dims[1], ni = dims[2];
    for (std::size_t k = 0; k < nk; ++k)
      for (std::size_t j = 0; j < nj; ++j)
        for (std::size_t i = 0; i < ni; ++i) out[(k * nj + j) * ni + i] = f(int(i), int(j), int(k));
    return true;
  };
  if (name.size() > 2 && (name.compare(name.size() - 2, 2, "_2") == 0 || name.compare(name.size() - 2, 2, "_1") == 0) &&
      varname.size() > 2 && varname.compare(varname.size() - 2, 2, name.substr(name.size() - 2)) == 0) {
    const std::string base = name.substr(0, name.size() - 2);
    if (name.back() == '2') return value(base, varname, dims, out);  // the current time level
    if (base == "U") return copy_field(s.u_1, dims, out);
    if (base == "V") return copy_field(s.v_1, dims, out);
    if (base == "W") return copy_field(s.w_1, dims, out);
    if (base == "PH") return copy_field(s.ph_1, dims, out);
    if (base == "THM") return copy_field(s.t_1, dims, out);
    if (base == "MU") return copy_field(s.mu_1, dims, out);
    for (int q = 0; q < s.n_scalars(); ++q)
      if (s.q_names[std::size_t(q)] == "tke" && base == "TKE") return copy_field(s.q_1[std::size_t(q)], dims, out);
  }
  // landuse_init and the surface driver set XICEM = XICE (the previous step's sea ice); the model carries its own
  // XICEM with sst_update and with the lake model (lakeini zeroes XICE at frozen lake points, not XICEM)
  if (name == "XICEM" && !(m_.suite && (m_.suite->options().sst_update == 1 || m_.suite->options().sf_lake_physics == 1)) &&
      value("SEAICE", "SEAICE", dims, out))
    return true;
  if (name == "U") return copy_field(s.u_2, dims, out);
  if (name == "V") return copy_field(s.v_2, dims, out);
  if (name == "W") return copy_field(s.w_2, dims, out);
  if (name == "PH") return copy_field(s.ph_2, dims, out);
  if (name == "THM") return copy_field(s.t_2, dims, out);
  if (name == "AL") return copy_field(s.al, dims, out);
  if (name == "ALT") return copy_field(s.alt, dims, out);
  if (name == "PHP") return copy_field(s.php, dims, out);
  if (name == "WW") return copy_field(s.ww, dims, out);
  if (name == "WW_M") return copy_field(s.ww_m, dims, out);
  if (name == "H_DIABATIC") return copy_field(s.h_diabatic, dims, out);
  if (name == "P") return copy_field(s.p, dims, out);
  if (name == "MU") return copy_field(s.mu_2, dims, out);
  if (name == "T") {  // th_phy_m_t0 as moist_physics_finish_em left it at the end of the step
    auto it = t_snap_.find(step_);
    if (it != t_snap_.end() && it->second.size() == n) { out = it->second; return true; }
    if (step_ == 0 && from_wrfinput("T", n, out)) return true;  // initial: the input's th_phy_m_t0
    if (step_ == 0 && wrfinput_id_ < 0) {  // ideal: the dry theta of the initialisation
      auto t0 = m_.init_out.find("T");
      if (t0 != m_.init_out.end() && t0->second.size() == n) { out = t0->second; return true; }
    }
  }
  if (name == "T") {  // th_phy_m_t0: dry potential temperature - t0
    static thread_local std::vector<real> ht, hq;
    const Layout L = download_timed(s.t_2, ht);
    if (s.P_QV >= 0) download_timed(s.q_2[s.P_QV], hq);
    return mass3([&](int i, int j, int k) {
      if constexpr (std::is_same_v<real, float>) {  // WRF real*4: (t_2+T0)/(1.+(R_v/R_d)*qv) - T0 in REAL
        const float t0f = float(b.t0), tm = ht[L.index(i, j, k)] + t0f;
        const float th = hq.empty() || m_.st->P_QV < 0 ? tm : tm / (1.f + (461.6f / 287.f) * hq[L.index(i, j, k)]);
        return double(th - t0f);
      }
      const double tm = double(ht[L.index(i, j, k)]) + b.t0;
      const double th = hq.empty() || m_.st->P_QV < 0 ? tm : tm / (1.0 + cst::rvovrd * double(hq[L.index(i, j, k)]));
      return th - b.t0;
    });
  }
  if (name == "ITIMESTEP") { out.assign(1, double(step_)); return true; }
  if (name == "NSTEPS" && m_.suite) { out.assign(1, double(m_.suite->nsteps)); return true; }  // clwrf_output_calc
  if ((name == "NYEAR" || name == "NDAY") && m_.suite && m_.suite->options().tmn_update == 1) {  // tmnupdate
    out.assign(1, name == "NYEAR" ? double(m_.suite->nyear) : double(m_.suite->nday));
    return true;
  }
  if (m_.suite && dims.size() == 2) {
    const phys::driver::IntField2* fi = nullptr;
    if (name == "KPBL") fi = &m_.suite->kpbl;
    else if (name == "IVGTYP") fi = &m_.suite->ivgtyp;
    else if (name == "ISLTYP") fi = &m_.suite->isltyp;
    else if (m_.suite->options().sf_surface_physics == 4) {
      if (name == "ISNOW" || name == "ISNOWXY") fi = &m_.suite->isnowxy;
      else if (name == "CROPCAT") fi = &m_.suite->cropcat;
      else if (name == "PGS" || name == "PGSXY") fi = &m_.suite->pgsxy;
    }
    if (!fi && m_.suite->options().cu_physics == 5) {  // G3DRV's shallow convection levels (Registry r)
      if (name == "K22_SHALLOW") fi = &m_.suite->k22_shallow;
      else if (name == "KBCON_SHALLOW") fi = &m_.suite->kbcon_shallow;
      else if (name == "KTOP_SHALLOW") fi = &m_.suite->ktop_shallow;
    }
    if (!fi && name == "UTYPE_URB" && m_.suite->urb_) fi = &m_.suite->urb_->utype_urb2d;  // sf_urban_physics = 1
    if (!fi) fi = m_.suite->bucket_int(to_lower(name));  // I_RAINC, I_ACSWUPT, ... (bucket_mm, bucket_J)
    if (fi) {
      std::vector<int> h;
      const Layout L = download_timed(*fi, h);
      out.resize(n);
      for (std::size_t j = 0; j < dims[0]; ++j)
        for (std::size_t i = 0; i < dims[1]; ++i) out[j * dims[1] + i] = double(h[L.index(int(i), int(j), 0)]);
      return true;
    }
  }
  if (wrfinput_id_ < 0) {  // ideal runs: the vertical coordinate and constants of the model (real data: wrfinput)
    using BS = dyn::BaseState;
    static const std::map<std::string, Array1 BS::*> a1 = {
        {"ZNU", &BS::znu}, {"ZNW", &BS::znw}, {"DNW", &BS::dnw}, {"DN", &BS::dn}, {"RDNW", &BS::rdnw}, {"RDN", &BS::rdn},
        {"FNM", &BS::fnm}, {"FNP", &BS::fnp}, {"C1H", &BS::c1h}, {"C2H", &BS::c2h}, {"C3H", &BS::c3h}, {"C4H", &BS::c4h},
        {"C1F", &BS::c1f}, {"C2F", &BS::c2f}, {"C3F", &BS::c3f}, {"C4F", &BS::c4f}};
    if (auto it = a1.find(name); it != a1.end()) {
      const Array1& v = b.*(it->second);
      if (std::size_t(v.size()) < n) return false;
      out.resize(n);
      for (std::size_t k = 0; k < n; ++k) out[k] = v[int(k)];
      return true;
    }
    static const std::map<std::string, double BS::*> a0 = {
        {"P_TOP", &BS::p_top}, {"CF1", &BS::cf1}, {"CF2", &BS::cf2}, {"CF3", &BS::cf3}, {"CFN", &BS::cfn},
        {"CFN1", &BS::cfn1}, {"RDX", &BS::rdx}, {"RDY", &BS::rdy}};
    if (auto it = a0.find(name); it != a0.end() && n == 1) { out.assign(1, b.*(it->second)); return true; }
    if (name == "THIS_IS_AN_IDEAL_RUN" && n == 1) { out.assign(1, 1.0); return true; }
  }
  {  // base state (the model's: blend_terrain and nest feedback change it)
    const Grid& g = m_.g;
    const int nx = g.nx, ny = g.ny, nz = g.nz;
    if (name == "PHB") return copy_base(b.phb, dims, nx, ny, nz + 1, out);
    if (name == "PB") return copy_base(b.pb, dims, nx, ny, nz, out);
    if (name == "ALB") return copy_base(b.alb, dims, nx, ny, nz, out);
    if (name == "T_INIT") return copy_base(b.t_init, dims, nx, ny, nz, out);
    if (name == "MUB") return copy_base(b.mub, dims, nx, ny, 1, out);
    if (name == "HGT") return copy_base(b.ht, dims, nx, ny, 1, out);
    if (b.mapped || wrfinput_id_ < 0) {  // ideal: m = 1, f = e = 0 (module_initialize_ideal ideal_landmap)
      if (wrfinput_id_ < 0) {
        if (name == "COSALPHA") return copy_base(b.cosa, dims, nx, ny, 1, out);
        if (name == "SINALPHA") return copy_base(b.sina, dims, nx, ny, 1, out);
        if (name == "F") return copy_base(b.f, dims, nx, ny, 1, out);
        if (name == "E") return copy_base(b.e, dims, nx, ny, 1, out);
      }
      if (name == "MAPFAC_MX" || (name == "MAPFAC_M" && same_m_)) return copy_base(b.msftx, dims, nx, ny, 1, out);
      if (name == "MAPFAC_MY") return copy_base(b.msfty, dims, nx, ny, 1, out);
      if (name == "MAPFAC_UX" || (name == "MAPFAC_U" && same_u_)) return copy_base(b.msfux, dims, nx + 1, ny, 1, out);
      if (name == "MAPFAC_UY") return copy_base(b.msfuy, dims, nx + 1, ny, 1, out);
      const int nyv = g.nys(Stagger::V);  // ny + 1 (ny for an x-z run)
      if (name == "MAPFAC_VX" || (name == "MAPFAC_V" && same_v_)) return copy_base(b.msfvx, dims, nx, nyv, 1, out);
      if (name == "MAPFAC_VY") return copy_base(b.msfvy, dims, nx, nyv, 1, out);
      if (name == "MF_VX_INV") return copy_base(b.msfvx_inv, dims, nx, nyv, 1, out);
    }
  }
  if (name == "P_HYD" && step_ > 0) {
    auto it = p_hyd_snap_.find(step_);
    if (it != p_hyd_snap_.end() && it->second.size() == n) { out = it->second; return true; }
  }
  if (m_.adapt) {  // the adaptive time step's state: restart fields, MAX_MSFTX / MAX_MSFTY also in the history
    const AdaptTimeStep& a = *m_.adapt;
    const phys::driver::PhysicsSuite* su = m_.suite.get();
    const std::map<std::string, double> sc = {
        {"LAST_DT_SEC", a.last_dt_sec}, {"LAST_DT_SEC_NUM", a.last_dt_sec_num}, {"LAST_DT_SEC_DEN", a.last_dt_sec_den},
        {"LAST_STEP_UPDATED", a.last_step_updated}, {"STEPPING_TO_TIME", a.stepping_to_time ? 1.0 : 0.0},
        {"MAX_MSFTX", double(a.max_msftx())}, {"MAX_MSFTY", double(a.max_msfty())},
        {"RADTACTTIME", su ? double(su->radtacttime) : 0.0}, {"BLDTACTTIME", su ? double(su->bldtacttime) : 0.0},
        {"CUDTACTTIME", su ? double(su->cudtacttime) : 0.0}, {"DTBC", m_.bc ? double(real(m_.bc->dtbc)) : 0.0}};
    auto it = sc.find(name);
    if (it != sc.end() && n == 1) { out.assign(1, it->second); return true; }
    if (name == "FCX" || name == "GCX") {  // lbc_fcx_gcx of the current dt (adapt_timestep)
      const int w = std::max(1, wc_->integer("spec_bdy_width")), sz = wc_->integer("spec_zone"),
                rz = wc_->integer("relax_zone");
      const Grid& g = m_.g;
      std::vector<double> fcx(std::size_t(w), 0.0), gcx(std::size_t(w), 0.0);
      for (int loop = sz + 1; g.bc_x == BC::Specified && loop <= sz + rz - 1 && loop <= w; ++loop) {
        fcx[std::size_t(loop - 1)] = double(real(0.1) / real(g.dt) * real(sz + rz - loop) / real(rz - 1));
        gcx[std::size_t(loop - 1)] = double(real(1.0) / real(g.dt) / real(50.) * real(sz + rz - loop) / real(rz - 1));
      }
      if (n == std::size_t(w)) { out = name == "FCX" ? fcx : gcx; return true; }
    }
  }
  // a moved nest's field (move_begin): also the phy_init / start_em fields below, which the move shifts, interpolates
  // and start_domain recomputes
  if (!model_only_ && !moved_.empty() && moved_value(name, n, out)) return true;
  if (!model_only_) {  // phy_init / start_em values (nest feedback replaces them on the parent)
    auto it = phy_init_.find(name);
    if (it != phy_init_.end() && it->second.size() == n) {
      auto fb = fed_.find(name);
      out = fb != fed_.end() && fb->second.size() == n ? fb->second : it->second;
      return true;
    }
  }
  if (name == "P_HYD" && !(m_.suite && step_ > 0)) {  // start_em: p_hyd = p + pb until phy_prep sets it
    if (p_hyd0_.empty()) {
      std::vector<real> hp, hpb;
      const Layout L = download_timed(s.p, hp), Lb = download_timed(b.pb, hpb);
      mass3([&](int i, int j, int k) { return double(hp[L.index(i, j, k)] + hpb[Lb.index(i, j, k)]); });
      p_hyd0_ = out;
    }
    out = p_hyd0_;
    return out.size() == n;
  }
  if (name == "SAVE_TOPO_FROM_REAL") { out.assign(1, 0.0); return true; }
  if (name == "DTBC") {  // time since the last boundary update (spec_bdyupdate's dtbc)
    // nests: med_nest_force sets dtbc = 0 at every parent step and solve_em adds dt in REAL (the model's dtbc:
    // 3 * real(50 / 3) of a nest of ratio 3 under dt 50 s; the time since the parent step in double is 1 ulp off)
    if (wc_->domain() > 1 && m_.bc) {
      out.assign(1, double(real(m_.bc->dtbc)));
      return true;
    }
    // an ideal domain (no specified boundaries) never resets it: solve_em's dtbc + dt from the start
    const double iv = wc_->domain() > 1 ? m_.g.dt * std::max(1, wc_->integer("parent_time_step_ratio"))
                      : m_.g.bc_x == BC::Specified ? wc_->num("interval_seconds") : 0.0;
    out.assign(1, iv > 0 ? std::fmod(time_sec_, iv) == 0 && time_sec_ > 0 ? iv : std::fmod(time_sec_, iv) : time_sec_);
    return true;
  }  // output_wrf: 0 in model output
  if (name == "AREA2D" || name == "DX2D") {  // compute_2d_dx_area: dx*dy and dx (REAL)
    const real dx = real(m_.g.dx), dy = real(m_.g.dy);
    out.assign(n, name == "AREA2D" ? double(dx * dy) : double(dx));
    return true;
  }
  if (name == "XTIME") {  // the clock: minutesSinceSimulationStart of the exact time
    out.assign(1, !has_exact_        ? time_sec_ / 60.0
                  : exact_adaptive_ ? double(wrf_time::minutes<real>(exact_))
                                    : wrf_time::minutes<double>(exact_));
    return true;
  }
  for (int q = 0; q < s.n_scalars(); ++q) {  // moist species and scalars under WRF's names
    std::string qn = s.q_names[std::size_t(q)];
    static const std::map<std::string, std::string> wn = {{"qv", "QVAPOR"}, {"qc", "QCLOUD"}, {"qr", "QRAIN"},
                                                          {"qi", "QICE"},   {"qs", "QSNOW"},  {"qg", "QGRAUP"},
                                                          {"qni", "QNICE"}, {"qnr", "QNRAIN"}, {"tke", "TKE"},
                                                          {"qke_adv", "qke_adv"}, {"qnc", "QNCLOUD"}, {"qnn", "QNCCN"},
                                                          {"qnwfa", "QNWFA"}, {"qnifa", "QNIFA"}, {"qnbca", "QNBCA"},
                                                          {"qns", "QNSNOW"}, {"qng", "QNGRAUPEL"},
                                                          {"qir", "QIR"}, {"qib", "QIB"},
      {"qh", "QHAIL"}, {"qndrop", "QNDROP"}, {"qnh", "QNHAIL"}, {"qnn", "QNCCN"}, {"qvolg", "QVGRAUPEL"},
      {"qvolh", "QVHAIL"}, {"qt", "CWM"}};
    auto it = wn.find(qn);
    if (it != wn.end() && it->second == name) return copy_field(s.q_2[std::size_t(q)], dims, out);
  }
  const std::string vn = to_lower(varname);
  if (vn == "rho" && dims.size() == 3) {
    // grid%rho: moist_physics_prep_em sets it on the tile without the spec zone; the spec-zone ring keeps
    // phy_prep's value of the step start
    const Field3* ring = m_.suite ? &m_.suite->prep.rho : prep_ ? &prep_->rho : nullptr;
    const bool spec = m_.g.bc_x == BC::Specified || m_.g.bc_y == BC::Specified;
    const Field3* inner = nullptr;
    for (const Field3* f : f3_)
      if (f->name() == vn) { inner = f; break; }
    std::vector<double> r;
    if (inner && ring && spec && copy_field(*inner, dims, out) && copy_field(*ring, dims, r)) {
      const std::size_t nk = dims[0], nj = dims[1], ni = dims[2];
      const bool px = m_.g.bc_x != BC::Periodic;
      for (std::size_t k = 0; k < nk; ++k)
        for (std::size_t j = 0; j < nj; ++j)
          for (std::size_t i = 0; i < ni; ++i)
            if (j == 0 || j + 1 == nj || (px && (i == 0 || i + 1 == ni)))
              out[(k * nj + j) * ni + i] = r[(k * nj + j) * ni + i];
      return true;
    }
  }
  for (const Field2* f : f2_)
    if (f->name() == vn && copy_field(*f, dims, out)) return true;
  if ((vn == "mu_ndg_old" || vn == "mu_ndg_new") && dims.size() == 3 && dims[0] == 1)  // fdda2d: (one_stag, j, i)
    for (const Field2* f : f2_)
      if (f->name() == vn && copy_field(*f, {dims[1], dims[2]}, out)) return true;
  for (const Field3* f : f3_)
    if (f->name() == vn && copy_field(*f, dims, out)) return true;
  if (prep_)  // phy_prep of a run without column physics (first_rk_step_part1 runs it every step)
    for (const Field3* f : {&prep_->t_phy, &prep_->u_phy, &prep_->v_phy, &prep_->rho, &prep_->p_hyd_w, &prep_->z,
                            &prep_->z_at_w, &prep_->p8w, &prep_->t8w})
      if (f->name() == vn && copy_field(*f, dims, out)) return true;
  {  // the 1-D base profiles (module_initialize_ideal / wrfinput): u_base, v_base, t_base, qv_base, z_base
    const dyn::BaseState& bs = *m_.base;
    const Array1* a = name == "U_BASE" ? &bs.u_base : name == "V_BASE" ? &bs.v_base : name == "T_BASE" ? &bs.t_base
                    : name == "QV_BASE" ? &bs.qv_base_1d : name == "Z_BASE" ? &bs.z_base : nullptr;
    if (a && std::size_t(a->size()) == n) {
      out.resize(n);
      for (std::size_t k = 0; k < n; ++k) out[k] = (*a)[int(k)];
      return true;
    }
  }
  if ((name == "DECLIN" || name == "SOLCON") && m_.suite && m_.suite->radiation()) {  // radiation_driver's radconst
    out.assign(1, name == "DECLIN" ? m_.suite->radiation()->declin() : m_.suite->radiation()->solcon());
    return true;
  }
  if (name == "HAS_REQC" || name == "HAS_REQI" || name == "HAS_REQS") {  // microphysics radii to the radiation
    const dyn::PhysicsCoupling* pc = m_.rk ? m_.rk->physics() : nullptr;
    // phy_init: P3 (mp_physics 50 / 51) sets has_reqc = has_reqi = 1 and leaves has_reqs = 0
    out.assign(1, pc && pc->params().microp_re && !(name == "HAS_REQS" && pc->p3()) ? 1.0 : 0.0);
    return true;
  }
  if (name == "AKPBL" && m_.suite && m_.suite->options().cu_physics != 0 && dims.size() == 2) {  // cumulus_driver
    std::vector<real> h;  // KPBL of the last cumulus call
    const Layout L = download_timed(m_.suite->akpbl, h);
    out.resize(n);
    for (std::size_t j = 0; j < dims[0]; ++j)
      for (std::size_t i = 0; i < dims[1]; ++i) out[j * dims[1] + i] = double(h[L.index(int(i), int(j), 0)]);
    return true;
  }
  if (m_.suite && m_.suite->urb_) {  // sf_urban_physics = 1
    const phys::urban::UrbanTables& ut = m_.suite->urban_tables_;
    if ((name == "DZR" || name == "DZB" || name == "DZG") && dims.size() == 1) {  // urban_param_init's layers [cm]
      const real* d = name == "DZR" ? ut.dzr : name == "DZB" ? ut.dzb : ut.dzg;
      out.resize(n);
      for (std::size_t k = 0; k < n; ++k) out[k] = k < std::size_t(phys::urban::kMaxUrbLayers) ? double(d[k]) : 0.0;
      return true;
    }
    // urban_var_init zeroes the morphology at every point without NUDAPT input (HGT_URB2D > 0 is refused)
    const std::string uv = to_lower(varname);  // BUILD_AREA_FRACTION, BUILD_SURF_RATIO, BUILD_HEIGHT, MH_URB2D, ...
    if (uv == "lp_urb2d" || uv == "lb_urb2d" || uv == "hgt_urb2d" || uv == "mh_urb2d" || uv == "stdh_urb2d" ||
        uv == "lf_urb2d") {
      out.assign(n, 0.0);
      return true;
    }
  }
  if (model_only_) return false;
  if (!moved_.empty() && moved_value(name, n, out)) return true;  // a moved nest's field (move_begin)
  auto fb = fed_.find(name);  // nest feedback of a field the model does not carry
  if (fb != fed_.end() && fb->second.size() == n) { out = fb->second; return true; }
  if (move_build_ && name == "NEST_POS") {
    nest_pos_input(n, out);
    return true;
  }
  return from_wrfinput(name, n, out);
}

namespace {

// share/interp_fcn.F feedback functions on NetCDF-ordered (k, j, i) arrays: coarse c (nk, cny, cnx),
// fine f (nk, fny, fnx); ipos, jpos = i/j_parent_start; staggered dims include the extra point
void feedback(const std::string& fn, std::vector<double>& c, int cnx, int cny, const std::vector<double>& f,
              int fnx, int fny, int nk, int ipos, int jpos, int nri, int nrj, bool xstag, bool ystag,
              int spec_zone, int fide, int fjde) {
  const int istag = xstag ? 0 : 1, jstag = ystag ? 0 : 1;
  auto C = [&](int ci, int k, int cj) -> double& {
    return c[(std::size_t(k) * cny + std::size_t(cj - 1)) * cnx + std::size_t(ci - 1)];
  };
  auto F = [&](int ni, int k, int nj) {
    return f[(std::size_t(k) * fny + std::size_t(nj - 1)) * fnx + std::size_t(ni - 1)];
  };
  const bool mark = fn == "mark_domain";
  const int sz = mark ? 1 : spec_zone;
  const int cj0 = jpos + sz, cj1 = std::min(jpos + (fjde - 1) / nrj - jstag - sz, cny);
  const int ci0 = ipos + sz, ci1 = std::min(ipos + (fide - 1) / nri - istag - sz, cnx);
  for (int cj = std::max(cj0, 1); cj <= cj1; ++cj)
    for (int k = 0; k < nk; ++k)
      for (int ci = std::max(ci0, 1); ci <= ci1; ++ci) {
        if (mark) {
          C(ci, k, cj) = 9021000.;
        } else if (fn == "copy_fcnm" || fn == "copy_fcni") {
          if (nrj % 2 != 0) C(ci, k, cj) = F((ci - ipos) * nri + istag + 1, k, (cj - jpos) * nrj + jstag + 1);
          else C(ci, k, cj) = F((ci - ipos) * nri + 1 + nri / 2 - 1, k, (cj - jpos) * nrj + 1 + nrj / 2 - 1);
        } else {  // copy_fcn: average of the fine points of the coarse cell / face
          real sum = 0;  // REAL in WRF (cfld += 1./REAL(n) * nfld)
          if (!xstag && !ystag) {
            const double inv = double(real(1.0) / real(nri * nrj));
            for (int dj = 0; dj < nrj; ++dj)
              for (int di = 0; di < nri; ++di)
                sum += (real(inv) * real(F((ci - ipos) * nri + 1 + di, k, (cj - jpos) * nrj + 1 + dj)));
          } else if (xstag) {
            const double inv = double(real(1.0) / real(nrj));
            for (int dj = 0; dj < nrj; ++dj) sum += (real(inv) * real(F((ci - ipos) * nri + 1, k, (cj - jpos) * nrj + 1 + dj)));
          } else {
            const double inv = double(real(1.0) / real(nri));
            for (int di = 0; di < nri; ++di) sum += (real(inv) * real(F((ci - ipos) * nri + 1 + di, k, (cj - jpos) * nrj + 1)));
          }
          C(ci, k, cj) = sum;
        }
      }
}

// copy_field's / store_field's checks of a field against NetCDF dims, without the copy
template <class F>
bool fits_copy(const F& f, const std::vector<std::size_t>& dims) {
  const Layout& L = f.layout();
  std::size_t nk = 1, nj = 1, ni = 1;
  if (dims.size() == 3) { nk = dims[0]; nj = dims[1]; ni = dims[2]; }
  else if (dims.size() == 2) { nj = dims[0]; ni = dims[1]; }
  else return false;
  const bool pad = dims.size() == 3 && L.nz > 1 && int(nk) == L.nz + 1;
  const bool sub = f.name() == "defor12" || f.name() == "defor13" || f.name() == "defor23";
  return !(sub ? (int(ni) > L.nx || int(nj) > L.ny || int(nk) != L.nz)
               : (int(ni) != L.nx || int(nj) != L.ny || (int(nk) != std::max(1, L.nz) && !pad)));
}
template <class F>
bool fits_store(const F& f, const std::vector<std::size_t>& dims) {
  const Layout& L = f.layout();
  std::size_t nk = 1, nj = 1, ni = 1;
  if (dims.size() == 3) { nk = dims[0]; nj = dims[1]; ni = dims[2]; }
  else if (dims.size() == 2) { nj = dims[0]; ni = dims[1]; }
  else return false;
  const bool pad = dims.size() == 3 && L.nz > 1 && int(nk) == L.nz + 1;
  return !(int(ni) != L.nx || int(nj) != L.ny || (int(nk) != std::max(1, L.nz) && !pad));
}
// the levels copy_field fills from the field (a padded level above kte is 0)
template <class F>
int filled_levels(const F& f, const std::vector<std::size_t>& dims) {
  if (dims.size() != 3) return 1;
  const int nk = int(dims[0]), nz = f.layout().nz;
  return nz > 1 && nk == nz + 1 ? nk - 1 : nk;
}

CPPWRF_HD inline real fb_at(const View3<const real>& v, int i, int j, int k) { return v(i, j, k); }
CPPWRF_HD inline real fb_at(const View2<const real>& v, int i, int j, int) { return v(i, j); }
CPPWRF_HD inline int fb_at(const View2<const int>& v, int i, int j, int) { return v(i, j); }
CPPWRF_HD inline void fb_put(const View3<real>& v, int i, int j, int k, real x) { v(i, j, k) = x; }
CPPWRF_HD inline void fb_put(const View2<real>& v, int i, int j, int, real x) { v(i, j) = x; }

// feedback() above on the device, in place on the parent field: (i0, j0, k) = 0-based parent point inside the nest,
// fine levels at or above fnk read 0 (copy_field's padded level). copy_fcn sums real(1/n) * f in real (WRF's
// REAL cfld), as feedback() of the copy_field values; store_field's real() of the result.
template <class CV, class FV>
struct KFeedbackReal {
  CV c;
  FV f;
  int ipos, jpos, nri, nrj, fnk;
  bool point, xstag, ystag;
  CPPWRF_HD void operator()(int i0, int j0, int k) const {
    const int ci = i0 + 1, cj = j0 + 1;
    const int istag = xstag ? 0 : 1, jstag = ystag ? 0 : 1;
    auto F = [&](int ni0, int nj0) { return k < fnk ? fb_at(f, ni0, nj0, k) : real(0); };
    if (point) {
      if (nrj % 2 != 0) fb_put(c, i0, j0, k, F((ci - ipos) * nri + istag, (cj - jpos) * nrj + jstag));
      else fb_put(c, i0, j0, k, F((ci - ipos) * nri + nri / 2 - 1, (cj - jpos) * nrj + nrj / 2 - 1));
      return;
    }
    real sum = 0;  // REAL in WRF (cfld += 1./REAL(n) * nfld)
    if (!xstag && !ystag) {
      const real inv = real(1.0) / real(nri * nrj);
      for (int dj = 0; dj < nrj; ++dj)
        for (int di = 0; di < nri; ++di) sum += (inv * F((ci - ipos) * nri + di, (cj - jpos) * nrj + dj));
    } else if (xstag) {
      const real inv = real(1.0) / real(nrj);
      for (int dj = 0; dj < nrj; ++dj) sum += (inv * F((ci - ipos) * nri, (cj - jpos) * nrj + dj));
    } else {
      const real inv = real(1.0) / real(nri);
      for (int di = 0; di < nri; ++di) sum += (inv * F((ci - ipos) * nri + di, (cj - jpos) * nrj));
    }
    fb_put(c, i0, j0, k, real(sum));
  }
};

// the integer fields (copy_fcni / copy_fcnm; copy_fcn's average rounded with lround as the host path did)
struct KFeedbackInt {
  View2<int> c;
  View2<const int> f;
  int ipos, jpos, nri, nrj;
  bool point;
  CPPWRF_HD void operator()(int i0, int j0, int) const {
    const int ci = i0 + 1, cj = j0 + 1;
    if (point) {
      if (nrj % 2 != 0) c(i0, j0) = f((ci - ipos) * nri + 1, (cj - jpos) * nrj + 1);
      else c(i0, j0) = f((ci - ipos) * nri + nri / 2 - 1, (cj - jpos) * nrj + nrj / 2 - 1);
      return;
    }
    const real inv = real(1.0) / real(nri * nrj);
    real sum = 0;  // REAL in WRF (cfld += 1./REAL(n) * nfld); unused: every integer field is fed back by copy_fcni / m
    for (int dj = 0; dj < nrj; ++dj)
      for (int di = 0; di < nri; ++di) sum += inv * real(f((ci - ipos) * nri + di, (cj - jpos) * nrj + dj));
    c(i0, j0) = int(std::lround(sum));
  }
};

// One parent / nest field pair of feedback_physics: the parent field (2-D, 3-D or integer), the nest's, the
// feedback function and the parent's NetCDF extents
struct FbPair {
  Field2* p2 = nullptr;
  const Field2* c2 = nullptr;
  Field3* p3 = nullptr;
  const Field3* c3 = nullptr;
  phys::driver::IntField2* pi = nullptr;
  const phys::driver::IntField2* ci = nullptr;
  bool point = false, xs = false, ys = false;
  int cnx = 0, cny = 0, nk = 1, fnk = 1;
};

}  // namespace

struct WrfHistory::FeedbackCache {
  int num_land_cat = 0;  // domain_atts sets it from the input file: the stream fields depend on it
  std::vector<wrf_io::OutVar> vars;  // history fields, then the restart stream's others
  std::map<const WrfHistory*, std::vector<FbPair>> pairs;  // per nest
  std::vector<signed char> model;  // per var: value() of the model (-1: not asked yet)
};

WrfHistory::FeedbackCache& WrfHistory::feedback_cache() {
  const int nlc = wc_->integer("num_land_cat");
  if (fb_cache_ && fb_cache_->num_land_cat == nlc) return *fb_cache_;
  fb_cache_ = std::make_unique<FeedbackCache>();
  fb_cache_->num_land_cat = nlc;
  const Grid& g = m_.g;
  std::vector<wrf_io::OutVar>& vars = fb_cache_->vars;
  vars = fb_schema_->history_vars(*wc_, g.nx + 1, g.ny + 1, g.nz + 1, int(sizeof(real)));
  std::set<std::string> have;
  for (const wrf_io::OutVar& v : vars) have.insert(v.name);
  for (wrf_io::OutVar& v : fb_schema_->restart_vars(*wc_, g.nx + 1, g.ny + 1, g.nz + 1, int(sizeof(real))))
    if (!have.count(v.name)) vars.push_back(std::move(v));
  fb_cache_->model.assign(vars.size(), -1);
  return *fb_cache_;
}

// Also without column physics: the microphysics accumulations and h_diabatic are fed back as well. The field pairs
// are found once per nest; the feedback runs on the device on the fields themselves.
void WrfHistory::feedback_physics(WrfHistory& child, int ipos, int jpos, int ratio) {
  const Grid& g = m_.g;
  const Grid& cg = child.m_.g;
  // A decomposed run: the writer, which alone has the output's tables, finds the field pairs and names them to the
  // other workers (tile::field_index: the same number on every worker); every worker then feeds back the points
  // of its patch of the parent from a whole copy of the nest's field.
  struct Wire {
    int kind, pidx, cidx, point, xs, ys, cnx, cny, nk, fnk;
  };
  std::vector<Wire> wire;
  int wire_zone = 1;
  auto run_wire = [&] {
    const tile::Use use(g);
    for (const Wire& e : wire) {
      const tile::FieldRef pr = tile::field_at(e.pidx), cr = tile::field_at(e.cidx);
      tile::WholeCopy wc;
      wc.get(cr.base, cr.L);
      const Layout& cL = wc.layout();
      const int istag = e.xs ? 0 : 1, jstag = e.ys ? 0 : 1;
      const int ci0 = std::max(ipos + wire_zone, 1), ci1 = std::min(ipos + cg.nx / ratio - istag - wire_zone, e.cnx);
      const int cj0 = std::max(jpos + wire_zone, 1), cj1 = std::min(jpos + cg.ny / ratio - jstag - wire_zone, e.cny);
      const Range3D r{ci0 - 1, ci1, cj0 - 1, cj1, 0, e.nk};
      if (e.kind == 0) {
        parallel_for(r, KFeedbackInt{View2<int>{pr.data<int>(), int(pr.L.sj)}, View2<const int>{wc.data<int>(), int(cL.sj)},
                                     ipos, jpos, ratio, ratio, e.point != 0});
      } else if (e.kind == 2) {
        using K = KFeedbackReal<View2<real>, View2<const real>>;
        parallel_for(r, K{View2<real>{pr.data<real>(), int(pr.L.sj)}, View2<const real>{wc.data<real>(), int(cL.sj)}, ipos,
                          jpos, ratio, ratio, e.fnk, e.point != 0, e.xs != 0, e.ys != 0});
      } else {
        using K = KFeedbackReal<View3<real>, View3<const real>>;
        parallel_for(r, K{View3<real>{pr.data<real>(), int(pr.L.sj), int(pr.L.sk)},
                          View3<const real>{wc.data<real>(), int(cL.sj), int(cL.sk)}, ipos, jpos, ratio, ratio, e.fnk,
                          e.point != 0, e.xs != 0, e.ys != 0});
      }
      tile::exchange_base(pr.base);
    }
  };
  if (tile::tiled() && !tile::writer()) {
    int head[2] = {0, 1};
    tile::recv(0, head, sizeof head);
    wire.resize(std::size_t(head[0]));
    wire_zone = head[1];
    tile::recv(0, wire.data(), wire.size() * sizeof(Wire));
    run_wire();
    return;
  }
  FeedbackCache& fc = feedback_cache();
  const int spec_zone = std::max(1, wc_->integer("spec_zone"));
  auto it = fc.pairs.find(&child);
  if (it == fc.pairs.end()) {
    std::vector<FbPair>& pairs = fc.pairs[&child];
    std::set<std::string> done;
    for (const wrf_io::OutVar& v : fc.vars) {
      if (!v.var || v.var->nest_up.empty() || v.dimlens.size() < 2 || !done.insert(v.var->varname).second) continue;
      const std::string fn = v.var->nest_up.substr(0, v.var->nest_up.find(':'));
      if (fn == "mark_domain") continue;
      const std::string vn = to_lower(v.var->varname);
      // P3's TH_OLD / QV_OLD are smoothed after the feedback (Registry rusd): med_nest_feedback feeds them back
      if (vn == "th_old" || vn == "qv_old") continue;
      // the suite's fields, the microphysics accumulations and h_diabatic (state of the dycore)
      auto find2 = [&](const Model& m, const std::vector<const Field2*>& l) -> Field2* {
        for (const Field2* f : l)
          if (f->name() == vn) return const_cast<Field2*>(f);
        // slope_rad / topo_shading: SLOPE and SLP_AZI (Registry rdu, copy_fcn) are the suite's topo_slope /
        // topo_slp_azi, which the surface driver's TOPO_RAD_ADJ reads; fed back after every parent step
        if (m.suite && m.suite->topo_) {
          if (vn == "slope") return &m.suite->topo_->slope;
          if (vn == "slp_azi") return &m.suite->topo_->slp_azi;
        }
        if (m.rk && m.rk->physics()) {
          dyn::PhysicsCoupling& pc = *m.rk->physics();
          for (Field2* f : {&pc.rainnc, &pc.snownc, &pc.graupelnc})
            if (f->name() == vn && f->layout().total > 0) return f;
        }
        return nullptr;
      };
      auto find3 = [&](const Model& m, const std::vector<const Field3*>& l) -> Field3* {
        for (const Field3* f : l)
          if (f->name() == vn) return const_cast<Field3*>(f);
        if (vn == "h_diabatic" && m.st->n_moist > 0) return &m.st->h_diabatic;
        return nullptr;
      };
      FbPair e;
      e.point = fn == "copy_fcnm" || fn == "copy_fcni";
      Field2* p2 = find2(m_, f2_);
      Field3* p3 = p2 ? nullptr : find3(m_, f3_);
      if (!p2 && !p3) {  // integer fields (copy_fcni / copy_fcnm): land-use and soil categories, Noah-MP's
        auto ifield = [&](const Model& m) -> phys::driver::IntField2* {
          if (!m.suite) return nullptr;
          phys::driver::PhysicsSuite& su = *m.suite;
          if (v.name == "IVGTYP") return &su.ivgtyp;
          if (v.name == "ISLTYP") return &su.isltyp;
          if (su.options().sf_surface_physics == 4) {
            if (v.name == "ISNOWXY") return &su.isnowxy;
            if (v.name == "CROPCAT") return &su.cropcat;
            if (v.name == "PGSXY") return &su.pgsxy;
          }
          return su.bucket_int(to_lower(v.name));
        };
        e.pi = ifield(m_);
        e.ci = ifield(child.m_);
        if (!e.pi || !e.ci || v.dimlens.size() != 2) continue;
        e.cnx = g.nx;
        e.cny = g.ny;
        pairs.push_back(e);
        continue;
      }
      if (!(p2 ? fits_copy(*p2, v.dimlens) && fits_store(*p2, v.dimlens)
               : fits_copy(*p3, v.dimlens) && fits_store(*p3, v.dimlens)))
        continue;
      e.xs = v.stagger == "X";
      e.ys = v.stagger == "Y";
      std::vector<std::size_t> cd = v.dimlens;
      cd[cd.size() - 1] = std::size_t(cg.nx + (e.xs ? 1 : 0));
      cd[cd.size() - 2] = std::size_t(cg.ny + (e.ys ? 1 : 0));
      const Field2* c2 = p2 ? find2(child.m_, child.f2_) : nullptr;
      const Field3* c3 = p3 ? find3(child.m_, child.f3_) : nullptr;
      if (!(c2 ? fits_copy(*c2, cd) : c3 && fits_copy(*c3, cd))) continue;
      e.p2 = p2; e.c2 = c2; e.p3 = p3; e.c3 = c3;
      e.cnx = int(v.dimlens.back());
      e.cny = int(v.dimlens[v.dimlens.size() - 2]);
      e.nk = p2 ? filled_levels(*p2, v.dimlens) : filled_levels(*p3, v.dimlens);
      e.fnk = c2 ? filled_levels(*c2, cd) : filled_levels(*c3, cd);
      pairs.push_back(e);
    }
    it = fc.pairs.find(&child);
  }
  if (tile::tiled()) {
    for (const FbPair& e : it->second) {
      Wire w{};
      w.kind = e.pi ? 0 : e.p2 ? 2 : 3;
      w.pidx = tile::field_index(e.pi ? e.pi->base() : e.p2 ? e.p2->base() : e.p3->base());
      w.cidx = tile::field_index(e.pi ? e.ci->base() : e.p2 ? e.c2->base() : e.c3->base());
      w.point = e.point; w.xs = e.xs; w.ys = e.ys;
      w.cnx = e.cnx; w.cny = e.cny; w.nk = e.nk; w.fnk = e.fnk;
      wire.push_back(w);
    }
    wire_zone = spec_zone;
    const int head[2] = {int(wire.size()), spec_zone};
    for (int o = 1; o < tile::count(); ++o) {
      tile::send(o, head, sizeof head);
      tile::send(o, wire.data(), wire.size() * sizeof(Wire));
    }
    run_wire();
    return;
  }
  // feedback()'s bounds: the nest's interior on the parent without spec_zone rows (fine ide = nx + 1)
  for (const FbPair& e : it->second) {
    const int istag = e.xs ? 0 : 1, jstag = e.ys ? 0 : 1;
    const int ci0 = std::max(ipos + spec_zone, 1), ci1 = std::min(ipos + cg.nx / ratio - istag - spec_zone, e.cnx);
    const int cj0 = std::max(jpos + spec_zone, 1), cj1 = std::min(jpos + cg.ny / ratio - jstag - spec_zone, e.cny);
    const Range3D r{ci0 - 1, ci1, cj0 - 1, cj1, 0, e.nk};
    if (e.pi) {
      parallel_for(r, KFeedbackInt{e.pi->view(), e.ci->cview(), ipos, jpos, ratio, ratio, e.point});
    } else if (e.p2) {
      using K = KFeedbackReal<View2<real>, View2<const real>>;
      parallel_for(r, K{e.p2->view(), e.c2->cview(), ipos, jpos, ratio, ratio, e.fnk, e.point, e.xs, e.ys});
    } else {
      using K = KFeedbackReal<View3<real>, View3<const real>>;
      parallel_for(r, K{e.p3->view(), e.c3->cview(), ipos, jpos, ratio, ratio, e.fnk, e.point, e.xs, e.ys});
    }
  }
}

void WrfHistory::landuse_phy_init(const std::vector<double>& lu, const std::vector<double>& xice,
                                  const std::vector<double>& snowc, const std::vector<double>& albbck_in,
                                  const std::vector<double>& snoalb_in) {
  const LanduseInit li = landuse_init(lu_.tables, lu_.mminlu, lu_.julday, lu_.cen_lat, lu_.iswater, lu_.isice, lu, xice,
                                      snowc, lu_.fractional_seaice, lu_.usemonalb, albbck_in, snoalb_in);
  auto rl = [](const std::vector<double>& v) {  // WRF REAL
    std::vector<double> r(v.size());
    for (std::size_t p = 0; p < v.size(); ++p) r[p] = double(real(v[p]));
    return r;
  };
  if (!m_.suite) {
    phy_init_["ALBBCK"] = rl(li.albbck); phy_init_["ALBEDO"] = rl(li.albedo); phy_init_["ZNT"] = rl(li.z0);
    phy_init_["EMISS"] = rl(li.emiss); phy_init_["Z0"] = rl(li.z0); phy_init_["EMBCK"] = rl(li.embck);
    phy_init_["MAVAIL"] = rl(li.mavail);
  }
  phy_init_["THC"] = rl(li.thc);
  phy_init_["LU_STATE"] = rl(li.lu_state);
  phy_init_["LANDUSE_ISICE"] = {double(lu_.isice)};
  phy_init_["LANDUSE_LUCATS"] = {double(li.lucats)};
  phy_init_["LANDUSE_LUSEAS"] = {double(li.luseas)};
  phy_init_["LANDUSE_ISN"] = {double(li.isn)};
}

void WrfHistory::phy_init_after_feedback() {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  if (lu_.tables.empty()) return;
  const Grid& g = m_.g;
  const std::size_t n2 = std::size_t(g.nx) * g.ny;
  const std::vector<std::size_t> d2 = {std::size_t(g.ny), std::size_t(g.nx)};
  // the fed-back LU_INDEX, SEAICE and SNOWC (the model's fields or the history's fed_)
  std::vector<double> lu, xice, snowc, albbck_in, snoalb_in;
  if (!value("LU_INDEX", "lu_index", d2, lu) || !value("SEAICE", "xice", d2, xice)) return;
  if (!value("SNOWC", "snowc", d2, snowc)) snowc.assign(n2, 0.0);
  if (lu_.usemonalb && !(value("ALBBCK", "albbck", d2, albbck_in) && value("SNOALB", "snoalb", d2, snoalb_in)))
    throw std::runtime_error("usemonalb: the nest's parent lacks ALBBCK or SNOALB");
  landuse_phy_init(lu, xice, snowc, albbck_in, snoalb_in);
}

void WrfHistory::phy_init_from_restart(const std::string& wrfrst_path) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  int id;
  if (nc_open(wrfrst_path.c_str(), NC_NOWRITE, &id) != NC_NOERR)
    throw std::runtime_error("cannot open the restart file " + wrfrst_path);
  // what wrf.exe computes again on a restart whatever the file says: phy_init's STEPRA / STEPBL / STEPCU / STEPFG
  // (ra_init, bl_init, cu_init, fg_init: nint(*DT*60./DT)) and LANDUSE_ISICE (isice, module_physics_init.F:1190),
  // start_em's lbc_fcx_gcx (FCX, GCX: start_em.F:365)
  static const std::set<std::string> recomputed = {"STEPRA", "STEPBL", "STEPCU", "STEPFG", "LANDUSE_ISICE", "FCX",
                                                   "GCX"};
  for (auto& [name, v] : phy_init_) {
    if (recomputed.count(name)) continue;
    int vid, nd, dims[NC_MAX_VAR_DIMS];
    if (nc_inq_varid(id, name.c_str(), &vid) != NC_NOERR || nc_inq_varndims(id, vid, &nd) != NC_NOERR ||
        nc_inq_vardimid(id, vid, dims) != NC_NOERR)
      continue;
    std::size_t n = 1;
    for (int d = 0; d < nd; ++d) {
      std::size_t len = 0;
      nc_inq_dimlen(id, dims[d], &len);
      n *= len;
    }
    if (n != v.size()) continue;
    std::vector<double> f(n);
    if (nc_get_var_double(id, vid, f.data()) != NC_NOERR)
      throw std::runtime_error(wrfrst_path + ": cannot read " + name);
    v = std::move(f);
    // med_nest_initial of a restart feeds nothing back (input_restart only): the file's value, not that of the
    // initial feedback (a two-way parent; TOPOSLPX, SLOPE, CTOPO, ...)
    fed_.erase(name);
  }
  // med_nest_initial of a restart: parent%ht_coarse = parent%ht, the file's HGT (mediation_integrate.F:908), not the
  // terrain the initial feedback left (which differs where the run that wrote the file fed back and this one does
  // not: feedback changed at the restart)
  if (fed_.count("HT_COARSE")) {
    int vid, nd, dims[NC_MAX_VAR_DIMS];
    std::vector<double>& hc = fed_["HT_COARSE"];
    std::size_t n = 1;
    if (nc_inq_varid(id, "HGT", &vid) == NC_NOERR && nc_inq_varndims(id, vid, &nd) == NC_NOERR &&
        nc_inq_vardimid(id, vid, dims) == NC_NOERR) {
      for (int d = 0; d < nd; ++d) {
        std::size_t len = 0;
        nc_inq_dimlen(id, dims[d], &len);
        n *= len;
      }
      std::vector<double> f(n);
      if (n == hc.size() && nc_get_var_double(id, vid, f.data()) == NC_NOERR) hc = std::move(f);
    }
  }
  nc_close(id);
}

void WrfHistory::restart_slopes() {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  start_em_slopes();
  for (const char* f : {"TOPOSLPX", "TOPOSLPY", "LAP_HGT", "SLOPE", "SLP_AZI"}) fed_.erase(f);
}

void WrfHistory::start_domain_ctopo() {
  // a decomposed run: the writer's code (fed_ is the writer's)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  for (const char* f : {"CTOPO", "CTOPO2"}) fed_.erase(f);  // phy_init_'s 1 (a resumed run: its restart file's)
}

void WrfHistory::keep_ht_coarse() {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  const Grid& g = m_.g;
  for (const wrf_io::OutVar& v : fb_schema_->restart_vars(*wc_, g.nx + 1, g.ny + 1, g.nz + 1, int(sizeof(real))))
    if (v.name == "HT_COARSE") {
      std::vector<double> h;
      if (value("HGT", "ht", v.dimlens, h)) fed_[v.name] = std::move(h);
    }
}

void WrfHistory::queue_feedback_from(WrfHistory& child, int ipos, int jpos, int ratio) {
  // a -DMOVE_NESTS build rewrites NEST_POS from the terrain of this feedback; a moving nest's fields change
  if (tile::tiled() || move_build_) {
    feedback_from(child, ipos, jpos, ratio);
    return;
  }
  for (auto it = queued_fb_.begin(); it != queued_fb_.end(); ++it)
    if (it->child == &child) {
      queued_fb_.erase(it);
      break;
    }
  queued_fb_.push_back({&child, ipos, jpos, ratio});
}

void WrfHistory::run_queued_feedback() {
  if (queued_fb_.empty()) return;
  std::vector<QueuedFeedback> q;
  q.swap(queued_fb_);  // feedback_from's own reads find the queue empty
  for (const QueuedFeedback& e : q) feedback_from(*e.child, e.ipos, e.jpos, e.ratio);
}

void WrfHistory::feedback_from(WrfHistory& child, int ipos, int jpos, int ratio) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  // the child's own queued feedback first (a nest of the child): its fields are read below, as when every
  // feedback ran at once
  child.run_queued_feedback();
  const Grid& cg = child.m_.g;
  // history and restart fields (the restart stream carries more of them)
  FeedbackCache& fc = feedback_cache();
  const int spec_zone = std::max(1, wc_->integer("spec_zone"));
  for (std::size_t iv = 0; iv < fc.vars.size(); ++iv) {
    const wrf_io::OutVar& v = fc.vars[iv];
    if (v.name == "HT_COARSE") {  // med_feedback_domain: parent%ht_coarse = parent%ht (before the feedback)
      // the terrain after it: the same as before for a stationary nest; a -DMOVE_NESTS build keeps it before the
      // feedback (the nest driver's keep_ht_coarse)
      std::vector<double> h;
      if (!move_build_ && value("HGT", "ht", v.dimlens, h)) fed_[v.name] = std::move(h);
      continue;
    }
    if (!v.var || v.var->nest_up.empty() || v.dimlens.size() < 2) continue;
    const std::string fn = v.var->nest_up.substr(0, v.var->nest_up.find(':'));
    // whether value() takes it from the model depends on the configuration only (the fields' names and extents):
    // asked once
    if (fc.model[iv] < 0) {
      std::vector<double> tmp;
      model_only_ = true;
      fc.model[iv] = value(v.name, v.var->varname, v.dimlens, tmp) ? 1 : 0;
      model_only_ = false;
    }
    if (fc.model[iv]) continue;  // the model feeds back its own fields
    std::vector<double> c;
    // med_feedback_domain: grid%nest_mask = 0. before each nest's feedback (mediation_feedback_domain.F:115), so
    // NEST_MASK marks the last nest fed back only (NEST_POS keeps every sibling's)
    if (v.name == "NEST_MASK" || !value(v.name, v.var->varname, v.dimlens, c))
      c.assign([&] { std::size_t n = 1; for (auto l : v.dimlens) n *= l; return n; }(), 0.0);
    const bool xs = v.stagger == "X", ys = v.stagger == "Y";
    std::vector<std::size_t> cd = v.dimlens;
    cd[cd.size() - 1] = std::size_t(cg.nx + (xs ? 1 : 0));
    cd[cd.size() - 2] = std::size_t(cg.ny + (ys ? 1 : 0));
    std::vector<double> f;
    if (!child.value(v.name, v.var->varname, cd, f)) {
      if (fn != "mark_domain") continue;
      f.assign(cd.size() == 3 ? cd[0] * cd[1] * cd[2] : cd[0] * cd[1], 0.0);  // mark_domain reads no fine values
    }
    const int nk = v.dimlens.size() == 3 ? int(v.dimlens[0]) : 1;
    feedback(fn, c, int(v.dimlens.back()), int(v.dimlens[v.dimlens.size() - 2]), f, int(cd.back()),
             int(cd[cd.size() - 2]), nk, ipos, jpos, ratio, ratio, xs, ys, spec_zone, cg.nx + 1, cg.ny + 1);
    if (move_build_ && v.name == "NEST_POS" && v.dimlens.size() == 2) {
      // med_nest_feedback with -DMOVE_NESTS (share/mediation_integrate.F:1052-1069): over the parent's patch,
      // nest_pos = ht*1.5 + 1000. where mark_domain left 9021000., else ht + 500. where ht /= 0., else 0.
      std::vector<double> ht;
      if (!value("HGT", "ht", v.dimlens, ht)) throw std::runtime_error("NEST_POS: the parent's HGT");
      for (std::size_t q = 0; q < c.size(); ++q) {
        const real h = real(ht[q]);
        if (real(c[q]) == real(9021000.)) c[q] = double(h * real(1.5) + real(1000.));
        else if (h != real(0.)) c[q] = double(h + real(500.));
        else c[q] = 0.;
      }
    }
    fed_[v.name] = std::move(c);
  }
}

wrf_io::DomainAtts WrfHistory::domain_atts() {
  const Grid& g = m_.g;
  wrf_io::DomainAtts d;
  d.title = " OUTPUT FROM CPPWRF V4.8.0 MODEL";
  d.unverified_options = unverified_;
  d.start_date = restart_sec_ > 0 ? wrf_io::add_seconds(start_date_, std::lround(restart_sec_)) : start_date_;
  d.gmt_date = start_date_;
  d.simulation_start_date = start_date_;
  d.ide = g.nx + 1; d.jde = g.ny * jrep_ + 1; d.kde = g.nz + 1;
  d.grid_id = wc_->domain();
  d.parent_id = wc_->integer("parent_id"); d.i_parent_start = wc_->integer("i_parent_start");
  d.j_parent_start = wc_->integer("j_parent_start"); d.parent_grid_ratio = wc_->integer("parent_grid_ratio");
  // output_wrf.F:312-315: the namelist values of every domain (d01's parent_id may be 0 or 1, check_a_mundo); a
  // moved nest's are the move's (WRF dmpar: nl_set_i/j_parent_start in med_nest_move)
  if (i_parent_start_ > 0) d.i_parent_start = i_parent_start_;
  if (j_parent_start_ > 0) d.j_parent_start = j_parent_start_;
  d.dt = g.dt;
  if (m_.adapt) {
    d.adaptive = true;
    d.adapt_dt_start = m_.adapt->starting_time_step();
    d.adapt_dt_max = m_.adapt->max_time_step();
    d.adapt_dt_min = m_.adapt->min_time_step();
  }
  d.real_bytes = int(sizeof(real));
  d.ideal = wrfinput_id_ < 0;
  if (wrfinput_id_ >= 0) {  // grid metadata of the input file
    auto gatt_d = [&](const char* a, double def) {
      double v = def;
      nc_get_att_double(wrfinput_id_, NC_GLOBAL, a, &v);
      return v;
    };
    auto gatt_i = [&](const char* a, int def) {
      int v = def;
      nc_get_att_int(wrfinput_id_, NC_GLOBAL, a, &v);
      return v;
    };
    for (const char* a : {"CEN_LAT", "CEN_LON", "TRUELAT1", "TRUELAT2", "MOAD_CEN_LAT", "STAND_LON", "POLE_LAT", "POLE_LON"})
      d.proj[a] = gatt_d(a, 0);
    d.map_proj = gatt_i("MAP_PROJ", 0);
    std::size_t len = 0;
    if (nc_inq_attlen(wrfinput_id_, NC_GLOBAL, "MMINLU", &len) == NC_NOERR) {
      std::string s(len, ' ');
      nc_get_att_text(wrfinput_id_, NC_GLOBAL, "MMINLU", s.data());
      d.mminlu = s;
    }
    d.num_land_cat = gatt_i("NUM_LAND_CAT", 21); d.iswater = gatt_i("ISWATER", 17); d.islake = gatt_i("ISLAKE", -1);
    d.isice = gatt_i("ISICE", 15); d.isurban = gatt_i("ISURBAN", 13); d.isoilwater = gatt_i("ISOILWATER", 14);
    wc_->set("num_land_cat", std::to_string(d.num_land_cat));
    // input_wrf: config_flags%gmt/julyr/julday from the input file (real.exe's geth_julgmt), else the namelist's
    d.have_julgmt = true;
    d.gmt = gatt_d("GMT", wc_->num("gmt"));
    d.julyr = gatt_i("JULYR", wc_->integer("julyr"));
    d.julday = gatt_i("JULDAY", wc_->integer("julday"));
  } else {  // ideal: no land-use attributes (the namelist defaults)
    d.mminlu = "";
    d.iswater = d.islake = d.isice = d.isurban = d.isoilwater = 0;
    // ideal.exe writes the namelist's gmt / julyr / julday (Registry defaults 0, 0, 1)
    d.have_julgmt = true;
    d.gmt = wc_->num("gmt");
    d.julyr = wc_->integer("julyr");
    d.julday = wc_->integer("julday");
  }
  return d;
}

std::string WrfHistory::date_of(double time_sec) const {
  // the clock: wrf_timetoa of the time's whole seconds
  return has_exact_ ? wrf_io::add_seconds(start_date_, long(exact_.S)) : wrf_io::add_seconds(start_date_, std::lround(time_sec));
}

void WrfHistory::write_restart(long step, double time_sec, double history_interval_s, double history_ref_s,
                               double restart_secs_to_ring, double auxinput4_ref_s) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  step_ = step;
  time_sec_ = time_sec;
  const std::string date = date_of(time_sec);
  std::filesystem::create_directories(out_dir_);
  const std::string path = out_dir_ + "/" + wrf_io::stream_filename(rst_outname_, std::stoi(domain_tag_.substr(1)), date);
  last_path_ = path;
  const Grid& g = m_.g;
  wrf_io::DomainAtts d = domain_atts();
  // output_wrf restart_only: the alarms WRF created (all but 26 and 54) at this time; the history alarm has
  // just rung (or rings every history_interval), the restart alarm is ringing, 55 counts from the run's start
  // the time's whole seconds: output_wrf's WRFU_TimeIntervalGet(curtime - PrevRingTime, S=) truncates the fraction
  // of the exact clock (a time step of 60 / 11 s: 114 6/11 s is 114, not 115)
  const long el = has_exact_ ? long(exact_.S) : std::lround(time_sec);
  // d01's boundary alarm at a boundary time: med_restart_out runs before med_latbound_in reads the next boundary
  // values, so the alarm is ringing, and the step before set just_read_boundary = Is_alarm_tstep (solve_em.F:5103)
  const bool specified = g.bc_x == BC::Specified || g.bc_y == BC::Specified;
  bool bdy_due = false;
  if (d.grid_id == 1 && specified) {
    const double iv = wc_->num("interval_seconds"), eps = 1e-6 * g.dt;
    bdy_due = iv > 0 && std::floor((time_sec + eps) / iv) > std::floor((time_sec - g.dt + eps) / iv);
  }
  phy_init_["WE_JUST_D01_LBC"] = {bdy_due ? 1.0 : 0.0};
  for (int a = 1; a <= 55; ++a) {
    if (a == 26 || a == 54 || (a == 52 && d.grid_id > 1)) continue;  // nests have no boundary alarm
    char n1[40], n2[40];
    std::snprintf(n1, sizeof n1, "WRF_ALARM_ISRINGING_%02d", a);
    std::snprintf(n2, sizeof n2, "WRF_ALARM_SECS_TIL_NEXT_RING_%02d", a);
    int ring = 0, secs = 1700000000;
    if (a == 1 && hist_alarm_ring_ >= 0) {  // the adaptive time step: the history alarm by time (DomainRunner)
      ring = hist_alarm_ring_;
      secs = int(hist_alarm_secs_);
    } else if (a == 1 && history_interval_s > 0) {
      const long iv = std::lround(history_interval_s), since = el - std::lround(history_ref_s);
      secs = int(iv - since % iv);  // interval - (time - PrevRingTime)
      // the last step: med_restart_out runs before med_last_solve_io writes that frame
      // nests: med_restart_out of the parent runs before the nest's next med_before_solve_io turns it off
      if ((step == m_.nsteps || d.grid_id > 1) && since % iv == 0) ring = 1;
    } else if (a >= 2 && a <= 25 && aux_.count(a - 1) && aux_.at(a - 1).iv_s > 0) {
      // AUXHISTN_ALARM (N = a - 1): med_before_solve_io handles it as the history alarm
      const AuxStream& ax = aux_.at(a - 1);
      const long iv = std::lround(ax.iv_s), since = el - std::lround(ax.ref_s);
      secs = int(iv - since % iv);
      if ((step == m_.nsteps || d.grid_id > 1) && since % iv == 0) ring = 1;
    } else if (a == 30 && auxinput4_interval_s_ > 0) {
      const long iv = std::lround(auxinput4_interval_s_), since = el - std::lround(auxinput4_ref_s);
      // a resumed run before its first ring: ESMF_ClockAddAlarm set PrevRingTime to the alarm's first RingTime,
      // the restart time, and input_wrf's WRFU_AlarmSet leaves it (ESMF_Clock.F90:767)
      secs = int(since < 0 ? iv - (el - std::lround(restart_sec_)) : iv - since % iv);
      // d01 reads (and turns it off) before med_restart_out; at the last step and on nests it is still ringing
      if ((step == m_.nsteps || d.grid_id > 1) && since >= 0 && since % iv == 0) ring = 1;
    } else if (a == 36 && aux10_iv_s_ > 0) {  // AUXINPUT10_ALARM (grid_fdda), as the auxinput4 alarm
      const long iv = std::lround(aux10_iv_s_), since = el - std::lround(aux10_ref_s_);
      // PrevRingTime: the last ring up to the alarm's StopTime (no ring after it)
      long last = el;
      if (aux10_stop_s_ >= 0 && el > std::lround(aux10_stop_s_)) last = std::lround(aux10_stop_s_);
      const long lsince = last - std::lround(aux10_ref_s_);
      secs = int(lsince < 0 ? iv - (el - std::lround(restart_sec_)) : iv - (el - (last - lsince % iv)));
      if ((step == m_.nsteps || d.grid_id > 1) && since >= 0 && since % iv == 0 && last == el) ring = 1;
    } else if (a == 51) {
      ring = rst_ringing_;
      secs = int(std::lround(restart_secs_to_ring));
    } else if (a == 52) {
      // set_timekeeping creates d01's boundary alarm ringing; only med_latbound_in of a specified boundary (real
      // data) turns it off
      ring = specified && !bdy_due ? 0 : 1;
    } else if (a == 55) {  // created at the start of this run (the restart time of a resumed run)
      // interval 0 - (time - start).S: WRFU_TimeIntervalGet's S truncates the fraction (an adaptive time step's
      // restart time, a time_step_fract run), it does not round
      const long whole = has_exact_ ? long(exact_.S) : el;
      secs = int(-(whole - std::lround(restart_sec_)));
    }
    d.restart_alarms.push_back({n1, ring});
    d.restart_alarms.push_back({n2, secs});
  }
  std::vector<wrf_io::OutVar> vars = schema_->restart_vars(*wc_, g.nx + 1, g.ny * jrep_ + 1, g.nz + 1, int(sizeof(real)));
  for (wrf_io::OutVar& v : vars)
    if (v.name == "XTIME") {
      std::string sd = start_date_.substr(0, 19);
      sd[10] = ' ';
      v.desc = v.units = "minutes since " + sd;
    }
  wrf_io::StreamFile f(path, std::move(vars), *wc_, d, wrf_io::Stream::restart, !wc_->logical("use_netcdf_classic"));
  f.write(date, [&](const wrf_io::OutVar& v, std::vector<double>& out) {
    return out_value(v, out);
  });
}

void WrfHistory::write(long step, double time_sec) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  step_ = step;
  time_sec_ = time_sec;
  const std::string date = date_of(time_sec);
  // DT: grid%dt when the file is opened (the netCDF I/O keeps the attributes of a file's first frame)
  if (!file_ || file_->writes() >= std::size_t(frames_per_outfile_)) {
    file_.reset();
    std::filesystem::create_directories(out_dir_);
    const std::string path = out_dir_ + "/" + wrf_io::stream_filename(hist_outname_, std::stoi(domain_tag_.substr(1)), date);
    hist_path_ = path;
    const Grid& g = m_.g;
    const wrf_io::DomainAtts d = domain_atts();
    std::vector<wrf_io::OutVar> vars = schema_->history_vars(*wc_, g.nx + 1, g.ny * jrep_ + 1, g.nz + 1, int(sizeof(real)));
    for (wrf_io::OutVar& v : vars)
      if (v.name == "XTIME") {  // output_wrf: minutes since the simulation start
        std::string sd = start_date_.substr(0, 19);
        sd[10] = ' ';
        v.desc = v.units = "minutes since " + sd;
      }
    file_ = std::make_unique<wrf_io::StreamFile>(path, std::move(vars), *wc_, d, wrf_io::Stream::history,
                                                 !wc_->logical("use_netcdf_classic"));
  }
  last_path_ = hist_path_;
  file_->write(date, [&](const wrf_io::OutVar& v, std::vector<double>& out) {
    return out_value(v, out);
  });
  t_snap_.erase(t_snap_.begin(), t_snap_.lower_bound(step));
  p_hyd_snap_.erase(p_hyd_snap_.begin(), p_hyd_snap_.lower_bound(step));
}

void WrfHistory::set_auxhist_alarm(int stream, double interval_s, double ref_s) {
  aux_[stream].iv_s = interval_s;
  aux_[stream].ref_s = ref_s;
}

// p_lev_diags / z_lev_diags: the fields of the frame's step. Step 0: start_em's pld / zld (t = t_2, p_hyd = p + pb,
// p_hyd_w of start_em from the terrain); later: diagnostics_driver's at the end of the step (t = th_phy_m_t0, the
// step's phy_prep p_hyd / p_hyd_w). The model computes a frame's fields where they are written (an auxhist interval
// that is a multiple of the time step from the start of a single-domain run: diagnostics_driver computes them at
// that step's end, MOD(NINT(curr_secs2 + dt), NINT(interval)) = 0)
bool WrfHistory::plz_value(const std::string& name, std::size_t n, std::vector<double>& out) {
  static const std::vector<std::string> pl = {"P_PL", "U_PL", "V_PL", "T_PL", "RH_PL", "GHT_PL", "S_PL", "TD_PL", "Q_PL"};
  static const std::vector<std::string> zl = {"Z_ZL", "U_ZL", "V_ZL", "T_ZL", "RH_ZL", "GHT_ZL", "S_ZL", "TD_ZL", "Q_ZL",
                                              "P_ZL"};
  const bool is_pl = plz_.p_lev_diags == 1 && std::find(pl.begin(), pl.end(), name) != pl.end();
  const bool is_zl = plz_.z_lev_diags == 1 && std::find(zl.begin(), zl.end(), name) != zl.end();
  if (!is_pl && !is_zl) return false;
  if (plz_step_ != step_) {
    const Grid& g = m_.g;
    const std::size_t nx = std::size_t(g.nx), ny = std::size_t(g.ny), nz = std::size_t(g.nz);
    PlzInput in;
    in.nx = g.nx; in.ny = g.ny; in.nz = g.nz;
    auto get = [&](const char* nm, const char* var, std::vector<std::size_t> dims, std::vector<double>& v) {
      if (!value(nm, var, dims, v)) throw std::runtime_error(std::string("p_lev_diags / z_lev_diags: no ") + nm);
    };
    get("U", "u_2", {nz, ny, nx + 1}, in.u);
    get("V", "v_2", {nz, ny + 1, nx}, in.v);
    if (step_ == 0) get("THM", "t_2", {nz, ny, nx}, in.t);  // start_em passes grid%t_2
    else get("T", "th_phy_m_t0", {nz, ny, nx}, in.t);
    get("QVAPOR", "qv", {nz, ny, nx}, in.qv);
    get("PH", "ph_2", {nz + 1, ny, nx}, in.zp);
    get("PHB", "phb", {nz + 1, ny, nx}, in.zb);
    get("P", "p", {nz, ny, nx}, in.pp);
    get("PB", "pb", {nz, ny, nx}, in.pb);
    get("P_HYD", "p_hyd", {nz, ny, nx}, in.p);
    get("HGT", "ht", {ny, nx}, in.ht);
    if (step_ == 0) {  // start_em.F:861-871 (a real-data run): p_hyd_w from p_surf of the terrain
      std::vector<double> t00v, p00v, av;
      if (!from_wrfinput("T00", 1, t00v) || !from_wrfinput("P00", 1, p00v) || !from_wrfinput("TLP", 1, av))
        throw std::runtime_error("p_lev_diags / z_lev_diags: the wrfinput's T00, P00, TLP are needed");
      const dyn::BaseState& b = *m_.base;
      const real t00 = real(t00v[0]), p00 = real(p00v[0]), a = real(av[0]), p_top = real(b.p_top);
      const real gr = real(cst::g), r_d = real(cst::r_d);
      in.pw.assign((nz + 1) * ny * nx, 0.0);
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i) {
          const real ht = real(in.ht[j * nx + i]);
          const real p_surf = p00 * libm::exp(-t00 / a + libm::pow((t00 / a) * (t00 / a) - real(2.) * gr * ht / a / r_d,
                                                                   real(0.5)));
          real w = real(in.pp[j * nx + i]) + real(b.c3f[0]) * (p_surf - p_top) + real(b.c4f[0]) + p_top;
          in.pw[j * nx + i] = double(w);
          for (std::size_t k = 1; k <= nz; ++k) {
            const std::size_t m = ((k - 1) * ny + j) * nx + i;
            w = real(2.) * (real(in.pp[m]) + real(in.pb[m])) - w;
            in.pw[(k * ny + j) * nx + i] = double(w);
          }
        }
    } else {
      if (!m_.suite || !copy_field(m_.suite->prep.p_hyd_w, {nz + 1, ny, nx}, in.pw))
        throw std::runtime_error("p_lev_diags / z_lev_diags need the column physics (phy_prep's p_hyd_w)");
    }
    plz_out_.clear();
    if (plz_.p_lev_diags == 1) pld(in, plz_, plz_out_);
    if (plz_.z_lev_diags == 1) zld(in, plz_, plz_out_);
    plz_step_ = step_;
  }
  auto it = plz_out_.find(name);
  if (it == plz_out_.end() || it->second.size() != n) return false;
  out = it->second;
  return true;
}

// output_wrf treats the auxiliary history streams as the history (global attributes of history_only) except
// adjust_output_times; the variables are those of stream h:N (Registry hN, iofields_filename)
void WrfHistory::write_auxhist(int stream, long step, double time_sec) {
  // a decomposed run: the writer's code; the other workers answer its requests for the fields (tile::Service)
  const tile::Service svc;
  if (svc.served()) return;
  run_queued_feedback();
  step_ = step;
  time_sec_ = time_sec;
  const std::string date = date_of(time_sec);
  AuxStream& ax = aux_[stream];
  const std::string sn = std::to_string(stream);
  const int frames = std::max(1, wc_->integer("frames_per_auxhist" + sn));
  if (!ax.file || ax.file->writes() >= std::size_t(frames)) {
    ax.file.reset();
    std::filesystem::create_directories(out_dir_);
    const std::string path = out_dir_ + "/" + wrf_io::stream_filename(wc_->get("auxhist" + sn + "_outname"),
                                                                      std::stoi(domain_tag_.substr(1)), date);
    ax.path = path;
    const Grid& g = m_.g;
    std::vector<wrf_io::OutVar> vars = schema_->stream_vars(*wc_, g.nx + 1, g.ny * jrep_ + 1, g.nz + 1, int(sizeof(real)),
                                                            stream / 31, stream % 31);
    for (wrf_io::OutVar& v : vars)
      if (v.name == "XTIME") {
        std::string sd = start_date_.substr(0, 19);
        sd[10] = ' ';
        v.desc = v.units = "minutes since " + sd;
      }
    wrf_io::DomainAtts da = domain_atts();
    da.auxhist = stream;
    ax.file = std::make_unique<wrf_io::StreamFile>(path, std::move(vars), *wc_, da, wrf_io::Stream::history,
                                                   !wc_->logical("use_netcdf_classic"));
  }
  last_path_ = ax.path;
  ax.file->write(date, [&](const wrf_io::OutVar& v, std::vector<double>& out) {
    return out_value(v, out);
  });
}

// ---------------------------------------------------------------- moving nests (cases/nest_move.hpp)

void WrfHistory::nest_pos_input(std::size_t n, std::vector<double>& out) {
  // grid%nest_pos = grid%ht; where ( grid%nest_pos .gt. 0 ) grid%nest_pos = grid%nest_pos + 500. at the input of
  // the domain (the wrfinput terrain, before a nest's blending)
  if (!from_wrfinput("HGT", n, out)) out.assign(n, 0.0);
  for (double& x : out) {
    const real h = real(x);
    x = h > real(0) ? double(h + real(500.)) : double(h);
  }
}

bool WrfHistory::moved_value(const std::string& name, std::size_t n, std::vector<double>& out) const {
  auto vn = moved_varname_.find(name);
  if (vn == moved_varname_.end()) return false;
  const MoveArray& a = moved_.at(vn->second);
  const Layout& L = a.L;
  const std::size_t nk = std::size_t(std::max(1, L.nz)), nj = std::size_t(L.ny), ni = std::size_t(L.nx);
  if (nk * nj * ni != n) return false;
  out.resize(n);
  for (std::size_t k = 0; k < nk; ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i)
        out[(k * nj + j) * ni + i] = double(a.v[L.index(int(i), int(j), int(k))]);
  return true;
}

namespace {
// a Layout of grid g for a history field of NetCDF extents dims ([nk,] nj, ni) and stagger "X" / "Y" / ""
bool move_layout(const Grid& g, const std::vector<std::size_t>& dims, const std::string& stagger, Layout& L) {
  if (dims.size() != 2 && dims.size() != 3) return false;
  const Stagger s = stagger == "X" ? Stagger::U : stagger == "Y" ? Stagger::V : Stagger::M;
  L = Layout::make(g, s, dims.size() == 3 ? 3 : 2);
  if (std::size_t(L.nx) != dims.back() || std::size_t(L.ny) != dims[dims.size() - 2]) return false;
  if (dims.size() == 3) {
    L.nz = int(dims[0]);
    L.total = std::size_t(L.sk) * std::size_t(L.nz);
  }
  return true;
}
}  // namespace

void WrfHistory::move_begin() {
  if (!moved_.empty()) return;
  run_queued_feedback();
  FeedbackCache& fc = feedback_cache();
  const Grid& g = m_.g;
  for (std::size_t iv = 0; iv < fc.vars.size(); ++iv) {
    const wrf_io::OutVar& v = fc.vars[iv];
    if (!v.var || v.dimlens.size() < 2 || moved_.count(v.var->varname)) continue;
    Layout L;
    if (!move_layout(g, v.dimlens, v.stagger, L)) continue;
    std::vector<double> tmp;
    model_only_ = true;
    const bool model = value(v.name, v.var->varname, v.dimlens, tmp);
    model_only_ = false;
    if (model) continue;
    std::vector<double> cur;
    if (!value(v.name, v.var->varname, v.dimlens, cur)) {
      std::size_t n = 1;
      for (auto l : v.dimlens) n *= l;
      cur.assign(n, 0.0);  // WRF's initial 0 (a field no input sets)
    }
    MoveArray a;
    a.name = v.name;
    a.L = L;
    a.v.assign(L.total, real(0));
    const std::size_t nk = std::size_t(std::max(1, L.nz)), nj = std::size_t(L.ny), ni = std::size_t(L.nx);
    for (std::size_t k = 0; k < nk; ++k)
      for (std::size_t j = 0; j < nj; ++j)
        for (std::size_t i = 0; i < ni; ++i) a.v[L.index(int(i), int(j), int(k))] = real(cur[(k * nj + j) * ni + i]);
    moved_varname_[v.name] = v.var->varname;
    moved_.emplace(v.var->varname, std::move(a));
  }
}

namespace {
// a (k, j, i) array at the domain's points into a move array of layout L (the halo 0)
void to_move_array(const std::vector<double>& a, const Layout& L, std::vector<real>& v) {
  v.assign(L.total, real(0));
  const std::size_t nk = std::size_t(std::max(1, L.nz)), nj = std::size_t(L.ny), ni = std::size_t(L.nx);
  for (std::size_t k = 0; k < nk; ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i) v[L.index(int(i), int(j), int(k))] = real(a[(k * nj + j) * ni + i]);
}
}  // namespace

bool WrfHistory::move_t_source(MoveArray& out) {
  if (t_last_.empty()) return false;
  const Grid& g = m_.g;
  if (!move_layout(g, {std::size_t(g.nz), std::size_t(g.ny), std::size_t(g.nx)}, "", out.L)) return false;
  out.name = "T";
  to_move_array(t_last_, out.L, out.v);
  return true;
}

void WrfHistory::move_t_begin() {
  MoveArray a;
  if (!move_t_source(a)) throw std::runtime_error("moving nests: the nest has no th_phy_m_t0 of its last step");
  moved_["th_phy_m_t0"] = std::move(a);  // no moved_varname_: value("T") keeps reading the snapshots
}

void WrfHistory::move_t_end() {
  auto it = moved_.find("th_phy_m_t0");
  if (it == moved_.end()) return;
  const MoveArray& a = it->second;
  const Layout& L = a.L;
  const std::size_t nk = std::size_t(L.nz), nj = std::size_t(L.ny), ni = std::size_t(L.nx);
  t_last_.assign(nk * nj * ni, 0.0);
  for (std::size_t k = 0; k < nk; ++k)
    for (std::size_t j = 0; j < nj; ++j)
      for (std::size_t i = 0; i < ni; ++i) t_last_[(k * nj + j) * ni + i] = double(a.v[L.index(int(i), int(j), int(k))]);
  auto sn = t_snap_.find(t_last_step_);
  if (sn != t_snap_.end()) sn->second = t_last_;
  moved_.erase(it);
}

void WrfHistory::move_set_p_hyd(std::vector<double> p_hyd) {
  if (m_.suite || t_last_step_ < 0) return;  // with column physics P_HYD is the suite's field (the move sets it)
  auto it = p_hyd_snap_.find(t_last_step_);
  if (it != p_hyd_snap_.end()) it->second = std::move(p_hyd);
}

void WrfHistory::move_start_em() {
  if (moved_.empty()) return;
  const Grid& g = m_.g;
  const dyn::BaseState& b = *m_.base;
  const int nx = g.nx, ny = g.ny;
  std::vector<double> ht, mx, my, sa, ca;
  if (!copy_base(b.ht, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, ht)) return;
  const bool mapped = b.mapped;
  if (mapped) {
    copy_base(b.msftx, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, mx);
    copy_base(b.msfty, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, my);
    copy_base(b.sina, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, sa);
    copy_base(b.cosa, {std::size_t(ny), std::size_t(nx)}, nx, ny, 1, ca);
  }
  const bool px = wc_->logical("periodic_x"), py = wc_->logical("periodic_y");
  phys::driver::topo::Slopes t = phys::driver::topo::start_em_slopes(nx, ny, g.dx, g.dy, px, py, ht, mapped ? &mx : nullptr,
                                                                     mapped ? &my : nullptr, mapped ? &sa : nullptr,
                                                                     mapped ? &ca : nullptr);
  const std::pair<const char*, std::vector<double>*> f[] = {{"toposlpx", &t.toposlpx}, {"toposlpy", &t.toposlpy},
                                                            {"lap_hgt", &t.lap_hgt}, {"slope", &t.slope},
                                                            {"slp_azi", &t.slp_azi}};
  for (const auto& [vn, v] : f) {
    auto it = moved_.find(vn);
    if (it == moved_.end()) continue;
    MoveArray& a = it->second;
    if (a.L.nx != nx || a.L.ny != ny) continue;
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) a.v[a.L.index(i, j, 0)] = real((*v)[std::size_t(j) * nx + i]);
  }
}

WrfHistory::MoveArray* WrfHistory::move_array(const std::string& varname) {
  auto it = moved_.find(varname);
  return it == moved_.end() ? nullptr : &it->second;
}

void WrfHistory::move_shift(int px, int py) {
  for (auto& [vn, a] : moved_) {
    unsigned char* b = reinterpret_cast<unsigned char*>(a.v.data());
    if (px != 0) nest::move::shift_x(b, a.L, int(sizeof(real)), px);
    if (py != 0) nest::move::shift_y(b, a.L, int(sizeof(real)), py);
  }
}

bool WrfHistory::move_source(const std::string& varname, MoveArray& out) {
  FeedbackCache& fc = feedback_cache();
  for (const wrf_io::OutVar& v : fc.vars) {
    if (!v.var || v.var->varname != varname) continue;
    Layout L;
    if (!move_layout(m_.g, v.dimlens, v.stagger, L)) return false;
    std::vector<double> cur;
    if (!value(v.name, v.var->varname, v.dimlens, cur)) {
      std::size_t n = 1;
      for (auto l : v.dimlens) n *= l;
      cur.assign(n, 0.0);  // WRF's initial 0 (a field no input sets), as move_begin
    }
    out.name = v.name;
    out.L = L;
    out.v.assign(L.total, real(0));
    const std::size_t nk = std::size_t(std::max(1, L.nz)), nj = std::size_t(L.ny), ni = std::size_t(L.nx);
    for (std::size_t k = 0; k < nk; ++k)
      for (std::size_t j = 0; j < nj; ++j)
        for (std::size_t i = 0; i < ni; ++i)
          out.v[L.index(int(i), int(j), int(k))] = real(cur[(k * nj + j) * ni + i]);
    return true;
  }
  return false;
}

bool WrfHistory::schema_in_use(const std::string& varname) const {
  const wrf_io::SchemaVar* v = fb_schema_->find(varname);
  return v && fb_schema_->in_use(v->conds, *wc_);
}

std::vector<std::string> WrfHistory::schema_members(const std::string& array) const {
  std::vector<std::string> r;
  for (const wrf_io::SchemaMember* m : fb_schema_->members_in_use(array, *wc_))
    if (std::find(r.begin(), r.end(), m->member) == r.end()) r.push_back(m->member);
  return r;
}

char WrfHistory::schema_type(const std::string& varname) const {
  const wrf_io::SchemaVar* v = fb_schema_->find(varname);
  return v && !v->type.empty() ? v->type[0] : 0;
}


}  // namespace cppwrf::cases
#endif
