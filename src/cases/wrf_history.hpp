// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// wrfout_d0N history files as WRF v4.8.0 writes them: the history stream of the WRF I/O schema
// (data/wrf_schema) for this configuration, with WRF's dimensions, variables, attributes and global
// attributes. Values come from the model state (by WRF name); a variable the model does not carry keeps
// its wrfinput value (WRF reads it from the input stream and leaves it unchanged) or WRF's initial 0.
#ifdef CPPWRF_HAVE_NETCDF
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "cases/model.hpp"
#include "cases/plz_diags.hpp"
#include "core/wrf_time.hpp"
#include "io/config.hpp"
#include "phys/driver/phy_prep.hpp"

namespace cppwrf::wrf_io {
struct DomainAtts;
struct OutVar;
class StreamFile;
class WrfSchema;
class WrfConfig;
class Namelist;
}  // namespace cppwrf::wrf_io

namespace cppwrf::cases {

class WrfHistory {
 public:
  // fields: model fields written under their (WRF lower-case) names
  WrfHistory(const io::Config& cfg, const Model& m, std::string out_dir, std::string domain_tag,
             std::string start_date, std::vector<const Field2*> fields2, std::vector<const Field3*> fields3);
  ~WrfHistory();
  // one history frame at model time time_sec after the start (step = WRF's itimestep)
  void write(long step, double time_sec);
  // one frame of the auxiliary history stream N (med_hist_out(AUXHISTN_ALARM): auxhistN_outname, frames_per_auxhistN;
  // the variables of stream h:N, Registry and iofields_filename)
  void write_auxhist(int stream, long step, double time_sec);
  void write_auxhist3(long step, double time_sec) { write_auxhist(3, step, time_sec); }
  // AUXHISTN_ALARM for the restart files (alarm N + 1): its interval and a time it rang, in seconds (interval 0: none)
  void set_auxhist_alarm(int stream, double interval_s, double ref_s);
  void set_auxhist3_alarm(double interval_s, double ref_s) { set_auxhist_alarm(3, interval_s, ref_s); }
  // grid_fdda: AUXINPUT10_ALARM for the restart files (alarm 36): its interval, a time it rang and its StopTime, in
  // seconds since the simulation start (interval 0: none; stop < 0: none)
  void set_auxinput10_alarm(double interval_s, double ref_s, double stop_s) {
    aux10_iv_s_ = interval_s;
    aux10_ref_s_ = ref_s;
    aux10_stop_s_ = stop_s;
  }
  // wrfrst_d0N_<date>: the restart stream at model time time_sec when the restart alarm rings (alarms from the
  // history alarm's interval and a time it rang, in seconds; the restart alarm's seconds to its next ring; a time the
  // sst_update alarm rang)
  void write_restart(long step, double time_sec, double history_interval_s, double history_ref_s,
                     double restart_secs_to_ring, double auxinput4_ref_s);
  // before step n of a frame that will be written: runs without column physics evaluate phy_prep as
  // first_rk_step_part1 does every step (P_HYD of the frame)
  void before_step(long n);
  // phy_prep of that step where first_rk_step_part1 runs it (RK stage 1, after rk_step_prep)
  void first_rk_prep();
  // after the solve of step n, before nest feedback changes the state: WRF's T (th_phy_m_t0) of the frame
  void after_solve(long n);
  // med_nest_feedback for the history fields the model does not carry (Registry u= functions)
  // med_feedback_domain for the column-physics state: every field of the parent's physics suite with a Registry
  // feedback function (copy_fcn / copy_fcnm / copy_fcni) takes the child's values inside the nest
  void feedback_physics(WrfHistory& child, int ipos, int jpos, int ratio);
  void feedback_from(WrfHistory& child, int i_parent_start, int j_parent_start, int ratio);
  // feedback_from of a parent step, run when the fields it sets are next read (an output, the nest's start): they
  // are output fields only. The interior a call sets is the nest's values alone and the rest keeps its values, so
  // the last call per nest, in the order of those last calls, sets what every call in turn sets; the nest does not
  // step between its last call and the run (each parent step queues it after the nest's steps). Without a
  // decomposition; a decomposed run feeds back at once.
  void queue_feedback_from(WrfHistory& child, int i_parent_start, int j_parent_start, int ratio);
  // med_nest_initial: parent%ht_coarse = parent%ht when a nest starts or restarts, with or without feedback
  // (share/mediation_integrate.F:789, 908)
  void keep_ht_coarse();
  // start_domain of a domain whose nest opened during the run (med_nest_initial: start_domain(nest), then
  // start_domain(parent)): start_em's slope arrays and laplacian again from the blended / fed-back terrain
  void restart_slopes();
  // med_nest_initial's start_domain(parent) after the feedback (start_em.F:1620-1621, topo_wind = 0, not a
  // restart): CTOPO = CTOPO2 = 1 again on a parent without column physics (the fed-back average of ones is
  // 1 + 1 ulp in double precision); the parent's frames before its first step's feedback hold 1, as WRF's
  void start_domain_ctopo();
  // med_nest_initial's start_domain(parent) after the feedback at the parent's first step (itimestep = 0:
  // start_em runs phy_init again, mediation_integrate.F:856, start_em.F:246-247, 1033): landuse_init's fields of
  // the history (THC; without column physics also ALBBCK, ALBEDO, ZNT, Z0, EMISS, EMBCK, MAVAIL) from the fed-back
  // LU_INDEX, SEAICE and SNOWC (the column physics' fields: phy_init_after_feedback in real_physics.cpp)
  void phy_init_after_feedback();
  // a run resumed from WRF's restart file: phy_init leaves these fields to the restart stream (its landuse_init is
  // in the IF(.not.restart) part, module_physics_init.F:1247-1439), so the history's phy_init values are the file's
  // (a parent's fed-back THC, LU_STATE, ... of the run that wrote it) where the file has them
  void phy_init_from_restart(const std::string& wrfrst_path);
  // a run resumed from a restart file at time_sec: START_DATE is the restart time
  void set_restart_time(double time_sec) { restart_sec_ = time_sec; }
  // the clock's exact time since the simulation start of the next write (Times = its whole seconds, XTIME =
  // minutesSinceSimulationStart; adaptive: the adaptive time step's clock, XTIME in real, else n fixed clock steps,
  // XTIME in double as before in the FP32 build), and the history alarm of the next write_restart (adaptive time step:
  // ringing, seconds to the next ring)
  void set_exact_time(const wrf_time::Interval& t, bool adaptive = true) {
    exact_ = t;
    has_exact_ = true;
    exact_adaptive_ = adaptive;
  }
  void set_history_alarm(int ring, long secs) { hist_alarm_ring_ = ring; hist_alarm_secs_ = secs; }
  // WRF_ALARM_ISRINGING_51 of the next write_restart: the domain's own restart alarm rang at that step (a nest's files
  // are written when domain 1's alarm rings, its own may not)
  void set_restart_ringing(int ring) { rst_ringing_ = ring; }
  // the file of the last write (write, write_auxhist3, write_restart), for the log
  const std::string& last_path() const { return last_path_; }

  // ---- moving nests (cases/nest_move.hpp) ----
  // a history field over the domain's memory (Layout of the domain's grid: the halo included)
  struct MoveArray {
    std::string name;  // the NetCDF name
    Layout L;
    std::vector<real> v;
  };
  // the fields of a wrf.exe built with -DMOVE_NESTS (a run with prescribed moves): NEST_POS is the terrain + 500 m at
  // the input (share/mediation_wrfmain.F:113-118, mediation_integrate.F:663-666) and med_nest_feedback rewrites it
  // after each feedback (mediation_integrate.F:1052-1069); the feedback of the history fields runs at once
  void set_move_build(bool on) { move_build_ = on; }
  bool move_build() const { return move_build_; }
  // the nest's position after a move: WRF dmpar's nl_set_i/j_parent_start (share/mediation_nest_move.F:165-186),
  // which output_wrf.F:312-315 writes as I_PARENT_START / J_PARENT_START
  void set_parent_start(int i, int j) {
    i_parent_start_ = i;
    j_parent_start_ = j;
  }
  // the end of step n of a moving run when no frame is due: grid%th_phy_m_t0 as after_solve takes it
  void move_track(long n);
  // a parent's grid%th_phy_m_t0 of its last solve over the domain's memory (the halo 0); false: none
  bool move_t_source(MoveArray& out);
  // a move: the last solve's th_phy_m_t0 as the move array "th_phy_m_t0" (shifted with the others, interpolated by
  // move_nest); move_t_end makes it the last solve's T again (the frame of that step, written after the move)
  void move_t_begin();
  void move_t_end();
  // start_domain after the move: P_HYD = p + pb of the last solve's frame (a run without column physics)
  void move_set_p_hyd(std::vector<double> p_hyd);
  // start_domain after the move (start_em.F:1574-1615): TOPOSLPX, TOPOSLPY, LAP_HGT, SLOPE, SLP_AZI from the moved
  // HGT, map factors and rotation over the whole domain
  void move_start_em();
  // the queued feedback of the history fields, run now (before a nest of this domain moves)
  void move_flush() { run_queued_feedback(); }
  // the first move of this domain: every history and restart field value() does not take from the model becomes a
  // move array, from its current values (the halo 0); afterwards value() reads it
  void move_begin();
  MoveArray* move_array(const std::string& varname);  // by the Registry name; nullptr: none
  void move_shift(int px, int py);                     // shift_domain_em on every move array
  // a field's current values (value(): the model's or not) over the domain's memory, the halo 0
  bool move_source(const std::string& varname, MoveArray& out);
  // the Registry variable is allocated in this configuration (its package), the 4-D array's members in use
  bool schema_in_use(const std::string& varname) const;
  std::vector<std::string> schema_members(const std::string& array) const;
  char schema_type(const std::string& varname) const;  // 'r', 'i', ... (0: unknown)

 private:
  // value() of a stream variable; ideal x-z runs repeat the model's row (WRF: e_sn = 3, two identical rows)
  bool out_value(const wrf_io::OutVar& v, std::vector<double>& out);
  bool value(const std::string& name, const std::string& varname, const std::vector<std::size_t>& dims,
             std::vector<double>& out);
  wrf_io::DomainAtts domain_atts();
  void start_em_slopes();
  // phy_init's landuse_init (module_physics_init.F) of the history's phy_init_ fields
  void landuse_phy_init(const std::vector<double>& lu, const std::vector<double>& xice, const std::vector<double>& snowc,
                        const std::vector<double>& albbck_in, const std::vector<double>& snoalb_in);
  bool from_wrfinput(const std::string& name, std::size_t n, std::vector<double>& out);

  // nest feedback: the Registry fields with a u= function (history and restart streams) and, per nest, the
  // parent / nest field pairs of feedback_physics and the fields feedback_from leaves to the model
  struct FeedbackCache;
  FeedbackCache& feedback_cache();
  std::unique_ptr<FeedbackCache> fb_cache_;
  struct QueuedFeedback {
    WrfHistory* child;
    int ipos, jpos, ratio;
  };
  std::vector<QueuedFeedback> queued_fb_;  // queue_feedback_from's calls not run yet, in order
  void run_queued_feedback();  // runs them (before any read or change of fed_ / phy_init_)

  const Model& m_;
  std::string unverified_;  // io::tier_attribute of the configuration (empty: every option verified)
  std::string out_dir_, domain_tag_, start_date_, wrfinput_, hist_outname_, rst_outname_, last_path_, hist_path_;
  std::vector<const Field2*> f2_;
  std::vector<const Field3*> f3_;
  std::unique_ptr<wrf_io::Namelist> nl_;
  std::unique_ptr<wrf_io::WrfSchema> schema_;
  std::unique_ptr<wrf_io::WrfSchema> fb_schema_;  // Registry streams without iofields_filename (nest feedback)
  std::unique_ptr<wrf_io::WrfConfig> wc_;
  std::unique_ptr<wrf_io::StreamFile> file_;
  int frames_per_outfile_ = 10;
  struct AuxStream {  // an auxiliary history stream: its open file, name, frames per file and alarm
    std::unique_ptr<wrf_io::StreamFile> file;
    std::string path;
    double iv_s = 0, ref_s = 0;
  };
  std::map<int, AuxStream> aux_;
  // p_lev_diags / z_lev_diags (cases/plz_diags.hpp): the fields of the frame's step, computed at its first read
  PlzOptions plz_;
  long plz_step_ = -2;
  std::map<std::string, std::vector<double>> plz_out_;
  bool plz_value(const std::string& name, std::size_t n, std::vector<double>& out);
  int jrep_ = 1;  // output rows per model row: 2 for ideal x-z runs (ny = 1)
  double auxinput4_interval_s_ = 0;  // sst_update: the AUXINPUT4 alarm
  int rst_ringing_ = 1;  // set_restart_ringing
  double aux10_iv_s_ = 0, aux10_ref_s_ = 0, aux10_stop_s_ = -1;  // grid_fdda: the AUXINPUT10 alarm
  int wrfinput_id_ = -1;
  std::vector<double> p_hyd0_;  // P_HYD of the initial state (start_em)
  std::unique_ptr<phys::driver::PhyPrepFields> prep_;  // runs without column physics
  std::map<long, std::vector<double>> p_hyd_snap_;  // P_HYD of phy_prep at the start of the step
  std::map<long, std::vector<double>> t_snap_;  // T at the end of the solve, by step
  bool same_m_ = false, same_u_ = false, same_v_ = false;
  bool model_only_ = false;
  std::map<std::string, std::vector<double>> fed_;  // nest-feedback values of such fields
  bool move_build_ = false;
  int i_parent_start_ = 0, j_parent_start_ = 0;  // set_parent_start (0: the namelist's)
  std::vector<double> t_last_;  // th_phy_m_t0 of the last solve (a moving run), (k, j, i)
  long t_last_step_ = -1;
  std::map<std::string, MoveArray> moved_;            // moving nests: by Registry varname
  std::map<std::string, std::string> moved_varname_;  // NetCDF name -> varname of moved_
  bool moved_value(const std::string& name, std::size_t n, std::vector<double>& out) const;
  void nest_pos_input(std::size_t n, std::vector<double>& out);  // the MOVE_NESTS build's NEST_POS before a feedback
  std::map<std::string, std::vector<double>> phy_init_;  // phy_init fields of runs without column physics
  struct LanduseInputs {  // landuse_init's table and wrfinput attributes (tables empty: no LANDUSE.TBL)
    std::string tables, mminlu;
    int julday = 0, iswater = 17, isice = 15, fractional_seaice = 0;
    double cen_lat = 0;
    bool usemonalb = false;
  } lu_;
  long step_ = 0;
  long prep_step_ = -1;
  double restart_sec_ = 0;
  double time_sec_ = 0;
  bool has_exact_ = false;
  bool exact_adaptive_ = true;
  wrf_time::Interval exact_;
  int hist_alarm_ring_ = -1;
  long hist_alarm_secs_ = 0;
  std::string date_of(double time_sec) const;  // Times of a write

};

}  // namespace cppwrf::cases
#endif
