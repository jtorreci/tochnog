#ifndef TN_SERIAL_STATE_H
#define TN_SERIAL_STATE_H

// P3.4 (wave 4 team C): serial control flags, snapshots, the RNG sequence
// and serial assembly scratch, moved out of the legacy globals into the
// run context. One sub-struct per source file. Every initializer is copied
// verbatim from the former definition (a static zero becomes an explicit
// zero); member initializers only, no constructor logic, no reset().
//
// Deferred (consumers outside the unit, see serial_state.md):
//   top.cc   step_first_of_control      (extern in hypoplas.cc)
//   elem.cc  delete_capture_iteration   (extern in so.cc)
//
// Pointer workspaces became std::vector with identical indexing and
// identical growth points; an empty vector is the former NULL pointer.
// The RNG is one run-owned sequence: same call order, negative-seed
// reinitialization unchanged, no split streams.

#include "tochnog.h"

#include <array>
#include <vector>

namespace tn {

struct SerialState {

  // top.cc: control-entry flags, step bookkeeping and the boundary
  // right-hand-side snapshot of the current equilibrium iteration.
  struct TopState {
    // C94: a step that reached the iteration cap and reduced the next
    // step (/4) is kept but not written to control_print_history.
    long int step_history_skip = 0;
    // Set when the control loop enters a control index (also on a
    // control_repeat re-entry); step_start() consumes it, so the
    // one-shot mesh operations of that index run on its FIRST step only.
    long int step_start_control_entry = 0;
    // Set with step_start_control_entry; the first time step after
    // entering a control index starts its iterations from zero
    // velocities (C180).
    long int timestep_control_entry = 0;
    // C62: the node_rhside written by bounda() in an equilibrium
    // iteration, restored by the post-solve material state pass.
    std::vector<double> bounda_rhside_snapshot;
    long int bounda_rhside_snapshot_max_node = -1;
    // First-step bookkeeping of the velocity reset (C180).
    long int first_step_last_icontrol = -1;
    // Post-solve material state pass (F4 T5, C35): read by elem() to
    // skip the element matrix store during the pass.
    long int material_state_post_pass = 0;
    // control_system_call: one missing-script warning per run.
    long int warned = 0;
  } top;

  // calcul.cc: modifiers of the post_calcul item being calculated;
  // calculate() sets them per item, the parallel node loop only reads.
  struct CalculState {
    long int calcul_modify_multiply = 0, calcul_modify_limit = 0,
      calcul_modify_absolute = 0;
    double calcul_modify_factor = 1., calcul_modify_lower = 0.,
      calcul_modify_upper = 0.;
  } calcul;

  // area.cc: frozen support displacement image and capture bookkeeping
  // (support_edge_normal stiffness freeze, C38).
  struct AreaState {
    long int sen_freeze_active = 0, sen_freeze_last_icontrol = -1,
      sen_freeze_max_node = -1;
    std::vector<double> sen_freeze_dis;
  } area;

  // elem.cc: per-thread assembly workspaces (one slice per thread, the
  // former pointer globals) and the material inertia accumulation.
  struct ElemState {
    std::vector<long int> node_nel;
    std::vector<double> node_lhside;
    std::vector<double> node_rhside;
    std::vector<double> node_dof_tmp;
    // post_materi_inertia_summed (C162): zeroed before every assembly.
    long int inertia_summed_on = 0;
    double inertia_summed_acc[MDIM] = {};
    // node_inertia (manual 6.889, C162): per-node material inertia force
    // of this assembly.
    long int node_inertia_materi_filled = 0;
    std::vector<double> node_inertia_materi;
  } elem;

  // general.cc: groundflow_apply -no skips the groundflow element
  // equation for all timesteps.
  struct GeneralState {
    long int groundflow_apply_skip = 0;
    // -YES only while solve() (so.cc) reassembles the full-stiffness
    // auxiliary system of the displacement-primary transient; read by
    // elem.cc, materi.cc, truss.cc and materi_dynamic_effective().
    long int disp_primary_reference = -NO;
  } general;

  // calcul_force.cc: once-per-run section-force warning suppression
  // (one set per msf_element_contribution_* function) and the
  // previous-step velocity snapshot of post_element_force _inertia.
  struct CalculForceState {
    struct MsfWarn2d {
      long int warned_centroid = 0, warned_ambiguous = 0,
        warned_axisym = 0, warned_edof = 0;
    } msf_2d;
    struct MsfWarn3d {
      long int warned_4sides = 0, warned_centroid = 0,
        warned_ambiguous = 0, warned_opposing = 0, warned_length = 0,
        warned_orient = 0, warned_edof = 0;
    } msf_3d;
    std::vector<double> pef_vel_prev;
    long int pef_vel_prev_len = 0;
    long int pef_vel_prev_init = 0;
  } calcul_force;

  // data.cc: original-group to cloned-group association of
  // change_dataitem_geometry (manual Professional 6.48).
  struct DataState {
    std::vector<long int> clone_map;
    long int clone_map_len = 0;
  } data;

  // extrude.cc: control_mesh_extrude runs once per run.
  struct ExtrudeState {
    long int extruded = 0;
  } extrude;

  // nonloc.cc: derived record stride of the nonlocal softvar records.
  struct NonlocState {
    long int nonlocal_softvar_stride = 1;
  } nonloc;

  // math.cc: the shared random-generator sequence (Numerical Recipes
  // ran1 / gasdev). One run-owned stream: scalar_ran_normal consumes
  // scalar_ran_uniform in pairs and caches every second value; a
  // negative seed reinitializes the uniform stream but does not clear
  // the cached normal value. Do not split into independent streams.
  struct MathState {
    // scalar_ran_normal
    int iset = 0;
    double gset = 0.;
    // scalar_ran_uniform
    long ix1 = 0, ix2 = 0, ix3 = 0;
    std::array<double, 98> r{};
    int iff = 0;
  } math;

  // materi.cc: once-per-run selective-reduced-integration warning.
  struct MateriState {
    long int sri_warning_done = 0;
  } materi;

  // stress.cc: end-of-run plastic non-convergence report (C187).
  struct StressState {
    long int plasti_uncon_pass = 0, plasti_uncon_pass_element = 0,
      plasti_uncon_steps = 0, plasti_uncon_points_max = 0,
      plasti_uncon_element = 0, plasti_uncon_cap = 0;
    double plasti_uncon_time = 0.;
  } stress;

  // post.cc: current post node range, the located post element and the
  // deterministic point-search settings (F5 T2 V9, F6).
  struct PostState {
    std::vector<long int> post_node_in_range;
    long int post_found_element = LONG_MAX;
    long int post_point_search_group = -1,
      post_point_search_coord = NODE_START_REFINED;
    double post_point_search_eps = 1.e-3;
  } post;
};

} // namespace tn
#endif
