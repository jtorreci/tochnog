#ifndef TN_PRINT_STATE_H
#define TN_PRINT_STATE_H

// P3.7: the print and error-snapshot state of one run (plan
// ProjectDocs/manual-developer/p3_database_plan.md section 2.4). Every
// member copies the initializer of the global or function-static it
// replaces; nothing here runs code at construction. The code reaches the
// state through tn::current_run().print.

#include "tochnog.h"

#include <array>
#include <string>
#include <vector>

namespace tn {

struct PrintState {

  // print_beam_force_moment.cc: sequence number of the
  // beam_force_moment.<seq> files (-separate_sequential)
  long int beam_force_moment_seq = 0;

  // print_db.cc: recursion guard of element_intpnt_set() (set for one
  // call of print_database; the previous value is restored on every exit
  // path by IntpntSetActiveGuard) and the sequence number of the <base>_<nnnn>.dbs
  // files (-separate_sequential)
  long int intpnt_set_active = 0;
  long int dbs_sequential = 0;

  // print_dl.cc: sequence numbers of the dof line / point files
  // (-separate_sequential)
  long int dof_line_seq = 0;
  long int dof_point_seq = 0;

  // print_fr.cc: the .frd file written with control_print_frd -yes (one
  // file per run, appended to, holding the mesh once) and its state
  long int frd_yes_started = 0;
  long int frd_yes_counter = 0;
  long int frd_yes_last_icontrol = -2;
  long int frd_yes_incr = 0;
  long int frd_yes_step = 0;
  std::string frd_yes_filename{};
  // sequence number of the <base>_<nnnn>.frd files (-separate_sequential)
  long int frd_sequential = 0;

  // print_gm.cc: the <base>.msh file of control_print_gmsh -yes and
  // print_gmsh_calculation (appended to, holding the mesh once), the last
  // time printed to it and the sequence number of the
  // <base>_<nnnn>.msh files (-separate_sequential)
  long int gmsh_yes_prints = 0;
  double gmsh_yes_time = 0.;
  long int gmsh_sequential = 0;

  // print_hi.cc: moving-average windows of control_print_history_smooth,
  // one ring buffer per history set, filled in order and averaged over
  // the values written so far (ring-buffer order unchanged)
  long int smooth_buf_init = 0;
  std::array<std::vector<double>, DATA_ITEM_SIZE> smooth_buf{};
  std::array<long int, DATA_ITEM_SIZE> smooth_count{};
  std::array<long int, DATA_ITEM_SIZE> smooth_n{};
  // print_dof: sequence number of the <dof>.<seq> files
  // (-separate_sequential)
  long int dof_seq = 0;

  // print_interface_stress.cc: sequence number of the
  // interface_stress.<seq> files (-separate_sequential)
  long int interface_stress_seq = 0;

  // print_te.cc: the <base>.plt file of the non-separate tecplot prints
  // (appended to, holding the mesh once), the last time printed to it and
  // the sequence number of the <base>_<nnnn>.plt files
  // (-separate_sequential)
  long int tecplot_printed = 0;
  long int tecplot_started = 0;
  double tecplot_time = 0.;
  long int tecplot_sequential = 0;

  // print_vt.cc: sequence number of the <base>_<nnnn>.vtk files
  // (-separate_sequential)
  long int vtk_sequential = 0;

  // data.cc: print_mesh_dof is written once per run
  long int print_mesh_dof_done = 0;

  // miscel.cc: the GiD error files (<name>_error_flavia.*) are written by
  // one error stop per run; a second error inside that print adds
  // nothing.
  long int print_gid_error_file = 0;

  // set by input() once db_initialize() has run: before it the database
  // administration is not set up and no GiD error print is possible;
  // cleared when the calculation ends normally (ERROR-EXIT-PRINT).
  long int print_gid_error_db_ready = 0;

  // print_gi.cc: the GiD output options of the control_print_gid record
  // that prints, read by print_gid_options_get and released by
  // print_gid_options_free (per print, through GiDOptionsScope)
  struct GiDOptions {
    long int coord = -YES;
    long int group = -YES;
    long int other = -YES;
    long int node_type = -NODE_START_REFINED;
    long int spring2 = 1;
    long int beam_vectors = -NO;
    long int truss_vector = -NO;
    long int element_mpc = -YES;
    long int smooth_n = 10;
    long int ndof = 0;
    long int ndof_calcul = 0;
    long int nelement_group = 0;
    long int nsmooth_dof = 0;
    long int max_node = -1;
    long int mesh_activate_gravity = -NO;
    long int nold_element = 0;
    long int *old_element_numbers = NULL;
    long int dof[DATA_ITEM_SIZE] = {};
    long int dof_calcul[DATA_ITEM_SIZE] = {};
    long int element_group[DATA_ITEM_SIZE] = {};
    long int smooth_dof[DATA_ITEM_SIZE] = {};
    // the nodes of the print version that are the first node of an mpc
    // (control_print_gid_element_mpc -no only)
    std::vector<long int> mpc_node{};
    double beam_normal[MDIM] = {};
    double truss_normal[MDIM] = {};
    double time_current = 0.;
  };
  GiDOptions gid;
};

// RAII guard of PrintState::intpnt_set_active (print_db.cc): the flag is
// set on construction and its previous value is restored on every exit
// path, including an exception thrown by the guarded call.
class IntpntSetActiveGuard {
public:
  explicit IntpntSetActiveGuard( PrintState &print ) noexcept
    : print_(print), previous_(print.intpnt_set_active)
  {
    print_.intpnt_set_active = 1;
  }
  ~IntpntSetActiveGuard() { print_.intpnt_set_active = previous_; }
  IntpntSetActiveGuard( const IntpntSetActiveGuard & ) = delete;
  IntpntSetActiveGuard &operator=( const IntpntSetActiveGuard & ) = delete;
private:
  PrintState &print_;
  long int previous_;
};

// Releases one GiD print's owned option storage also during exception
// unwinding. The normal print_gid_options_free call remains in place.
class GiDOptionsScope {
public:
  GiDOptionsScope() = default;
  ~GiDOptionsScope();
  GiDOptionsScope( const GiDOptionsScope & ) = delete;
  GiDOptionsScope &operator=( const GiDOptionsScope & ) = delete;
};

} // namespace tn

#endif
