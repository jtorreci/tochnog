#ifndef TN_SOLVER_STATE_H
#define TN_SOLVER_STATE_H

#include "tochnog.h"

#include <limits.h>
#include <vector>

#ifndef PATH_MAX
#define PATH_MAX 4096
#endif

#ifdef TN_SUITESPARSE
#include "cholmod.h"
#include "umfpack.h"
#endif

// Kept as the original solver diagonal default; so.cc uses the same macro.
#define EPS_MAT 1.e-8

namespace tn {

struct SolverState {
  struct SoState {
    double *solve_solution = NULL;
    double solve_zero_diagonal = EPS_MAT;
    std::vector<char> solve_zero_diagonal_flag;
    long int solve_zero_diagonal_capture_step = 0;
    long int solve_any_previous = 0;
    long int solve_pardiso_superlu_failed = 0;
    long int solve_suitesparse_failed = 0;
    long int solve_amgcl_failed = 0;
    long int solve_mkl_pardiso_failed = 0;
    long int solve_superlu_retry_failed = 0;
    long int warned_pardiso = 0;
    long int warned_pardiso_bicg = 0;
    long int warned_dense = 0;

    ~SoState() { delete[] solve_solution; }
  };

  struct BicgState {
    // Non-owning views of solve_iterative_bicg()'s local vectors.
    double *d1 = NULL;
    double *d2 = NULL;
    double *p = NULL;
    double *Ad1_thread = NULL;
    double *Ad2_thread = NULL;
    double *p_thread = NULL;
    double *residue_thread = NULL;
    long int solve_iterative_bicg_use_cg = 0;
    long int solve_iterative_bicg_breakdown = 0;
    double bicg_breakdown_initial_error = 0.;
    double bicg_breakdown_real_residual = 0.;

    long int bicg_csr_on = 0;
    long int *bicg_csr_rowptr = NULL;
    int *bicg_csr_col = NULL;
    double *bicg_csr_val = NULL;
    double *bicg_csr_lhside = NULL;
    double *bicg_csr_bfac = NULL;
    // Non-owning aliases of the current product's output vectors.
    double *bicg_csr_Ad1 = NULL;
    double *bicg_csr_Ad2 = NULL;
    double *bicg_csr_p_tmp = NULL;
    double *bicg_csr_residue = NULL;
    long int bicg_csr_nblock = 1;
    long int bicg_csr_parallel = 0;

    ~BicgState() {
      delete[] bicg_csr_rowptr;
      delete[] bicg_csr_col;
      delete[] bicg_csr_val;
      delete[] bicg_csr_lhside;
      delete[] bicg_csr_bfac;
    }
  };

  struct SoLinearState {
#ifdef TN_SUITESPARSE
    struct SuiteSparseState {
      int64_t n = -1;
      std::vector<int64_t> Ap, Ai;
      cholmod_common c = {};
      int c_started = 0;
      cholmod_factor *L = NULL;
      void *symbolic = NULL;
      int cholmod_rejected = 0;

      void forget_analysis() {
        if ( L ) cholmod_l_free_factor( &L, &c );
        if ( symbolic ) umfpack_dl_free_symbolic( &symbolic );
        n = -1; Ap.clear(); Ai.clear();
      }
      ~SuiteSparseState() {
        forget_analysis();
        if ( c_started ) cholmod_l_finish( &c );
      }
    };
    SuiteSparseState ss_state;
#endif
    long int suitesparse_announced[2] = { 0, 0 };
    long int amgcl_announced = 0;
    long int mkl_pardiso_announced = 0;
  };

  struct MpcState {
    long int mpc_tie_count = 0;
    long int mpc_tie_cap = 0;
    long int *mpc_tie_slave_ig = NULL;
    long int *mpc_tie_off = NULL;
    long int *mpc_tie_nm = NULL;
    long int mpc_tie_master_cap = 0;
    long int *mpc_tie_master_ig = NULL;
    double *mpc_tie_master_fac = NULL;
    long int mpc_tie_mark_size = 0;
    long int *mpc_tie_mark = NULL;
    long int mpc_tie_elim_lo = -1;
    long int mpc_tie_elim_hi = -1;
    long int mpc_applied_n = 0;
    long int mpc_applied_cap = 0;
    long int *mpc_applied = NULL;
    std::vector<long int> mpc_value_applied;
    long int mpc_tie_solve_nlocal = 0;
    long int mesh_truss_distribute_mpc_done = 0;

    ~MpcState() {
      delete[] mpc_tie_slave_ig;
      delete[] mpc_tie_off;
      delete[] mpc_tie_nm;
      delete[] mpc_tie_master_ig;
      delete[] mpc_tie_master_fac;
      delete[] mpc_tie_mark;
      delete[] mpc_applied;
    }
  };

  struct MapState {
    struct ConvIpRule {
      long int name, npoint;
      double iso[MPOINT*MDIM];
      std::vector<long int> simp;
    };

    long int map_cache_max = -1;
    long int *map_cache_name = NULL;
    long int *map_cache_nnol = NULL;
    long int *map_cache_offset = NULL;
    long int *map_cache_nodes = NULL;
    double *map_cache_coords = NULL;
    double *map_cache_centroid = NULL;
    double *map_cache_radius = NULL;
    std::vector<ConvIpRule> conv_ip_rules;

    ~MapState() {
      delete[] map_cache_name;
      delete[] map_cache_nnol;
      delete[] map_cache_offset;
      delete[] map_cache_nodes;
      delete[] map_cache_coords;
      delete[] map_cache_centroid;
      delete[] map_cache_radius;
    }
  };

  struct GroupState {
    double *control_input_birth_time = NULL;
    long int control_input_birth_length = 0;
    int dependency_time_set = 0;
    double dependency_time = 0.;
    long int group_data_frozen = 0;
    long int group_data_frozen_apply = -YES;
    long int group_data_frozen_max_dep = -1;

    ~GroupState() { delete[] control_input_birth_time; }
  };

  struct RotateState {
    struct Rotate3dSweep {
      long int nel = 0, ncopy = 0, full = 0, node_offset = 0;
      double dt = 0., angle = 0.;
      std::vector<char> on_axis;
    };

    std::vector<char> rotate3d_given;
    std::vector<long int> r3_label, r3_svm;
    char rotate3d_file[MCHAR] = "";
    char rotate3d_program[PATH_MAX] = "";
    Rotate3dSweep r3s;
    long int r3_geometry_next = 0;
  };

  struct SafetySlipState {
    struct Zone {
      long int kind, index, idat_result, nvalue, nvar, nm, nr, segment_n,
        found;
      double first[DATA_ITEM_SIZE], last[DATA_ITEM_SIZE],
        best[DATA_ITEM_SIZE], fs_best;
      long int ibest;
      long int dof_indx;
      double direction[3];
      long int grd_nx, grd_ny;
      double grd_range[4], *grd;
    };

    long int safety_slip_nzone = 0;
    Zone *safety_slip_zones = NULL;

    ~SafetySlipState() {
      if ( safety_slip_zones!=NULL ) {
        for ( long int i=0; i<safety_slip_nzone; i++ )
          delete[] safety_slip_zones[i].grd;
        delete[] safety_slip_zones;
      }
    }
  };

  SolverState() = default;
  SolverState(const SolverState &) = delete;
  SolverState &operator=(const SolverState &) = delete;

  SoState so;
  BicgState bicg;
  SoLinearState linear;
  MpcState mpc;
  MapState map;
  GroupState group;
  RotateState rotate;
  SafetySlipState safety_slip;
};

} // namespace tn
#endif
