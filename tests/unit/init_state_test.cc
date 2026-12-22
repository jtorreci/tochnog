#include "run_context.h"
#include "tn_error.h"
#include "tn_output.h"
#include <atomic>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <unistd.h>

namespace {

int failures = 0;

void check(bool condition, const char *expression)
{
  if (condition) return;
  std::fprintf(stderr, "FAIL: %s\n", expression);
  ++failures;
}

#define CHECK(expression) check((expression), #expression)

void defaults(const tn::InitState &state)
{
  CHECK(state.echo == 0);
  CHECK(state.ndim == -1);
  CHECK(state.derivatives == 0);
  CHECK(state.beam_rotation == 0);
  CHECK(state.condif_temperature == 0);
  CHECK(state.groundflow_velocity == 0);
  CHECK(state.groundflow_pressure == 0);
  CHECK(state.groundflow_saturation == 0);
  CHECK(state.groundflow_pressure_gradient == 0);
  CHECK(state.materi_history_variables == 0);
  CHECK(state.materi_damage == 0);
  CHECK(state.materi_density == 0);
  CHECK(state.materi_displacement == 0);
  CHECK(state.materi_displacement_relative == 0);
  CHECK(state.materi_diffusion == 0);
  CHECK(state.materi_maxwell_stress == 0);
  CHECK(state.materi_plasti_incremental_substeps == 0);
  CHECK(state.materi_plasti_kappa == 0);
  CHECK(state.materi_strain_intergranular == 0);
  CHECK(state.materi_strain_isa_c == 0);
  CHECK(state.materi_strain_isa_eacc == 0);
  CHECK(state.materi_plasti_cap1_history == 0);
  CHECK(state.materi_plasti_camclay_history == 0);
  CHECK(state.materi_plasti_diprisco_history == 0);
  CHECK(state.materi_plasti_hypo_history == 0);
  CHECK(state.materi_plasti_kappa_shear == 0);
  CHECK(state.materi_plasti_hardsoil_history == 0);
  CHECK(state.materi_strain_plasti_hardsoil == 0);
  CHECK(state.materi_strain_plasti_cap == 0);
  CHECK(state.materi_strain_plasti_compression == 0);
  CHECK(state.materi_strain_plasti_diprisco == 0);
  CHECK(state.materi_strain_plasti_druckprag == 0);
  CHECK(state.materi_strain_plasti_camclay == 0);
  CHECK(state.materi_strain_plasti_mohr_coul == 0);
  CHECK(state.materi_strain_plasti_tension == 0);
  CHECK(state.materi_strain_plasti_vonmises == 0);
  CHECK(state.materi_plasti_gencam_bonded_history == 0);
  CHECK(state.materi_strain_plasti_gencam_bonded == 0);
  CHECK(state.materi_strain_total_kappa == 0);
  CHECK(state.materi_strain_total_compression_kappa == 0);
  CHECK(state.materi_strain_total_shear_kappa == 0);
  CHECK(state.materi_strain_total_tension_kappa == 0);
  CHECK(state.materi_plasti_rho == 0);
  CHECK(state.materi_plasti_f == 0);
  CHECK(state.materi_plasti_f_nonlocal == 0);
  CHECK(state.materi_plasti_softvar_local == 0);
  CHECK(state.materi_plasti_softvar_nonlocal == 0);
  CHECK(state.materi_strainenergy == 0);
  CHECK(state.materi_plasti_phimob == 0);
  CHECK(state.materi_strain_elasti == 0);
  CHECK(state.materi_strain_plasti == 0);
  CHECK(state.materi_strain_total == 0);
  CHECK(state.materi_stress == 0);
  CHECK(state.materi_velocity == 0);
  CHECK(state.materi_velocity_integrated == 0);
  CHECK(state.materi_acceleration == 0);
  CHECK(state.materi_stress_pressure_history == 0);
  CHECK(state.materi_void_fraction == 0);
  CHECK(state.materi_work == 0);
  CHECK(state.maxwell_e == 0);
  CHECK(state.maxwell_fe == 0);
  CHECK(state.maxwell_er == 0);
  CHECK(state.maxwell_ei == 0);
  CHECK(state.residue == 0);
  CHECK(state.wave_scalar == 0);
  CHECK(state.wave_fscalar == 0);
  CHECK(state.find_local_softvar == 0);
  CHECK(state.find_nonlocal_weights == 0);
  CHECK(state.nonlocal_first_set == 0);
  CHECK(state.any_runtime == 0);
  CHECK(state.nder == 1);
  CHECK(state.npuknwn == 0);
  CHECK(state.nuknwn == 0);
  CHECK(state.npointmax == 27);
  CHECK(state.nprinc == 0);
  CHECK(state.dam_indx == -1);
  CHECK(state.dens_indx == -1);
  CHECK(state.diff_indx == -1);
  CHECK(state.dis_indx == -1);
  CHECK(state.dis_rel_indx == -1);
  CHECK(state.ener_indx == -1);
  CHECK(state.phimob_indx == -1);
  CHECK(state.epe_indx == -1);
  CHECK(state.epi_indx == -1);
  CHECK(state.epp_indx == -1);
  CHECK(state.ept_indx == -1);
  CHECK(state.isac_indx == -1);
  CHECK(state.isaeacc_indx == -1);
  CHECK(state.hsepp_indx == -1);
  CHECK(state.capepp_indx == -1);
  CHECK(state.cepp_indx == -1);
  CHECK(state.depp_indx == -1);
  CHECK(state.dpepp_indx == -1);
  CHECK(state.camepp_indx == -1);
  CHECK(state.mcepp_indx == -1);
  CHECK(state.tnepp_indx == -1);
  CHECK(state.vmepp_indx == -1);
  CHECK(state.gencamepp_indx == -1);
  CHECK(state.eptk_indx == -1);
  CHECK(state.eptkc_indx == -1);
  CHECK(state.eptks_indx == -1);
  CHECK(state.eptkt_indx == -1);
  CHECK(state.maxfe_indx == -1);
  CHECK(state.maxe_indx == -1);
  CHECK(state.maxer_indx == -1);
  CHECK(state.maxei_indx == 0);
  CHECK(state.gvel_indx == -1);
  CHECK(state.hisv_indx == -1);
  CHECK(state.kap_indx == -1);
  CHECK(state.kapsh_indx == -1);
  CHECK(state.f_indx == -1);
  CHECK(state.fn_indx == -1);
  CHECK(state.cap1_indx == -1);
  CHECK(state.mstres_indx == -1);
  CHECK(state.pres_indx == -1);
  CHECK(state.res_indx == -1);
  CHECK(state.rho_indx == -1);
  CHECK(state.gsat_indx == -1);
  CHECK(state.pres_grad_indx == -1);
  CHECK(state.rot_indx == -1);
  CHECK(state.scal_indx == -1);
  CHECK(state.stres_indx == -1);
  CHECK(state.sph_indx == -1);
  CHECK(state.hshis_indx == -1);
  CHECK(state.substeps_indx == -1);
  CHECK(state.svloc_indx == -1);
  CHECK(state.svnonloc_indx == -1);
  CHECK(state.temp_indx == -1);
  CHECK(state.fscal_indx == -1);
  CHECK(state.vel_indx == -1);
  CHECK(state.acc_indx == -1);
  CHECK(state.veli_indx == -1);
  CHECK(state.void_indx == -1);
  CHECK(state.work_indx == -1);
  CHECK(state.map_version_from == 0);
  CHECK(state.map_version_to == 0);
  CHECK(state.map_always == 0);
  CHECK(state.post_found == 0);
  CHECK(state.post_node_length == 0);
  CHECK(state.npost_node == 0);
  CHECK(state.post_stale == 0);
  CHECK(state.post_element_force_stale == 0);
  CHECK(state.calcul_matrix == 0);
  CHECK(state.calcul_vector == 0);
  CHECK(state.calcul_ecomplex == 0);
  CHECK(state.calcul_scalar_indx == 0);
  CHECK(state.calcul_operat == 0);
  CHECK(state.calcul_mat_indx == 0);
  CHECK(state.calcul_vec_indx == 0);
  CHECK(state.nodes_in_geometry == nullptr);
  CHECK(state.parallel_active == 0);
  CHECK(state.eigen_active == 0);
  CHECK(state.hyper_active == 0);
  CHECK(state.timestep_decrease == 0);
  CHECK(state.solve_global_local == nullptr);
  CHECK(state.solve_nlocal == 0);
  CHECK(state.solve_options_matrix_group == 0);
  CHECK(state.solve_b == nullptr);
  CHECK(state.solve_x == nullptr);
  CHECK(state.options_element_dof == -YES);
  CHECK(state.element_dof_only == 0);
  CHECK(state.tn_print_precision == 12);
  CHECK(state.options_nonlocal_softvar == 0);
  CHECK(state.check_used == -NO);
  CHECK(state.check_target == -YES);
  CHECK(state.check_error == -YES);
  CHECK(state.check_warning == -YES);
  CHECK(state.check_nan == -NO);
  CHECK(state.check_data == -NO);
  CHECK(state.check_memory == -NO);
  CHECK(state.check_memory_usage == -NO);
  CHECK(state.check_memory_usage_result == 0.);
  CHECK(state.check_solver_eps == 0.);
  CHECK(state.check_element_shape_factor == 0.);
  CHECK(state.post_node_result.empty());
  for (long int i=0; i<MCHAR; ++i) {
    CHECK(state.data_file[i] == 0);
    CHECK(state.data_file_base[i] == 0);
  }
  for (long int i=0; i<DATA_ITEM_SIZE; ++i) {
    CHECK(state.post_node[i] == 0);
    for (long int j=0; j<MCHAR; ++j)
      CHECK(state.initialization_names[i][j] == 0);
  }
  for (long int i=0; i<MDIM; ++i) CHECK(state.post_point[i] == 0);
  for (long int i=0; i<MUKNWN; ++i) CHECK(state.post_point_dof[i] == 0);
  CHECK(state.geometry_ent[0] == 0);
  CHECK(state.geometry_ent[1] == 0);
}

} // namespace

int main()
{
  tn::RunContext first, second;
  defaults(first.init);
  defaults(second.init);

  first.init.ndim = 3;
  first.init.data_file[0] = 'x';
  first.init.post_node[0] = 4;
  first.init.post_node_result.push_back(1.0);
  first.init.nodes_in_geometry = &first.init.post_node[0];
  defaults(second.init);

  {
    tn::RunScope scope(first);
    CHECK(&tn::current_run().init == &first.init);
    tn::RunScope nested(second);
    CHECK(&tn::current_run().init == &second.init);
  }

  // initialize() resets only the active context's file/initialization names.
  std::strcpy(first.init.data_file, "first.dat");
  std::strcpy(first.init.data_file_base, "first");
  std::strcpy(first.init.initialization_names[0], "materi_velocity");
  std::strcpy(second.init.data_file, "second.dat");
  std::strcpy(second.init.data_file_base, "second");
  std::strcpy(second.init.initialization_names[0], "condif_temperature");
  {
    tn::RunScope scope(first);
    post_calcul_name_set(0, "sigxx", "sig");
    std::strcpy(swit_routine_stack[0], "top");
    initialize();
    CHECK(first.init.data_file[0] == '\0');
    CHECK(first.init.data_file_base[0] == '\0');
    CHECK(first.init.initialization_names[0][0] == '\0');
    CHECK(std::strcmp(post_calcul_name(0), "") == 0);
    CHECK(swit_routine_stack[0][0] == '\0');
  }
  CHECK(std::strcmp(second.init.data_file, "second.dat") == 0);
  CHECK(std::strcmp(second.init.data_file_base, "second") == 0);
  CHECK(std::strcmp(second.init.initialization_names[0], "condif_temperature") == 0);

  // TN_PRECISION tracks the active RunScope's tn_print_precision.
  first.init.tn_print_precision = 6;
  second.init.tn_print_precision = 15;
  {
    tn::RunScope scope(first);
    CHECK(TN_PRECISION == 6);
    {
      tn::RunScope nested(second);
      CHECK(TN_PRECISION == 15);
    }
    CHECK(TN_PRECISION == 6);
  }

  // pri(const char *) applies check_error / check_warning per RunContext.
  {
    std::ostringstream capture;
    tn::set_out_buffer(capture.rdbuf());
    first.init.check_error = -NO;
    first.init.check_warning = -NO;
    {
      tn::RunScope scope(first);
      pri("Error suppressed");
      pri("Warning suppressed");
      pri("Notice kept");
    }
    {
      tn::RunScope scope(second);
      pri("Error visible");
      pri("Warning visible");
    }
    tn::reset_out();
    CHECK(capture.str() == "Notice kept\nError visible\nWarning visible\n");
    first.init.check_error = -YES;
    first.init.check_warning = -YES;
  }

  // Serial loop range and worker propagation of active InitState + parallel_active reset.
  {
    tn::RunScope scope(first);
    static long int dof_type[MUKNWN + 1], dof_label[MUKNWN + 1];
    std::memset(dof_type, 0, sizeof(dof_type));
    std::memset(dof_label, 0, sizeof(dof_label));
    first.init.ndim = 2;
    first.init.tn_print_precision = 9;
    db_initialize(dof_type, dof_label);

    long int serial_loop[4] = {-1, -1, -1, -1};
    long int nloop = 0, ithread = -1;
    parallel_sys_next_of_loop(serial_loop, 2, nloop, ithread);
    CHECK(nloop == 3 && ithread == 0);
    CHECK(serial_loop[0] == 0 && serial_loop[1] == 1 && serial_loop[2] == 2);

    const long int processors = 4;
    db_put(OPTIONS_PROCESSORS, 0, &processors, 1);
    static tn::InitState *expected_init = nullptr;
    static tn::InitState *inactive_init = nullptr;
    static std::atomic<int> worker_ok{0};
    expected_init = &first.init;
    inactive_init = &second.init;
    worker_ok = 0;
    parallel_sys_routine(+[]() {
      auto &ini = tn::current_run().init;
      if (&ini == expected_init && ini.parallel_active == 1 &&
          ini.ndim == 2 && TN_PRECISION == 9 &&
          inactive_init->parallel_active == 0) {
        ++worker_ok;
      }
    });
    CHECK(worker_ok.load() == 4);
    CHECK(first.init.parallel_active == 0);

    tn::set_error_mode(tn::error_mode::throw_exception);
    bool threw = false;
    try {
      parallel_sys_routine(+[]() {
        if (tn::current_run().init.parallel_active == 1) tn::fatal(19);
      });
    } catch (const tn::fatal_error &err) {
      threw = (err.status == 19);
    }
    tn::set_error_mode(tn::error_mode::exit_process);
    CHECK(threw);
    CHECK(first.init.parallel_active == 0);
  }

  // exit_gid_error_print() documents a null-context early return via tn::active_run().
  {
    CHECK(tn::active_run() == nullptr);
    tn::set_error_mode(tn::error_mode::throw_exception);
    int pipe_fds[2] = {-1, -1};
    int saved_err = -1;
    if (pipe(pipe_fds) == 0) {
      std::fflush(stderr);
      saved_err = dup(STDERR_FILENO);
      if (saved_err >= 0) dup2(pipe_fds[1], STDERR_FILENO);
      close(pipe_fds[1]);
    }
    bool no_context_safe = true;
    try {
      exit_gid_error_print();
    } catch (const tn::fatal_error &) {
      no_context_safe = false;
    }
    std::fflush(stderr);
    if (saved_err >= 0) {
      dup2(saved_err, STDERR_FILENO);
      close(saved_err);
    }
    if (pipe_fds[0] >= 0) close(pipe_fds[0]);
    tn::set_error_mode(tn::error_mode::exit_process);
    CHECK(no_context_safe);
  }

  if (failures != 0) return 1;
  std::puts("init_state_test: passed");
  return 0;
}
