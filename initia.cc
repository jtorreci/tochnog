/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.


    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software Foundation 
    59 Temple Place, Suite 330, Boston, MA, 02111-1307, USA
*/

#include "tochnog.h"
#include "db_storage.h"

  // this routine is only meant to initialize static variables

long int 
  echo=0, ndim=-1, derivatives=0, 
  beam_rotation=0, condif_temperature=0, 
  groundflow_velocity=0, groundflow_pressure=0, groundflow_saturation=0,
  groundflow_pressure_gradient=0,
  materi_history_variables=0, materi_damage=0, materi_density=0, 
  materi_displacement=0, materi_displacement_relative=0, materi_diffusion=0, materi_maxwell_stress=0, 
  materi_plasti_incremental_substeps=0,
  materi_plasti_kappa=0, materi_strain_intergranular=0,
  materi_strain_isa_c=0, materi_strain_isa_eacc=0,
  materi_plasti_cap1_history=0,
  materi_plasti_camclay_history=0,
  materi_plasti_diprisco_history=0,
  materi_plasti_hypo_history=0, materi_plasti_kappa_shear=0,
  materi_plasti_hardsoil_history=0, materi_strain_plasti_hardsoil=0,
  materi_strain_plasti_cap=0, materi_strain_plasti_compression=0,
  materi_strain_plasti_diprisco=0, materi_strain_plasti_druckprag=0,
  materi_strain_plasti_camclay=0, materi_strain_plasti_mohr_coul=0,
  materi_strain_plasti_tension=0, materi_strain_plasti_vonmises=0,
  materi_plasti_gencam_bonded_history=0, materi_strain_plasti_gencam_bonded=0,
  materi_strain_total_kappa=0, materi_strain_total_compression_kappa=0,
  materi_strain_total_shear_kappa=0, materi_strain_total_tension_kappa=0,
  materi_plasti_rho=0, materi_plasti_f=0, materi_plasti_f_nonlocal=0,
  materi_plasti_softvar_local=0,
  materi_plasti_softvar_nonlocal=0,
  materi_strainenergy=0, materi_plasti_phimob=0, materi_strain_elasti=0, 
  materi_strain_plasti=0, materi_strain_total=0,
  materi_stress=0, materi_velocity=0, materi_velocity_integrated=0,
  materi_acceleration=0,
  materi_stress_pressure_history=0,
  materi_void_fraction=0, materi_work=0, 
  maxwell_e=0, maxwell_fe=0, maxwell_er=0, maxwell_ei=0,
  residue=0, wave_scalar=0, wave_fscalar=0,
  find_local_softvar=0, find_nonlocal_weights=0, nonlocal_first_set=0;
long int 
  any_runtime=0, nder=1, npuknwn=0, nuknwn=0, npointmax=27, nprinc=0, dam_indx=-1,
  dens_indx=-1, diff_indx=-1, dis_indx=-1, dis_rel_indx=-1, ener_indx=-1, phimob_indx=-1,
  epe_indx=-1, epi_indx=-1, epp_indx=-1, ept_indx=-1,
  isac_indx=-1, isaeacc_indx=-1,
  hsepp_indx=-1,
  capepp_indx=-1, cepp_indx=-1, depp_indx=-1, dpepp_indx=-1,
  camepp_indx=-1, mcepp_indx=-1, tnepp_indx=-1, vmepp_indx=-1,
  gencamepp_indx=-1,
  eptk_indx=-1, eptkc_indx=-1, eptks_indx=-1, eptkt_indx=-1,
  maxfe_indx=-1, maxe_indx=-1, maxer_indx=-1, maxei_indx=0,
  gvel_indx=-1, hisv_indx=-1, kap_indx=-1, kapsh_indx=-1, f_indx=-1, fn_indx=-1,
  cap1_indx=-1,
  mstres_indx=-1, pres_indx=-1, res_indx=-1, rho_indx=-1,
  gsat_indx=-1, pres_grad_indx=-1,
  rot_indx=-1, scal_indx=-1, stres_indx=-1, sph_indx=-1, hshis_indx=-1, substeps_indx=-1,
  svloc_indx=-1, svnonloc_indx=-1,
  temp_indx=-1, fscal_indx=-1, vel_indx=-1,
  acc_indx=-1,
  veli_indx=-1, void_indx=-1, work_indx=-1;
char 
  data_file[MCHAR], 
  data_file_base[MCHAR], 
  initialization_names[DATA_ITEM_SIZE][MCHAR];

// post_calcul item names (C209 T3): grown on demand, never shrunk, so a
// name of a former calculate() call stays readable as before

const char *post_calcul_name( long int icalcul )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  if ( icalcul<0 || icalcul>=(long int) post_calcul_names.size() ) return "";
  return post_calcul_names[icalcul].c_str();
}

const char *post_calcul_name_without_extension( long int icalcul )
{
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  if ( icalcul<0 ||
       icalcul>=(long int) post_calcul_names_without_extension.size() )
    return "";
  return post_calcul_names_without_extension[icalcul].c_str();
}

void post_calcul_name_set( long int icalcul, const char *name,
  const char *name_without_extension )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  if ( icalcul>=(long int) post_calcul_names.size() ) {
    post_calcul_names.resize( icalcul+1 );
    post_calcul_names_without_extension.resize( icalcul+1 );
  }
  post_calcul_names[icalcul] = name;
  post_calcul_names_without_extension[icalcul] = name_without_extension;
}

void post_calcul_names_clear( void )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  post_calcul_names.clear();
  post_calcul_names_without_extension.clear();
}
long int 
  map_version_from=0, map_version_to=0, map_always=0;
long int 
  post_found=0, post_node[DATA_ITEM_SIZE], post_node_length=0, npost_node=0,
  post_stale=0, post_element_force_stale=0;
double 
  post_point[MDIM], post_point_dof[MUKNWN];
std::vector<double> post_node_result;
long int 
  calcul_matrix=0, calcul_vector=0, calcul_ecomplex=0, calcul_scalar_indx=0,
  calcul_operat=0, calcul_mat_indx=0, calcul_vec_indx=0;
long int 
  geometry_ent[2], *nodes_in_geometry=NULL;
long int
  parallel_active=0;
long int
  eigen_active=0;
long int
  hyper_active=0;
long int
  timestep_decrease=0;
long int 
  *solve_global_local, solve_nlocal, solve_options_matrix_group;
double 
  *solve_b, *solve_x;
thread_local long int 
  swit_element_stack=-1, swit_node_stack=-1;
thread_local char 
  swit_routine_stack[MSTACK][MCHAR];
	// added for options_element_dof
long int options_element_dof=-YES;
// global_element_dof_apply -only (manual Professional 6.553)
long int element_dof_only=0;
// print_precision (manual Professional 6.997)
long int tn_print_precision=12;
double options_nonlocal_softvar=0;
long int check_used=-NO;
long int check_target=-YES;
long int check_error=-YES;
long int check_warning=-YES;
long int check_nan=-NO;
long int check_data=-NO;
long int check_memory=-NO;
long int check_memory_usage=-NO;
double check_memory_usage_result=0.;
double check_solver_eps=0.;
double check_element_shape_factor=0.;


void initialize( void )

{
  long int i=0;

  strcpy( data_file, "" );
  strcpy( data_file_base, "" );
  post_calcul_names_clear();
  for ( i=0; i<DATA_ITEM_SIZE; i++ )
    strcpy( initialization_names[i], "" );
  for ( i=0; i<MSTACK; i++ ) {
    strcpy( swit_routine_stack[i], "" );
  }

}
