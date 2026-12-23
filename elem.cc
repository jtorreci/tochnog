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
#include "tn_error.h"
#include "run_context.h"
#include <algorithm>

#define EPS_MATRIX 1.e-10

// C145: set when an element freezes its released load (ELEMENT_RHSIDE_DELETE)
// in this iteration; read and cleared by solve() at the first iteration.
// Deferred: delete_capture_iteration stays here because so.cc consumes it
// (outside this unit's edit surfaces).
long int delete_capture_iteration = 0;
// node_nel, node_lhside, node_rhside, node_dof_tmp, inertia_summed_* and
// node_inertia_materi* moved into tn::SerialState::elem (serial_state.h,
// P3.4); the pointer workspaces became vectors with identical indexing.

void element_loop( void )
{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.elem;
  long int swit=0, nthread=0, length=0, inod=0, max_node=0, 
    ithread=0, indx=0, idim=0, ipuknwn=0, iuknwn=0, ldum=0, 
    *node_nel_ptr=NULL;
  double *node_lhside_ptr=NULL, *node_rhside_ptr=NULL, 
    *node_dof_tmp_ptr=NULL, *node_dof_new_ptr=NULL;

  swit = set_swit(-1,-1,"element_loop");
  if ( swit ) pri( "In routine ELEMENT_LOOP" );

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  db_get( OPTIONS_PROCESSORS, 0, &nthread, ldum );

  // C209 T8 (P3.4): the per-thread node arrays are owned by the run's
  // vectors (zero-filled); each call re-sizes them identically to the
  // former local vectors and the workers write through the same indexes.
  length = (1+max_node)*nthread;
  st.node_nel.assign( std::max( length, 1L ), 0L );

  length = (1+max_node)*ini.npuknwn*nthread;
  st.node_lhside.assign( std::max( length, 1L ), 0. );

  length = (1+max_node)*ini.npuknwn*nthread;
  st.node_rhside.assign( std::max( length, 1L ), 0. );

  length = (1+max_node)*ini.nuknwn*nthread;
  st.node_dof_tmp.assign( std::max( length, 1L ), 0. );

  // C93: the integration-point stress store of global_element_dof_apply
  // -no for post_element_force (polynom.cc); allocated here, before the
  // threads start
  {
    long int max_el_ips=-1, max_pef_ips=-1;
    db_max_index( POST_ELEMENT_FORCE, max_pef_ips, VERSION_NORMAL, GET );
    db_max_index( ELEMENT, max_el_ips, VERSION_NORMAL, GET );
    if ( ini.options_element_dof!=-YES && ini.stres_indx>=0 && max_pef_ips>=0 &&
         max_el_ips+1>materi_ip_stress_nelem ) {
      long int nel_ips = max_el_ips+1;
      double *ips = get_new<double>( nel_ips*MPOINT*6 );
      long int *ipn = get_new<long int>( nel_ips );
      array_set( ips, 0., nel_ips*MPOINT*6 );
      array_set( ipn, 0, nel_ips );
      if ( materi_ip_stress!=NULL ) {
        array_move( materi_ip_stress, ips, materi_ip_stress_nelem*MPOINT*6 );
        for ( long int iel=0; iel<materi_ip_stress_nelem; iel++ )
          ipn[iel] = materi_ip_stress_npoint[iel];
        delete[] materi_ip_stress;
        delete[] materi_ip_stress_npoint;
      }
      materi_ip_stress = ips;
      materi_ip_stress_npoint = ipn;
      materi_ip_stress_nelem = nel_ips;
    }
  }

  // node_support_edge_normal_force (support_edge_normal output): area()
  // accumulates it over the elements of the sweep; zero it here, before
  // the threads start (F6, 2026-12-07: the per-element static sweep
  // detection in area() broke with more than one thread)
  {
    long int max_sen = -1, max_nsf = -1, isen = 0;
    db_max_index( SUPPORT_EDGE_NORMAL, max_sen, VERSION_NORMAL, GET );
    db_max_index( NODE_SUPPORT_EDGE_NORMAL_FORCE, max_nsf, VERSION_NORMAL,
      GET );
    if ( max_sen>=0 ) {
      double zero_sen[MDIM];
      array_set( zero_sen, 0., MDIM );
      for ( isen=0; isen<=max_nsf; isen++ )
        if ( db_active_index( NODE_SUPPORT_EDGE_NORMAL_FORCE, isen,
             VERSION_NORMAL ) )
          db_put( NODE_SUPPORT_EDGE_NORMAL_FORCE, isen, zero_sen, ini.ndim,
            VERSION_NEW );
    }
  }

  // post_materi_inertia_summed (C162): zeroed before every assembly; the
  // last assembly of the step holds the converged sum
  st.inertia_summed_on = ini.materi_velocity &&
    post_item_requested( POST_MATERI_INERTIA_SUMMED );
  array_set( st.inertia_summed_acc, 0., MDIM );
  // node_inertia (manual 6.889, C162): per-node material inertia force of
  // this assembly; the last assembly of the step holds the final iterate
  st.node_inertia_materi_filled = 0;
  st.node_inertia_materi.clear();
  if ( ini.materi_velocity && max_node>=0 ) {
    st.node_inertia_materi.assign( (max_node+1)*MDIM, 0. );
  }

  plasti_unconverged_pass_start();
  get_group_data_freeze( 1 );
  parallel_sys_routine( &parallel_element_loop );
  get_group_data_freeze( 0 );

  // The Professional (02-08-2026, probes c162) fills node_inertia at every
  // node when the material inertia is applied: minus the lumped material
  // mass times the acceleration of the velocity dofs, without the gravity
  // share and without node_mass (that GNU fill in dof.cc is then skipped).
  if ( !st.node_inertia_materi.empty() ) {
    if ( st.node_inertia_materi_filled ) {
      long int inod_ni=0;
      for ( inod_ni=0; inod_ni<=max_node; inod_ni++ ) {
        if ( !db_active_index( NODE, inod_ni, VERSION_NORMAL ) ) continue;
        db_put( NODE_INERTIA, inod_ni, &st.node_inertia_materi[inod_ni*MDIM],
          ini.ndim, VERSION_NEW );
      }
    }
    st.node_inertia_materi.clear();
  }

  if ( st.inertia_summed_on ) {
    db_put( POST_MATERI_INERTIA_SUMMED, 0, st.inertia_summed_acc, ini.ndim );
  }

  db_set_dbl( NODE_DOF_TMP, VERSION_NORMAL );
  db_set_int( NODE_NEL, VERSION_NORMAL );

    // merge results for different threads
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
      node_nel_ptr = db_int( NODE_NEL, inod, VERSION_NORMAL );
      node_lhside_ptr = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
      node_rhside_ptr = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
      node_dof_new_ptr = db_dbl( NODE_DOF, inod, VERSION_NEW );
      node_dof_tmp_ptr = db_dbl( NODE_DOF_TMP, inod, VERSION_NORMAL );
      for ( ithread=0; ithread<nthread; ithread++ ) {
        indx = ithread*(1+max_node)+inod;
        node_nel_ptr[0] += st.node_nel[indx];
        indx = ithread*(1+max_node)*ini.npuknwn+inod*ini.npuknwn;
        array_add( node_lhside_ptr, &st.node_lhside[indx], 
          node_lhside_ptr, ini.npuknwn );
        array_add( node_rhside_ptr, &st.node_rhside[indx], 
          node_rhside_ptr, ini.npuknwn );
        indx = ithread*(1+max_node)*ini.nuknwn+inod*ini.nuknwn;
        array_add( node_dof_tmp_ptr, &st.node_dof_tmp[indx], 
          node_dof_tmp_ptr, ini.nuknwn );
      }
      if ( ini.derivatives && node_nel_ptr[0]>0 && !stress_recovery_post_pass ) {
        for ( idim=0; idim<ini.ndim; idim++ ) {
          for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
            iuknwn = ipuknwn*ini.nder + idim + 1;
            node_dof_new_ptr[iuknwn] = 
              node_dof_tmp_ptr[iuknwn]/((double)node_nel_ptr[0]);
          }
        }
      }
    }
  }

  db_delete( NODE_DOF_TMP, VERSION_NORMAL );
  db_delete( NODE_NEL, VERSION_NORMAL );

  st.node_nel.clear();
  st.node_lhside.clear();
  st.node_rhside.clear();
  st.node_dof_tmp.clear();

  if ( swit ) pri( "Out routine ELEMENT_LOOP" );
}

void parallel_element_loop( void )

{
  long int element=0, max_element=0, iloop=0, nloop=0, swit=0,
    ithread=0;

  swit = set_swit(-1,-1,"parallel_element_loop");
  if ( swit ) pri( "In routine PARALLEL_ELEMENT_LOOP" );

    // loop over elements
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_element>=0 ) {
    std::vector<long int> next_of_loop( 1+max_element );
    parallel_sys_next_of_loop( next_of_loop.data(), max_element, nloop,
      ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      element = next_of_loop[iloop];
      if ( element>max_element )
        break;
      if ( db_active_index( ELEMENT, element, VERSION_NORMAL ) )
        elem( element, ithread );
    }
  }

  if ( swit ) pri( "Out routine PARALLEL_ELEMENT_LOOP" );
}

void elem( long int element, long int ithread )

  /* 
     Left hand-side and right hand-side in an element.

     old_unknowns -> unknown values at time t
     new_unknowns -> unknown values at time t+dt
     old_grad -> gradient over shape at time 0 (total) or at time t (updated)
     new_grad -> gradient over shape at time t+dt 
     coord -> nodal coordinates at time 0 (total) or at time t (updated)
     new_coord -> nodal coordinates at time t+dt
  */

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.elem;
  long int inol=0, inod=0, ipuknwn=0, iuknwn=0, jpuknwn=0, juknwn=0, 
    iprinc=0, jnol=0, jnod=0, len_type=0, indxi=0, indxj=0,
    idim=0, type=0, swit=0, itype=0, ipoint=0, length=0, npoint=0,
    nnol=0, name=0, icontrol=0, element_group=0,  element_empty=0,
    indx=0, max_node=0, memory=-UPDATED, disp_primary_ref=-NO, options_solver=-MATRIX_ITERATIVE_BICG,
    options_matrix_group=-NO, options_matrix_length=0, mnolnuknwn=ini.npointmax*ini.nuknwn,
    length_element_matrix_values=0, filled=0, membrane=-NO, test1=0, test2=0,
    ldum=0, n=0, axisymmetric=0, plasti_on_boundary=0, *types=NULL, 
    *el=NULL, *nodes=NULL, *dof_type=NULL, element_dof_initialised=0,
    *dof_principal=NULL, *element_matrix_unknowns=NULL, 
    *group_matrix_unknowns=NULL, *int_array=NULL, one=1,
    length_nei=1+ini.npointmax*ini.ndim+ini.npointmax+2;
  double dtime=0., volfac=0., volumeip=0., tmp=0., tmp1=0., tmp2=0.,
    element_delete_factor=0., dens=0., vel=0., materi_dens=0.,
    materi_density_minimum=0., materi_diffusion_minimum=0.,
    element_mass=0., res=0., radius=0.,
    control_relaxation_materi_velocity=0., control_relaxation_condif_temperature=0.,
    control_relaxation_groundflow_pressure=0., control_relaxation_wave_fscalar=0.,
    control_relaxation_maxwell_e=0., element_strainenergy=0.,
    element_volume=0., time_current=0., time_total=0., disp_primary_factor=1.,
    *coord=NULL, *new_coord=NULL,
    *h=NULL, *coord_ip=NULL, *old_dof=NULL, *new_dof=NULL, 
    *old_unknowns=NULL, *new_unknowns=NULL, 
    *old_grad_old_unknowns=NULL, *old_grad_new_unknowns=NULL, 
    *new_grad_old_unknowns=NULL, *new_grad_new_unknowns=NULL, 
    *volume=NULL, *force_element_volume=NULL, 
    *tendon_element_rhside=NULL, 
    *residue_factor=NULL, *element_residue=NULL, 
    *element_dof_tmp_factor=NULL, *element_dof_tmp=NULL, 
    *element_softvar_tmp=NULL, 
    *element_lhside=NULL, *element_rhside=NULL, 
    *element_matrix_delete=NULL, *element_rhside_delete=NULL, 
    *condif_flow=NULL, *element_matrix_values=NULL, *element_matrix=NULL, 
    *element_matrix_second_values=NULL, 
    *element_matrix_second=NULL, *new_b=NULL, 
    *old_d=NULL, *new_d=NULL, 
    *massflow=NULL, *grad_massflow=NULL, 
    *dbl_array=NULL, *element_dof_npoint=NULL, *element_dof_npoint_new=NULL,
    *nonlocal_element_info=NULL;
  // C27: conductive heat flux per integration point (element_flux_temperature)
  long int flux_temperature_set=0;
  long int iter_state_found=0;
  double flux_temperature[MPOINT*MDIM];

  db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
  memory = materi_memory_default();
  db_get_if_exists( GROUP_MATERI_MEMORY, element_group, &memory, ldum );

  // The measured f=0 displacement-primary map has a fixed reference mass
  // and elastic operator. The normal f<1 pass identifies it directly; the
  // auxiliary f=1 pass is marked by solve() while it is reassembled.
  disp_primary_factor = materi_dynamic_effective( NULL );
  if ( tn::current_run().serial.general.disp_primary_reference==-YES ||
       ( ini.materi_velocity && ini.materi_displacement &&
         disp_primary_factor>=0. && disp_primary_factor<1. ) ) {
    disp_primary_ref = -YES;
    memory = -TOTAL_LINEAR;
  }

  db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );

  if ( db_active_index( GROUP_TIME, element_group, VERSION_NORMAL ) ||
       db_active_index( GROUP_TIME_FILL, element_group, VERSION_NORMAL ) ) {
    db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
    time_total = time_current + dtime;
    if ( !group_time_alive( element_group, time_total ) ) return;
  }
  // mesh_element_group_apply / control_mesh_element_group_apply
  if ( !element_group_applied( element_group ) ) return;
  // mesh_activate_gravity_method -method1: out of the calculation before
  // the element start time of activation (C46d)
  if ( mesh_activate_gravity_method1_any() ) {
    db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
    if ( !mesh_activate_gravity_in_calculation( element, element_group,
         time_current+dtime ) ) return;
  }

  swit = set_swit(element,-1,"elem");
  if ( swit ) pri( "In routine ELEM" );

  length = db_len( ELEMENT, element, VERSION_NORMAL );
  nnol = length - 1;

  n = MTYPE + nnol+1 + nnol + ini.nuknwn + ini.nuknwn +
    2*nnol*ini.nprinc*nnol*ini.nprinc + 4*nnol*ini.nprinc*nnol*ini.nprinc;
  int_array = get_new<long int>(n);
                                           
  indx = 0;
  types = &int_array[indx]; indx += MTYPE;
  el = &int_array[indx]; indx += nnol+1;
  nodes = &int_array[indx]; indx += nnol;
  dof_type = &int_array[indx]; indx += ini.nuknwn;
  dof_principal = &int_array[indx]; indx += ini.nuknwn;
  element_matrix_unknowns = &int_array[indx]; indx += 2*nnol*ini.nprinc*nnol*ini.nprinc;
  group_matrix_unknowns = &int_array[indx]; indx += 4*nnol*ini.nprinc*nnol*ini.nprinc;
  assert( indx<=n );

  db_get( ELEMENT, element, el, length );
  name = el[0]; nnol = length - 1; array_move( &el[1], nodes, nnol );
  if ( swit ) {
    pri( "element", element );
    pri( "name", name );
    pri( "nodes", nodes, nnol );
  }

  n = nnol*ini.ndim + nnol*ini.ndim + MPOINT*nnol + 
    ini.ndim + nnol*ini.nuknwn +
    nnol*ini.nuknwn + ini.nuknwn + ini.nuknwn + 
    ini.ndim*ini.nuknwn + ini.ndim*ini.nuknwn +
    ini.ndim*ini.nuknwn + ini.ndim*ini.nuknwn + MPOINT + ini.nprinc + nnol*ini.npuknwn +
    ini.nprinc + nnol*ini.npuknwn + nnol + nnol*ini.nuknwn + nnol*ini.npuknwn +
    nnol*ini.npuknwn + nnol*ini.npuknwn + nnol*ini.npuknwn + nnol*ini.npuknwn + nnol*ini.npuknwn +
    ini.ndim + nnol*ini.nprinc*nnol*ini.nprinc + 
    nnol*ini.npuknwn*nnol*ini.npuknwn + MPOINT*MSTRAIN*nnol*ini.ndim +
    MPOINT*ini.ndim*nnol + MPOINT*ini.ndim*nnol +
    nnol*ini.ndim + ini.ndim*ini.ndim +
    nnol*ini.nprinc*nnol*ini.nprinc + nnol*ini.npuknwn*nnol*ini.npuknwn  + nnol +
    mnolnuknwn + mnolnuknwn + length_nei;
  dbl_array = get_new<double>(n);

  indx = 0;
  coord = &dbl_array[indx]; indx += nnol*ini.ndim;
  new_coord = &dbl_array[indx]; indx += nnol*ini.ndim;
  h = &dbl_array[indx]; indx += MPOINT*nnol;
  coord_ip = &dbl_array[indx]; indx += ini.ndim;
  old_dof = &dbl_array[indx]; indx += nnol*ini.nuknwn;
  new_dof = &dbl_array[indx]; indx += nnol*ini.nuknwn;
  old_unknowns = &dbl_array[indx]; indx += ini.nuknwn;
  new_unknowns = &dbl_array[indx]; indx += ini.nuknwn;
  old_grad_old_unknowns = &dbl_array[indx]; indx += ini.ndim*ini.nuknwn;
  old_grad_new_unknowns = &dbl_array[indx]; indx += ini.ndim*ini.nuknwn;
  new_grad_old_unknowns = &dbl_array[indx]; indx += ini.ndim*ini.nuknwn;
  new_grad_new_unknowns = &dbl_array[indx]; indx += ini.ndim*ini.nuknwn;
  volume = &dbl_array[indx]; indx += MPOINT;
  force_element_volume = &dbl_array[indx]; indx += ini.nprinc;
  tendon_element_rhside = &dbl_array[indx]; indx += nnol*ini.npuknwn;
  residue_factor = &dbl_array[indx]; indx += ini.nprinc;
  element_residue = &dbl_array[indx]; indx += nnol*ini.npuknwn;
  element_dof_tmp_factor = &dbl_array[indx]; indx += nnol;
  element_dof_tmp = &dbl_array[indx]; indx += nnol*ini.nuknwn;
  element_lhside = &dbl_array[indx]; indx += nnol*ini.npuknwn;
  element_rhside = &dbl_array[indx]; indx += nnol*ini.npuknwn;
  element_matrix_delete = &dbl_array[indx];  indx += nnol*ini.npuknwn;
  element_rhside_delete = &dbl_array[indx]; indx += nnol*ini.npuknwn;
  condif_flow = &dbl_array[indx]; indx += ini.ndim;
  element_matrix_values = &dbl_array[indx]; indx += nnol*ini.nprinc*nnol*ini.nprinc;
  element_matrix = &dbl_array[indx]; indx += nnol*ini.npuknwn*nnol*ini.npuknwn;
  new_b = &dbl_array[indx]; indx += MPOINT*MSTRAIN*nnol*ini.ndim;
  old_d = &dbl_array[indx]; indx += MPOINT*ini.ndim*nnol;
  new_d = &dbl_array[indx]; indx += MPOINT*ini.ndim*nnol;
  massflow = &dbl_array[indx]; indx += nnol*ini.ndim;
  grad_massflow = &dbl_array[indx]; indx += ini.ndim*ini.ndim;
  element_matrix_second_values = &dbl_array[indx]; indx += nnol*ini.nprinc*nnol*ini.nprinc;
  element_matrix_second = &dbl_array[indx]; indx += nnol*ini.npuknwn*nnol*ini.npuknwn;
  element_softvar_tmp = &dbl_array[indx]; indx += nnol;
  element_dof_npoint = &dbl_array[indx]; indx += mnolnuknwn;
  element_dof_npoint_new = &dbl_array[indx]; indx += mnolnuknwn;
  nonlocal_element_info = &dbl_array[indx]; indx += length_nei;
  assert( indx<=n );

    // initialize
  array_set( tendon_element_rhside, 0., nnol*ini.npuknwn );
  array_set( element_rhside, 0., nnol*ini.npuknwn );
  array_set( element_matrix_delete, 0., nnol*ini.npuknwn );
  array_set( element_rhside_delete, 0., nnol*ini.npuknwn );
  array_set( element_lhside, 0., nnol*ini.npuknwn );
  array_set( element_residue, 0., nnol*ini.npuknwn );
  array_set( element_dof_tmp, 0., nnol*ini.nuknwn );
  array_set( element_dof_tmp_factor, 0., nnol );
  array_set( element_softvar_tmp, 0., nnol );
  array_set( condif_flow, 0., ini.ndim );
  array_set( massflow, 0., nnol*ini.ndim );
  array_set( grad_massflow, 0., ini.ndim*ini.ndim );
  array_set( element_matrix, 0., nnol*ini.npuknwn*nnol*ini.npuknwn );
  array_set( element_matrix_second, 0., nnol*ini.npuknwn*nnol*ini.npuknwn );
  array_set( element_dof_npoint, 0., mnolnuknwn );
  array_set( element_dof_npoint_new, 0., mnolnuknwn );
  array_set( nonlocal_element_info, 0., length_nei );

  db_get_if_exists( GROUP_AXISYMMETRIC, element_group, &axisymmetric, ldum );
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  db_get_if_exists( DOF_TYPE, 0, dof_type, ldum );
  db_get( DOF_PRINCIPAL, 0, dof_principal, ldum );
  db_get( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( OPTIONS_SOLVER, 0, &options_solver,
    ldum );
  db_get_if_exists( CONTROL_OPTIONS_SOLVER, icontrol, &options_solver,
    ldum );
  // solver (manual Professional 6.1047): the global record overwrites
  // every control_solver (see top.cc)
  db_get_if_exists( SOLVER, 0, &options_solver,
    ldum );
  db_get_if_exists( GROUP_MATERI_MEMBRANE, element_group, &membrane, ldum );
  db_get_if_exists( GROUP_TYPE, element_group, types, len_type );
  if ( len_type<=0 ) goto skip_element;
  // VG-SUCTION-DOF (2026-12-05): a -groundflow listed before -materi is
  // assembled after it, so that group_groundflow_permeability_vertical_stress
  // reads the constitutive stress of the same integration point, as the
  // Professional 02-08-2026 does in either group_type order
  for ( itype=0; itype<len_type && types[itype]!=-GROUNDFLOW; itype++ ) ;
  if ( itype<len_type ) {
    for ( ipuknwn=itype+1; ipuknwn<len_type; ipuknwn++ ) {
      if ( types[ipuknwn]==-MATERI ) {
        for ( ; ipuknwn>itype; ipuknwn-- ) {
          ldum = types[ipuknwn];
          types[ipuknwn] = types[ipuknwn-1];
          types[ipuknwn-1] = ldum;
        }
        break;
      }
    }
  }

  options_matrix_length = nnol*ini.nprinc*nnol*ini.nprinc;
  db_get_if_exists( OPTIONS_MATRIX_LENGTH, 0, &options_matrix_length, ldum );

    // Deleted elements (ELEMENT_DELETE_FACTOR active): the Professional
    // stores only the delete factor and the frozen released-stress RHS
    // (element_rhside_delete); it does NOT store a matrix-delete record.
    // The old GNU code restored a diagonal-only snapshot of the element
    // matrix here, which under-relaxed the deleted element. Now the element
    // matrix is recomputed each iteration and scaled in full by the delete
    // factor at add_to_system_vectors (see below). The nonlocal-softvar
    // search still returns early.
  if ( db_active_index( ELEMENT_RHSIDE_DELETE, element, VERSION_NORMAL ) &&
       ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY )
    return;
    // get dof of element
  for ( inol=0; inol<nnol; inol++ ) {
    inod = nodes[inol];
    indx = inod*ini.npuknwn;
    array_move( db_dbl( NODE_DOF, inod, VERSION_NORMAL ), 
      &old_dof[inol*ini.nuknwn], ini.nuknwn );
    array_move( db_dbl( NODE_DOF, inod, VERSION_NEW ),
      &new_dof[inol*ini.nuknwn], ini.nuknwn );
    // C145 (2026-12-04): the iteration that freezes the released load of a
    // partially deleted element (ELEMENT_RHSIDE_DELETE not yet stored)
    // evaluates the element in the state at the start of the step: zero
    // velocity, so the displacement and stress are the old ones. The step
    // predictor (new velocity = old velocity) gave an extrapolated stress
    // (2 x the stress force in a linear case) and a released load out of
    // equilibrium; the Professional 02-08-2026 freezes stress force plus
    // body force at the old state (0 at equilibrium).
    if ( ini.materi_velocity && !stress_recovery_post_pass &&
         db_active_index( ELEMENT_DELETE_FACTOR, element, VERSION_NORMAL ) &&
         !db_active_index( ELEMENT_RHSIDE_DELETE, element, VERSION_NORMAL ) ) {
      for ( idim=0; idim<ini.ndim; idim++ )
        new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder] = 0.;
    }
    if ( ini.materi_displacement ) {
      for ( idim=0; idim<ini.ndim; idim++ ) {
        new_dof[inol*ini.nuknwn+ini.dis_indx+idim*ini.nder] = 
          old_dof[inol*ini.nuknwn+ini.dis_indx+idim*ini.nder] +
          new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder] * dtime;   
      }
    }
  }
  	// added for options_element_dof
  if(ini.options_element_dof==-YES) {
    // F5 T2 V5: GET_IF_EXISTS, the step end drops the (zero) record of the
    // elements without an integration rule (springs, trusses, beams); the
    // buffers are zero then, as the record was
    db_get_if_exists( ELEMENT_INTPNT_DOF, element, element_dof_npoint, mnolnuknwn );		
    // C151 (2026-12-06): the kappa / kappa_shear of the previous global
    // iteration at the integration point (VERSION_NEW, written by the
    // previous material evaluation) feed the plasticity rules, as the
    // Professional 02-08-2026
    if( (ini.materi_plasti_softvar_nonlocal && !ini.find_local_softvar) ||
        ini.materi_plasti_kappa || ini.materi_plasti_kappa_shear )
    	iter_state_found = db_get_if_exists( ELEMENT_INTPNT_DOF, element, element_dof_npoint_new, mnolnuknwn, VERSION_NEW );		
    db_get( ELEMENT_DOF_INITIALISED, element, &element_dof_initialised, one );
  }
  if ( swit ) {
    pri( "old_dof", old_dof, nnol, ini.nuknwn );
    pri( "new_dof", new_dof, nnol, ini.nuknwn );
  }

  if ( ini.materi_diffusion ) {
    materi_diffusion_minimum = EPS_MATERI_DIFFUSION_MINIMUM;
    db_get_if_exists( MATERI_DIFFUSION_MINIMUM, 0,
      &materi_diffusion_minimum, ldum );
    for ( inol=0; inol<nnol; inol++ ) {
      if ( new_dof[inol*ini.nuknwn+ini.diff_indx] >= materi_diffusion_minimum )
        filled++;
    }
    if (        filled == 0    ) {
      element_empty = -YES;
    } else if ( filled == nnol ) {
      element_empty = -NO;
    } else {
      element_empty = -FRONT;
    }                                          
    length = 1;
    db_put( ELEMENT_EMPTY, element, &element_empty,
      length, VERSION_NEW );
    if ( element_empty==-YES ) goto skip_element;
  }

  if ( ini.materi_density ) {
    materi_density_minimum = EPS_MATERI_DENSITY_MINIMUM;
    db_get_if_exists( MATERI_DENSITY_MINIMUM, 0,
      &materi_density_minimum, ldum );
    for ( inol=0; inol<nnol; inol++ ) {
      if ( new_dof[inol*ini.nuknwn+ini.dens_indx] >= materi_density_minimum )
        filled++;
    }
    if (        filled == 0    ) {
      element_empty = -YES;
    } else if ( filled == nnol ) {
      element_empty = -NO;
    } else {
      element_empty = -FRONT;
    }                                          
    length = 1;
    db_put( ELEMENT_EMPTY, element, &element_empty,
      length, VERSION_NEW );
    if ( element_empty==-YES ) goto skip_element;
  }

  array_set( new_unknowns, 0., ini.nuknwn );
  for ( inol=0; inol<nnol; inol++ ) {
    array_add( &new_dof[inol*ini.nuknwn], new_unknowns, new_unknowns, ini.nuknwn );
  }
  array_multiply( new_unknowns, new_unknowns, 1./nnol, ini.nuknwn );
  materi_dens = get_materi_density( element, element_group, nnol, nodes, new_unknowns );

    // get element node coordinates
  for ( inol=0; inol<nnol; inol++ ) {
    inod = nodes[inol];
    db_get( NODE, inod, &coord[inol*ini.ndim], ldum );
    db_get( NODE, inod, &new_coord[inol*ini.ndim], ldum, VERSION_NEW );
  }
  if ( disp_primary_ref==-YES )
    array_move( coord, new_coord, nnol*ini.ndim );

  if ( db_active_index( OPTIONS_RESIDUEFACTOR, 0, VERSION_NORMAL ) )
    db_get( OPTIONS_RESIDUEFACTOR, 0, residue_factor, ldum );
  else array_set( residue_factor, 1., ini.nprinc );

    // lumped relaxation
  db_get_if_exists( CONTROL_RELAXATION_MATERI_VELOCITY, icontrol, 
    &control_relaxation_materi_velocity, ldum );
  db_get_if_exists( CONTROL_RELAXATION_CONDIF_TEMPERATURE, icontrol, 
    &control_relaxation_condif_temperature, ldum );
  db_get_if_exists( CONTROL_RELAXATION_GROUNDFLOW_PRESSURE, icontrol, 
    &control_relaxation_groundflow_pressure, ldum );
  db_get_if_exists( CONTROL_RELAXATION_WAVE_FSCALAR, icontrol, 
    &control_relaxation_wave_fscalar, ldum );
  db_get_if_exists( CONTROL_RELAXATION_MAXWELL_E, icontrol, 
    &control_relaxation_maxwell_e, ldum );
  for ( inol=0; inol<nnol; inol++ ) {
    for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
      iuknwn = ipuknwn*ini.nder;
      indx = inol*ini.npuknwn + ipuknwn;
      if      ( dof_type[iuknwn]==-MATERI_VELOCITY ) {
        element_lhside[indx] = control_relaxation_materi_velocity * dtime;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_materi_velocity * dtime;
      }
      else if ( dof_type[iuknwn]==-WAVE_FSCALAR ) {
        element_lhside[indx] = control_relaxation_wave_fscalar * dtime;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_wave_fscalar * dtime;
      }
      else if ( dof_type[iuknwn]==-CONDIF_TEMPERATURE ) {
        element_lhside[indx] = control_relaxation_condif_temperature;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_condif_temperature;
      }
      else if ( dof_type[iuknwn]==-GROUNDFLOW_PRESSURE ) {
        element_lhside[indx] = control_relaxation_groundflow_pressure;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_groundflow_pressure;
      }
      else if ( dof_type[iuknwn]==-MAXWELL_EI ) {
        element_lhside[indx] = control_relaxation_maxwell_e;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_maxwell_e;
      }
      else if ( dof_type[iuknwn]==-MAXWELL_ER ) {
        element_lhside[indx] = control_relaxation_maxwell_e;
        element_matrix[indx*nnol*ini.npuknwn+indx] = 
          control_relaxation_maxwell_e;
      }
    }
  }

    // structural elements
  if      ( name==-BEAM ) {
    beam_3d( element, element_group, coord, old_dof, 
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }
  else if ( name==-CONTACTSPRING ) {
    contactspring( element, name, element_group, 
      nnol, nodes, coord, old_dof,
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }
  else if ( name==-SPRING1 || name==-SPRING2 ) {
    spring( element, name, element_group, coord, old_dof,
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }
  else if ( db_active_index( GROUP_INTERFACE, element_group, VERSION_NORMAL ) ) {
    // interface elements (Carril A): 2D quadrilaterals whose strains are
    // the displacement differences between the two opposite sides
    // -prism12 (two tria6 sides): PRISM12-INTERFACE, 2026-12-06
    interface_element( element, name, element_group, coord, old_dof,
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }
  else if ( name==-TRUSS ) {
    truss( element, element_group, coord, old_dof, 
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }
  else if ( name==-TRUSSBEAM ) {
    beam_3d( element, element_group, coord, old_dof, 
      new_dof, element_lhside, element_matrix, element_rhside );
    truss( element, element_group, coord, old_dof, 
      new_dof, element_lhside, element_matrix, element_rhside );
    if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) return;
    goto add_to_system_vectors;
  }

    // update node coordinates for total lagrange for isoparametric elements
  for ( inol=0; inol<nnol; inol++ ) {
    inod = nodes[inol];
    if ( ini.materi_displacement && memory!=-TOTAL_LINEAR ) {
      for ( idim=0; idim<ini.ndim; idim++ ) new_coord[inol*ini.ndim+idim] +=
        new_dof[inol*ini.nuknwn+ini.dis_indx+idim*ini.nder];
    }
  }
  if ( swit ) {
    pri( "coord", coord, nnol, ini.ndim );
    pri( "new_coord", new_coord, nnol, ini.ndim );
  }

    // mass flow
  if ( ini.materi_velocity && ini.materi_density ) {
    for ( inol=0; inol<nnol; inol++ ) {
      dens = new_dof[inol*ini.nuknwn+ini.dens_indx];
      for ( idim=0; idim<ini.ndim; idim++ ) {
        vel = new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder];
        indx = inol*ini.ndim+idim;
        massflow[indx] = dens * vel;
        if ( axisymmetric==-YES ) {
          radius = new_coord[inol*ini.ndim];
          massflow[indx] *= 2. * PIRAD * radius;
        }
      }
    }
    if ( swit ) pri( "massflow", massflow, nnol, ini.ndim );
  }

  group_materi_plasti_boundary_evaluate( ini, nodes, nnol,
    element_group, plasti_on_boundary );

    // polynomials and integration point volumes
  pol( element, element_group, name, nnol, coord, new_coord, 
    npoint, h, old_d, new_d, new_b, volume );
  if ( swit ) {
    pri( "volume", volume, npoint );
    pri( "h", h, npoint, nnol );
    pri( "old_d", old_d, npoint*ini.ndim, nnol );
    pri( "new_d", new_d, npoint*ini.ndim, nnol );
  }

  //added for nonlocal_element_info
  if(ini.find_nonlocal_weights && scalar_dabs(ini.options_nonlocal_softvar)>TINY) {
    array_set(nonlocal_element_info, 0, length_nei);
    db_get( NONLOCAL_ELEMENT_INFO, element, nonlocal_element_info, 
  	  length_nei );		
    nonlocal_element_info[0]=npoint;
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        // coordinate of integration point
      matrix_ab( &h[ipoint*nnol], new_coord, coord_ip, 1, nnol, ini.ndim );
        // volume factor
      volume_factor( element_group, coord_ip, volfac );
        // volume integration point
      volumeip = volfac*volume[ipoint];
      for(int idim=0; idim<ini.ndim; idim++) 
	      nonlocal_element_info[1+ipoint*ini.ndim+idim]=coord_ip[idim];
      nonlocal_element_info[1+npoint*ini.ndim+ipoint]=volumeip;
    }
    db_put( NONLOCAL_ELEMENT_INFO, element, nonlocal_element_info, 
  	  length_nei );		

    delete[] int_array;
    delete[] dbl_array;

    return;
  }
  
  if(ini.options_element_dof==-YES) {
    if(ini.npointmax<npoint) {
       tn::out()<<"set 'number_of_intagration_points' at least "<<npoint<<" in inicialization part'"<<endl;
       exit_tn_on_error(); 
    }
  }
  
    // loop over integration points
  for ( ipoint=0; ipoint<npoint; ipoint++ ) {
    materi_ip_stress_current_valid = 0;   // VG-SUCTION-DOF (materi.cc, groundda.cc)
    if ( swit ) pri( "ipoint", ipoint );

      // old_unknowns
    matrix_ab( &h[ipoint*nnol], old_dof, old_unknowns, 1, nnol, ini.nuknwn );
    if ( swit ) pri( "old_unknowns", old_unknowns, ini.nuknwn );

      // new_unknowns
    matrix_ab( &h[ipoint*nnol], new_dof, new_unknowns, 1, nnol, ini.nuknwn );
    if ( swit ) pri( "new_unknowns", new_unknowns, ini.nuknwn );

    // C93: the -no integration-point stress store starts from the
    // interpolated unknowns, as ELEMENT_INTPNT_DOF does with -yes;
    // materi() overwrites it with the constitutive stress
    if ( materi_ip_stress!=NULL && element<materi_ip_stress_nelem &&
         ipoint<MPOINT && !ini.find_local_softvar &&
         !stress_recovery_post_pass ) {
      for ( long int ics=0; ics<6; ics++ )
        materi_ip_stress[(element*MPOINT+ipoint)*6+ics] =
          new_unknowns[ini.stres_indx+ics*ini.nder];
      materi_ip_stress_npoint[element] = npoint;
    }
    
	// added for options_element_dof
	// uses remembered values of dofs in integration point
	// whenever mesh changes, dofs in i. points are calculated from nodes
    if(ini.options_element_dof==-YES) {
    	long int startindx=ini.nuknwn*ipoint;
	if(element_dof_initialised) {
	  // the remembered IP dofs. The stress restore keeps the
	  // original MDIM*MDIM=9-slot limit (the solver behavior is
	  // untouched); the WRITE below stores the FULL stress block
	  // (6 components x nder slots, the compacted symmetric layout
	  // of stress_indx(), input.cc) because the materi_stress_force
	  // section integration (calcul_force.cc LOT 4) reads the
	  // syy/syz/szz components from ELEMENT_INTPNT_DOF, which the former
	  // 9-slot limit lost for the nder>1 models (`derivatives`,
	  // fixed 2026-08-28). The strain blocks keep the original
	  // MDIM*MDIM limit (the -1 block indices would make wider
	  // ranges catch unrelated slots).
          for ( int i=0; i<ini.nuknwn; i++ ) 
	    if((ini.hisv_indx>=0 && i>=ini.hisv_indx && i<(ini.hisv_indx+ini.materi_history_variables*ini.nder))||
	      (i>=ini.stres_indx && i<(ini.stres_indx+6*ini.nder))||
	      (ini.epe_indx>=0 && i>=ini.epe_indx && i<(ini.epe_indx+MDIM*MDIM))||
   	      (ini.epp_indx>=0 && i>=ini.epp_indx && i<(ini.epp_indx+MDIM*MDIM))||
   	      (ini.ept_indx>=0 && i>=ini.ept_indx && i<(ini.ept_indx+MDIM*MDIM))||
   	      (ini.epi_indx>=0 && i>=ini.epi_indx && i<(ini.epi_indx+MDIM*MDIM))||
	      // ISA back strain c and accumulated strain
	      (ini.isac_indx>=0 && i>=ini.isac_indx && i<(ini.isac_indx+6*ini.nder))||
	      (ini.isaeacc_indx>=0 && i==ini.isaeacc_indx)||
	      // F4 T6f WU2 (2026-10-11): the hardening parameter kappa is an
	      // integration-point state (manual: materi_plasti_kappa); read
	      // it back from ELEMENT_INTPNT_DOF instead of the h-lumped nodal value.
	      (ini.materi_plasti_kappa && i==ini.kap_indx) ||
	      // C68 (F4 T6f): the other integration-point states of the
	      // constitutive update (kappa_shear, cap1 pc, damage, the
	      // kinematic hardening rho and the Maxwell stresses) likewise.
	      (ini.materi_plasti_kappa_shear && i==ini.kapsh_indx) ||
	      // F5 T2 V7: the total strain kappas (history maxima)
	      (ini.materi_strain_total_kappa && i==ini.eptk_indx) ||
	      (ini.materi_strain_total_compression_kappa && i==ini.eptkc_indx) ||
	      (ini.materi_strain_total_shear_kappa && i==ini.eptks_indx) ||
	      (ini.materi_strain_total_tension_kappa && i==ini.eptkt_indx) ||
	      (ini.materi_plasti_cap1_history && i==ini.cap1_indx) ||
	      (ini.materi_plasti_hardsoil_history && i==ini.hshis_indx) ||
	      // HSHIS-SHARED-NODE (2026-12-19): the hardsoil plastic strain
	      // (gamma_p of the hardening, C157) is an integration-point state
	      (ini.materi_strain_plasti_hardsoil && i>=ini.hsepp_indx &&
	       i<(ini.hsepp_indx+6*ini.nder)) ||
	      (ini.materi_damage && i==ini.dam_indx) ||
	      // DOF-ELEMENT-DOF-SET (2026-11-25): f and work are
	      // integration-point states too (materi.cc writes them)
	      (ini.materi_plasti_f && i==ini.f_indx) || (ini.materi_work && i==ini.work_indx) ||
	      (ini.materi_plasti_rho && i>=ini.rho_indx && i<(ini.rho_indx+6*ini.nder)) ||
	      (ini.materi_maxwell_stress && i>=ini.mstres_indx &&
	       i<(ini.mstres_indx+ini.materi_maxwell_stress*6*ini.nder)) ||
	      i==ini.svloc_indx || i==ini.svnonloc_indx) 
	       old_unknowns[i]=element_dof_npoint[i+startindx];
	  // C151: previous global iteration value of the hardening
	  // parameters at this point (step-start value without a record)
	  if ( ini.materi_plasti_kappa ) new_unknowns[ini.kap_indx] = iter_state_found ?
	    element_dof_npoint_new[ini.kap_indx+startindx] : old_unknowns[ini.kap_indx];
	  if ( ini.materi_plasti_kappa_shear ) new_unknowns[ini.kapsh_indx] = iter_state_found ?
	    element_dof_npoint_new[ini.kapsh_indx+startindx] : old_unknowns[ini.kapsh_indx];
	  if ( ini.materi_plasti_hardsoil_history ) new_unknowns[ini.hshis_indx] = iter_state_found ?
	    element_dof_npoint_new[ini.hshis_indx+startindx] : old_unknowns[ini.hshis_indx];
	}
	else if ( ini.materi_plasti_hardsoil_history )
	  // C211 (2026-12-20): an element rebuilt from the node dofs (after
	  // control_restart or a mesh change) starts hshis at its step-start
	  // value, as an initialised element does. The interpolated new node
	  // value already holds the increment that a neighbouring hardsoil
	  // element assembled in this step; an element whose law does not
	  // update hshis kept it as its own increment (shared node 22 above
	  // the mean after a restart).
	  new_unknowns[ini.hshis_indx] = old_unknowns[ini.hshis_indx];
	if( ini.materi_plasti_softvar_nonlocal && ini.materi_plasti_softvar_local &&
			!ini.find_local_softvar ) {  
		new_unknowns[ini.svnonloc_indx]=element_dof_npoint_new[ini.svnonloc_indx+startindx];
		new_unknowns[ini.svloc_indx]=element_dof_npoint_new[ini.svloc_indx+startindx];
	}
	if( !(scalar_dabs(ini.options_nonlocal_softvar)>TINY) ) {
		if( ini.materi_plasti_softvar_nonlocal) 
			new_unknowns[ini.svnonloc_indx]=old_unknowns[ini.svnonloc_indx]; //No change
		if( ini.materi_plasti_softvar_local) 
			new_unknowns[ini.svloc_indx]=old_unknowns[ini.svloc_indx]; 
	}
    }
        
      // gradient of unknowns
    matrix_ab( &old_d[ipoint*ini.ndim*nnol], old_dof, old_grad_old_unknowns,
      ini.ndim, nnol, ini.nuknwn );
    matrix_ab( &old_d[ipoint*ini.ndim*nnol], new_dof, old_grad_new_unknowns,
      ini.ndim, nnol, ini.nuknwn );
    matrix_ab( &new_d[ipoint*ini.ndim*nnol], old_dof, new_grad_old_unknowns,
      ini.ndim, nnol, ini.nuknwn );
    matrix_ab( &new_d[ipoint*ini.ndim*nnol], new_dof, new_grad_new_unknowns,
      ini.ndim, nnol, ini.nuknwn );
    if ( swit ) {
      pri( "old_grad_old_unknowns", old_grad_old_unknowns, ini.ndim, ini.nuknwn );
      pri( "old_grad_new_unknowns", old_grad_new_unknowns, ini.ndim, ini.nuknwn );
      pri( "new_grad_old_unknowns", new_grad_old_unknowns, ini.ndim, ini.nuknwn );
      pri( "new_grad_new_unknowns", new_grad_new_unknowns, ini.ndim, ini.nuknwn );
    }

      // gradient of conservation variables
    if ( ini.materi_velocity && ini.materi_density ) {
      matrix_ab( &new_d[ipoint*ini.ndim*nnol], massflow, 
        grad_massflow, ini.ndim, nnol, ini.ndim );
      if ( swit ) pri( "grad_massflow", grad_massflow, ini.ndim, ini.ndim );
    }

      // coordinate of integration point
    matrix_ab( &h[ipoint*nnol], new_coord, coord_ip, 1, nnol, ini.ndim );
    if ( swit ) pri( "coord_ip", coord_ip, ini.ndim );

      // volume factor
    volume_factor( element_group, coord_ip, volfac );
    if ( swit ) pri( "volfac", volfac );

      // volume integration point
    if ( ini.materi_diffusion )
      volumeip = volfac*volume[ipoint]*new_unknowns[ini.diff_indx];
    else
      volumeip = volfac*volume[ipoint];

    if ( membrane==-YES && ini.materi_strain_total ) {
      if ( ini.ndim==2 )
        volumeip *= ( 1. + new_unknowns[ini.ept_indx+2*ini.nder] );
      else {
        assert( ini.ndim==1 );
        volumeip *= ( 1. + new_unknowns[ini.ept_indx+1*ini.nder] ) *
          ( 1. + new_unknowns[ini.ept_indx+2*ini.nder] );
      }
    }

      // total element volume
    element_volume += volumeip;

      // element force
    force_element_volume_set( element, nnol, nodes, coord_ip, force_element_volume );
    for ( inol=0; inol<nnol; inol++ ) {
      iprinc=0;
      for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
        iuknwn = ipuknwn*ini.nder;
        if ( dof_principal[iuknwn]>=0 ) {
          indx = inol*ini.npuknwn + ipuknwn;
          tmp = h[ipoint*nnol+inol] * force_element_volume[iprinc];
          element_rhside[indx] += volumeip * tmp;
          if ( ini.residue ) element_residue[indx] -= 
            h[ipoint*nnol+inol] * force_element_volume[iprinc];
          iprinc++;
        }
      }
    }

      // loop over differential operators
    for ( itype=0; itype<len_type; itype++ ) {
      type = types[itype];
      // groundflow_apply -no (manual Professional 6.555): the groundflow
      // equation is skipped for all timesteps (general.cc)
      if ( type==-GROUNDFLOW && groundflow_apply_off() ) continue;
      // Stress-only pass (stress_recovery_post_pass): only the MATERI block
      // (stress recovery) is assembled; the lumped/momentum operator and the
      // other physics are left untouched.
      if ( !stress_recovery_post_pass )
        general( element, name, nnol, element_group, type, 
        nodes, coord_ip, old_dof, new_dof, 
        old_unknowns, new_unknowns, 
        new_grad_new_unknowns, &h[ipoint*nnol], 
        &new_d[ipoint*ini.ndim*nnol], volumeip, npoint, ipoint,
        grad_massflow, element_rhside, element_residue, 
        element_lhside, element_matrix );
      if      ( type==-CONDIF ) {
        // C27: conductive heat flux -conductivity * grad(temp) at this
        // point (Professional 02-08-2026 element_flux_temperature, printed
        // by control_print_gmsh as the mean over the points)
        if ( ini.condif_temperature && !stress_recovery_post_pass &&
             !ini.find_local_softvar && ipoint<MPOINT ) {
          double flux_conductivity[MDIM];
          condif_conductivity_get( element, element_group, new_unknowns,
            flux_conductivity );
          for ( idim=0; idim<ini.ndim; idim++ )
            flux_temperature[ipoint*ini.ndim+idim] = -flux_conductivity[idim] *
              new_grad_new_unknowns[idim*ini.nuknwn+ini.temp_indx];
          flux_temperature_set = 1;
        }
        if ( !stress_recovery_post_pass )
        condif( element, element_group, nnol,
          &h[ipoint*nnol], coord_ip, volumeip,
          new_unknowns, element_lhside, element_matrix, element_rhside,
          element_residue );
      }
      else if ( type==-GROUNDFLOW ) {
        if ( !stress_recovery_post_pass )
        groundflow( element, element_group, nnol, nodes,
          coord_ip, &h[ipoint*nnol], 
          &new_d[ipoint*ini.ndim*nnol], volumeip, old_unknowns, 
          new_unknowns, new_grad_new_unknowns,
          element_matrix, element_rhside, element_residue );
      }
      else if ( type==-MATERI ) 
        materi( element, element_group, name, nnol, npoint, 
          nodes, plasti_on_boundary, coord_ip, coord, new_coord, ipoint,
          new_dof, &h[ipoint*nnol], &new_d[ipoint*ini.ndim*nnol], 
          &new_b[ipoint*MSTRAIN*nnol*ini.ndim], 
          volumeip, old_unknowns, new_unknowns,
          old_grad_old_unknowns, 
          old_grad_new_unknowns, new_grad_new_unknowns,
          element_lhside, element_matrix,
          element_rhside, element_residue, tendon_element_rhside );
      else if ( type==-MAXWELL_FREQUENCY ||  type==-MAXWELL_TIME ) {
        if ( !stress_recovery_post_pass )
        maxwell( type, element, element_group, nnol, volumeip,
          new_unknowns, old_dof, new_dof,
          &h[ipoint*nnol], &new_d[ipoint*ini.ndim*nnol], 
          element_lhside, element_matrix, element_matrix_second,
          element_rhside );
      }
      else if ( type==-WAVE ) {
        if ( !stress_recovery_post_pass )
          wave( element, element_group, nnol, 
          &h[ipoint*nnol], &new_d[ipoint*ini.ndim*nnol],
          volumeip, new_unknowns, new_grad_new_unknowns, 
          element_lhside, element_matrix, 
          element_rhside, element_residue );
      }
      else if ( type!=-EMPTY && type!=-NONE ) {
        pri( "Error detected for element ", element );
        pri( "Illegal group_type  ", type );
        exit_tn_on_error();
      }
    }

  if(!ini.find_local_softvar && !stress_recovery_post_pass) {//Not used when searching for local values of softening variable 
    
      // contribution to unknown gradients in nodes
    if ( ini.derivatives ) {
      for ( inol=0; inol<nnol; inol++ ) {
        for ( idim=0; idim<ini.ndim; idim++ ) {
          for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
            iuknwn = ipuknwn*ini.nder + idim + 1;
            element_dof_tmp[inol*ini.nuknwn+iuknwn] += h[ipoint*nnol+inol] * 
              new_grad_new_unknowns[idim*ini.nuknwn+ipuknwn*ini.nder];
          }
        }
        element_dof_tmp_factor[inol] += h[ipoint*nnol+inol];
      }
    }

      // contribution to element strain energy
    if ( ini.materi_strainenergy ) {
      element_strainenergy += volumeip * new_unknowns[ini.ener_indx];
    }
	// added for options_element_dof
    if(ini.options_element_dof==-YES) {
    	long int startindx=ini.nuknwn*ipoint;
        for ( int i=0; i<ini.nuknwn; i++ ) 
 	  if((ini.hisv_indx>=0 && i>=ini.hisv_indx && i<(ini.hisv_indx+ini.materi_history_variables*ini.nder))||
	    (i>=ini.stres_indx && i<(ini.stres_indx+6*ini.nder))||
	    (ini.epe_indx>=0 && i>=ini.epe_indx && i<(ini.epe_indx+MDIM*MDIM))||
   	    (ini.epp_indx>=0 && i>=ini.epp_indx && i<(ini.epp_indx+MDIM*MDIM))||
   	    (ini.ept_indx>=0 && i>=ini.ept_indx && i<(ini.ept_indx+MDIM*MDIM))||
   	    (ini.epi_indx>=0 && i>=ini.epi_indx && i<(ini.epi_indx+MDIM*MDIM))||
	    (ini.isac_indx>=0 && i>=ini.isac_indx && i<(ini.isac_indx+6*ini.nder))||
	    (ini.isaeacc_indx>=0 && i==ini.isaeacc_indx)||
	    (ini.materi_plasti_kappa && i==ini.kap_indx) || // F4 T6f WU2: IP kappa
	    // C68 (F4 T6f): the other integration-point states
	    (ini.materi_plasti_kappa_shear && i==ini.kapsh_indx) ||
	    // F5 T2 V7: the total strain kappas (history maxima)
	    (ini.materi_strain_total_kappa && i==ini.eptk_indx) ||
	    (ini.materi_strain_total_compression_kappa && i==ini.eptkc_indx) ||
	    (ini.materi_strain_total_shear_kappa && i==ini.eptks_indx) ||
	    (ini.materi_strain_total_tension_kappa && i==ini.eptkt_indx) ||
	    (ini.materi_plasti_cap1_history && i==ini.cap1_indx) ||
	    (ini.materi_plasti_hardsoil_history && i==ini.hshis_indx) ||
	    (ini.materi_strain_plasti_hardsoil && i>=ini.hsepp_indx &&
	     i<(ini.hsepp_indx+6*ini.nder)) ||
	    (ini.materi_damage && i==ini.dam_indx) ||
	    // DOF-ELEMENT-DOF-SET: f and work (materi.cc)
	    (ini.materi_plasti_f && i==ini.f_indx) || (ini.materi_work && i==ini.work_indx) ||
	    (ini.materi_plasti_rho && i>=ini.rho_indx && i<(ini.rho_indx+6*ini.nder)) ||
	    (ini.materi_maxwell_stress && i>=ini.mstres_indx &&
	     i<(ini.mstres_indx+ini.materi_maxwell_stress*6*ini.nder)) ||
	           i==ini.svloc_indx || i==ini.svnonloc_indx ||
	    // ELEMENT-INTPNT-DOF-TEMPERATURE (2026-11-27, Professional
	    // 02-08-2026 probes eidt t1-t5): the principal dofs (velocity,
	    // temperature, pressure) are written interpolated; the
	    // displacement is not written (0). Before, the -1 index of an
	    // unused strain block copied the slots 0..7 (velocity and
	    // displacement) and the temperature / pressure slots stayed 0.
	    dof_principal[i]>=0)
	    element_dof_npoint[i+startindx]=new_unknowns[i];//only for unknowns filled in materi.cc
    }
    } //Not used when searching for local values of softening variable - end
    if(ini.find_local_softvar) {
    	long int startindx=ini.nuknwn*ipoint;
	element_dof_npoint[ini.svloc_indx+startindx]=new_unknowns[ini.svloc_indx];
	long int npoint_nuknwn = npoint*ini.nuknwn;
	db_put( ELEMENT_INTPNT_DOF, element, element_dof_npoint, npoint_nuknwn, VERSION_NEW );		
    }
  }
  //end loop over integration points

  if(!ini.find_local_softvar && !stress_recovery_post_pass) {//Not used when searching for local values of softening variable 

  //added for options_element_dof 
  // Partially deleted element (ELEMENT_DELETE_FACTOR active): its
  // integration-point state is FROZEN at the value of the FIRST delete
  // iteration (manual Professional 6.174: the reactivated element takes
  // its strains/stresses from the moment just before being deleted;
  // global_element_dof_apply defaults to -yes in the Professional, so
  // the element remembers its own IP values). The frozen released load
  // (ELEMENT_RHSIDE_DELETE) is captured in the same first iteration; from
  // then on the stored ELEMENT_INTPNT_DOF must NOT follow the recomputed
  // constitutive value (measured on delete2.dat: the recompute drifts to
  // 1.4 while the Professional freezes the pre-deletion 1.0, which then
  // changes the reactivated element's equilibrium to 1.0 instead of the
  // documented 0.8). ELEMENT_INTPNT_DOF VERSION_NEW is a copy of VERSION_NORMAL
  // at the step start, so skipping the PUT keeps the frozen value across
  // the step-end version copy.
  if ( ini.options_element_dof==-YES &&
       !( db_active_index( ELEMENT_DELETE_FACTOR, element, VERSION_NORMAL ) &&
          db_active_index( ELEMENT_RHSIDE_DELETE, element, VERSION_NORMAL ) ) ) {
    // F5 T2 V5: the npoint points of the element only (manual 6.437, as
    // the Professional 02-08-2026 writes element_intpnt_dof), not the
    // npointmax-point buffer; the record keeps that length from now on.
    long int npoint_nuknwn = npoint*ini.nuknwn;
    db_put( ELEMENT_INTPNT_DOF, element, element_dof_npoint, npoint_nuknwn, VERSION_NEW );
  }		
  
  array_multiply( tendon_element_rhside, tendon_element_rhside,
    1./npoint, nnol*ini.npuknwn );
  array_add( tendon_element_rhside, element_rhside, 
    element_rhside, nnol*ini.npuknwn );
  if ( ini.derivatives ) {
    for ( inol=0; inol<nnol; inol++ ) {
      indx = inol * ini.nuknwn;
      if ( element_dof_tmp_factor[inol]!=0. ) 
        array_multiply( &element_dof_tmp[indx], &element_dof_tmp[indx],
        1./element_dof_tmp_factor[inol], ini.nuknwn );
    }
  }

    // area integrals. Elements of groups with type -empty/-none only
    // (group_type X -empty) carry no loads: skipping them keeps edge
    // loads (force_element_edge* and friends) from being applied TWICE
    // on a face shared by a material element and an -empty element
    // (corpus force12: face between group 1 and group 2).
  {
    long int itype_empty=0, any_material_type=0;
    for ( itype_empty=0; itype_empty<len_type; itype_empty++ ) {
      if ( types[itype_empty]!=-EMPTY && types[itype_empty]!=-NONE )
        any_material_type = 1;
    }
    if ( any_material_type ) {
      area( element, name, element_group, nnol, nodes, new_coord, new_dof, 
        element_lhside, element_matrix, element_rhside );
    }
  }

    // residue
  if ( ini.residue ) {
    for ( inol=0; inol<nnol; inol++ ) {
      ipuknwn = ini.res_indx/ini.nder;
      res = element_residue[inol*ini.npuknwn+ipuknwn];
      iprinc = 0;
      for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
        iuknwn = ipuknwn * ini.nder;
        if ( dof_principal[iuknwn]>=0 ) {
  	      res += residue_factor[iprinc] * 
            scalar_dabs(element_residue[inol*ini.npuknwn+ipuknwn]);
          iprinc++;
        }
      }
      ipuknwn = ini.res_indx/ini.nder;
      iuknwn = ipuknwn * ini.nder;
      indx = inol*ini.npuknwn + ipuknwn;
      element_rhside[indx] += ( res - new_dof[inol*ini.nuknwn+iuknwn] ) / dtime;
      element_lhside[indx] += 1. / dtime;
    }
  }

    // store elements results
  length = 1;
  db_put( ELEMENT_VOLUME, element, &element_volume, length );
  if ( ini.materi_velocity ) {
    element_mass = materi_dens * element_volume;
    db_put( ELEMENT_MASS, element, &element_mass, length );
  }
  if ( ini.materi_strainenergy ) {
    db_put( ELEMENT_STRAINENERGY, element, &element_strainenergy, 
      length );
  }
  if ( flux_temperature_set ) {
    length = npoint*ini.ndim;
    db_put( ELEMENT_FLUX_TEMPERATURE, element, flux_temperature,
      length );
  }
  }//Not used when searching for local values of softening variable - end
  
  add_to_system_vectors:

    // Deleted-element semantics (Professional): the deleted element applies
    // its FROZEN released-stress internal force as a nodal load and contributes
    // NOTHING else. On the first iteration in which the factor is active the
    // freshly computed element RHS is stored as the frozen released load
    // (element_rhside_delete); on later iterations the frozen value is reused
    // (scaled by element_delete_factor).
    //
    // The frozen RHS is a CONSTANT, so the element's tangent contribution to
    // the staggered momentum residual must vanish: the historic "scale the
    // full element matrix by element_delete_factor" left the deleted element's
    // stiffness in the solve while its internal force was frozen, so the
    // Newton cancellation A = dt*K = dt*B^T*C*B no longer held and the
    // staggered u-sigma map relaxed geometrically instead of solving in one
    // pass (mpc5 contracted at rate 0.5, reaching sigyy=0.5 only at k~12
    // instead of at the test's own 2 iterations). Zeroing the matrix (and the
    // lumped lhside used by the nodal stress projection) restores the
    // Jacobian consistency; the released load keeps carrying the delete.
    //
    // Measured against the Professional binary (02-08-2026): the full node_dof
    // field of mpc5 and delete3 is reproduced exactly for every delete factor
    // tested (mpc5 post_point sigyy=0.5 at the test's 2 iterations, delete3
    // sigyy=0.6). The GNU nodal-stress projection is a post-solve lumped update
    // of the pre-solve residual, so the reported stress trails the velocity by
    // one iteration (the Professional reports it in sync).
  if ( db_active_index( ELEMENT_DELETE_FACTOR, element, VERSION_NORMAL ) ) {
    // Stress-only pass: the frozen released load is already stored and must
    // NOT be re-applied (it would double the momentum RHS); only the stress
    // exclusion below is needed.
    if ( !stress_recovery_post_pass ) {
    db_get( ELEMENT_DELETE_FACTOR, element, &element_delete_factor, ldum );
    if ( !db_active_index( ELEMENT_RHSIDE_DELETE, element, VERSION_NORMAL ) ) {
      length = nnol*ini.npuknwn;
      db_put( ELEMENT_RHSIDE_DELETE, element, element_rhside,
        length );
      delete_capture_iteration = 1;  // read by solve() (C145)
    }
    db_get( ELEMENT_RHSIDE_DELETE, element, element_rhside_delete,
      ldum );
    for ( inol=0; inol<nnol*ini.npuknwn; inol++ ) {
      element_rhside[inol] = element_delete_factor * element_rhside_delete[inol];
      element_lhside[inol] = 0.;
    }
    }
    // A currently deleted element is EXCLUDED from the nodal stress
    // recovery: its stress slots contribute neither numerator nor
    // denominator, so a node whose only adjacent element is deleted keeps
    // its previous stress and a shared node is recovered from the active
    // elements alone (measured on delete3: the Professional's node_lhside
    // for the stress dofs is 1 on the shared nodes and 0 on the nodes
    // exclusive to the deleted element, node_dof = 0.6/1.0). The frozen
    // released load (element_rhside_delete) is a MOMENTUM right-hand side;
    // leaving it in the stress slots would pollute the absolute average
    // (the reverted 2026-09-15 naive attempt: delete3 0.6 -> 0.12).
    if ( stress_recovery_absolute && ini.stres_indx>=0 ) {
      long int ip0 = ini.stres_indx/ini.nder;
      for ( inol=0; inol<nnol; inol++ )
        for ( ipuknwn=ip0; ipuknwn<ip0+6; ipuknwn++ ) {
          element_rhside[inol*ini.npuknwn+ipuknwn] = 0.;
          element_lhside[inol*ini.npuknwn+ipuknwn] = 0.;
        }
    }
    // K15 (2026-11-28): the absolutely recovered kappa likewise
    if ( ini.materi_plasti_kappa ) {
      for ( inol=0; inol<nnol; inol++ ) {
        element_rhside[inol*ini.npuknwn+ini.kap_indx/ini.nder] = 0.;
        element_lhside[inol*ini.npuknwn+ini.kap_indx/ini.nder] = 0.;
      }
    }
    for ( inol=0; inol<nnol*ini.npuknwn*nnol*ini.npuknwn; inol++ )
      element_matrix[inol] = 0.;
  }

  if(!ini.find_local_softvar) {//Not used when searching for local values of softening variable 

    // store element matrices sparse; not during the post-solve passes
    // (stress-only sync and material state pass, top.cc): no solve
    // follows them, so the stored matrices stay those of the last solve
    // (also what a step-close control_eigen uses)
  if ( !stress_recovery_post_pass && !tn::current_run().serial.top.material_state_post_pass &&
       options_solver!=-DIAGONAL && options_solver!=-NONE ) {

    length_element_matrix_values = 0;
    for ( inol=0; inol<nnol; inol++ ) {
      inod = nodes[inol];
      for ( jnol=0; jnol<nnol; jnol++ ) {
        jnod = nodes[jnol];
        for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
          iuknwn = ipuknwn*ini.nder;
          for ( jpuknwn=0; jpuknwn<ini.npuknwn; jpuknwn++ ) {
            juknwn = jpuknwn*ini.nder;
            indxi = inol*ini.npuknwn + ipuknwn;
            indxj = jnol*ini.npuknwn + jpuknwn;
            if ( dof_principal[iuknwn]>=0 && dof_principal[juknwn]>=0 ) {
              tmp1 = element_matrix[indxi*nnol*ini.npuknwn+indxj];
              tmp2 = element_matrix_second[indxi*nnol*ini.npuknwn+indxj];
              test1 = scalar_dabs(tmp1)>EPS_MATRIX;
              test2 = scalar_dabs(tmp2)>EPS_MATRIX;
              if ( test1 || test2 ) {
                element_matrix_values[length_element_matrix_values] = tmp1;
                element_matrix_second_values[length_element_matrix_values] = tmp2;
                element_matrix_unknowns[2*length_element_matrix_values+0] = 
                  inod*ini.npuknwn + ipuknwn;
                element_matrix_unknowns[2*length_element_matrix_values+1] = 
                  jnod*ini.npuknwn + jpuknwn;
                group_matrix_unknowns[4*length_element_matrix_values+0] = inol;
                group_matrix_unknowns[4*length_element_matrix_values+1] = ipuknwn;
                group_matrix_unknowns[4*length_element_matrix_values+2] = jnol;
                group_matrix_unknowns[4*length_element_matrix_values+3] = jpuknwn;
                length_element_matrix_values++;
              }
            } 
          }
        }
      }
    }
    if ( length_element_matrix_values>0 ) {
      if ( length_element_matrix_values>options_matrix_length ) {
        pri( "Error: too small value for OPTIONS_MATRIX_LENGTH for element", element );
        pri( "Set OPTIONS_MATRIX_LENGTH at least to", length_element_matrix_values );
        tn::fatal(TN_EXIT_STATUS);
      }
      db_get_if_exists( OPTIONS_MATRIX_GROUP, 0, &options_matrix_group, ldum );
      length = length_element_matrix_values;
      if ( options_matrix_group==-YES ) {
        if ( axisymmetric==-YES ) {
          pri( "Error: OPTIONS_MATRIX_GROUP cannot be used icw axisymmetry." );
          exit_tn_on_error();
        }
        parallel_sys_lock();
        if ( !db_active_index( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL) ) {
          db_put( GROUP_MATRIX_VALUES, element_group, element_matrix_values, 
            length );
          if ( ini.eigen_active ) {
            db_put( GROUP_MATRIX_SECOND_VALUES, element_group, 
              element_matrix_second_values, length );
          }
          length = 4*length_element_matrix_values;
          db_put( GROUP_MATRIX_UNKNOWNS, element_group, group_matrix_unknowns,
          length );
        }
        parallel_sys_unlock();
      }
      else {
        db_put( ELEMENT_MATRIX_VALUES, element, element_matrix_values, 
          length );
        if ( ini.eigen_active ) {
          db_put( ELEMENT_MATRIX_SECOND_VALUES, element, element_matrix_second_values, length );
        }
        length = 2*length_element_matrix_values;
        db_put( ELEMENT_MATRIX_UNKNOWNS, element, element_matrix_unknowns,
          length );
      }
    }
  }

    // add
  for ( inol=0; inol<nnol; inol++ ) {
    inod = nodes[inol];
    indx = ithread*(1+max_node)+inod;
    st.node_nel[indx]++;
    indx = ithread*(1+max_node)*ini.npuknwn+inod*ini.npuknwn;
    array_add( &st.node_rhside[indx], &element_rhside[inol*ini.npuknwn], 
      &st.node_rhside[indx], ini.npuknwn );
    for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
      iuknwn = ipuknwn*ini.nder;
      if ( options_solver==-DIAGONAL || dof_principal[iuknwn]<0 )
       	st.node_lhside[indx+ipuknwn] += element_lhside[inol*ini.npuknwn+ipuknwn];
    }
    indx = ithread*(1+max_node)*ini.nuknwn+inod*ini.nuknwn;
    array_add( &st.node_dof_tmp[indx], &element_dof_tmp[inol*ini.nuknwn], 
      &st.node_dof_tmp[indx], ini.nuknwn );
  }

    // The frozen released-stress RHS (ELEMENT_RHSIDE_DELETE) is stored and
    // applied at add_to_system_vectors above; no matrix-delete snapshot is
    // kept (the Professional has no element_matrix_delete record).

    // some final printing
  if ( swit ) {
    if ( options_solver!=-DIAGONAL ) {
      pri( "element_matrix", element_matrix, nnol*ini.npuknwn, nnol*ini.npuknwn );
      if ( ini.materi_stress ) pri( "element_matrix_second", 
        element_matrix_second, nnol*ini.npuknwn, nnol*ini.npuknwn );
    }
    pri( "element_lhside", element_lhside, nnol, ini.npuknwn );
    pri( "element_rhside", element_rhside, nnol, ini.npuknwn );
    pri( "element_residue", element_residue, nnol, ini.npuknwn );
  }
  if(ini.find_local_softvar>0) tn::out()<<ini.find_local_softvar<<endl;

  }//Not used when searching for local values of softening variable - end

  skip_element:

  delete[] int_array;
  delete[] dbl_array;

  if ( swit ) pri( "Out routine ELEM" );
}
