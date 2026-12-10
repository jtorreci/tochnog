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

// dof_limit (manual Professional 6.411): clamp the primary values of a
// node to the allowed [lower, upper] range of each dof (two values per dof
// in dof_label order). Measured on the Professional 02-08-2026 (probes
// f5/v5b b_lim, b_m22, f_s1): the node_dof records of every node are
// clamped, prescribed nodes and averaged dofs (stresses) included; a
// clamped velocity also clamps the displacement increment; the
// element_intpnt_dof records are not clamped.
static void dof_limit_clamp( double node_dof_new[], double limit[] )
{
  long int ipuknwn=0, iuknwn=0;

  for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
    iuknwn = ipuknwn*nder;
    if ( node_dof_new[iuknwn]<limit[2*ipuknwn] )
      node_dof_new[iuknwn] = limit[2*ipuknwn];
    if ( node_dof_new[iuknwn]>limit[2*ipuknwn+1] )
      node_dof_new[iuknwn] = limit[2*ipuknwn+1];
  }
}

// dof_limit on every node (serial): used after the nodal updates that do
// not pass through parallel_new_dof_diagonal (top.cc, hoisted stress sync
// and the end of the time step).
void dof_limit_apply( void )
{
  long int inod=0, max_node=-1, ldum=0, idum[1];
  double limit[2*MPUKNWN];

  if ( !db( DOF_LIMIT, 0, idum, limit, ldum, VERSION_NORMAL, GET_IF_EXISTS ) )
    return;
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( db_active_index( NODE, inod, VERSION_NORMAL ) )
      dof_limit_clamp( db_dbl( NODE_DOF, inod, VERSION_NEW ), limit );
  }
}

void parallel_new_dof_before( void )

{
  long int max_node=0, ipuknwn=0, iuknwn=0, idim=0, iloop=0, nloop=0, 
    inod=0, ldum=0, ithread=0, idum[1], *next_of_loop=NULL;
  double ddum[1], dtime=0., tmp=0., force_gravity[MDIM], node_damping[MDIM], 
    node_stiffness[MDIM], node_mass[MDIM], *node_dof=NULL, *node_dof_new=NULL, 
    *node_rhside=NULL, *node_lhside=NULL;

  if ( materi_velocity ) {
    // inertia_apply / control_inertia_apply (manual Professional 6.785,
    // default -no), read as in general.cc: the mass of a node_mass enters
    // the equations only when the inertia is applied; its gravity load
    // m*g always acts (C179, Professional 02-08-2026, probes c179 s1-s3)
    long int options_inertia=-NO, icontrol=0;
    db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
    db( OPTIONS_INERTIA, 0, &options_inertia, ddum, ldum, VERSION_NORMAL,
      GET_IF_EXISTS );
    {
      long int inertia_switches[DATA_ITEM_SIZE];
      if ( db( CONTROL_OPTIONS_INERTIA, icontrol, inertia_switches, ddum,
          ldum, VERSION_NORMAL, GET_IF_EXISTS ) )
        options_inertia = inertia_switches[0];
    }
    const double mass_factor = ( options_inertia==-YES ) ? 1. : 0.;
    array_set( node_damping, 0., ndim );
    array_set( node_stiffness, 0., ndim );
    array_set( node_mass, 0., ndim );
    array_set( force_gravity, 0., ndim );
    db( DTIME, 0, idum, &dtime, ldum, VERSION_NEW, GET );
    force_gravity_calculate( force_gravity );
    // force_point is applied by top(), serially, before the threads
    // start: called here, inside parallel_sys_routine, it ran once per
    // thread and the load was added nthread times.
    db_max_index( NODE, max_node, VERSION_NORMAL, GET );
    if ( max_node>=0 ) {
      next_of_loop = get_new_int(1+max_node);
      parallel_sys_next_of_loop( next_of_loop, max_node, nloop, ithread );
      for ( iloop=0; iloop<nloop; iloop++ ) {
        inod = next_of_loop[iloop];
        if ( inod>max_node )
          break;
        else if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
          node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
          node_dof_new = db_dbl( NODE_DOF, inod, VERSION_NEW );
          node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
          node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
          // per node: GET_IF_EXISTS leaves the arrays untouched when the
          // node has no record, so a value set once before the loop
          // leaked into the next nodes of the same thread (F6, 1 vs 4
          // threads differed: test-2014 node_force_inertia)
          array_set( node_damping, 0., ndim );
          array_set( node_stiffness, 0., ndim );
          array_set( node_mass, 0., ndim );
          db( NODE_DAMPING, inod, idum, node_damping, ldum,
            VERSION_NORMAL, GET_IF_EXISTS );
          db( NODE_STIFFNESS, inod, idum, node_stiffness, ldum,
            VERSION_NORMAL, GET_IF_EXISTS );
          db( NODE_MASS, inod, idum, node_mass, ldum,
            VERSION_NORMAL, GET_IF_EXISTS );
          // node_force: discrete nodal force (manual Professional 6.887),
          // an EXTERNAL load, +force along +x: node_rhside holds
          // external - internal, so the force is ADDED (same convention
          // as force_point and force_element_edge). C28 (2026-10-06):
          // the old "-=" pushed the node the wrong way (1D probe Pro
          // velx +1, GNU -2: the reversed load compressed the bar to
          // exactly zero length, a singular state, hence the "-2").
          {
            double node_force[MDIM];
            array_set( node_force, 0., MDIM );
            if ( db( NODE_FORCE, inod, idum, node_force, ldum,
                VERSION_NORMAL, GET_IF_EXISTS ) ) {
              for ( idim=0; idim<ndim; idim++ ) {
                ipuknwn = vel_indx/nder + idim;
                node_rhside[ipuknwn] += node_force[idim];
              }
            }
          }
          for ( idim=0; idim<ndim; idim++ ) {
            ipuknwn = vel_indx/nder + idim;
            iuknwn = vel_indx + idim * nder;
            // node_rhside holds external - internal: the inertia m*a is
            // subtracted, the gravity load m*g is an external force and is
            // added (C179: the old "+ m*g" inside tmp pushed it upwards)
            node_lhside[ipuknwn] += node_stiffness[idim]*dtime + node_damping[idim] +
              mass_factor * node_mass[idim] / dtime;
            tmp = node_damping[idim] * node_dof_new[iuknwn] +
              mass_factor * node_mass[idim] *
              ( node_dof_new[iuknwn] - node_dof[iuknwn] ) / dtime -
              node_mass[idim] * force_gravity[idim];
            if ( materi_displacement )
              tmp += node_stiffness[idim] * node_dof_new[dis_indx+idim*nder];
            else if ( materi_velocity_integrated ) 
              tmp += node_stiffness[idim] * node_dof_new[veli_indx+idim*nder];
            node_rhside[ipuknwn] -= tmp;
          }
          // node_inertia (manual Professional 6.889): a node_mass does not
          // fill it (C179, Professional 02-08-2026): without the inertia
          // applied the record keeps its input values, with it the record
          // holds the material share only (elem.cc, C162).
        }
      }
      delete[] next_of_loop;
    }
  }

}

void parallel_new_dof_diagonal( void )

{
  long int inod=0, max_node=0, ipuknwn=0, iuknwn=0, iprinc=0, iloop=0, nloop=0, 
    ithread=0, icontrol=0, idim=0, ind=0, options_solver=-MATRIX_ITERATIVE_BICG, 
    ldum=0, idum[1], dof_principal[MUKNWN], *next_of_loop=NULL, *node_bounded=NULL,
    use_dof_limit=0;
  double tmp=0., dtime=0., ddum[1], options_relaxation[MPRINC], *node_dof=NULL, 
    *node_dof_new=NULL, *node_rhside=NULL, *node_lhside=NULL,
    dof_limit[2*MPUKNWN];

  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
  db( DTIME, 0, idum, &dtime, ldum, VERSION_NEW, GET );
  db( OPTIONS_SOLVER, 0, &options_solver, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );
  db( CONTROL_OPTIONS_SOLVER, icontrol, &options_solver, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );
  // solver (manual Professional 6.1047): the global record overwrites
  // every control_solver (see top.cc)
  db( SOLVER, 0, &options_solver, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL, GET );
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  array_set( options_relaxation, 1., nprinc );
  db( OPTIONS_RELAXATION, 0, idum, options_relaxation, 
    ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( CONTROL_OPTIONS_RELAXATION, icontrol, idum, options_relaxation, 
    ldum, VERSION_NORMAL, GET_IF_EXISTS );
  use_dof_limit = db( DOF_LIMIT, 0, idum, dof_limit, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );

  if ( max_node>=0 ) {
    next_of_loop = get_new_int(1+max_node);
    parallel_sys_next_of_loop( next_of_loop, max_node, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      inod = next_of_loop[iloop];
      if ( inod>max_node )
        break;
      else if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
        node_dof_new = db_dbl( NODE_DOF, inod, VERSION_NEW );
        node_bounded = db_int( NODE_BOUNDED, inod, VERSION_NORMAL );
        node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
        node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
        iprinc = 0;
        for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
          iuknwn = ipuknwn*nder;
          if ( !node_bounded[ipuknwn] && node_lhside[ipuknwn]!=0. ) {
            // global_element_dof_apply -only: the non-principal dofs stay in
            // the integration points, the nodes are not updated
            if ( element_dof_only && dof_principal[iuknwn]<0 ) ;
            else if ( options_solver==-DIAGONAL || dof_principal[iuknwn]<0 ) {
              tmp = node_rhside[ipuknwn] / node_lhside[ipuknwn];
              if ( dof_principal[iuknwn]>=0 ) tmp *= options_relaxation[iprinc];
              // Nodal stress recovery (2026-09-15, Professional
              // alignment): the Professional ASSIGNS the absolute
              // weighted average of the per-element nodal stresses
              // (node_rhside = sum(volume*weight*new_sig),
              // node_lhside = sum(volume*weight)); it does not
              // accumulate the element stress increments. The stress
              // dofs are non-principal, so this is a post-solve update.
              // Every other non-principal dof keeps the incremental
              // (+=) form.
              if ( stress_recovery_absolute && stres_indx>=0 &&
                   iuknwn>=stres_indx && iuknwn<stres_indx+6*nder )
                node_dof_new[iuknwn] = tmp;
              // K15 (2026-11-28): kappa assigned as the stress (materi.cc
              // absolute numerator/denominator); clamped at 0 below
              else if ( materi_plasti_kappa && iuknwn==kap_indx )
                node_dof_new[iuknwn] = tmp;
              else
                node_dof_new[iuknwn] += tmp;
              if ( iuknwn==stres_indx+0*nder ) {
              }
              if ( iuknwn==stres_indx+3*nder ) {
              }
            }
          }
          if ( dof_principal[iuknwn]>=0 ) iprinc++;
        }
        // dof_limit: clamp the solved and updated values first, so the
        // integrated dofs below (displacement = old + v*dt, ...) follow
        // the clamped velocity (Professional b_m22: disx = clamped velx*dt)
        if ( use_dof_limit ) dof_limit_clamp( node_dof_new, dof_limit );
        if ( materi_damage ) {
          iuknwn = dam_indx;
          if ( node_dof_new[iuknwn]<0. ) node_dof_new[iuknwn] = 0.;
          if ( node_dof_new[iuknwn]>1. ) node_dof_new[iuknwn] = 1.;
        }
        if ( materi_displacement ) {
          for ( idim=0; idim<ndim; idim++ ) {
            iuknwn = dis_indx + idim * nder;
            ind = vel_indx+idim*nder;   
            node_dof_new[iuknwn] = node_dof[iuknwn] + node_dof_new[ind] * dtime;   
          }
        }
        if ( materi_displacement_relative ) {
          for ( idim=0; idim<ndim; idim++ ) {
            iuknwn = dis_rel_indx + idim * nder;
            ind = vel_indx+idim*nder;   
            node_dof_new[iuknwn] = node_dof[iuknwn] + node_dof_new[ind] * dtime;   
          }
        }
        if ( materi_plasti_kappa ) {
          iuknwn = kap_indx;
          if ( node_dof_new[iuknwn]<0. ) node_dof_new[iuknwn] = 0.;
        }
        if ( materi_plasti_cap1_history ) {
          iuknwn = cap1_indx;
          // C68b: c1his is stored <= 0 (Professional 02-08-2026).
          node_dof_new[iuknwn] = -scalar_dabs( node_dof_new[iuknwn] );
        }
        if ( ( materi_stress_pressure_history || materi_plasti_hardsoil_history ) &&
             materi_stress ) {
          // materi_stress_pressure_history (manual Professional 4.50)
          // and materi_plasti_hardsoil_history (manual 4.22, hardsoil
          // model): the maximum of the absolute value of the pressure
          // over time is added to the node_dof records (SHARED dof
          // sph_indx, same concept). p = -sig_mean (positive in
          // compression, same convention as the young_power/poisson_power
          // records). node_dof_new was copied from node_dof (VERSION_NORMAL)
          // at step start, so this is max(previous max, |p_new|): the
          // record is kept while unloading/reloading (|p| < max) and
          // updated when the current pressure is the new maximum. The
          // consumers are group_materi_elasti_stress_pressure_history_factor
          // and the hardsoil E50/Eur switch in set_stress() (stress.cc),
          // which read the interpolated dof.
          // C171: each record has its own dof (sph_indx, hshis_indx)
          tmp = scalar_dabs( -( node_dof_new[stres_indx] +
            node_dof_new[stres_indx+3*nder] +
            node_dof_new[stres_indx+5*nder] ) / 3. );
          if ( materi_stress_pressure_history &&
               node_dof_new[sph_indx] < tmp ) node_dof_new[sph_indx] = tmp;
          if ( materi_plasti_hardsoil_history &&
               node_dof_new[hshis_indx] < tmp ) node_dof_new[hshis_indx] = tmp;
        }
        if ( materi_acceleration ) {
          // acceleration records (manual Professional 4.11): the GNU
          // scheme solves velocities, so a = (v_new - v_old)/dt of the
          // step. For nodes whose acceleration is prescribed via
          // bounda_dof -accx the velocity bound is v_new = v_old + a*dt
          // (bounda.cc), so the derived value equals the prescribed
          // acceleration automatically.
          for ( idim=0; idim<ndim; idim++ ) {
            iuknwn = acc_indx + idim * nder;
            ind = vel_indx+idim*nder;
            node_dof_new[iuknwn] =
              ( node_dof_new[ind] - node_dof[ind] ) / dtime;
          }
        }
        if ( materi_velocity_integrated ) {
          for ( idim=0; idim<ndim; idim++ ) {
            iuknwn = veli_indx + idim * nder;
            ind = vel_indx+idim*nder;   
            node_dof_new[iuknwn] = node_dof[iuknwn] + node_dof_new[ind] * dtime;   
          }
        }
        if ( materi_void_fraction ) {
          iuknwn = void_indx;
          if ( node_dof_new[iuknwn]<0. ) node_dof_new[iuknwn] = 0.;
          if ( node_dof_new[iuknwn]>1. ) node_dof_new[iuknwn] = 1.;
        }
        if ( maxwell_e ) {
          for ( idim=0; idim<MDIM; idim++ ) {
            iuknwn = maxe_indx + idim*nder;
            node_dof_new[iuknwn] = node_dof[iuknwn] +
              node_dof_new[maxfe_indx+idim*nder] * dtime;   
          }
        }
        if ( wave_scalar ) {
          iuknwn = scal_indx;
          node_dof_new[iuknwn] = node_dof[iuknwn] +
            node_dof_new[fscal_indx] * dtime;   
        }
        if ( derivatives ) {
          for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
            if ( !node_bounded[ipuknwn] ) {
              iuknwn = ipuknwn*nder;
              node_dof_new[iuknwn+nder-1] = 
                ( node_dof_new[iuknwn] - node_dof[iuknwn] ) / dtime;
            }
          }
        }
        if ( materi_velocity ) {
          for ( idim=0; idim<ndim; idim++ ) {
            iuknwn = vel_indx + idim * nder;
          }
        }
        // dof_limit on the integrated dofs as well
        if ( use_dof_limit ) dof_limit_clamp( node_dof_new, dof_limit );
      }
    }
    delete[] next_of_loop;
  }

}
