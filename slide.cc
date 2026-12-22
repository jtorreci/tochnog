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
#include "run_context.h"

void slide_spring( long int inod, long int islide, double *new_node_dof,
  double *node_lhside, double *node_rhside, double normal[MDIM],
  double dtime, long int icontrol, long int swit );
void slide_penalty_law( long int inod, long int islide, double *new_node_dof,
  double *node_lhside, double *node_rhside, double normal[MDIM],
  double dtime, long int swit );

// slide() implements the slide_geometry family (manual Professional
// 6.1041-6.1047 + 6.370-6.372):
//
// LEGACY path (no slide_stiffness record for the slide index): velocity
// penalty constraint - the node is not allowed to move normal to the
// slide plane (slide_penalty), with an optional Coulomb friction
// (slide_friction, slide_axisymmetric scales it by 2*pi*r). Kept for
// the classic inputs (e.g. examp14) that only use slide_geometry.
//
// PROFESSIONAL path (slide_stiffness kn kt present): elastic-plastic
// slide springs on the TOTAL displacements, per node, following the
// support_edge_normal pattern (area.cc):
//   - the normal spring reacts on the total normal displacement
//     u_n = u.n  (the node started ON the slide plane, so the plane is
//     the fixed reference):  F_n = -k_n*u_n  on the node;
//   - the tangential spring reacts on the total tangential displacement
//     u_t = u - u_n n: elastic predictor F_t = -k_t*u_t capped by the
//     Mohr-Coulomb law  |F_t| <= c + F_n*tan(phi)  (slide_plasti_friction)
//     and by the tension cut-off of the connection
//     (slide_plasti_tension sig_t: maximum pull-off force; absent =
//     compression-only/gap);
//   - slide_plasti_residual_stiffness (knr ktr): FRACTION of the elastic
//     stiffness added to the matrix only (not the RHS) once the
//     corresponding yield branch is active - it only steadies the
//     iterations (the Professional writes a default 1e-2 1e-2);
//   - in axisymmetric problems (problem group_axisymmetric -yes or the
//     slide_axisymmetric record) every force/stiffness acts on the whole
//     ring: multiplied by 2*pi*r (r = radial node coordinate), like the
//     element assembly.
// The matrix terms are the per-direction diagonal (|n_i|/|t_i| weights)
// scaled by dtime, the standard node-based assembly (contact.cc).
// Output records per slide node (Professional .dbs): node_slide_direction
// = (n, t) with t the friction direction ON the node, node_slide_f = the
// plastic yield function value and node_slide_force = (force on the slide
// geometry along n, force on the slide geometry along t) = -force on the
// node in the local frame.

void slide( void )

{
  long int inod=0, max_node=0, swit=0, islide=0, max_slide=0,
    in_geometry=0, ldum=0, icontrol=0, slide_geometry[2];
  double dtime=0., rdum=0., ddum[MDIM], 
    *new_node_dof=NULL, *node_lhside=NULL, *node_rhside=NULL;

  if ( db_max_index( SLIDE_GEOMETRY, max_slide, VERSION_NORMAL, GET ) >= 0 ) {
    swit = set_swit(-1,-1,"slide");
    if ( swit ) pri( "In routine SLIDE" );
    db_get_if_exists( DTIME, 0, &dtime, ldum, VERSION_NEW );
    db_get_if_exists( ICONTROL, 0, &icontrol, ldum );
    for ( islide=0; islide<=max_slide; islide++ ) {
      if ( db_active_index( SLIDE_GEOMETRY, islide, VERSION_NORMAL ) ) {
        // slide_stiffness and/or slide_damping (F5 T5 U2): the
        // Professional elastic-plastic law; otherwise the legacy penalty law
        long int has_spring = db_active_index( SLIDE_STIFFNESS, islide,
          VERSION_NORMAL ) || db_active_index( SLIDE_DAMPING, islide,
          VERSION_NORMAL );
        db_get( SLIDE_GEOMETRY, islide, slide_geometry, 
          ldum );
        db_max_index( NODE, max_node, VERSION_NORMAL, GET );
        for ( inod=0; inod<=max_node; inod++ ) {
          if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
            // node_slide: ADDITIONAL membership by explicit node record
            // (manual Professional 6.893): the node belongs to the sliding
            // geometry with index islide when its node_slide record
            // carries slide_number islide, EVEN IF the node is not inside
            // the geometry itself. The plane normal still comes from
            // slide_geometry (for all members).
            long int node_slide_member = 0, node_slide_number = -1;
            double normal[MDIM];
            if ( db_get_if_exists( NODE_SLIDE, inod, &node_slide_number, ldum ) )
              if ( node_slide_number==islide ) node_slide_member = 1;
            // The membership test uses the START (undeformed) node
            // coordinates: the nodes belong to the plane where they were
            // created even after they slid far along it.
            geometry( inod, ddum, slide_geometry, in_geometry, rdum, normal,
              rdum, ddum, NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
            if ( node_slide_member ) in_geometry = 1;
            if ( in_geometry ) {
              new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
              node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
              node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
              if ( has_spring )
                slide_spring( inod, islide, new_node_dof, node_lhside,
                  node_rhside, normal, dtime, icontrol, swit );
              else
                slide_penalty_law( inod, islide, new_node_dof, node_lhside,
                  node_rhside, normal, dtime, swit );
            }
          }
        }
      }
    }
    if ( swit ) pri( "Out routine SLIDE" );
  }

}

// Professional elastic-plastic slide spring law (per node).
void slide_spring( long int inod, long int islide, double *new_node_dof,
  double *node_lhside, double *node_rhside, double normal[MDIM],
  double dtime, long int icontrol, long int swit )

{
  auto &ini = tn::current_run().init;
  long int idim=0, ldum=0;
  double values[DATA_ITEM_SIZE];
  double kn=0., kt=0., cn=0., ct=0., vn=0., un=0., ut_mag=0., S=0., cap_t=0., c=0., mu=0.,
    sig_t=1.e300, res_t=1.e-2, ax=1., radius=0.,
    tangent[MDIM], fn_node[MDIM], ft_node[MDIM], *coord=NULL;
  long int plasti_apply=-YES, stiffness_apply=-YES, has_friction=0,
    axisym=-NO, damping_apply=-YES, has_damping=0, slide_user=-NO;

  if ( !ini.materi_velocity ) return;
  // control gates (manual Professional 6.371/6.372): -no disables the
  // plastic caps respectively the slide_stiffness springs. Without a
  // control_slide_plasti_apply record the general plasti_apply /
  // control_plasti_apply switches (6.899/6.257) are used (manual 6.371).
  if ( materi_apply_gate_off( PLASTI_APPLY, CONTROL_PLASTI_APPLY ) )
    plasti_apply = -NO;
  db_get_if_exists( CONTROL_SLIDE_PLASTI_APPLY, icontrol, &plasti_apply, ldum );
  db_get_if_exists( CONTROL_SLIDE_STIFFNESS_APPLY, icontrol, &stiffness_apply, ldum );
  // slide_damping cn ct (manual 6.1045, F5 T5 U2): VISCOUS damping, the
  // force on the node is -cn*vn*n - ct*vt with v the node velocity.
  // DELIBERATE DIVERGENCE SLIDE-DAMPING-VISCOUS (owner decision
  // 2026-11-17): the Professional 02-08-2026 applies c*u/dt with u the
  // total slide displacement, i.e. an extra spring of stiffness c/dt.
  // control_slide_damping_apply -no (6.370, default -yes) switches it off.
  db_get_if_exists( CONTROL_SLIDE_DAMPING_APPLY, icontrol, &damping_apply, ldum );
  if ( damping_apply!=-NO && db_get_if_exists( SLIDE_DAMPING, islide, values, ldum ) ) {
    cn = values[0];
    ct = values[1];
    has_damping = 1;
  }
  if ( stiffness_apply==-NO && !has_damping ) return;

  if ( stiffness_apply!=-NO && db_get_if_exists( SLIDE_STIFFNESS, islide, values,
      ldum ) ) {
    kn = values[0];
    kt = values[1];
  }
  db_get_if_exists( SLIDE_USER, islide, &slide_user, ldum );
  // plastic friction phi c (manual 6.1042) and tension cut-off sig_t
  // (manual 6.1043): the records of the slide with the same index.
  if ( db_get_if_exists( SLIDE_PLASTI_FRICTION, islide, values, ldum ) ) {
    c = values[1];
    mu = tan( values[0] );
    has_friction = 1;
  }
  if ( db_get_if_exists( SLIDE_PLASTI_TENSION, islide, values, ldum ) )
    sig_t = values[0];
  // slide_plasti_residual_stiffness (tangential fraction of the elastic
  // stiffness, matrix only, active while the node slips); the
  // Professional defaults to 1e-2 when the record is absent.
  if ( db_get_if_exists( SLIDE_PLASTI_RESIDUAL_STIFFNESS, islide, values, ldum ) )
    res_t = values[1];
  // axisymmetric: the slide acts on the ring of circumference 2*pi*r.
  // Triggered by the slide_axisymmetric record (legacy, index 0) or by a
  // problem group with group_axisymmetric -yes (the corpus slide2/slide3).
  db_get_if_exists( SLIDE_AXISYMMETRIC, 0, &axisym, ldum );
  if ( axisym!=-YES ) {
    long int max_grp=0, gr=0;
    db_max_index( GROUP_TYPE, max_grp, VERSION_NORMAL, GET );
    for ( gr=0; gr<=max_grp && axisym!=-YES; gr++ )
      if ( db_active_index( GROUP_TYPE, gr, VERSION_NORMAL ) )
        db_get_if_exists( GROUP_AXISYMMETRIC, gr, &axisym, ldum );
  }
  if ( axisym==-YES ) {
    coord = db_dbl( NODE, inod, VERSION_NORMAL );
    radius = coord[0];
    ax = 2. * PIRAD * radius;
  }

  // total displacement of the node: the dis dofs (materi_displacement)
  // or the integrated velocities (materi_velocity_integrated).
  // C221: without either (a mesh fixed in space, the Eulerian die of
  // sfnet examp14) the springs act on the slide displacement accumulated
  // over the steps, node_slide_displacement = the value of the previous
  // step + the current node velocity times the time step, as the
  // Professional 02-08-2026 (elastic die, slide_stiffness kn 0: the same
  // velocities and stresses from the first step on, BACKLOG C221). Before
  // C221 the springs were inert there.
  long int displ_indx = -1, has_u = 0;
  double u[MDIM];
  array_set( u, 0., MDIM );
  if ( ini.materi_displacement ) displ_indx = ini.dis_indx;
  else if ( ini.materi_velocity_integrated ) displ_indx = ini.veli_indx;
  if ( displ_indx>=0 ) {
    for ( idim=0; idim<ini.ndim; idim++ )
      u[idim] = new_node_dof[displ_indx+idim*ini.nder];
    has_u = 1;
  }
  else if ( stiffness_apply!=-NO && ( kn!=0. || kt!=0. ) ) {
    double u_old[MDIM];
    long int lu = ini.ndim;
    array_set( u_old, 0., MDIM );
    db_get_if_exists( NODE_SLIDE_DISPLACEMENT, inod, u_old, ldum,
      VERSION_NORMAL );
    for ( idim=0; idim<ini.ndim; idim++ )
      u[idim] = u_old[idim] + new_node_dof[ini.vel_indx+idim*ini.nder] * dtime;
    db_put( NODE_SLIDE_DISPLACEMENT, inod, u, lu, VERSION_NEW );
    has_u = 1;
  }
  if ( !has_u && !has_damping ) return;

  array_set( tangent, 0., MDIM );
  array_set( fn_node, 0., MDIM );
  array_set( ft_node, 0., MDIM );
  un = 0.;
  if ( has_u ) {
    for ( idim=0; idim<ini.ndim; idim++ )
      un += u[idim] * normal[idim];
    for ( idim=0; idim<ini.ndim; idim++ )
      tangent[idim] = u[idim] - un*normal[idim];
  }
  ut_mag = array_size( tangent, ini.ndim );
  // the tangential FRICTION direction on the node opposes the tangential
  // displacement (the Professional node_slide_direction record)
  for ( idim=0; idim<ini.ndim; idim++ ) tangent[idim] *= -1.;
  if ( ut_mag>1.e-12 ) array_normalize( tangent, ini.ndim );

  // normal force (compression positive): S = -k_n*u_n on the node. The
  // normal spring is TWO-SIDED (the node is elastically attached to the
  // slide plane); slide_plasti_tension (manual 6.1044) only caps the
  // maximum TENSILE force the connection can take (S >= -sig_t) - absent
  // means no tension limit. S enters the friction cap and the applied
  // normal force.
  S = -kn*un;
  if ( S<-sig_t ) S = -sig_t;
  // friction cap c + |Fn|*tan(phi) (the Professional caps the tangential
  // force with the magnitude of the normal force, also in tension, F4 T6e
  // C53); without the plasti_friction record, or with
  // control_slide_plasti_apply -no, the tangential spring stays elastic.
  // sig_t defaults to 1.e300: an absent slide_plasti_tension record means
  // no tension limit (manual 6.1044, Pro), not a zero tensile capacity.
  cap_t = 1.e300;
  if ( has_friction && plasti_apply!=-NO ) {
    cap_t = c + mu*scalar_dabs( S );
  }
  // slide_user -yes (manual 6.1044): the user routine gives the cap
  if ( slide_user==-YES )
    user_slide_friction_force( inod, islide, S, ut_mag, cap_t );

  // the normal force on the node (out of the plane when compressed) and
  // the tangential force on the node: the elastic predictor magnitude
  // k_t*|u_t| capped by the Mohr-Coulomb limit. In the SLIP branch the
  // tangential force is capped (constant force) and the matrix keeps only
  // the residual fraction of the tangential stiffness (the elastic
  // tangential stiffness in the matrix biases the 2-iteration steps of
  // the velocity solver - measured on slide1). The residual fraction is
  // added to the matrix only (slide_plasti_residual_stiffness, default
  // 1e-2 1e-2 like the Professional) for stable iterations.
  for ( idim=0; idim<ini.ndim; idim++ ) {
    fn_node[idim] = ax*S*normal[idim];
    if ( ut_mag>1.e-12 ) {
      double ft_el = ax*kt*ut_mag;          // elastic predictor magnitude
      double ft_cap = ax*cap_t;             // cap on the ring force
      double ft_mag = ft_el;
      if ( ft_el>ft_cap ) {
        ft_mag = ft_cap;
        node_lhside[ini.vel_indx/ini.nder+idim] +=
          dtime*ax*res_t*kt*scalar_dabs( tangent[idim] );
      }
      else
        node_lhside[ini.vel_indx/ini.nder+idim] +=
          dtime*ax*kt*scalar_dabs( tangent[idim] );
      ft_node[idim] = ft_mag*tangent[idim];
    }
    else
      // node sits at the origin of the tangent frame: elastic spring
      node_lhside[ini.vel_indx/ini.nder+idim] +=
        dtime*ax*kt*( 1. - scalar_dabs( normal[idim] ) );
    // normal spring in the matrix (diagonal |n_i| weights, contact.cc
    // pattern)
    node_lhside[ini.vel_indx/ini.nder+idim] +=
      dtime*ax*kn*scalar_dabs( normal[idim] );
    node_rhside[ini.vel_indx/ini.nder+idim] += fn_node[idim] + ft_node[idim];
  }
  // viscous slide damping on the node velocity (unknown of the solve, so
  // the matrix gets cn and ct without the dtime factor of the springs)
  double fd_node[MDIM];
  array_set( fd_node, 0., MDIM );
  if ( has_damping ) {
    vn = 0.;
    for ( idim=0; idim<ini.ndim; idim++ )
      vn += new_node_dof[ini.vel_indx+idim*ini.nder] * normal[idim];
    for ( idim=0; idim<ini.ndim; idim++ ) {
      double vt_i = new_node_dof[ini.vel_indx+idim*ini.nder] - vn*normal[idim];
      fd_node[idim] = -ax*( cn*vn*normal[idim] + ct*vt_i );
      node_lhside[ini.vel_indx/ini.nder+idim] +=
        ax*( cn*scalar_dabs( normal[idim] ) +
             ct*( 1. - scalar_dabs( normal[idim] ) ) );
      node_rhside[ini.vel_indx/ini.nder+idim] += fd_node[idim];
    }
  }
  {
    double fout[MDIM], dirs[6], fval = 0., fric_mag = 0.;
    long int lfout = ini.ndim, ldirs = 6, lfval = 1;
    array_set( fout, 0., MDIM );
    array_set( dirs, 0., 6 );
    double ft_tot = 0., fd_n = 0., ftot_t[MDIM];
    for ( idim=0; idim<ini.ndim; idim++ ) fric_mag += ft_node[idim]*ft_node[idim];
    fric_mag = sqrt( fric_mag );
    // the damping force is part of the slide force (normal and
    // tangential components)
    for ( idim=0; idim<ini.ndim; idim++ ) fd_n += fd_node[idim]*normal[idim];
    for ( idim=0; idim<ini.ndim; idim++ ) {
      ftot_t[idim] = ft_node[idim] + fd_node[idim] - fd_n*normal[idim];
      ft_tot += ftot_t[idim]*ftot_t[idim];
    }
    ft_tot = sqrt( ft_tot );
    // node_slide_force = the force the material applies ON the slide
    // geometry (= -force on the node) in the local (n, t) frame:
    // slot 0 = k_n*u_n (compression negative), slot 1 = - tangential
    // force magnitude on the node.
    fout[0] = -S*ax - fd_n;
    if ( ut_mag>1.e-12 || has_damping ) fout[1] = -ft_tot;
    if ( has_friction && plasti_apply!=-NO )
      fval = fric_mag/ax - ( c + mu*scalar_dabs( S ) );
    for ( idim=0; idim<ini.ndim; idim++ ) {
      dirs[idim] = normal[idim];
      dirs[3+idim] = tangent[idim];
    }
    db_put( NODE_SLIDE_DIRECTION, inod, dirs, ldirs, VERSION_NEW );
    db_put( NODE_SLIDE_F, inod, &fval, lfval, VERSION_NEW );
    db_put( NODE_SLIDE_FORCE, inod, fout, lfout, VERSION_NEW );
    if ( swit ) pri( "node_slide_force", fout, ini.ndim );
  }
}

// Legacy slide penalty law (velocity constraint + friction) for slide
// geometries WITHOUT the Professional slide_stiffness record.
void slide_penalty_law( long int inod, long int islide, double *new_node_dof,
  double *node_lhside, double *node_rhside, double normal[MDIM],
  double dtime, long int /*swit*/ )

{
  auto &ini = tn::current_run().init;
  long int idim=0, ldum=0, slide_axisymmetric=-NO;
  double velocity[MDIM], slide_velocity[MDIM];
  double normal_velocity=0., slide_force=0., normal_force=0.,
    slide_friction=0., slide_penalty=1.e15, tmp=0., radius=0.,
    *coord=NULL;

  db_get_if_exists( SLIDE_FRICTION, inod, &slide_friction,
    ldum );
  db_get_if_exists( SLIDE_PENALTY, islide, &slide_penalty, ldum );
  db_get_if_exists( SLIDE_AXISYMMETRIC, 0, &slide_axisymmetric, ldum );
  for ( idim=0; idim<ini.ndim; idim++ ) velocity[idim] =
    new_node_dof[ini.vel_indx+idim*ini.nder];
  normal_velocity = array_inproduct( normal, velocity, ini.ndim );
  for ( idim=0; idim<ini.ndim; idim++ ) {
    tmp = velocity[idim] - normal_velocity * normal[idim];
    slide_velocity[idim] = tmp;
  }
  normal_force = array_inproduct( node_rhside, normal, ini.ndim );
  slide_force = slide_friction * normal_force;
  // slide_axisymmetric -yes: the slide friction acts on the
  // whole ring of circumference 2*pi*r (r = radial distance of
  // the node to the axis, the x coordinate in axisymmetric).
  if ( slide_axisymmetric==-YES ) {
    coord = db_dbl( NODE, inod, VERSION_NORMAL );
    radius = coord[0];
    slide_force *= 2. * PIRAD * radius;
  }
  // node_lhside / node_rhside hold one slot per PRINCIPAL dof: the
  // velocity component idim is vel_indx/nder+idim (as in slide_spring and
  // dof.cc), not the node_dof index vel_indx+idim*nder (F4 T6e C53: the
  // old index wrote into the eptxx slots of materi_strain_total models).
  if ( array_normalize( slide_velocity, ini.ndim ) ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      node_lhside[ini.vel_indx/ini.nder+idim] += slide_penalty * dtime;
      node_rhside[ini.vel_indx/ini.nder+idim] +=
        - slide_penalty * normal_velocity * dtime * normal[idim]
        - slide_force * slide_velocity[idim];
    }
  }
}
