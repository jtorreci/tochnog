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
#include "tn_error.h"

#define NDOF 3  // number of dof's 2d-beam per node
#define NNOL 2  // number of nodes 2d-beam
#define NDIM 2  // number of dimensions 2d-beam

void beam_3d( long int element, long int element_group, double coord_3d[], 
  double old_dof_3d[], double new_dof_3d[], double element_lhside_3d[], 
  double element_matrix_3d[], double element_rhside_3d[] ) 

// Beam element: the classic GNU beam in the x-y plane in 2D, the beam with
// local beam axes (beam_local) when a local z record applies, and in 3D
// always the native 3D beam (beam_local) with default local axes (F5 T2
// V4d, owner decision C37: bending about both local axes and torsion,
// as the Professional; the former 3D beam mapped the element onto the
// 2D beam in the group_beam_plane plane).
// A beam with plastic hinges (group_beam_force_moment_plasti, F5 T5
// U10) also uses beam_local in 2D (default local z = global z gives the
// same local axes as the classic 2D beam).

{
  auto &ini = tn::current_run().init;
  double record_vec[3];
  long int record = beam_direction_z_record( element, element_group,
    record_vec );

  long int ldum=0;
  double plasti[12];
  if ( record || ini.ndim==3 ||
       db_get_if_exists( GROUP_BEAM_FORCE_MOMENT_PLASTI, element_group, plasti,
         ldum ) ) {
    beam_local( element, element_group, record, record_vec, coord_3d,
      old_dof_3d, new_dof_3d, element_lhside_3d, element_matrix_3d,
      element_rhside_3d );
    return;
  }

  beam_2d( element, element_group, coord_3d, old_dof_3d, new_dof_3d, 
    element_lhside_3d, element_matrix_3d, element_rhside_3d );
}


void beam_2d( long int element, long int element_group, double coord[], 
  double old_dof[], double new_dof[], double element_lhside[], 
  double element_matrix[], double element_rhside[] )

// 2d beam in x-y plane

{
  auto &ini = tn::current_run().init;
  long int idim=0, jdim=0, inol=0, jnol=0, nnol=2, iuknwn=0, juknwn=0,
    ipuknwn=0, jpuknwn=0, idof=0, jdof=0, indx=0, swit=0, ldum=0, 
    displacement_indx=0, memory=-TOTAL_LINEAR, options_convection=-NO,
    length=0, icontrol=0, options_mesh[MDIM];
  double E=0., I=0., initial_L=0., dtime=0., ddum[NDIM],
    beam_inertia[3]={0.,0.,0.},
    old_beam_direction[NDIM], new_beam_direction[NDIM],
    old_beam_dof[NNOL*NDOF], new_beam_dof[NNOL*NDOF], 
    incremental_beam_dof[NNOL*NDOF], incremental_beam_moment[NNOL*NDOF], 
    old_beam_moment[NNOL*NDOF], new_beam_moment[NNOL*NDOF],
    backrotated_beam_moment[NNOL*NDOF], forwardrotated_beam_moment[NNOL*NDOF],
    old_coord[NNOL*NDIM], new_coord[NNOL*NDIM], initial_coord[NNOL*NDIM],
    old_rotation_matrix[NNOL*NDOF*NNOL*NDOF], new_rotation_matrix[NNOL*NDOF*NNOL*NDOF], 
    local_beam_matrix[NNOL*NDOF*NNOL*NDOF], new_beam_matrix[NNOL*NDOF*NNOL*NDOF], 
    work[NNOL*NDOF*NNOL*NDOF];

  swit = set_swit(element,-1,"beam");
  if ( swit ) pri( "In routine BEAM." );

  db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );
  db_get( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( GROUP_BEAM_YOUNG, element_group, &E, 
    ldum );
  // group_beam_inertia (manual Professional 6.590): index Iyy Izz J.
  // The GNU beam is the 2D x-y beam bending about the LOCAL z axis, so
  // it consumes Izz = value 2. The legacy GNU single-value form (only
  // Izz given) is still read for backward compatibility.
  {
    long int inertia_length=0;
    if ( db_get_if_exists( GROUP_BEAM_INERTIA, element_group, beam_inertia,
        inertia_length ) ) {
      if ( inertia_length==1 ) I = beam_inertia[0];
      else if ( inertia_length>=2 ) I = beam_inertia[1];
      else db_error( GROUP_BEAM_INERTIA, element_group );
    }
  }
  // manual Professional 6.591: group_beam_memory accepts -updated,
  // -updated_without_rotation and -total_linear; the default is
  // -total_linear (Professional 02-08-2026; F5 T2 V4d owner decision,
  // the GNU default was -updated). The GNU beam integrates a
  // geometrically linear law; -total_linear is mapped onto
  // -updated_without_rotation (initial coordinates fixed).
  db_get_if_exists( GROUP_BEAM_MEMORY, element_group, &memory,
    ldum );
  // -updated_linear: accepted by the Professional 02-08-2026 with the
  // linear result (probes bul), as -total_linear
  if ( memory==-TOTAL_LINEAR || memory==-UPDATED_LINEAR )
    memory = -UPDATED_WITHOUT_ROTATION;
  if ( memory!=-UPDATED && memory!=-UPDATED_WITHOUT_ROTATION )
    db_error( GROUP_BEAM_MEMORY, element_group );

  if ( ini.materi_velocity_integrated ) {
    options_convection = convection_apply_switch();
    db_get( OPTIONS_MESH, 0, options_mesh, ldum );
    for ( idim=0; idim<ini.ndim; idim++ ) {
      if ( options_mesh[idim]==-FIXED_IN_SPACE ) {
        if ( options_convection==-YES ) {
          pri( "Error: set OPTIONS_CONVECTION to -NO in analysis with beams." );
          exit_tn_on_error();
        }
      }
    }
  }

  if ( ini.materi_velocity_integrated )
    displacement_indx = ini.veli_indx;
  else {
    assert( ini.materi_displacement );
    displacement_indx = ini.dis_indx;
  }

    // geometry
  for ( idim=0; idim<NDIM; idim++ ) {
    if      ( ini.materi_velocity_integrated ) {
      for ( inol=0;inol<nnol; inol++ ) {
        initial_coord[inol*NDIM+idim] = 
          coord[inol*NDIM+idim];
        if ( options_mesh[idim]==-FOLLOW_MATERIAL )
          initial_coord[inol*NDIM+idim] -= 
          old_dof[inol*ini.nuknwn+ini.veli_indx+idim*ini.nder];
        old_coord[inol*NDIM+idim] = 
          initial_coord[inol*NDIM+idim] + 
          coord[inol*NDIM+idim];
        new_coord[inol*NDIM+idim] = 
          old_coord[inol*NDIM+idim] +
          new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder]*dtime;
      }
    }
    else {
      assert( ini.materi_displacement );
      for ( inol=0;inol<nnol; inol++ ) {
        initial_coord[inol*NDIM+idim] = 
          coord[inol*NDIM+idim];
        old_coord[inol*NDIM+idim] = 
          initial_coord[inol*NDIM+idim] + 
          old_dof[inol*ini.nuknwn+ini.dis_indx+idim*ini.nder];
        new_coord[inol*NDIM+idim] = 
          old_coord[inol*NDIM+idim] + 
          new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder]*dtime;
      }
    }
  }

  if ( memory==-UPDATED_WITHOUT_ROTATION ) {
    array_move( initial_coord, old_coord, NNOL*NDIM );
    array_move( initial_coord, new_coord, NNOL*NDIM );
  }
  initial_L = array_distance( &initial_coord[0], 
    &initial_coord[NDIM], ddum, NDIM );
  if ( swit ) {
    pri( "coord", coord, NNOL, NDIM );
    pri( "initial_coord", initial_coord, NNOL, NDIM );
    pri( "old_coord", old_coord, NNOL, NDIM );
    pri( "new_coord", new_coord, NNOL, NDIM );
    pri( "initial_length", initial_L );
  }

    // beam dofs in global x-y axes
  for ( inol=0;inol<NNOL; inol++ ) {
    for ( idim=0; idim<NDIM; idim++ ) {
      idof = idim;
      indx = inol*NDOF+idof;
      iuknwn = displacement_indx + idim*ini.nder;
      old_beam_dof[indx] = old_dof[inol*ini.nuknwn+iuknwn];
      new_beam_dof[indx] = old_dof[inol*ini.nuknwn+iuknwn] +
        new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder]*dtime;
      incremental_beam_dof[indx] = 
        new_beam_dof[indx] - old_beam_dof[indx];
    }
    idof = 2;
    indx = inol*NDOF+idof;
    if ( ini.ndim==2 )
      iuknwn = ini.rot_indx;
    else
      iuknwn = ini.rot_indx + 2*ini.nder;
    old_beam_dof[indx] = old_dof[inol*ini.nuknwn+iuknwn];
    new_beam_dof[indx] = new_dof[inol*ini.nuknwn+iuknwn];
    incremental_beam_dof[indx] = 
      new_beam_dof[indx] - old_beam_dof[indx];
  }
  if ( swit ) {
    pri( "old_beam_dof", old_beam_dof, NNOL, NDOF );
    pri( "new_beam_dof", new_beam_dof, NNOL, NDOF );
    pri( "incremental_beam_dof", incremental_beam_dof, NNOL, NDOF );
  }

    // beam direction
  array_subtract( &old_coord[NDIM], &old_coord[0], 
    old_beam_direction, NDIM );
  if ( !array_normalize( old_beam_direction, NDIM ) ) {
     pri( "Error: zero length detected in beam ", element );
     tn::fatal(TN_EXIT_STATUS);
  }
  array_subtract( &new_coord[NDIM], &new_coord[0], 
    new_beam_direction, NDIM );
  if ( !array_normalize( new_beam_direction, NDIM ) ) {
     pri( "Error: zero length detected in beam ", element );
     tn::fatal(TN_EXIT_STATUS);
  }
  if ( swit ) {
    pri( "old_beam_direction", old_beam_direction, NDIM );
    pri( "new_beam_direction", new_beam_direction, NDIM );
  }

    // rotation matrix
  array_set( old_rotation_matrix, 0., NNOL*NDOF*NNOL*NDOF );
  array_set( new_rotation_matrix, 0., NNOL*NDOF*NNOL*NDOF );
  old_rotation_matrix[0*NNOL*NDOF+0] = +old_beam_direction[0];
  old_rotation_matrix[0*NNOL*NDOF+1] = +old_beam_direction[1];
  old_rotation_matrix[1*NNOL*NDOF+0] = -old_beam_direction[1];
  old_rotation_matrix[1*NNOL*NDOF+1] = +old_beam_direction[0];
  old_rotation_matrix[2*NNOL*NDOF+2] = +1.;
  old_rotation_matrix[3*NNOL*NDOF+3] = +old_beam_direction[0];
  old_rotation_matrix[3*NNOL*NDOF+4] = +old_beam_direction[1];
  old_rotation_matrix[4*NNOL*NDOF+3] = -old_beam_direction[1];
  old_rotation_matrix[4*NNOL*NDOF+4] = +old_beam_direction[0];
  old_rotation_matrix[5*NNOL*NDOF+5] = +1.;
  new_rotation_matrix[0*NNOL*NDOF+0] = +new_beam_direction[0];
  new_rotation_matrix[0*NNOL*NDOF+1] = +new_beam_direction[1];
  new_rotation_matrix[1*NNOL*NDOF+0] = -new_beam_direction[1];
  new_rotation_matrix[1*NNOL*NDOF+1] = +new_beam_direction[0];
  new_rotation_matrix[2*NNOL*NDOF+2] = +1.;
  new_rotation_matrix[3*NNOL*NDOF+3] = +new_beam_direction[0];
  new_rotation_matrix[3*NNOL*NDOF+4] = +new_beam_direction[1];
  new_rotation_matrix[4*NNOL*NDOF+3] = -new_beam_direction[1];
  new_rotation_matrix[4*NNOL*NDOF+4] = +new_beam_direction[0];
  new_rotation_matrix[5*NNOL*NDOF+5] = +1.;
  if ( swit ) {
    pri( "old_rotation_matrix", old_rotation_matrix, NNOL*NDOF, NNOL*NDOF );
    pri( "new_rotation_matrix", new_rotation_matrix, NNOL*NDOF, NNOL*NDOF );
  }

    // beam matrix in local coordinates, dofs: UY1 ROTZ1 UY2 ROTZ2
  array_set( local_beam_matrix, 0., NNOL*NDOF*NNOL*NDOF );
    // UY1
  local_beam_matrix[1*NNOL*NDOF+1] = +(E*I/initial_L)*12./(initial_L*initial_L);
  local_beam_matrix[1*NNOL*NDOF+2] = +(E*I/initial_L)*6./initial_L;
  local_beam_matrix[1*NNOL*NDOF+4] = -(E*I/initial_L)*12./(initial_L*initial_L);
  local_beam_matrix[1*NNOL*NDOF+5] = +(E*I/initial_L)*6./initial_L;
    // ROTZ1
  local_beam_matrix[2*NNOL*NDOF+2] = +(E*I/initial_L)*4;
  local_beam_matrix[2*NNOL*NDOF+4] = -(E*I/initial_L)*6./initial_L;
  local_beam_matrix[2*NNOL*NDOF+5] = +(E*I/initial_L)*2.;
    // UY2
  local_beam_matrix[4*NNOL*NDOF+4] = +(E*I/initial_L)*12./(initial_L*initial_L);
  local_beam_matrix[4*NNOL*NDOF+5] = -(E*I/initial_L)*6./initial_L;
    // ROTZ2
  local_beam_matrix[5*NNOL*NDOF+5] = +(E*I/initial_L)*4.;
  matrix_symmetric( local_beam_matrix, NNOL*NDOF );
  if ( swit ) pri( "local_beam_matrix", local_beam_matrix, NNOL*NDOF, NNOL*NDOF );

    // global beam matrix
  matrix_atba( new_rotation_matrix, local_beam_matrix, 
    new_beam_matrix, work, NNOL*NDOF, NNOL*NDOF );
  if ( swit ) pri( "new_beam_matrix", new_beam_matrix, 
    NNOL*NDOF, NNOL*NDOF );

    // old beam forces in global axes
  array_set( old_beam_moment, 0., NNOL*NDOF );
  db_get_if_exists( ELEMENT_BEAM_MOMENT, element, old_beam_moment,
    length );
  if ( swit ) pri( "old_beam_moment", old_beam_moment, NNOL, NDOF );

    // backrotated old beam forces in global axes
  matrix_atb( old_rotation_matrix, old_beam_moment, 
    backrotated_beam_moment, NNOL*NDOF, NNOL*NDOF, 1 );
  if ( swit ) pri( "backrotated_beam_moment", backrotated_beam_moment, NNOL, NDOF );

    // forwardrotated old beam forces in global axes
  matrix_ab( new_rotation_matrix, backrotated_beam_moment, 
    forwardrotated_beam_moment, NNOL*NDOF, NNOL*NDOF, 1 );
  if ( swit ) pri( "forwardrotated_beam_moment", forwardrotated_beam_moment, NNOL, NDOF );

    // incremental beam forces in global axes
  matrix_ab( new_beam_matrix, incremental_beam_dof, 
    incremental_beam_moment, NNOL*NDOF, NNOL*NDOF, 1 );
  if ( swit ) pri( "incremental_beam_moment", incremental_beam_moment, NNOL, NDOF );

    // new beam moment in global axes
  array_add( incremental_beam_moment, forwardrotated_beam_moment, new_beam_moment, NNOL*NDOF );
  if ( swit ) pri( "new_beam_moment", new_beam_moment, NNOL, NDOF );

    // fill in force vector and matrix
  for ( inol=0; inol<NNOL; inol++ ) {
    for ( idim=0; idim<NDIM; idim++ ) {
      idof = idim;
      iuknwn = ini.vel_indx + idim*ini.nder;
      ipuknwn = iuknwn/ini.nder;
      element_rhside[inol*ini.npuknwn+ipuknwn] -= new_beam_moment[inol*NDOF+idof];
      for ( jnol=0; jnol<NNOL; jnol++ ) {
        for ( jdim=0; jdim<NDIM; jdim++ ) {
          jdof = jdim;
          juknwn = ini.vel_indx + jdim*ini.nder;
          jpuknwn = juknwn/ini.nder;
          indx = inol*ini.npuknwn*NNOL*ini.npuknwn+ipuknwn*NNOL*ini.npuknwn+jnol*ini.npuknwn+jpuknwn;
          element_matrix[indx] +=
            new_beam_matrix[(inol*NDOF+idof)*NNOL*NDOF+jnol*NDOF+jdof]*dtime;
        }
        jdof = 2;
        if ( ini.ndim==2 )
          juknwn = ini.rot_indx;
        else
          juknwn = ini.rot_indx + 2*ini.nder;
        jpuknwn = juknwn/ini.nder;
        indx = inol*ini.npuknwn*NNOL*ini.npuknwn+ipuknwn*NNOL*ini.npuknwn+jnol*ini.npuknwn+jpuknwn;
        element_matrix[indx] +=
          new_beam_matrix[(inol*NDOF+idof)*NNOL*NDOF+jnol*NDOF+jdof];
      }
    }
    idof = 2;
    if ( ini.ndim==2 )
      iuknwn = ini.rot_indx;
    else
      iuknwn = ini.rot_indx + 2*ini.nder;
    ipuknwn = iuknwn/ini.nder;
    element_rhside[inol*ini.npuknwn+ipuknwn] -= new_beam_moment[inol*NDOF+idof];
    for ( jnol=0; jnol<NNOL; jnol++ ) {
      for ( jdim=0; jdim<NDIM; jdim++ ) {
        jdof = jdim;
        juknwn = ini.vel_indx + jdim*ini.nder;
        jpuknwn = juknwn/ini.nder;
        indx = inol*ini.npuknwn*NNOL*ini.npuknwn+ipuknwn*NNOL*ini.npuknwn+jnol*ini.npuknwn+jpuknwn;
        element_matrix[indx] +=
          new_beam_matrix[(inol*NDOF+idof)*NNOL*NDOF+jnol*NDOF+jdof]*dtime;
      }
      jdof = 2;
      if ( ini.ndim==2 )
        juknwn = ini.rot_indx;
      else
        juknwn = ini.rot_indx + 2*ini.nder;
      jpuknwn = juknwn/ini.nder;
      indx = inol*ini.npuknwn*NNOL*ini.npuknwn+ipuknwn*NNOL*ini.npuknwn+jnol*ini.npuknwn+jpuknwn;
      element_matrix[indx] +=
        new_beam_matrix[(inol*NDOF+idof)*NNOL*NDOF+jnol*NDOF+jdof];
    }
  }
  for ( indx=0; indx<NNOL*ini.npuknwn; indx++ )
    element_lhside[indx] += element_matrix[indx*NNOL*ini.npuknwn+indx];

  if ( swit ) {
    pri( "element_rhside", element_rhside, NNOL, ini.npuknwn );
    pri( "element_lhside", element_lhside, NNOL, ini.npuknwn );
    pri( "element_matrix", element_matrix, NNOL*ini.npuknwn, NNOL*ini.npuknwn );
  }
 
    // element_beam_direction (manual Professional 6.414, F5 T2 V4d):
    // local x, y and z axes; the 2D beam lies in the x-y plane
  {
    double axes[3*3] = { new_beam_direction[0], new_beam_direction[1], 0.,
      -new_beam_direction[1], new_beam_direction[0], 0., 0., 0., 1. };
    length = 3*3;
    db_put( ELEMENT_BEAM_DIRECTION, element, axes,
      length, VERSION_NEW );
  }
  length = NNOL*NDOF;
  db_put( ELEMENT_BEAM_MOMENT, element, new_beam_moment,
    length, VERSION_NEW );

    // element_beam_force_moment (manual Professional 6.416, F5 T2 V4c):
    // the forces and moments in the local beam axes; local x = beam
    // direction, local y = in-plane perpendicular (row 1 of the rotation
    // matrix), local z = out of the beam plane. The 2D beam only has
    // force_x, force_y and moment_z per node; the other components are 0.
  {
    double force_moment[2*6];
    array_set( force_moment, 0., 2*6 );
    for ( inol=0; inol<NNOL; inol++ ) {
      force_moment[inol*6+0] =
        new_rotation_matrix[0*NNOL*NDOF+0]*new_beam_moment[inol*NDOF+0] +
        new_rotation_matrix[0*NNOL*NDOF+1]*new_beam_moment[inol*NDOF+1];
      force_moment[inol*6+1] =
        new_rotation_matrix[1*NNOL*NDOF+0]*new_beam_moment[inol*NDOF+0] +
        new_rotation_matrix[1*NNOL*NDOF+1]*new_beam_moment[inol*NDOF+1];
      force_moment[inol*6+5] = new_beam_moment[inol*NDOF+2];
    }
    length = 2*6;
    db_put( ELEMENT_BEAM_FORCE_MOMENT, element, force_moment,
      length, VERSION_NEW );
  }

  if ( swit ) pri( "Out function BEAM" );
}


long int beam_direction_z_record( long int element, long int element_group,
  double vec[] )

// Local beam z record of a beam element (F5 T2 V4c): returns the record
// that applies and fills vec[3] with its values, or returns 0 if none.
// Priority (Professional 02-08-2026 probes): element_beam_direction_z
// (6.415) over group_beam_direction_z (6.593) over
// group_beam_direction_z_reference_point (6.594).

{
  long int ldum=0;

  array_set( vec, 0., 3 );
  if ( db_get_if_exists( ELEMENT_BEAM_DIRECTION_Z, element, vec, ldum ) )
    return ELEMENT_BEAM_DIRECTION_Z;
  if ( db_get_if_exists( GROUP_BEAM_DIRECTION_Z, element_group, vec, ldum ) )
    return GROUP_BEAM_DIRECTION_Z;
  if ( db_get_if_exists( GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT, element_group,
      vec, ldum ) )
    return GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT;
  return 0;
}

#define BEAM_LOCAL_NLOC 12  // local beam dofs: 2 nodes x (ux uy uz rx ry rz)
#define BEAM_PLASTIC_TOL 1.e-10 // relative tolerance of the plastic limits

static void beam_plastic_hinges( long int element, double L, double EIz,
  double EIy, double GJ, double plasti[], double du_l[], double f_l[],
  double K[] );
#define BEAM_LOCAL_PERPENDICULAR_TOL 1.e-3 // |cos| of direction_z vs beam axis
#define BEAM_LOCAL_VERTICAL_TOL 1.e-6 // beam along z: default local z = global y
#define BEAM_LOCAL_ZERO_TOL 1.e-10 // relative length of a vanishing z axis

void beam_local( long int element, long int element_group, long int record,
  double record_vec[], double coord[], double old_dof[], double new_dof[],
  double element_lhside[], double element_matrix[], double element_rhside[] )

// Beam with local beam axes (F5 T2 V4c; manual Professional 6.415, 6.416,
// 6.593, 6.594), used when a local z record applies to the beam (see
// beam_direction_z_record) and for every 3D beam (record 0: default local
// z, F5 T2 V4d). Euler-Bernoulli beam in the local axes:
// bending in the local x-y plane with E*Izz, bending in the local x-z
// plane with E*Iyy, torsion with G*J (group_beam_young E, group_beam_shear
// G, group_beam_inertia Iyy Izz J). As the classic GNU beam it has no
// axial stiffness (the Professional neither: group_beam_area is not a
// Professional record; combine with a truss for the axial force).
// Local axes: x = beam direction node 1 -> node 2, z = the part of the
// record vector perpendicular to x (direction record: the vector itself,
// which must be perpendicular to the beam; reference point: the vector
// from the beam middle point to the point), y = z cross x.
// The forces and moments are kept in ELEMENT_BEAM_FORCE_MOMENT in the
// local axes (the record is both the output of 6.416 and the state); a
// new step adds K_local * (T * incremental global dofs), which keeps the
// local forces attached to the rotating beam (as beam_2d with its
// backrotated / forwardrotated forces). In 2D only velx, vely and the
// single rotation (about global z) are assembled.

{
  auto &ini = tn::current_run().init;
  long int i=0, j=0, k=0, inol=0, jnol=0, idim=0, s=0, t=0, swit=0, ldum=0,
    length=0, icontrol=0, memory=-TOTAL_LINEAR, options_convection=-NO,
    displacement_indx=0, inertia_length=0, options_mesh[MDIM],
    present[BEAM_LOCAL_NLOC], puknwn[BEAM_LOCAL_NLOC],
    is_disp[BEAM_LOCAL_NLOC];
  double E=0., G=0., Iyy=0., Izz=0., J=0., dtime=0., L=0., Lnew=0., c=0.,
    vlen=0., zlen=0., EI=0., beam_inertia[3]={0.,0.,0.},
    initial_coord[2*3], old_coord[2*3], new_coord[2*3], ex[3], ey[3],
    ez[3], ex0[3], v[3], R[3*3], T[BEAM_LOCAL_NLOC*BEAM_LOCAL_NLOC],
    K[BEAM_LOCAL_NLOC*BEAM_LOCAL_NLOC], KT[BEAM_LOCAL_NLOC*BEAM_LOCAL_NLOC],
    Kg[BEAM_LOCAL_NLOC*BEAM_LOCAL_NLOC], du_g[BEAM_LOCAL_NLOC],
    du_l[BEAM_LOCAL_NLOC], f_l[BEAM_LOCAL_NLOC], f_g[BEAM_LOCAL_NLOC],
    plasti[BEAM_LOCAL_NLOC];
  const long int nnol=2, n=BEAM_LOCAL_NLOC;

  swit = set_swit(element,-1,"beam_local");
  if ( swit ) pri( "In routine BEAM_LOCAL." );

  db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );
  db_get( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( GROUP_BEAM_YOUNG, element_group, &E,
    ldum );
  db_get_if_exists( GROUP_BEAM_SHEAR, element_group, &G,
    ldum );
  // group_beam_inertia Iyy Izz J; the legacy GNU single-value form is
  // the bending inertia for both axes (no torsion stiffness)
  if ( db_get_if_exists( GROUP_BEAM_INERTIA, element_group, beam_inertia,
      inertia_length ) ) {
    if      ( inertia_length==1 ) {
      Iyy = beam_inertia[0]; Izz = beam_inertia[0];
    }
    else if ( inertia_length==2 ) {
      Iyy = beam_inertia[0]; Izz = beam_inertia[1];
    }
    else if ( inertia_length==3 ) {
      Iyy = beam_inertia[0]; Izz = beam_inertia[1]; J = beam_inertia[2];
    }
    else db_error( GROUP_BEAM_INERTIA, element_group );
  }
  db_get_if_exists( GROUP_BEAM_MEMORY, element_group, &memory,
    ldum );
  // -updated_linear: accepted by the Professional 02-08-2026 with the
  // linear result (probes bul), as -total_linear
  if ( memory==-TOTAL_LINEAR || memory==-UPDATED_LINEAR )
    memory = -UPDATED_WITHOUT_ROTATION;
  if ( memory!=-UPDATED && memory!=-UPDATED_WITHOUT_ROTATION )
    db_error( GROUP_BEAM_MEMORY, element_group );

  if ( ini.materi_velocity_integrated ) {
    options_convection = convection_apply_switch();
    db_get( OPTIONS_MESH, 0, options_mesh, ldum );
    for ( idim=0; idim<ini.ndim; idim++ ) {
      if ( options_mesh[idim]==-FIXED_IN_SPACE ) {
        if ( options_convection==-YES ) {
          pri( "Error: set OPTIONS_CONVECTION to -NO in analysis with beams." );
          exit_tn_on_error();
        }
      }
    }
    displacement_indx = ini.veli_indx;
  }
  else {
    assert( ini.materi_displacement );
    displacement_indx = ini.dis_indx;
  }

    // geometry (3 components; z = 0 in 2D): initial, old and new
    // coordinates of the two nodes
  array_set( initial_coord, 0., 2*3 );
  for ( inol=0; inol<nnol; inol++ ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      initial_coord[inol*3+idim] = coord[inol*ini.ndim+idim];
      if ( ini.materi_velocity_integrated &&
           options_mesh[idim]==-FOLLOW_MATERIAL )
        initial_coord[inol*3+idim] -=
          old_dof[inol*ini.nuknwn+ini.veli_indx+idim*ini.nder];
    }
  }
  array_move( initial_coord, old_coord, 2*3 );
  array_move( initial_coord, new_coord, 2*3 );
  if ( memory==-UPDATED ) {
    for ( inol=0; inol<nnol; inol++ ) {
      for ( idim=0; idim<ini.ndim; idim++ ) {
        old_coord[inol*3+idim] +=
          old_dof[inol*ini.nuknwn+displacement_indx+idim*ini.nder];
        new_coord[inol*3+idim] = old_coord[inol*3+idim] +
          new_dof[inol*ini.nuknwn+ini.vel_indx+idim*ini.nder]*dtime;
      }
    }
  }
  array_subtract( &initial_coord[3], &initial_coord[0], ex0, 3 );
  L = array_size( ex0, 3 );
  // BEAM-UPDATED-LINEAR (2026-11-27, Professional 02-08-2026 probes bul):
  // the -updated beam takes its local axes and its length from the
  // deformed geometry at the START of the step (old_coord); within the step
  // the axes do not follow the velocity. Before, the GNU took the axes from
  // the end-of-step chord (new_coord) and the initial length.
  if ( memory==-UPDATED ) {
    array_subtract( &old_coord[3], &old_coord[0], ex, 3 );
    Lnew = array_size( ex, 3 );
    L = Lnew;
  }
  else {
    array_subtract( &new_coord[3], &new_coord[0], ex, 3 );
    Lnew = array_size( ex, 3 );
  }
  if ( L<=0. || Lnew<=0. ) {
    pri( "Error: zero length detected in beam ", element );
    exit_tn_on_error();
  }
  array_multiply( ex0, ex0, 1./L, 3 );
  array_multiply( ex, ex, 1./Lnew, 3 );

    // local z axis
  if ( !record ) {
      // no local z record (3D, F5 T2 V4d): the normal of the GNU-only
      // group_beam_plane (first axis x second axis) if given, else the
      // Professional default, global z (global y for a beam along z)
    long int group_beam_plane[2], index_plane[2];
    array_set( v, 0., 3 );
    if ( db_get_if_exists( GROUP_BEAM_PLANE, element_group, group_beam_plane,
        ldum ) ) {
      double a[3], b[3];
      for ( idim=0; idim<2; idim++ ) {
        if      ( group_beam_plane[idim]==-X ) index_plane[idim] = 0;
        else if ( group_beam_plane[idim]==-Y ) index_plane[idim] = 1;
        else if ( group_beam_plane[idim]==-Z ) index_plane[idim] = 2;
        else db_error( GROUP_BEAM_PLANE, element_group );
      }
      if ( index_plane[0]>=index_plane[1] )
        db_error( GROUP_BEAM_PLANE, element_group );
      array_set( a, 0., 3 ); a[index_plane[0]] = 1.;
      array_set( b, 0., 3 ); b[index_plane[1]] = 1.;
      array_outproduct_3D( a, b, v );
      if ( scalar_dabs( array_inproduct( v, ex0, 3 ) ) >
           1.-BEAM_LOCAL_PERPENDICULAR_TOL ) {
        pri( "Error, the beam is perpendicular to its GROUP_BEAM_PLANE. "
          "Element", element );
        exit_tn_on_error();
      }
    }
    else if ( sqrt( ex0[0]*ex0[0] + ex0[1]*ex0[1] ) <=
              BEAM_LOCAL_VERTICAL_TOL )
      v[1] = 1.;
    else
      v[2] = 1.;
  }
  else if ( record==GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT ) {
    for ( idim=0; idim<3; idim++ )
      v[idim] = record_vec[idim] -
        0.5*( new_coord[idim] + new_coord[3+idim] );
  }
  else {
    array_move( record_vec, v, 3 );
    vlen = array_size( v, 3 );
    if ( vlen<=0. ||
         scalar_dabs( array_inproduct( v, ex0, 3 ) ) >
         BEAM_LOCAL_PERPENDICULAR_TOL*vlen ) {
      if ( record==ELEMENT_BEAM_DIRECTION_Z )
        pri( "Error, ELEMENT_BEAM_DIRECTION_Z should be perpendicular "
          "to the beam length direction. Element", element );
      else
        pri( "Error, GROUP_BEAM_DIRECTION_Z should be perpendicular "
          "to the beam length direction. Element", element );
      exit_tn_on_error();
    }
  }
  vlen = array_size( v, 3 );
  c = array_inproduct( v, ex, 3 );
  for ( idim=0; idim<3; idim++ ) ez[idim] = v[idim] - c*ex[idim];
  zlen = array_size( ez, 3 );
  if ( zlen<=BEAM_LOCAL_ZERO_TOL*( vlen+L ) ) {
    pri( "Error, GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT lies on the "
      "beam length axis. Element", element );
    exit_tn_on_error();
  }
  array_multiply( ez, ez, 1./zlen, 3 );
  array_outproduct_3D( ez, ex, ey );
  for ( idim=0; idim<3; idim++ ) {
    R[0*3+idim] = ex[idim];
    R[1*3+idim] = ey[idim];
    R[2*3+idim] = ez[idim];
  }
  if ( swit ) {
    pri( "initial_coord", initial_coord, 2, 3 );
    pri( "new_coord", new_coord, 2, 3 );
    pri( "local axes", R, 3, 3 );
  }

    // transformation local = T global (4 blocks of R)
  array_set( T, 0., n*n );
  for ( k=0; k<4; k++ ) {
    for ( i=0; i<3; i++ ) {
      for ( j=0; j<3; j++ )
        T[(k*3+i)*n+k*3+j] = R[i*3+j];
    }
  }

    // local stiffness; local dofs per node: ux uy uz rx ry rz
  array_set( K, 0., n*n );
  {
    long int dz[4] = { 1, 5, 7, 11 }; // uy1 rz1 uy2 rz2 (x-y plane, Izz)
    long int dy[4] = { 2, 4, 8, 10 }; // uz1 ry1 uz2 ry2 (x-z plane, Iyy)
    double kz[16] = { 12., 6.*L, -12., 6.*L,
                      6.*L, 4.*L*L, -6.*L, 2.*L*L,
                      -12., -6.*L, 12., -6.*L,
                      6.*L, 2.*L*L, -6.*L, 4.*L*L };
    double ky[16] = { 12., -6.*L, -12., -6.*L,
                      -6.*L, 4.*L*L, 6.*L, 2.*L*L,
                      -12., 6.*L, 12., 6.*L,
                      -6.*L, 2.*L*L, 6.*L, 4.*L*L };
    EI = E*Izz/(L*L*L);
    for ( i=0; i<4; i++ ) {
      for ( j=0; j<4; j++ ) K[dz[i]*n+dz[j]] += EI*kz[i*4+j];
    }
    EI = E*Iyy/(L*L*L);
    for ( i=0; i<4; i++ ) {
      for ( j=0; j<4; j++ ) K[dy[i]*n+dy[j]] += EI*ky[i*4+j];
    }
    K[3*n+3] += G*J/L; K[3*n+9] -= G*J/L;
    K[9*n+3] -= G*J/L; K[9*n+9] += G*J/L;
  }

    // global dofs of the 12 slots (velocity for the translations, the
    // rotation dof itself for the rotations); 2D: velx, vely, rotz
  for ( inol=0; inol<nnol; inol++ ) {
    for ( s=0; s<6; s++ ) {
      i = inol*6 + s;
      present[i] = 0; puknwn[i] = 0; is_disp[i] = 0; du_g[i] = 0.;
      if ( s<3 ) {
        if ( s<ini.ndim ) {
          present[i] = 1; is_disp[i] = 1;
          puknwn[i] = ( ini.vel_indx + s*ini.nder )/ini.nder;
          du_g[i] = new_dof[inol*ini.nuknwn+ini.vel_indx+s*ini.nder]*dtime;
        }
      }
      else if ( ini.ndim==3 || s==5 ) {
        t = ( ini.ndim==3 ) ? ini.rot_indx + (s-3)*ini.nder : ini.rot_indx;
        present[i] = 1;
        puknwn[i] = t/ini.nder;
        du_g[i] = new_dof[inol*ini.nuknwn+t] - old_dof[inol*ini.nuknwn+t];
      }
    }
  }

    // new local forces = old local forces + K * T * incremental dofs
  matrix_ab( T, du_g, du_l, n, n, 1 );
  array_set( f_l, 0., n );
  db_get_if_exists( ELEMENT_BEAM_FORCE_MOMENT, element, f_l, length );
  if ( db_get_if_exists( GROUP_BEAM_FORCE_MOMENT_PLASTI, element_group, plasti,
      ldum ) &&
      // plasti_apply / control_plasti_apply -no (and
      // linear_calculation_apply): elastic beam (Professional, LINCALC)
      !materi_apply_gate_off( PLASTI_APPLY, CONTROL_PLASTI_APPLY ) )
      // plastic hinges: return mapping of the end forces, K becomes the
      // consistent tangent
    beam_plastic_hinges( element, L, E*Izz, E*Iyy, G*J, plasti, du_l,
      f_l, K );
  else {
    for ( i=0; i<n; i++ ) {
      for ( j=0; j<n; j++ ) f_l[i] += K[i*n+j]*du_l[j];
    }
  }
  matrix_atb( T, f_l, f_g, n, n, 1 );

    // global beam matrix Kg = T^t K T
  for ( i=0; i<n; i++ ) {
    for ( j=0; j<n; j++ ) {
      KT[i*n+j] = 0.;
      for ( k=0; k<n; k++ ) KT[i*n+j] += K[i*n+k]*T[k*n+j];
    }
  }
  for ( i=0; i<n; i++ ) {
    for ( j=0; j<n; j++ ) {
      Kg[i*n+j] = 0.;
      for ( k=0; k<n; k++ ) Kg[i*n+j] += T[k*n+i]*KT[k*n+j];
    }
  }
  if ( swit ) {
    pri( "du_g", du_g, nnol, 6 );
    pri( "f_l", f_l, nnol, 6 );
  }

    // fill in force vector and matrix
  for ( i=0; i<n; i++ ) {
    if ( !present[i] ) continue;
    inol = i/6;
    element_rhside[inol*ini.npuknwn+puknwn[i]] -= f_g[i];
    for ( j=0; j<n; j++ ) {
      if ( !present[j] ) continue;
      jnol = j/6;
      element_matrix[(inol*ini.npuknwn+puknwn[i])*nnol*ini.npuknwn+
        jnol*ini.npuknwn+puknwn[j]] += Kg[i*n+j]*( is_disp[j] ? dtime : 1. );
    }
  }
  for ( i=0; i<nnol*ini.npuknwn; i++ )
    element_lhside[i] += element_matrix[i*nnol*ini.npuknwn+i];

  length = n;
  db_put( ELEMENT_BEAM_FORCE_MOMENT, element, f_l, length,
    VERSION_NEW );
  length = 3*3;
  db_put( ELEMENT_BEAM_DIRECTION, element, R, length, VERSION_NEW );

  if ( swit ) pri( "Out routine BEAM_LOCAL." );
}


static long int beam_plastic_admissible( double a[], double b[], long int nc,
  double q[] )

// 1 if the moments q satisfy every limit a q <= b (relative tolerance)

{
  long int m=0;
  double tol=0.;

  for ( m=0; m<nc; m++ ) {
    tol = BEAM_PLASTIC_TOL*( b[m] + scalar_dabs(q[0]) + scalar_dabs(q[1]) );
    if ( a[m*2]*q[0] + a[m*2+1]*q[1] > b[m] + tol ) return 0;
  }
  return 1;
}


static long int beam_plastic_active( double a[], double b[], long int nc,
  double q[] )

// bit mask of the limits a q <= b that q reaches (relative tolerance)

{
  long int m=0, mask=0;
  double tol=0.;

  for ( m=0; m<nc; m++ ) {
    tol = BEAM_PLASTIC_TOL*( b[m] + scalar_dabs(q[0]) + scalar_dabs(q[1]) );
    if ( a[m*2]*q[0] + a[m*2+1]*q[1] >= b[m] - tol ) mask |= 1<<m;
  }
  return mask;
}


static long int beam_plastic_plane( double k[], double qold[], double qt[],
  double Y1, double Y2, double Ys, double q[], double C[] )

// Ideally plastic return mapping of the two end moments q of one bending
// plane: closest point (energy norm of the elastic stiffness k, 2x2) of
// the trial moments qt on the admissible polygon |q1| <= Y1, |q2| <= Y2,
// |q1 + q2| <= Ys (the end shear force is (q1 + q2) / L). This is the
// exact backward Euler solution of associative perfect plasticity with
// these linear limits. C is the tangent for the system matrix: k with
// the active directions condensed (k - k a a^t k / (a^t k a) for one
// limit, 0 for two), but only when these limits were already reached by
// the converged moments qold of the previous step. A limit first reached
// in this step keeps the elastic k: a trial that overshoots during the
// iterations would otherwise put transient hinges in the matrix and can
// make it singular (a false mechanism); the step then converges with
// the elastic matrix and the next steps use the condensed one.
// Returns 0 if no admissible point is found.

{
  long int j=0, l=0, nc=6, old_active=0;
  double a[6*2] = { 1., 0., -1., 0., 0., 1., 0., -1., 1., 1., -1., -1. },
    b[6] = { Y1, Y1, Y2, Y2, Ys, Ys }, ka[2], kb[2], r[2], G[4], lam[2],
    aka=0., det=0.;

  old_active = beam_plastic_active( a, b, nc, qold );
  array_move( k, C, 4 );
    // elastic
  q[0] = qt[0]; q[1] = qt[1];
  if ( beam_plastic_admissible( a, b, nc, q ) ) return 1;
    // one active limit
  for ( j=0; j<nc; j++ ) {
    r[0] = a[j*2]*qt[0] + a[j*2+1]*qt[1] - b[j];
    if ( r[0]<=0. ) continue;
    ka[0] = k[0]*a[j*2] + k[1]*a[j*2+1];
    ka[1] = k[2]*a[j*2] + k[3]*a[j*2+1];
    aka = a[j*2]*ka[0] + a[j*2+1]*ka[1];
    if ( aka<=0. ) continue;
    q[0] = qt[0] - r[0]/aka*ka[0];
    q[1] = qt[1] - r[0]/aka*ka[1];
    if ( beam_plastic_admissible( a, b, nc, q ) ) {
      if ( old_active & (1<<j) ) {
        C[0] = k[0] - ka[0]*ka[0]/aka; C[1] = k[1] - ka[0]*ka[1]/aka;
        C[2] = k[2] - ka[1]*ka[0]/aka; C[3] = k[3] - ka[1]*ka[1]/aka;
      }
      return 1;
    }
  }
    // two active limits: a corner of the polygon, no stiffness left
  for ( j=0; j<nc; j++ ) {
    for ( l=j+1; l<nc; l++ ) {
      ka[0] = k[0]*a[j*2] + k[1]*a[j*2+1];
      ka[1] = k[2]*a[j*2] + k[3]*a[j*2+1];
      kb[0] = k[0]*a[l*2] + k[1]*a[l*2+1];
      kb[1] = k[2]*a[l*2] + k[3]*a[l*2+1];
      G[0] = a[j*2]*ka[0] + a[j*2+1]*ka[1];
      G[1] = a[j*2]*kb[0] + a[j*2+1]*kb[1];
      G[2] = a[l*2]*ka[0] + a[l*2+1]*ka[1];
      G[3] = a[l*2]*kb[0] + a[l*2+1]*kb[1];
      det = G[0]*G[3] - G[1]*G[2];
      if ( scalar_dabs(det) <= BEAM_PLASTIC_TOL*( G[0]*G[3] + scalar_dabs(G[1]*G[2]) ) )
        continue;
      r[0] = a[j*2]*qt[0] + a[j*2+1]*qt[1] - b[j];
      r[1] = a[l*2]*qt[0] + a[l*2+1]*qt[1] - b[l];
      lam[0] = ( G[3]*r[0] - G[1]*r[1] )/det;
      lam[1] = ( G[0]*r[1] - G[2]*r[0] )/det;
      if ( lam[0]<0. || lam[1]<0. ) continue;
      q[0] = qt[0] - lam[0]*ka[0] - lam[1]*kb[0];
      q[1] = qt[1] - lam[0]*ka[1] - lam[1]*kb[1];
      if ( beam_plastic_admissible( a, b, nc, q ) ) {
        if ( (old_active & (1<<j)) && (old_active & (1<<l)) )
          array_set( C, 0., 4 );
        return 1;
      }
    }
  }
  return 0;
}


static void beam_plastic_hinges( long int element, double L, double EIz,
  double EIy, double GJ, double plasti[], double du_l[], double f_l[],
  double K[] )

// Plastic hinges at the beam element ends (group_beam_force_moment_plasti,
// manual Professional 6.589; F5 T5 U10, GNU model, owner decision
// 2026-11-22: a real ideally plastic model instead of the Professional
// clipping of the end forces, BEAM-PLASTIC-HINGE). plasti holds the
// limits of the local end forces and moments fx fy fz mx my mz of node 1
// and of node 2. The element forces follow from independent end moments:
// bending in the local x-y plane (mz1 mz2, shear fy = (mz1+mz2)/L), in the
// local x-z plane (my1 my2, shear fz = -(my1+my2)/L) and torsion
// (mx2 = -mx1); the beam has no axial stiffness, so fx stays 0 and its
// limits play no role. Per plane the end moments are returned to the
// admissible set (beam_plastic_plane) from the converged forces f_l of
// the previous step plus the elastic increment of du_l; unloading is
// elastic. On return f_l holds the new local forces and K (12x12, local
// dofs ux uy uz rx ry rz per node) the consistent tangent.

{
  long int i=0, j=0, a=0, c=0, p=0;
  const long int n=BEAM_LOCAL_NLOC;
  double kp[4], qold[2], qt[2], q[2], C[4], B[2][BEAM_LOCAL_NLOC], dth[2],
    Ys=0., T=0., ct=0.;

  for ( i=0; i<n; i++ ) {
    if ( plasti[i]<0. ) {
      pri( "Error: GROUP_BEAM_FORCE_MOMENT_PLASTI limits should not be "
        "negative. Element", element );
      exit_tn_on_error();
    }
  }

  array_set( K, 0., n*n );
  for ( p=0; p<2; p++ ) {
      // p 0: x-y plane (uy rz, E Izz); p 1: x-z plane (uz ry, E Iyy)
    long int iu = ( p==0 ) ? 1 : 2, ir = ( p==0 ) ? 5 : 4;
    double sgn = ( p==0 ) ? -1. : 1., EI = ( p==0 ) ? EIz : EIy;
      // end rotations relative to the chord: theta = r + sgn (u2-u1)/L
    for ( a=0; a<2; a++ ) {
      array_set( B[a], 0., n );
      B[a][a*6+ir] = 1.;
      B[a][iu] = -sgn/L;
      B[a][6+iu] = sgn/L;
      dth[a] = array_inproduct( B[a], du_l, n );
    }
    kp[0] = 4.*EI/L; kp[1] = 2.*EI/L; kp[2] = 2.*EI/L; kp[3] = 4.*EI/L;
    qold[0] = f_l[ir];
    qold[1] = f_l[6+ir];
    qt[0] = f_l[ir] + kp[0]*dth[0] + kp[1]*dth[1];
    qt[1] = f_l[6+ir] + kp[2]*dth[0] + kp[3]*dth[1];
    Ys = L*( plasti[iu] < plasti[6+iu] ? plasti[iu] : plasti[6+iu] );
    if ( !beam_plastic_plane( kp, qold, qt, plasti[ir], plasti[6+ir], Ys, q,
        C ) ) {
      pri( "Error: no admissible plastic state found for beam element",
        element );
      exit_tn_on_error();
    }
    f_l[ir] = q[0];
    f_l[6+ir] = q[1];
    f_l[iu] = -sgn*( q[0] + q[1] )/L;
    f_l[6+iu] = sgn*( q[0] + q[1] )/L;
    for ( a=0; a<2; a++ ) {
      for ( c=0; c<2; c++ ) {
        for ( i=0; i<n; i++ ) {
          if ( B[a][i]==0. ) continue;
          for ( j=0; j<n; j++ )
            K[i*n+j] += B[a][i]*C[a*2+c]*B[c][j];
        }
      }
    }
  }

    // torsion
  T = f_l[9] + GJ/L*( du_l[9] - du_l[3] );
  ct = GJ/L;
  Ys = plasti[3] < plasti[9] ? plasti[3] : plasti[9];
  if ( scalar_dabs(T) > Ys ) {
    T = ( T>0. ) ? Ys : -Ys;
      // no torsion stiffness when the limit was already reached
    if ( f_l[9]*T>0. &&
         scalar_dabs(f_l[9]) >= Ys*( 1.-BEAM_PLASTIC_TOL ) ) ct = 0.;
  }
  f_l[3] = -T;
  f_l[9] = T;
  K[3*n+3] += ct; K[3*n+9] -= ct;
  K[9*n+3] -= ct; K[9*n+9] += ct;

  f_l[0] = 0.;
  f_l[6] = 0.;
}
