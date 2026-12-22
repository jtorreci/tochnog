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

#define SLIP 1
#define STICK 2

// Contact target geometry with index itar: the GNU name contact_geometry
// (and contact_geometry_switch) or the Professional name
// contact_target_geometry (and contact_target_geometry_switch), manual
// 6.106/6.107. If both names are given for the same index, the GNU name
// wins. Read-only: this runs inside the parallel contact loop, where a db
// PUT would allocate and abort ("Data is allocated in a parallel loop").
// Returns 1 if a target geometry exists for itar; geom[0..1] then holds the
// geometry entity and index, and swit the switch (-NO if absent).
static long int contact_geometry_get( long int itar, long int geom[],
  long int &swit )

{
  long int ldum=0;

  swit = -NO;
  if ( db_active_index( CONTACT_GEOMETRY, itar, VERSION_NORMAL ) ) {
    db_get( CONTACT_GEOMETRY, itar, geom, ldum );
    db_get_if_exists( CONTACT_GEOMETRY_SWITCH, itar, &swit, ldum );
    return 1;
  }
  if ( db_active_index( CONTACT_TARGET_GEOMETRY, itar, VERSION_NORMAL ) ) {
    db_get( CONTACT_TARGET_GEOMETRY, itar, geom, ldum );
    db_get_if_exists( CONTACT_TARGET_GEOMETRY_SWITCH, itar, &swit, ldum );
    return 1;
  }
  return 0;
}

#define CONTACT_CACHE_FACTOR 1.1

void parallel_contact( void )

{
  auto &ini = tn::current_run().init;
  long int icont=0, inum=0, itar=0, idim=0, inol=0, inod=0,
    nnol=0, iside=0, nside=0, nnol_side=0, name=0, 
    max_node=0, max_element=0, swit=0, ipuknwn=0, ldum=0, 
    length=0, use_element_target=0, use_contact_geometry=0, 
    max_contact_geometry=0, max_total=0, inside_target=0,
    contact_geometry_switch=0, contact_stick=-YES, status=0, iteration=0, 
    number_of_side_boundary_nodes=0, iloop=0,
    nloop=0, idat=0, max=0, any_contact_data=0, ithread=0, 
    max_node_boundary=0, idum[1], contact_geometry[10], 
    *el=NULL, *nodes=NULL, *side_nodes=NULL, *next_of_loop=NULL;
  double penetration=0.,
    tmp=0., temp=0., pres=0., pressure_penalty=0., temperature_penalty=0., 
    velocity_penalty=0., dtime=0., normal_force=0., friction_force=0., 
    pressure_force=0., temperature_force=0., friction_energy=0., 
    contact_heat_generation=0., slip_size=0., contact_friction=0.,
    contact_phi=0., contact_c=0., plasti_friction_active=0,
    fac=0., contact_relaxation=1., rdum=0., 
    ddum[MNOL], *tar_coord=NULL, *node_force=NULL,
    *normal_dir=NULL, *vec1=NULL, *vec2=NULL, *average_tar_coord=NULL, 
    *average_tar_side_coord=NULL, *cont_coord=NULL, *tar_side_coord=NULL, 
    *cont_vel=NULL, *average_tar_vel=NULL, *tar_side_vel=NULL, 
    *slip_dir=NULL, *penetration_coord=NULL, *weight=NULL, 
    *node_lhside=NULL, *node_rhside=NULL, *new_node_dof=NULL;

  for ( idat=0; idat<MDAT; idat++ ) {
    db_highest_index( idat, max, VERSION_NORMAL );
    if ( db_data_class(idat)==CONTACT && max>=0 ) any_contact_data = 1;
  }

  // contact_apply -yes/-no: the contact algorithm can be enabled/disabled
  // per timestep (manual 6.99). Default: enabled when contact data exists.
  // control_contact_apply index -yes/-no (manual 6.112): same gate, but
  // scoped to the control_timestep record with the same index.
  if ( any_contact_data ) {
    long int contact_apply = -YES, control_contact_apply = -YES, icontrol = 0;
    db_get_if_exists( ICONTROL, 0, &icontrol, ldum );
    db_get_if_exists( CONTACT_APPLY, 0, &contact_apply, ldum );
    db_get_if_exists( CONTROL_CONTACT_APPLY, icontrol, &control_contact_apply,
      ldum );
    if ( contact_apply==-NO || control_contact_apply==-NO ) return;
  }

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  if ( max_node >= 0 && any_contact_data ) {

    db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
    db_max_index( NODE_BOUNDARY, max_node_boundary, VERSION_NORMAL, GET );
    db_max_index( CONTACT_GEOMETRY, max_contact_geometry, VERSION_NORMAL, GET );
    // contact_target_geometry/_switch (manual 6.106/6.107) is the
    // Professional name of contact_geometry/_switch: scan the union of
    // both index ranges (see contact_geometry_get).
    {
      long int max_target_geometry = -1;
      db_max_index( CONTACT_TARGET_GEOMETRY, max_target_geometry,
        VERSION_NORMAL, GET );
      if ( max_target_geometry>max_contact_geometry )
        max_contact_geometry = max_target_geometry;
    }
    max_total = 1;
    max_total += max_contact_geometry;
    if ( max_node_boundary>=0 ) max_total += max_element;

    el = get_new<long int>(MNOL+1);
    nodes = get_new<long int>(MNOL);
    side_nodes = get_new<long int>(MNOL);
    tar_coord = get_new<double>( MNOL*MDIM );
    node_force = get_new<double>( MDIM );
    normal_dir = get_new<double>( MDIM );
    vec1 = get_new<double>( MDIM );
    vec2 = get_new<double>( MDIM );
    average_tar_coord = get_new<double>( MDIM );
    average_tar_side_coord = get_new<double>( MDIM );
    cont_coord = get_new<double>( MDIM );
    tar_side_coord = get_new<double>( MDIM*MNOL );
    cont_vel = get_new<double>( MDIM );
    average_tar_vel = get_new<double>( MDIM );
    tar_side_vel = get_new<double>( MDIM );
    slip_dir = get_new<double>( MDIM );
    penetration_coord = get_new<double>( MDIM );
    weight = get_new<double>( MNOL ); // one weight per side node (4 on a hex8 side)

    area_node_dataitem();

    swit = set_swit(-1,-1,"contact");
    if ( swit ) pri( "In routine CONTACT" );

    db_get( NUMBER_ITERATIONS, 0, &iteration, ldum, VERSION_NEW );
    // B1: per-direction fixed_in_space flag (options_mesh, set by top.cc)
    long int options_mesh_contact[MDIM]={0,0,0};
    array_set( options_mesh_contact, -FIXED_IN_SPACE, ini.ndim );
    db_get_if_exists( OPTIONS_MESH, 0, options_mesh_contact, ldum );
    // explicit prediction x + v*dtime: in the first iteration, and in
    // every iteration in a fixed_in_space direction without
    // displacements, where the stored node never moves (B1, C173)
    long int contact_predict[MDIM]={0,0,0};
    for ( idim=0; idim<ini.ndim; idim++ )
      contact_predict[idim] = ( iteration==1 ||
        ( !ini.materi_displacement &&
          options_mesh_contact[idim]==-FIXED_IN_SPACE ) );
    // contact_heatgeneration is the legacy GNU name; contact_heat_generation
    // (manual 6.100) is the Professional name of the same factor (which part
    // of the frictional energy loss Q = eta*Ff*vf becomes heat on the
    // condif_temperature dof). Read both without allocating (this runs in a
    // parallel loop): if both records exist the Professional name wins.
    contact_heat_generation = 0.;
    db_get_if_exists( CONTACT_HEATGENERATION, 0,
      &contact_heat_generation, ldum );
    db_get_if_exists( CONTACT_HEAT_GENERATION, 0,
      &contact_heat_generation, ldum );
    db_get_if_exists( CONTACT_PENALTY_PRESSURE, 0, 
      &pressure_penalty, ldum );
    db_get_if_exists( CONTACT_PENALTY_TEMPERATURE, 0, 
      &temperature_penalty, ldum );
    db_get_if_exists( CONTACT_PENALTY_VELOCITY, 0, 
      &velocity_penalty, ldum );
    db_get_if_exists( CONTACT_FRICTION, 0, &contact_friction, 
      ldum );
    // contact_plasti_friction phi c: Mohr-Coulomb friction on the contact
    // surface, max_fric = max(c + Fn*tan(phi), 0) (manual 6.104). Takes
    // precedence over the simple contact_friction mu*Fn.
    if ( db( CONTACT_PLASTI_FRICTION, 0, idum, ddum, ldum,
        VERSION_NORMAL, GET_IF_EXISTS ) ) {
      contact_phi = ddum[0]; contact_c = ddum[1];
      plasti_friction_active = 1;
    }
    db_get_if_exists( CONTACT_STICK, 0, &contact_stick,
      ldum );
    db_get_if_exists( CONTACT_RELAXATION, 0, &contact_relaxation, 
      ldum );
    db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );
    if ( swit ) {
      pri( "pressure_penalty", pressure_penalty );
      pri( "temperature_penalty", temperature_penalty );
      pri( "velocity_penalty", velocity_penalty );
      pri( "contact_friction", contact_friction );
    }

      // loop over contacters
    // B4 (2026-12-10): centroid and radius of every target element, with
    // the coordinates the search below uses (displacement and prediction
    // added). parallel_contact runs serially and changes no node dof, so
    // they stay valid for the whole call. A contacter farther than
    // CONTACT_CACHE_FACTOR radii from the centroid cannot be found inside
    // the element by point_el() (see map.cc: point_el rejects beyond
    // (1+1e-6) radii for bars, quads and hexes; the enlarged tet / 2D
    // triangle stays within 1.004 radii), so that target is skipped.
    // Triangles in 3D (projection on their plane) and element types the
    // search refuses are never skipped. The results are unchanged.
    long int contact_cache_n = 0;
    double *contact_cache_centroid = NULL, *contact_cache_radius = NULL;
    if ( max_node_boundary>=0 && max_element>=0 ) {
      contact_cache_n = max_element + 1;
      contact_cache_centroid = get_new<double>( contact_cache_n*MDIM );
      contact_cache_radius = get_new<double>( contact_cache_n );
      for ( itar=0; itar<contact_cache_n; itar++ ) {
        contact_cache_radius[itar] = -1.;   // -1: never skip
        if ( !db_active_index( ELEMENT, itar, VERSION_NORMAL ) ) continue;
        db_get( ELEMENT, itar, el, length );
        name = el[0]; nnol = length - 1;
        if ( name!=-BAR2 && name!=-QUAD4 && name!=-TET4 && name!=-HEX8 &&
             !( name==-TRIA3 && ini.ndim<3 ) ) continue;
        double *centroid = &contact_cache_centroid[itar*MDIM];
        array_set( centroid, 0., ini.ndim );
        for ( inol=0; inol<nnol; inol++ ) {
          inod = el[1+inol];
          new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
          db_get( NODE, inod, &tar_coord[inol*ini.ndim], ldum, VERSION_NEW );
          for ( idim=0; idim<ini.ndim; idim++ ) {
            if ( ini.materi_displacement ) tar_coord[inol*ini.ndim+idim] +=
              new_node_dof[ini.dis_indx+idim*ini.nder];
            if ( contact_predict[idim] ) tar_coord[inol*ini.ndim+idim] +=
              new_node_dof[ini.vel_indx+idim*ini.nder]*dtime;
            centroid[idim] += tar_coord[inol*ini.ndim+idim]/nnol;
          }
        }
        double radius = 0., work_c[MDIM];
        for ( inol=0; inol<nnol; inol++ ) {
          tmp = array_distance( centroid, &tar_coord[inol*ini.ndim], work_c, ini.ndim );
          if ( tmp>radius ) radius = tmp;
        }
        contact_cache_radius[itar] = radius;
      }
    }

    if ( max_node>=0 ) {
      next_of_loop = get_new<long int>(1+max_node);
      parallel_sys_next_of_loop( next_of_loop, max_node, nloop, ithread );
      for ( iloop=0; iloop<nloop; iloop++ ) {
        icont = next_of_loop[iloop];
        if ( icont>max_node )
          break;
        else if ( db_active_index( NODE, icont, VERSION_NORMAL ) ) {
            // contacter coordinates
          db_get( NODE, icont, cont_coord, ldum, VERSION_NEW );
          new_node_dof = db_dbl( NODE_DOF, icont, VERSION_NEW );
          node_rhside = db_dbl( NODE_RHSIDE, icont, VERSION_NORMAL );
          for ( idim=0; idim<ini.ndim; idim++ ) {
            if ( ini.materi_displacement ) cont_coord[idim] += 
              new_node_dof[ini.dis_indx+idim*ini.nder];
              // explicit prediction
            if ( contact_predict[idim] ) cont_coord[idim] += 
              new_node_dof[ini.vel_indx+idim*ini.nder]*dtime;
            cont_vel[idim] = new_node_dof[ini.vel_indx+idim*ini.nder];
          }
          if ( swit ) {
            pri( "node_contacter", icont );
            pri( "cont_coord", cont_coord, ini.ndim );
            pri( "cont_vel", cont_vel, ini.ndim );
          }
            // loop over target geometries and elements
          for ( inum=0; inum<=max_total; inum++ ) {
            inside_target = 0;
            if ( inum<=max_contact_geometry ) {
              use_contact_geometry = 1;
              use_element_target = 0;
              itar = inum;
            }
            else {
              use_contact_geometry = 0;
              use_element_target = 1;
              itar = inum - max_contact_geometry - 1;
            }
            if ( (use_element_target&&db_active_index(ELEMENT,itar, 
                  VERSION_NORMAL))||
                 (use_contact_geometry&&contact_geometry_get(itar,
                  contact_geometry,contact_geometry_switch)) ) {
              if ( use_element_target ) {
                if ( itar<contact_cache_n && contact_cache_radius[itar]>=0. ) {
                  double work_c[MDIM];
                  if ( array_distance( &contact_cache_centroid[itar*MDIM],
                         cont_coord, work_c, ini.ndim ) >
                       CONTACT_CACHE_FACTOR*contact_cache_radius[itar] + 1.e-12 )
                    continue;
                }
                if ( swit ) pri( "itar", itar );
                db_get( ELEMENT, itar, el, length );
                name = el[0]; nnol = length - 1; 
                if  ( name!=-BAR2 && name!=-TRIA3 && name!=-QUAD4 &&
                      name!=-TET4 && name!=-HEX8 ) {
                  tn::out() << "\nError: " << db_name( name );
                  tn::out() << " is not available for contact analysis.\n"; 
                  tn::fatal(TN_EXIT_STATUS);
                }
                // contact_target_element_group: only elements of the listed
                // groups can act as targets (manual 6.105).
                if ( db_active_index( CONTACT_TARGET_ELEMENT_GROUP, 0,
                    VERSION_NORMAL ) ) {
                  long int gr = 0, ngr = 0, found_gr = 0;
                  db_get_if_exists( ELEMENT_GROUP, itar, &gr, ldum );
                  long int *tgr = db_int( CONTACT_TARGET_ELEMENT_GROUP, 0,
                    VERSION_NORMAL );
                  ngr = db_len( CONTACT_TARGET_ELEMENT_GROUP, 0,
                    VERSION_NORMAL );
                  for ( long int ig=0; ig<ngr; ig++ )
                    if ( tgr[ig]==gr ) { found_gr = 1; break; }
                  if ( !found_gr ) continue;
                }
                array_move( &el[1], nodes, nnol );
                  // target coordinates and average
                array_set( average_tar_coord, 0., ini.ndim );
                array_set( average_tar_vel, 0., ini.ndim );
                for ( inol=0; inol<nnol; inol++ ) {
                  inod = nodes[inol];
                  new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
                  db_get( NODE, inod, &tar_coord[inol*ini.ndim], 
                    ldum, VERSION_NEW );
                  for ( idim=0; idim<ini.ndim; idim++ ) {
                    if ( ini.materi_displacement ) tar_coord[inol*ini.ndim+idim] += 
                      new_node_dof[ini.dis_indx+idim*ini.nder];
                    if ( contact_predict[idim] ) tar_coord[inol*ini.ndim+idim] += 
                      new_node_dof[ini.vel_indx+idim*ini.nder]*dtime;
                    average_tar_coord[idim] += tar_coord[inol*ini.ndim+idim]/nnol;
                    average_tar_vel[idim] += new_node_dof[ini.vel_indx+idim*ini.nder]/nnol;
                  }
                }
                  // inside target element?
                if ( !array_member(nodes,icont,nnol,ldum) &&
                    point_el( cont_coord, tar_coord, ddum, name, nnol ) ) {
                  if ( swit ) {
                    pri( "tar_coord", tar_coord, nnol, ini.ndim );
                    pri( "average_tar_coord", average_tar_coord, ini.ndim );
                    pri( "average_tar_vel", average_tar_vel, ini.ndim );
                  }
                    // A target element needs more than one layer (manual
                    // 6.105): the Professional stops when the contacter is
                    // inside a target element whose nodes are all on the
                    // boundary of the mesh.
                  long int nnol_boundary = 0;
                  for ( inol=0; inol<nnol; inol++ ) {
                    if ( db_active_index( NODE_BOUNDARY, nodes[inol],
                        VERSION_NORMAL ) ) nnol_boundary++;
                  }
                  if ( nnol_boundary==nnol ) {
                    pri( "Error, a target element has all nodes on the boundary of the mesh." );
                    exit_tn_on_error();
                  }
                    // loop over target sides
                  if      ( name==-BAR2 ) {
                    nside = 2;
                    nnol_side = 1;
                  }
                  else if ( name==-TRIA3 ) {
                    nside = 3;
                    nnol_side = 2;
                  }
                  else if ( name==-QUAD4 ) {
                    nside = 4;
                    nnol_side = 2;
                  }
                  else if ( name==-TET4 ) {
                    nside = 4;
                    nnol_side = 3;
                  }
                  else if ( name==-HEX8 ) {
                    nside = 6;
                    nnol_side = 4;
                  }
                  else {
                    nside = 0;
                    nnol_side = 0;
                  }
                  for ( iside=0; iside<nside && !inside_target; iside++ ) {
                    if ( swit ) pri( "iside", iside );
                    if      ( name==-BAR2 ) {
                      if ( iside==0 )
                        side_nodes[0] = 0;
                      else {
                        assert( iside==1 );
                        side_nodes[0] = 1;
                      }
                    }
                    else if ( name==-TRIA3 ) {
                      if      ( iside==0 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                      }
                      else if ( iside==1 ) {
                        side_nodes[0] = 1;
                        side_nodes[1] = 2;
                      }
                      else {
                        assert ( iside==2 );
                        side_nodes[0] = 2;
                        side_nodes[1] = 0;
                      }
                    }
                    else if ( name==-QUAD4 ) {
                      if      ( iside==0 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                      }
                      else if ( iside==1 ) {
                        side_nodes[0] = 1;
                        side_nodes[1] = 3;
                      }
                      else if ( iside==2 ) {
                        side_nodes[0] = 3;
                        side_nodes[1] = 2;
                      }
                      else {
                        assert( iside==3 );
                        side_nodes[0] = 2;
                        side_nodes[1] = 0;
                      }
                    }
                    else if ( name==-TET4 ) {
                      if      ( iside==0 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                        side_nodes[2] = 2;
                      }
                      else if ( iside==1 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                        side_nodes[2] = 3;
                      }
                      else if ( iside==2 ) {
                        side_nodes[0] = 2;
                        side_nodes[1] = 3;
                        side_nodes[2] = 0;
                      }
                      else {
                        assert ( iside==3 );
                        side_nodes[0] = 2;
                        side_nodes[1] = 3;
                        side_nodes[2] = 1;
                      }
                    }
                    else if ( name==-HEX8 ) {
                        // hex8 nodes are in tensor order (as quad4);
                        // each face is listed cyclically, as
                        // project_point_exactly_on_quad expects
                      if      ( iside==0 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                        side_nodes[2] = 3;
                        side_nodes[3] = 2;
                      }
                      else if ( iside==1 ) {
                        side_nodes[0] = 0;
                        side_nodes[1] = 1;
                        side_nodes[2] = 5;
                        side_nodes[3] = 4;
                      }
                      else if ( iside==2 ) {
                        side_nodes[0] = 1;
                        side_nodes[1] = 3;
                        side_nodes[2] = 7;
                        side_nodes[3] = 5;
                      }
                      else if ( iside==3 ) {
                        side_nodes[0] = 3;
                        side_nodes[1] = 2;
                        side_nodes[2] = 6;
                        side_nodes[3] = 7;
                      }
                      else if ( iside==4 ) {
                        side_nodes[0] = 2;
                        side_nodes[1] = 0;
                        side_nodes[2] = 4;
                        side_nodes[3] = 6;
                      }
                      else if ( iside==5 ) {
                        side_nodes[0] = 4;
                        side_nodes[1] = 5;
                        side_nodes[2] = 7;
                        side_nodes[3] = 6;
                      }
                    }
                    number_of_side_boundary_nodes = 0;
                    for ( inol=0; inol<nnol_side; inol++ ) {
                      inod = nodes[side_nodes[inol]];
                      if ( db_active_index( NODE_BOUNDARY, inod, VERSION_NORMAL ) )
                        number_of_side_boundary_nodes++;
                    }
                    if ( swit ) pri( "number_of_side_boundary_nodes",
                      number_of_side_boundary_nodes );
                      // every node of the side on the boundary (a hex8
                      // side has 4 nodes, not ndim)
                    if ( number_of_side_boundary_nodes==nnol_side ) {
                      inside_target = 1;
                        // side properties
                      array_set( average_tar_side_coord, 0., ini.ndim );
                      array_set( tar_side_vel, 0., ini.ndim );
                      for ( inol=0; inol<nnol_side; inol++ ) {
                        inod = nodes[side_nodes[inol]];
                        new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
                        db_get( NODE, inod, &tar_side_coord[inol*ini.ndim], ldum, 
                          VERSION_NEW );
                        for ( idim=0; idim<ini.ndim; idim++ ) {
                          if ( ini.materi_displacement ) 
                            tar_side_coord[inol*ini.ndim+idim] +=
                            new_node_dof[ini.dis_indx+idim*ini.nder];
                          if ( contact_predict[idim] ) 
                            tar_side_coord[inol*ini.ndim+idim] +=
                            new_node_dof[ini.vel_indx+idim*ini.nder]*dtime;
                          average_tar_side_coord[idim] += 
                            tar_side_coord[inol*ini.ndim+idim]/nnol_side;
                          tar_side_vel[idim] += 
                            new_node_dof[ini.vel_indx+idim*ini.nder] / nnol_side;
                        }
                      }
                      if ( swit ) {
                        pri( "average_tar_side_coord", 
                          average_tar_side_coord, ini.ndim );
                        pri( "tar_side_vel", tar_side_vel, ini.ndim );
                      }
                      if      ( nnol_side==1 ) {
                        weight[0] = 1.;
                      }
                      else if ( nnol_side==2 ) {
                        project_point_exactly_on_line( cont_coord, 
                          &tar_side_coord[0*ini.ndim], 
                          &tar_side_coord[1*ini.ndim], weight );
                      }
                      else if ( nnol_side==3 ) {
                        project_point_exactly_on_triangle( cont_coord, 
                          &tar_side_coord[0*ini.ndim], 
                          &tar_side_coord[1*ini.ndim], 
                          &tar_side_coord[2*ini.ndim], 
                          weight );
                      }
                      else {
                        assert( nnol_side==4 );
                        project_point_exactly_on_quad( cont_coord, 
                          &tar_side_coord[0*ini.ndim], 
                          &tar_side_coord[1*ini.ndim], 
                          &tar_side_coord[2*ini.ndim], 
                          &tar_side_coord[3*ini.ndim], 
                          weight );
                      }
                        // normal
                      if      ( nnol_side==1 ) {
                        normal_dir[0] = -1.;
                      }
                      else if ( nnol_side==2 ) {
                        array_subtract( &tar_side_coord[1*ini.ndim], 
                          &tar_side_coord[0*ini.ndim], vec1, ini.ndim );
                        normal_dir[0] = -vec1[1];
                        normal_dir[1] = +vec1[0];
                      }
                      else if ( nnol_side==3 ) {
                        array_subtract( &tar_side_coord[1*ini.ndim], 
                          &tar_side_coord[0*ini.ndim], vec1, ini.ndim );
                        array_subtract( &tar_side_coord[2*ini.ndim], 
                          &tar_side_coord[0*ini.ndim], vec2, ini.ndim );
                        array_outproduct_3D( vec1, vec2, normal_dir );
                      }
                      else {
                        assert( nnol_side==4 );
                        array_subtract( &tar_side_coord[1*ini.ndim], 
                          &tar_side_coord[0*ini.ndim], vec1, ini.ndim );
                        array_subtract( &tar_side_coord[2*ini.ndim], 
                          &tar_side_coord[0*ini.ndim], vec2, ini.ndim );
                        array_outproduct_3D( vec1, vec2, normal_dir );
                      }
                        // check if normal is outward
                      array_subtract( average_tar_side_coord, 
                        average_tar_coord, vec1, ini.ndim );
                      tmp = array_inproduct( vec1, normal_dir, ini.ndim );
                      if ( tmp<0. ) 
                        array_multiply( normal_dir, normal_dir, -1., ini.ndim );
                      array_normalize( normal_dir, ini.ndim );
                        // penetration
                      array_set( penetration_coord, 0., ini.ndim );
                      for ( inol=0; inol<nnol_side; inol++ ) {
                        for ( idim=0; idim<ini.ndim; idim++ ) {
                          penetration_coord[idim] += weight[inol] *
                            tar_side_coord[inol*ini.ndim+idim];
                        }
                      }
                      array_subtract( cont_coord, penetration_coord, vec1, ini.ndim );
                      penetration = array_inproduct( vec1, normal_dir, ini.ndim );
                      if ( swit ) {
                        pri( "normal", normal_dir, ini.ndim );
                        pri( "penetration_coord", penetration_coord, ini.ndim );
                        pri( "penetration vector", vec1, ini.ndim );
                        pri( "penetration normal", normal_dir, ini.ndim );
                        pri( "penetration", penetration );
                      }
                    }
                  }
                }
              }
              else {
                assert( use_contact_geometry );
                  // contact_geometry and its switch were read by
                  // contact_geometry_get in the target test above
                  // B1 (2026-12-08): test the contacter position used
                  // by the element-target branch (node plus displacement
                  // plus the explicit prediction), not the stored node
                  // record; on a -fixed_in_space mesh the stored record
                  // never moves and the contact never acted
                geometry( icont, ddum, contact_geometry, inside_target, rdum, 
                  normal_dir, penetration, ddum, PLUS_DISPLACEMENT, 
                  PROJECT_ON_EDGE, VERSION_NEW, cont_coord );
                if ( inside_target ) {
                  if ( contact_geometry_switch==-YES ) {
                    array_multiply( normal_dir, normal_dir, -1., ini.ndim );
                    penetration = -penetration;
                  }
                  if ( penetration<0. )
                    inside_target = 1;
                  else
                    inside_target = 0;            
                  if ( swit ) {
                    pri( "normal", normal_dir, ini.ndim );
                    pri( "penetration", penetration );
                    pri( "inside_target", inside_target );
                  }
                }
              }
              if ( inside_target ) {
                if ( use_element_target ) {
                  fac = 2.;
                  if ( ini.groundflow_pressure ) {
                    new_node_dof = db_dbl( NODE_DOF, icont, VERSION_NEW );
                    pres = -new_node_dof[ini.pres_indx];
                    for ( inol=0; inol<nnol_side; inol++ ) {
                      inod = nodes[side_nodes[inol]];
                      new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
                      pres += weight[inol] * new_node_dof[ini.pres_indx];
                    } 
                    pressure_force = pressure_penalty * pres;
                  }
                  if ( ini.condif_temperature ) {
                    new_node_dof = db_dbl( NODE_DOF, icont, VERSION_NEW );
                    temp = -new_node_dof[ini.temp_indx];
                    for ( inol=0; inol<nnol_side; inol++ ) {
                      inod = nodes[side_nodes[inol]];
                      new_node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
                      temp += weight[inol] * new_node_dof[ini.temp_indx];
                    } 
                    temperature_force = temperature_penalty * temp;
                  }
                }
                else {
                  assert( use_contact_geometry );
                  fac = 1.;
                  array_set( tar_side_vel, 0., ini.ndim );
                }
                  // slip direction
                array_subtract( tar_side_vel, cont_vel, slip_dir, ini.ndim );
                tmp = array_inproduct( normal_dir, slip_dir, ini.ndim );
                array_multiply( normal_dir, vec1, tmp, ini.ndim );
                array_subtract( slip_dir, vec1, slip_dir, ini.ndim );
                slip_size = array_size( slip_dir, ini.ndim );
                array_normalize( slip_dir, ini.ndim );
                  // penetration force
                normal_force = velocity_penalty * scalar_dabs(penetration);
                  // slip force
                for ( idim=0; idim<ini.ndim; idim++ ) {
                  ipuknwn = ini.vel_indx/ini.nder + idim;
                  node_force[idim] = node_rhside[ipuknwn] * slip_dir[idim];
                }
                // friction limit: simple mu*Fn or plastic Mohr-Coulomb
                // max_fric = max(c + Fn*tan(phi), 0) (contact_plasti_friction)
                double friction_limit = contact_friction * normal_force;
                if ( plasti_friction_active ) {
                  friction_limit = contact_c + normal_force * tan( contact_phi );
                  if ( friction_limit < 0. ) friction_limit = 0.;
                }
                if ( contact_stick==-NO || 
                    array_size(node_force,ini.ndim)>=0.5*friction_limit ) {
                  status = SLIP;
                  friction_force = friction_limit;
                  friction_energy = contact_heat_generation * friction_force * slip_size;
                }
                else {
                  status = STICK;
                  friction_force = velocity_penalty * slip_size * dtime;
                  friction_energy = 0.;
                }
                if ( swit ) {
                  pri( "normal_force", normal_force );
                  pri( "slip_dir", slip_dir, ini.ndim );
                  pri( "node_force", node_force, ini.ndim );
                  if ( status==STICK ) pri( "status is STICK" );
                  else pri( "status is SLIP" );
                  pri( "friction_force", friction_force );
                  pri( "friction_energy", friction_energy );
                  pri( "pressure_force", pressure_force );
                  pri( "temperature_force", temperature_force );
                }
                  // contacter contributions
                node_lhside = db_dbl( NODE_LHSIDE, icont, VERSION_NORMAL );
                node_rhside = db_dbl( NODE_RHSIDE, icont, VERSION_NORMAL );
                if ( ini.groundflow_pressure ) {
                  ipuknwn = ini.pres_indx/ini.nder;
                  node_lhside[ipuknwn] += pressure_penalty * fac;
                  node_rhside[ipuknwn] += pressure_force;
                }
                if ( ini.condif_temperature ) {
                  ipuknwn = ini.temp_indx/ini.nder;
                  node_lhside[ipuknwn] += temperature_penalty * fac;
                  node_rhside[ipuknwn] += temperature_force;
                  if ( use_contact_geometry ) 
                    node_rhside[ipuknwn] += friction_energy;
                  else 
                    node_rhside[ipuknwn] += 0.5 * friction_energy;
                }
                for ( idim=0; idim<ini.ndim; idim++ ) {
                  ipuknwn = ini.vel_indx/ini.nder + idim;
                    // normal force on contacter
                  node_lhside[ipuknwn] += velocity_penalty *  contact_relaxation *
                    scalar_dabs(normal_dir[idim]) * dtime * fac;
                  node_rhside[ipuknwn] += normal_force * normal_dir[idim];
                    // friction force on contacter
                  if ( status==STICK ) {
                    node_lhside[ipuknwn] += velocity_penalty * 
                      scalar_dabs(slip_dir[idim]) * dtime * fac;
                    node_rhside[ipuknwn] += friction_force * slip_dir[idim];
                  }
                  else {
                    assert( status==SLIP );
                    node_rhside[ipuknwn] += friction_force * slip_dir[idim];
                  }
                }
                if ( swit ) {
                  pri( "cont_inod", icont );
                  pri( "node_lhside", node_lhside, ini.npuknwn );
                  pri( "node_rhside", node_rhside, ini.npuknwn );
                }
                  // target contributions
                if ( use_element_target ) {
                  parallel_sys_lock();
                  for ( inol=0; inol<nnol_side; inol++ ) {
                    inod = nodes[side_nodes[inol]];
                    node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
                    node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
                    if ( ini.groundflow_pressure ) {
                      ipuknwn = ini.pres_indx/ini.nder;
                      node_lhside[ipuknwn] += pressure_penalty * weight[inol] * fac;
                      node_rhside[ipuknwn] -= pressure_force * weight[inol];
                    }
                    if ( ini.condif_temperature ) {
                      ipuknwn = ini.temp_indx/ini.nder;
                      node_lhside[ipuknwn] += temperature_penalty * weight[inol] * fac;
                      node_rhside[ipuknwn] -= ( temperature_force +
                        0.5 * friction_energy ) * weight[inol];
                    }
                    for ( idim=0; idim<ini.ndim; idim++ ) {
                      ipuknwn = ini.vel_indx/ini.nder + idim;
                        // normal force on target
                      node_lhside[ipuknwn] +=  contact_relaxation *
                        velocity_penalty * weight[inol] * 
                        scalar_dabs(normal_dir[idim]) * dtime * fac;
                      node_rhside[ipuknwn] -= 
                        normal_force * weight[inol] * normal_dir[idim];
                        // friction force on target
                      if ( status==STICK ) {
                        node_lhside[ipuknwn] += 
                          velocity_penalty * weight[inol] * 
                          scalar_dabs(slip_dir[idim]) * dtime * fac;
                        node_rhside[ipuknwn] -= 
                          friction_force * weight[inol] * slip_dir[idim];
                      }
                      else {
                        assert( status==SLIP );
                        node_rhside[ipuknwn] -= 
                          friction_force * weight[inol] * slip_dir[idim];
                      }
                    }
                    if ( swit ) {
                      pri( "tar_inod", inod );
                      pri( "node_lhside", node_lhside, ini.npuknwn );
                      pri( "node_rhside", node_rhside, ini.npuknwn );
                    }
                  }
                  parallel_sys_unlock();
                }
              }
            }
          }
        }
      }
      delete[] next_of_loop;
    }
    delete[] contact_cache_centroid;
    delete[] contact_cache_radius;

    delete[] el;
    delete[] nodes;
    delete[] side_nodes;
    delete[] tar_coord;
    delete[] node_force;
    delete[] normal_dir;
    delete[] vec1;
    delete[] vec2;
    delete[] average_tar_coord;
    delete[] average_tar_side_coord;
    delete[] cont_coord;
    delete[] tar_side_coord;
    delete[] cont_vel;
    delete[] average_tar_vel;
    delete[] tar_side_vel;
    delete[] slip_dir;
    delete[] penetration_coord;
    delete[] weight;

    if ( swit ) pri( "Out routine CONTACT" );
  }

}
