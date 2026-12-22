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

void remesh( long int version )

{
  auto &ini = tn::current_run().init;
  long int inod=0, ino=0, idim=0, max_node=0, length=0,
    swit=0, swit_node=0, in=0, icontrol=0, nnod=0, max_node_boundary=0,
    ldum=0, node_remesh_allowed[MDIM],
    *node_node=NULL, *next_of_loop=NULL;
  double dx=0., dtime=0., tmp=0., smallest_distance=0., dx_geometry[MDIM], 
    dx_residue[MDIM], average_coord[MDIM], residue_gradient[MDIM], 
    coord[MDIM], neighbour_coord[MDIM], work[MDIM], 
    node_remesh_velocity[MDIM], control_remesh_factor[2], *node_dof=NULL;

  swit = set_swit(-1,-1,"parallel_remesh");
  if ( swit ) pri( "In routine PARALLEL_REMESH" );

  length = db_data_length(NODE_NODE);
  node_node = get_new<long int>(length);
  node_dof = get_new<double>(MUKNWN);

  if ( db_max_index( NODE_BOUNDARY, max_node_boundary, VERSION_NORMAL, GET ) < 0 ) {
    pri( "Error: node_boundary should be specified if you use control_mesh_remesh." );
    tn::fatal(TN_EXIT_STATUS);
  }

  db_get_if_exists( DTIME, 0, &dtime, ldum, VERSION_NEW );
  db_get( ICONTROL, 0, &icontrol, ldum );
  if ( db_active_index( CONTROL_MESH_REMESH_FACTOR, icontrol, VERSION_NORMAL ) ) {
    db_get( CONTROL_MESH_REMESH_FACTOR, icontrol, 
      control_remesh_factor, ldum );
    if ( control_remesh_factor[0]<0. || control_remesh_factor[1]<0. ) 
      db_error( CONTROL_MESH_REMESH_FACTOR, icontrol );
    if ( control_remesh_factor[1]>0. && !ini.residue ) 
      db_error( CONTROL_MESH_REMESH_FACTOR, icontrol );
  }
  else {
    control_remesh_factor[0] = 1.;
    control_remesh_factor[1] = 0.;
  }

  db_max_index( NODE, max_node, version, GET );
  db_version_copy( version, VERSION_TMP );

  array_set( dx_geometry, 0., ini.ndim );
  array_set( dx_residue, 0., ini.ndim );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( db_active_index( NODE, inod, VERSION_TMP ) ) {
      swit_node = swit; swit = swit && set_swit(-1,inod,"");
      db_get( NODE, inod, coord, ldum, VERSION_TMP );
      db_get( NODE_NODE, inod, node_node, nnod, VERSION_TMP );
      if ( ini.materi_displacement ) {
        db_get( NODE_DOF, inod, node_dof, ini.nuknwn, VERSION_TMP );
        for ( idim=0; idim<ini.ndim; idim++ )
          coord[idim] += node_dof[ini.dis_indx+idim*ini.nder];
      }
      if ( swit ) {
        pri( "inod", inod );
        pri( "old coord", coord, ini.ndim );
      }
         // relocate
      if ( nnod>0 ) {
          // geometric remeshing displacement
        if      ( control_remesh_factor[0]>0. ) {
          array_set( average_coord, 0., ini.ndim );
          for ( in=0; in<nnod; in++ ) {
            ino = labs(node_node[in]);
            db_get( NODE, ino, neighbour_coord, ldum, VERSION_TMP );
            if ( ini.materi_displacement ) {
              db_get( NODE_DOF, ino, node_dof, ini.nuknwn, VERSION_TMP );
              for ( idim=0; idim<ini.ndim; idim++ )
                neighbour_coord[idim] += node_dof[ini.dis_indx+idim*ini.nder];
            }
            if ( swit ) pri( "neighbour_coord-b", neighbour_coord, ini.ndim );
            array_add( average_coord, neighbour_coord, average_coord, 
              ini.ndim );
          }
          array_multiply( average_coord, average_coord, 1./nnod, ini.ndim );
          if ( swit ) pri( "average_coord", average_coord, ini.ndim );
          array_subtract( average_coord, coord, dx_geometry, ini.ndim );
          array_multiply( dx_geometry, dx_geometry, control_remesh_factor[0], ini.ndim );
          if ( swit ) pri( "dx_geometry 1", dx_geometry, ini.ndim );
        }
          // residue remeshing displacement
        if ( control_remesh_factor[1]>0. ) {
          db_get( NODE_DOF, inod, node_dof, ini.nuknwn, VERSION_TMP );
          array_move( &node_dof[ini.res_indx+1], residue_gradient, ini.ndim );
          array_normalize( residue_gradient, ini.ndim );
          smallest_distance = DBL_MAX;
          for ( in=0; in<nnod; in++ ) {
            ino = labs(node_node[in]);
            db_get( NODE, ino, neighbour_coord, ldum, VERSION_TMP );
            tmp = array_distance( coord, neighbour_coord, work, ini.ndim );
            if ( tmp<smallest_distance ) smallest_distance = tmp;
          }
          array_multiply( residue_gradient, dx_residue, 0.01*smallest_distance, 
            ini.ndim );
          array_multiply( dx_residue, dx_residue, control_remesh_factor[1], ini.ndim );
        }
        if      ( db_active_index( NODE_REMESH_ALLOWED, inod, VERSION_TMP ) ) {
          db_get( NODE_REMESH_ALLOWED, inod, node_remesh_allowed, ldum, VERSION_TMP );
          for ( idim=0; idim<ini.ndim; idim++ ) {
            if ( node_remesh_allowed[idim]==-NO ) {
              dx_geometry[idim] = 0.;
              dx_residue[idim] = 0.;
            }
          }
        }
        else if ( db_active_index( NODE_BOUNDARY, inod, VERSION_TMP ) ) {
          array_set( dx_geometry, 0., ini.ndim );
          array_set( dx_residue, 0., ini.ndim );
        }
        for ( idim=0; idim<ini.ndim; idim++ ) {
          dx = dx_geometry[idim] + dx_residue[idim];
          if ( dtime!=0. ) 
            node_remesh_velocity[idim] = dx/dtime;
          else 
            node_remesh_velocity[idim] = 0.;
          coord[idim] += dx;
          if ( swit ) pri( "new coord becoming", coord, ini.ndim );
        }
        db_put( NODE, inod, coord, ini.ndim, VERSION_TMP );
        db_put( NODE_REMESH_VELOCITY, inod, node_remesh_velocity, ini.ndim, 
          VERSION_TMP );
        if ( swit ) pri( "new coord", coord, ini.ndim );
      }
      swit = swit_node;
    }
    delete[] next_of_loop;
  }

  db_version_copy( VERSION_TMP, version );
  db_version_delete( VERSION_TMP );

  delete[] node_node;
  delete[] node_dof;

  if ( swit ) pri( "Out routine PARALLEL_REMESH" );
}
