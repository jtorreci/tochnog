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

#define EPS_WEIGHT 1.e-3

// B4 (2026-12-10): cache of the old mesh for the point-in-element search.
// map_element / map_node scan every old element for every new element /
// node (O(N_new x N_old)); per scan they read the element and its node
// coordinates from the database and call point_el(). The cache holds, per
// old element, its type, nodes, node coordinates, centroid (the same sum
// as the scan: coords/old_nnol in node order, so the smallest-distance
// fallback is bit-identical) and radius (largest node distance to the
// centroid). point_el() is skipped when the point is farther than
// MAP_CACHE_FACTOR radii from the centroid: point_el() itself rejects
// beyond (1+1e-6) radii (its EPS_SIZE) for bars, quads, hexes and prisms, and the
// enlarged simplex of a tet / 2D triangle (eps_iso 1e-3) stays within
// 1.004 radii. Triangles in 3D project the point on their plane and are
// never skipped. The search order and results are unchanged.
#define MAP_CACHE_FACTOR 1.1
static long int map_cache_max = -1;
static long int *map_cache_name = NULL, *map_cache_nnol = NULL,
  *map_cache_offset = NULL, *map_cache_nodes = NULL;
static double *map_cache_coords = NULL, *map_cache_centroid = NULL,
  *map_cache_radius = NULL;

void map_cache_free( void )

{
  delete[] map_cache_name; map_cache_name = NULL;
  delete[] map_cache_nnol; map_cache_nnol = NULL;
  delete[] map_cache_offset; map_cache_offset = NULL;
  delete[] map_cache_nodes; map_cache_nodes = NULL;
  delete[] map_cache_coords; map_cache_coords = NULL;
  delete[] map_cache_centroid; map_cache_centroid = NULL;
  delete[] map_cache_radius; map_cache_radius = NULL;
  map_cache_max = -1;
}

void map_cache_build( void )

{
  long int iel=0, inol=0, idim=0, length=0, total=0, ldum=0, idum[1],
    old_el[MNOL+1];
  double ddum[1], tmp=0., work[MDIM];

  map_cache_free();
  db_max_index( ELEMENT, map_cache_max, map_version_from, GET );
  if ( map_cache_max<0 ) return;
  long int n = map_cache_max + 1;
  map_cache_name = new long int[n];
  map_cache_nnol = new long int[n];
  map_cache_offset = new long int[n];
  map_cache_centroid = new double[n*MDIM];
  map_cache_radius = new double[n];
  for ( iel=0; iel<n; iel++ ) {
    map_cache_nnol[iel] = -1;
    map_cache_offset[iel] = total;
    if ( db_active_index( ELEMENT, iel, map_version_from ) ) {
      db( ELEMENT, iel, old_el, ddum, length, map_version_from, GET );
      map_cache_name[iel] = old_el[0];
      map_cache_nnol[iel] = length - 1;
      total += length - 1;
    }
  }
  map_cache_nodes = new long int[total+1];
  map_cache_coords = new double[(total+1)*MDIM];
  for ( iel=0; iel<n; iel++ ) {
    long int old_nnol = map_cache_nnol[iel];
    if ( old_nnol<0 ) continue;
    long int *nodes = &map_cache_nodes[map_cache_offset[iel]];
    double *coords = &map_cache_coords[map_cache_offset[iel]*MDIM];
    db( ELEMENT, iel, old_el, ddum, length, map_version_from, GET );
    for ( inol=0; inol<old_nnol; inol++ ) {
      nodes[inol] = old_el[1+inol];
      db( NODE, nodes[inol], idum, &coords[inol*ndim], ldum,
        map_version_from, GET );
    }
    double *centroid = &map_cache_centroid[iel*MDIM];
    array_set( centroid, 0., ndim );
    for ( inol=0; inol<old_nnol; inol++ ) {
      for ( idim=0; idim<ndim; idim++ ) centroid[idim] +=
        coords[inol*ndim+idim]/old_nnol;
    }
    map_cache_radius[iel] = 0.;
    for ( inol=0; inol<old_nnol; inol++ ) {
      tmp = array_distance( centroid, &coords[inol*ndim], work, ndim );
      if ( tmp>map_cache_radius[iel] ) map_cache_radius[iel] = tmp;
    }
  }
}

// can point_el() find the point in the cached old element iel?
static long int map_cache_may_contain( long int iel, double point[] )

{
  double work[MDIM];
  long int name = map_cache_name[iel];
  if ( ndim==3 && ( name==-TRIA3 || name==-TRIA6 ) ) return 1;
  double distance = array_distance( &map_cache_centroid[iel*MDIM], point,
    work, ndim );
  return distance <= MAP_CACHE_FACTOR*map_cache_radius[iel] + 1.e-12;
}

void parallel_map_element( void )

{
  long int element=0, max_map_element=0, iloop=0, nloop=0, swit=0,
    ithread=0, *next_of_loop=NULL;

  swit = set_swit(-1,-1,"parallel_map_element");
  if ( swit ) pri( "In routine PARALLEL_MAP_ELEMENT" );

    // loop over elements
  db_max_index( ELEMENT, max_map_element, map_version_to, GET );
  if ( max_map_element>=0 ) {
    next_of_loop = get_new_int(1+max_map_element);
    parallel_sys_next_of_loop( next_of_loop, max_map_element, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      element = next_of_loop[iloop];
      if ( element>max_map_element )
        break;
      else if ( db_active_index( ELEMENT, element, map_version_to ) )
        map_element( element );
    }
    delete[] next_of_loop;
  }

  if ( swit ) pri( "Out routine PARALLEL_MAP_ELEMENT" );
}

void parallel_map_node( void )

{
  long int inod=0, max_map_node=0, iloop=0, nloop=0, swit=0,
    ithread=0, *next_of_loop=NULL;

  swit = set_swit(-1,-1,"parallel_map_node");
  if ( swit ) pri( "In routine PARALLEL_MAP_NODE" );

    // loop over elements
  db_max_index( NODE, max_map_node, map_version_to, GET );
  if ( max_map_node>=0 ) {
    next_of_loop = get_new_int(1+max_map_node);
    parallel_sys_next_of_loop( next_of_loop, max_map_node, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      inod = next_of_loop[iloop];
      if ( inod>max_map_node )
        break;
      else if ( db_active_index( NODE, inod, map_version_to ) )
        map_node( inod );
    }
    delete[] next_of_loop;
  }

  if ( swit ) pri( "Out routine PARALLEL_MAP_NODE" );
}

void map_element( long int element )

{
  long int max_old_element=0, found=0, length=0, name=0, in=0, 
    iel=0, inol=0, old_nnol=0, tmp_nnol=0, idim=0,
    element_smallest_distance=0, use_smallest_distance=0,
    swit=0, ldum=0, idum[1], old_el[MNOL+1], old_nodes[MNOL], 
    tmp_el[MNOL+1], tmp_nodes[MNOL];
  double distance=0., smallest_distance=DBL_MAX, 
    ddum[1], coord[MDIM], coords[MDIM*MNOL],
    average_coord[MDIM], weight[MNOL], tmp_coord[MDIM],
    work[MDIM];

  swit = set_swit(-1,-1,"map_element");
  if ( swit ) pri( "In routine MAP_ELEMENT" );

  start_of_map_element:

  db( ELEMENT, element, tmp_el, ddum, length, map_version_to, GET );
  tmp_nnol = length - 1; array_move( &tmp_el[1], tmp_nodes, tmp_nnol );
  array_set( average_coord, 0., ndim );
  for ( inol=0; inol<tmp_nnol; inol++ ) {
    in = tmp_nodes[inol];
    db( NODE, in, idum, coord, ldum, map_version_to, GET );
    for ( idim=0; idim<ndim; idim++ ) 
      average_coord[idim] += coord[idim]/tmp_nnol;
  }
  found = 0;
  db_max_index( ELEMENT, max_old_element, map_version_from, GET );
  for ( iel=0; iel<=max_old_element && !found; iel++ ) {
    if ( map_cache_max>=0 ) {
      // B4: cached old mesh (same order, same tests)
      if ( iel>map_cache_max || map_cache_nnol[iel]<0 ) continue;
      old_nnol = map_cache_nnol[iel];
      long int hit = 0;
      if ( use_smallest_distance )
        hit = ( iel==element_smallest_distance );
      else if ( map_cache_may_contain( iel, average_coord ) ) {
        array_move( &map_cache_coords[map_cache_offset[iel]*MDIM], coords,
          old_nnol*ndim );
        hit = point_el( average_coord, coords, weight, map_cache_name[iel],
          old_nnol );
      }
      if ( hit ) {
        found = 1;
        length = 1 + tmp_nnol;
        create_element( iel, element, tmp_el, length,
          map_version_from, map_version_to );
      }
      else {
        distance = array_distance( coord, &map_cache_centroid[iel*MDIM],
          work, ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
      continue;
    }
    if ( db_active_index( ELEMENT, iel, map_version_from ) ) {
      db( ELEMENT, iel, old_el, ddum, length, map_version_from, GET );
      name = old_el[0];
      old_nnol = length - 1; array_move( &old_el[1], old_nodes, old_nnol );
      for ( inol=0; inol<old_nnol; inol++ ) {
        in = old_nodes[inol];
        db( NODE, in, idum, &coords[inol*ndim], ldum, map_version_from, GET );
      }
      if ( (point_el(average_coord,coords,weight,name,old_nnol) && 
            !use_smallest_distance) ||
           (iel==element_smallest_distance && use_smallest_distance) 
         ) {
        found = 1;
        length = 1 + tmp_nnol;
        create_element( iel, element, tmp_el, length,
          map_version_from, map_version_to );
      }
      else {
        array_set( tmp_coord, 0., ndim );
        for ( inol=0; inol<old_nnol; inol++ ) {
          for ( idim=0; idim<ndim; idim++ ) tmp_coord[idim] += 
            coords[inol*ndim+idim]/old_nnol;
        }
        distance = array_distance( coord, tmp_coord, work, ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
    }
  }
  if ( !found && map_always ) {
    use_smallest_distance = 1;
    goto start_of_map_element;
  }

  if ( swit ) pri( "Out routine MAP_ELEMENT" );
}

void map_node( long int inod )

{
  long int max_old_element=0, found=0, length=0, name=0, in=0, 
    iel=0, inol=0, old_nnol=0, idim=0, iuknwn=0, tmp_node_number=0,
    element_smallest_distance=0, use_smallest_distance=0,
    ldum=0, weight_nnol=0, idum[1], old_el[MNOL+1],
    old_nodes[MNOL], weight_nodes[MNOL];
  double total_weight=0., distance=0., smallest_distance=DBL_MAX,
    ddum[1], weight[MNOL], we[MNOL], coord[MDIM], coords[MDIM*MNOL],
    node[MDIM], node_dof[MUKNWN], 
    node_start_refined[MDIM], node_dof_start_refined[MUKNWN],
    tmp_node[MDIM], tmp_node_dof[MUKNWN], 
    tmp_node_start_refined[MDIM], tmp_node_dof_start_refined[MUKNWN],
    tmp_coord[MDIM], work[MDIM];

  start_of_map_node:

  found = 0;
  db( NODE, inod, idum, coord, ndim, map_version_to, GET );
  db_max_index( ELEMENT, max_old_element, map_version_from, GET );
  for ( iel=0; iel<=max_old_element && !found; iel++ ) {
    long int cached_hit = -1;
    if ( map_cache_max>=0 ) {
      // B4: cached old mesh (same order, same tests)
      if ( iel>map_cache_max || map_cache_nnol[iel]<0 ) continue;
      old_nnol = map_cache_nnol[iel];
      if ( use_smallest_distance ) {
        cached_hit = ( iel==element_smallest_distance );
        // the scan also calls point_el here: it fills the weights we
        if ( cached_hit ) {
          array_move( &map_cache_coords[map_cache_offset[iel]*MDIM], coords,
            old_nnol*ndim );
          point_el( coord, coords, we, map_cache_name[iel], old_nnol );
        }
      }
      else if ( map_cache_may_contain( iel, coord ) ) {
        array_move( &map_cache_coords[map_cache_offset[iel]*MDIM], coords,
          old_nnol*ndim );
        cached_hit = point_el( coord, coords, we, map_cache_name[iel],
          old_nnol ) ? 1 : 0;
      }
      else
        cached_hit = 0;
      if ( !cached_hit ) {
        distance = array_distance( coord, &map_cache_centroid[iel*MDIM],
          work, ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
        continue;
      }
      array_move( &map_cache_nodes[map_cache_offset[iel]], old_nodes,
        old_nnol );
    }
    if ( cached_hit==1 || db_active_index( ELEMENT, iel, map_version_from ) ) {
      if ( cached_hit!=1 ) {
      db( ELEMENT, iel, old_el, ddum, length, map_version_from, GET );
      name = old_el[0];
      old_nnol = length - 1; array_move( &old_el[1], old_nodes, old_nnol );
      for ( inol=0; inol<old_nnol; inol++ ) {
        in = old_nodes[inol];
        db( NODE, in, idum, &coords[inol*ndim], ldum, map_version_from, GET );
      }
      }
      if ( cached_hit==1 ||
           (point_el(coord,coords,we,name,old_nnol) && !use_smallest_distance) ||
           (iel==element_smallest_distance && use_smallest_distance) 
         ) {
        found = 1;
          // only use nodes which really contribute something
        total_weight = 0.; weight_nnol = 0;
        array_set( weight, 0., old_nnol );
        for ( inol=0; inol<old_nnol; inol++ ) {
          if (scalar_dabs(we[inol])>EPS_WEIGHT ) {
            weight[weight_nnol] = we[inol];
            weight_nodes[weight_nnol] = old_nodes[inol];
            weight_nnol++;
            total_weight += we[inol];
          }
        }
        if ( total_weight>0. ) {
          for ( inol=0; inol<weight_nnol; inol++ ) weight[inol] /= total_weight;
        }
        array_set( tmp_node, 0., ndim );
        array_set( tmp_node_dof, 0., nuknwn );
        array_set( tmp_node_start_refined, 0., ndim );
        array_set( tmp_node_dof_start_refined, 0., nuknwn );
        for ( inol=0; inol<weight_nnol; inol++ ) {
          in = weight_nodes[inol];
          db( NODE, in, idum, node, ldum, map_version_from, GET );
          db( NODE_START_REFINED, in, idum, node_start_refined, 
            ldum, map_version_from, GET );
          for ( idim=0; idim<ndim; idim++ ) {
            tmp_node[idim] += weight[inol] * node[idim];
            tmp_node_start_refined[idim] += weight[inol] * 
              node_start_refined[idim];
          }
          if ( nuknwn>0 ) {
            db( NODE_DOF, in, idum, node_dof, ldum, map_version_from, GET );
            db( NODE_DOF_START_REFINED, in, idum, node_dof_start_refined, 
              ldum, map_version_from, GET );
            for ( iuknwn=0; iuknwn<nuknwn; iuknwn++ ) {
              tmp_node_dof[iuknwn] += weight[inol] * node_dof[iuknwn];
              tmp_node_dof_start_refined[iuknwn] += weight[inol] * 
                node_dof_start_refined[iuknwn];
            }
          }
        }
        tmp_node_number = inod;
        create_node( weight_nodes, weight_nnol, tmp_node_number, tmp_node,
          tmp_node_dof, tmp_node_start_refined,
          tmp_node_dof_start_refined,
          map_version_from, map_version_to );
      }
      else {
        array_set( tmp_coord, 0., ndim );
        for ( inol=0; inol<old_nnol; inol++ ) {
          for ( idim=0; idim<ndim; idim++ ) tmp_coord[idim] += 
            coords[inol*ndim+idim]/old_nnol;
        }
        distance = array_distance( coord, tmp_coord, work, ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
    }
  }
  if ( !found && map_always ) {
    use_smallest_distance = 1;
    goto start_of_map_node;
  }

}
