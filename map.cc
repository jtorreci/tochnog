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

// ---------------------------------------------------------------------------
// C73 (2026-12-19, GNU extension): convection of the integration-point state
// on a mesh fixed in space (convection_intpnt_apply -yes, default -no).
//
// The Professional 02-08-2026 and the GNU before C73 keep the
// integration-point state (stress, strains, kappa, history ...) at the
// points while the material flows through the mesh. With the record, at the
// start of every time step each point takes the state at the foot of its
// characteristic x* = x_ip - v(x_ip) dtime (semi-Lagrangian step, operator
// splitting: convection, then the material update of the step).
//
// The value at x* is interpolated over the points of the element f that
// contains x*: tensor-linear over the point grid of f inside the hull of
// its points; between that hull and a face of f it is bridged, direction by
// direction, with the hull of the neighbour across the face (and the
// diagonal neighbours at corners). All weights are non-negative and sum to
// 1: the result is a convex combination of the old point values, and with
// v = 0 the state is unchanged. A point that only interpolates inside its own
// element stalls when v dt is below the distance from its upstream face to
// the hull (1D prototype: CFL < 0.42 for 2 Gauss points); the bridge removes
// that (BACKLOG C73, odd/tasks/c73-convect-intpnt-state.md L6-L8).
//
// Elements: bar (1D), quad (2D) and hex (3D) Lagrange elements with tensor
// point rules. Another continuum element stops the calculation. Inflow: a
// point whose foot is outside the mesh keeps its value. Only the
// non-principal dofs of element_intpnt_dof are convected (the principal ones
// are taken from the nodes); the side records (damage effective stress,
// undrained pressure, hardsoil gammap initial) are not convected.

#include <vector>

#define CONV_IP_EPS_INSIDE 1.e-9
#define CONV_IP_EPS_CROSS 1.e-6
#define CONV_IP_EPS_NEWTON 1.e-12
#define CONV_IP_MAX_NEWTON 50

struct ConvIpElem {
  long int ok, from_nodes, name, nnol, npoint, npol[MDIM], ngrid[MDIM],
    ipmap[MPOINT];
  long int nodes[MNOL];
  double coord[MNOL*MDIM], grid[MDIM][MPOINT], bmin[MDIM], bmax[MDIM];
};

// nodes per iso direction of the supported tensor elements, 0 if not
static long int conv_ip_layout( long int name, long int npol[] )

{
  long int n=0, d=0;
  if      ( ndim==1 && name==-BAR2 ) n = 2;
  else if ( ndim==1 && name==-BAR3 ) n = 3;
  else if ( ndim==1 && name==-BAR4 ) n = 4;
  else if ( ndim==2 && name==-QUAD4 ) n = 2;
  else if ( ndim==2 && name==-QUAD9 ) n = 3;
  else if ( ndim==2 && name==-QUAD16 ) n = 4;
  else if ( ndim==2 && name==-QUAD6 ) n = 3;
  else if ( ndim==3 && name==-HEX8 ) n = 2;
  else if ( ndim==3 && name==-HEX27 ) n = 3;
  else if ( ndim==3 && name==-HEX64 ) n = 4;
  if ( n==0 ) return 0;
  for ( d=0; d<MDIM; d++ ) npol[d] = ( d<ndim ) ? n : 1;
  if ( name==-QUAD6 ) npol[1] = 2;
  return 1;
}

// shape functions and iso derivatives, node order xi fastest (pol())
static void conv_ip_shape( const ConvIpElem &e, const double iso[],
  double N[], double dN[] )

{
  long int d=0, k0=0, k1=0, k2=0, inol=0;
  double h[MDIM][MPOINT], p[MDIM][MPOINT];
  for ( d=0; d<MDIM; d++ ) {
    if ( d<ndim ) interpolation_polynomial( iso[d], e.npol[d], h[d], p[d] );
    else { h[d][0] = 1.; p[d][0] = 0.; }
  }
  inol = 0;
  for ( k2=0; k2<e.npol[2]; k2++ ) {
    for ( k1=0; k1<e.npol[1]; k1++ ) {
      for ( k0=0; k0<e.npol[0]; k0++ ) {
        N[inol] = h[0][k0]*h[1][k1]*h[2][k2];
        dN[inol*MDIM+0] = p[0][k0]*h[1][k1]*h[2][k2];
        dN[inol*MDIM+1] = h[0][k0]*p[1][k1]*h[2][k2];
        dN[inol*MDIM+2] = h[0][k0]*h[1][k1]*p[2][k2];
        inol++;
      }
    }
  }
}

static void conv_ip_map( const ConvIpElem &e, const double iso[], double x[] )

{
  long int inol=0, d=0;
  double N[MNOL], dN[MNOL*MDIM];
  conv_ip_shape( e, iso, N, dN );
  for ( d=0; d<ndim; d++ ) {
    x[d] = 0.;
    for ( inol=0; inol<e.nnol; inol++ ) x[d] += N[inol]*e.coord[inol*ndim+d];
  }
}

// iso coordinates of x (also outside the element: extrapolated map)
static long int conv_ip_inverse( const ConvIpElem &e, const double x[],
  double iso[] )

{
  long int iter=0, inol=0, d=0, j=0;
  double N[MNOL], dN[MNOL*MDIM], r[MDIM], J[MDIM][MDIM], dx[MDIM], det=0.,
    size=0.;
  for ( d=0; d<MDIM; d++ ) iso[d] = 0.;
  for ( d=0; d<ndim; d++ )
    size = scalar_dmax( size, e.bmax[d]-e.bmin[d] );
  if ( size<=0. ) return 0;
  for ( iter=0; iter<CONV_IP_MAX_NEWTON; iter++ ) {
    conv_ip_shape( e, iso, N, dN );
    for ( d=0; d<ndim; d++ ) {
      r[d] = x[d];
      for ( j=0; j<ndim; j++ ) J[d][j] = 0.;
      for ( inol=0; inol<e.nnol; inol++ ) {
        r[d] -= N[inol]*e.coord[inol*ndim+d];
        for ( j=0; j<ndim; j++ )
          J[d][j] += dN[inol*MDIM+j]*e.coord[inol*ndim+d];
      }
    }
    if      ( ndim==1 ) {
      if ( J[0][0]==0. ) return 0;
      dx[0] = r[0]/J[0][0];
    }
    else if ( ndim==2 ) {
      det = J[0][0]*J[1][1] - J[0][1]*J[1][0];
      if ( det==0. ) return 0;
      dx[0] = (  J[1][1]*r[0] - J[0][1]*r[1] ) / det;
      dx[1] = ( -J[1][0]*r[0] + J[0][0]*r[1] ) / det;
    }
    else {
      det = J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])
          - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
          + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
      if ( det==0. ) return 0;
      for ( j=0; j<3; j++ ) {
        double A[3][3];
        for ( long int a=0; a<3; a++ )
          for ( long int b=0; b<3; b++ ) A[a][b] = ( b==j ) ? r[a] : J[a][b];
        dx[j] = ( A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
                - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
                + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]) ) / det;
      }
    }
    double step = 0.;
    for ( d=0; d<ndim; d++ ) {
      iso[d] += dx[d];
      if ( iso[d]>10. ) iso[d] = 10.;
      if ( iso[d]<-10. ) iso[d] = -10.;
      step = scalar_dmax( step, scalar_dabs(dx[d]) );
    }
    if ( step<CONV_IP_EPS_NEWTON ) return 1;
  }
  return 0;
}

static long int conv_ip_contains( const ConvIpElem &e, const double x[],
  double iso[] )

{
  long int d=0;
  double tol=0.;
  for ( d=0; d<ndim; d++ ) {
    tol = 1.e-6*( e.bmax[d]-e.bmin[d] ) + 1.e-12;
    if ( x[d]<e.bmin[d]-tol || x[d]>e.bmax[d]+tol ) return 0;
  }
  if ( !conv_ip_inverse( e, x, iso ) ) return 0;
  for ( d=0; d<ndim; d++ )
    if ( scalar_dabs(iso[d])>1.+CONV_IP_EPS_INSIDE ) return 0;
  return 1;
}

// element that contains x: start, its node neighbours (two layers), then all
static long int conv_ip_locate( const std::vector<ConvIpElem> &el,
  const std::vector< std::vector<long int> > &node_elems,
  std::vector<long int> &stamp, long int &istamp, long int start,
  const double x[], long int exclude )

{
  long int layer=0, k=0, inol=0, iel=0;
  double iso[MDIM];
  std::vector<long int> front, next;
  istamp++;
  front.push_back( start );
  stamp[start] = istamp;
  for ( layer=0; layer<3 && !front.empty(); layer++ ) {
    next.clear();
    for ( k=0; k<(long int) front.size(); k++ ) {
      iel = front[k];
      if ( iel!=exclude && conv_ip_contains( el[iel], x, iso ) ) return iel;
      for ( inol=0; inol<el[iel].nnol; inol++ ) {
        const std::vector<long int> &ne = node_elems[el[iel].nodes[inol]];
        for ( long int m=0; m<(long int) ne.size(); m++ ) {
          if ( stamp[ne[m]]!=istamp ) {
            stamp[ne[m]] = istamp;
            next.push_back( ne[m] );
          }
        }
      }
    }
    front.swap( next );
  }
  // the elements of the last front were marked but not tested
  for ( k=0; k<(long int) front.size(); k++ ) {
    iel = front[k];
    if ( iel!=exclude && conv_ip_contains( el[iel], x, iso ) ) return iel;
  }
  for ( iel=0; iel<(long int) el.size(); iel++ ) {
    if ( !el[iel].ok || iel==exclude || stamp[iel]==istamp ) continue;
    if ( conv_ip_contains( el[iel], x, iso ) ) return iel;
  }
  return -1;
}

// tensor-linear weights of the points of e at iso clamped to its point hull
static void conv_ip_hull_weights( const ConvIpElem &e, const double iso[],
  double factor, long int iel, std::vector<long int> &w_el,
  std::vector<long int> &w_ip, std::vector<double> &w )

{
  long int d=0, lo[MDIM], corner=0, g[MDIM];
  double t[MDIM];
  for ( d=0; d<MDIM; d++ ) { lo[d] = 0; t[d] = 0.; }
  for ( d=0; d<ndim; d++ ) {
    long int n = e.ngrid[d];
    if ( n==1 ) continue;
    double c = iso[d];
    if ( c<e.grid[d][0] ) c = e.grid[d][0];
    if ( c>e.grid[d][n-1] ) c = e.grid[d][n-1];
    long int k = 0;
    while ( k<n-2 && c>e.grid[d][k+1] ) k++;
    lo[d] = k;
    t[d] = ( c-e.grid[d][k] ) / ( e.grid[d][k+1]-e.grid[d][k] );
  }
  for ( corner=0; corner<(1<<ndim); corner++ ) {
    double wc = factor;
    for ( d=0; d<ndim; d++ ) {
      long int up = ( corner>>d ) & 1;
      if ( e.ngrid[d]==1 ) {
        if ( up ) { wc = 0.; break; }
        g[d] = 0;
        continue;
      }
      g[d] = lo[d] + up;
      wc *= up ? t[d] : 1.-t[d];
    }
    if ( wc<=0. ) continue;
    long int lin = 0, stride = 1;
    for ( d=0; d<ndim; d++ ) { lin += g[d]*stride; stride *= e.ngrid[d]; }
    w_el.push_back( iel );
    w_ip.push_back( e.ipmap[lin] );
    w.push_back( wc );
  }
}

void convect_intpnt_state( double dtime )

{
  long int swit=-NO, ldum=0, idum[1], max_element=-1, max_node=-1, iel=0,
    inol=0, d=0, ipoint=0, k=0, length=0, el_rec[1+MNOL],
    options_mesh[MDIM], node_mesh[MDIM], dof_principal[MUKNWN];
  double ddum[1];

  db( CONVECTION_INTPNT_APPLY, 0, &swit, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  if ( swit!=-YES ) return;
  if ( dtime<=0. || !materi_velocity || convection_apply_switch()==-NO )
    return;

  for ( d=0; d<MDIM; d++ ) options_mesh[d] = -FIXED_IN_SPACE;
  db( OPTIONS_MESH, 0, options_mesh, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  for ( k=0; k<MUKNWN; k++ ) dof_principal[k] = -1;
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );

  // nodal convective velocity (material velocity minus the remesh velocity,
  // 0 in the dimensions that follow the material and at nodes with
  // node_convection_apply -no), as general() does for the nodal dofs
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  if ( max_node<0 ) return;
  std::vector<double> vnode( (max_node+1)*MDIM, 0. );
  for ( long int inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE_DOF, inod, VERSION_NORMAL ) ) continue;
    double *dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
    double remesh[MDIM] = { 0., 0., 0. };
    if ( db_active_index( NODE_REMESH_VELOCITY, inod, VERSION_NORMAL ) )
      db( NODE_REMESH_VELOCITY, inod, idum, remesh, ldum, VERSION_NORMAL,
        GET );
    long int nca = -YES;
    db( NODE_CONVECTION_APPLY, inod, &nca, ddum, ldum, VERSION_NORMAL,
      GET_IF_EXISTS );
    node_options_mesh( inod, options_mesh, node_mesh );
    for ( d=0; d<ndim; d++ ) {
      if ( nca==-NO || node_mesh[d]==-FOLLOW_MATERIAL ) continue;
      vnode[inod*MDIM+d] = dof[vel_indx+d*nder] - remesh[d];
    }
  }

  // the elements: geometry, point grid, point coordinates and velocities,
  // and a copy of the old point values
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_element<0 ) return;
  std::vector<ConvIpElem> el( max_element+1 );
  std::vector< std::vector<double> > old_ip( max_element+1 ),
    x_ip( max_element+1 ), v_ip( max_element+1 );
  std::vector< std::vector<long int> > node_elems( max_node+1 );
  double *h = get_new_dbl( MPOINT*MNOL );
  double *old_d = get_new_dbl( MPOINT*MDIM*MNOL );
  double *new_d = get_new_dbl( MPOINT*MDIM*MNOL );
  double *new_b = get_new_dbl( MPOINT*MSTRAIN*MNOL*MDIM );
  double *volume = get_new_dbl( MPOINT );
  double save_shape_factor = check_element_shape_factor;
  check_element_shape_factor = 0.;
  for ( iel=0; iel<=max_element; iel++ ) {
    ConvIpElem &e = el[iel];
    e.ok = 0; e.from_nodes = 0;
    if ( !db_active_index( ELEMENT, iel, VERSION_NORMAL ) ||
         !db_active_index( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL ) ||
         !db_active_index( ELEMENT_DOF_INITIALISED, iel, VERSION_NORMAL ) )
      continue;
    long int init = 0, group = 0;
    db( ELEMENT_DOF_INITIALISED, iel, &init, ddum, ldum, VERSION_NORMAL, GET );
    db( ELEMENT_GROUP, iel, &group, ddum, ldum, VERSION_NORMAL,
      GET_IF_EXISTS );
    if ( db_active_index( GROUP_INTERFACE, group, VERSION_NORMAL ) ) continue;
    db( ELEMENT, iel, el_rec, ddum, length, VERSION_NORMAL, GET );
    e.name = el_rec[0];
    e.nnol = length - 1;
    if ( !conv_ip_layout( e.name, e.npol ) ) {
      if ( element_intpnt_supported( e.name, e.nnol ) ) {
        pri( "Error: convection_intpnt_apply supports bar, quad and hex "
          "elements only; element", iel );
        exit(TN_EXIT_STATUS);
      }
      continue;
    }
    for ( inol=0; inol<e.nnol; inol++ ) {
      e.nodes[inol] = el_rec[1+inol];
      db( NODE, e.nodes[inol], idum, &e.coord[inol*ndim], ldum,
        VERSION_NORMAL, GET );
    }
    for ( d=0; d<ndim; d++ ) {
      e.bmin[d] = e.bmax[d] = e.coord[d];
      for ( inol=1; inol<e.nnol; inol++ ) {
        e.bmin[d] = scalar_dmin( e.bmin[d], e.coord[inol*ndim+d] );
        e.bmax[d] = scalar_dmax( e.bmax[d], e.coord[inol*ndim+d] );
      }
    }
    pol( iel, group, e.name, e.nnol, e.coord, e.coord, e.npoint, h, old_d,
      new_d, new_b, volume );
    long int len_ip = db_len( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    if ( e.npoint<1 || e.npoint*nuknwn>len_ip ) continue;

    // node iso coordinates and the iso coordinates of the points (the
    // Lagrange shape functions reproduce the linear iso fields)
    double node_iso[MDIM][MPOINT], ip_iso[MPOINT][MDIM], wdum[MPOINT];
    for ( d=0; d<ndim; d++ ) {
      if ( e.npol[d]==2 ) { node_iso[d][0] = -1.; node_iso[d][1] = 1.; }
      else integration_lobatto( e.npol[d], node_iso[d], wdum );
    }
    for ( ipoint=0; ipoint<e.npoint; ipoint++ ) {
      for ( d=0; d<ndim; d++ ) ip_iso[ipoint][d] = 0.;
      long int k0=0, k1=0, k2=0;
      inol = 0;
      for ( k2=0; k2<e.npol[2]; k2++ )
        for ( k1=0; k1<e.npol[1]; k1++ )
          for ( k0=0; k0<e.npol[0]; k0++ ) {
            long int kk[3] = { k0, k1, k2 };
            for ( d=0; d<ndim; d++ )
              ip_iso[ipoint][d] += h[ipoint*e.nnol+inol]*node_iso[d][kk[d]];
            inol++;
          }
    }
    // the tensor grid of the points
    long int tensor = 1, total = 1;
    for ( d=0; d<ndim; d++ ) {
      e.ngrid[d] = 0;
      for ( ipoint=0; ipoint<e.npoint; ipoint++ ) {
        double c = ip_iso[ipoint][d];
        long int found = 0;
        for ( k=0; k<e.ngrid[d]; k++ )
          if ( scalar_dabs( e.grid[d][k]-c )<1.e-9 ) found = 1;
        if ( !found ) e.grid[d][e.ngrid[d]++] = c;
      }
      for ( long int a=0; a<e.ngrid[d]; a++ )
        for ( long int b=a+1; b<e.ngrid[d]; b++ )
          if ( e.grid[d][b]<e.grid[d][a] ) {
            double tmp = e.grid[d][a];
            e.grid[d][a] = e.grid[d][b]; e.grid[d][b] = tmp;
          }
      total *= e.ngrid[d];
    }
    if ( total!=e.npoint ) tensor = 0;
    for ( k=0; tensor && k<total; k++ ) e.ipmap[k] = -1;
    for ( ipoint=0; tensor && ipoint<e.npoint; ipoint++ ) {
      long int lin = 0, stride = 1;
      for ( d=0; d<ndim; d++ ) {
        long int gk = 0;
        while ( gk<e.ngrid[d] &&
                scalar_dabs( e.grid[d][gk]-ip_iso[ipoint][d] )>=1.e-9 ) gk++;
        lin += gk*stride;
        stride *= e.ngrid[d];
      }
      if ( lin>=total || e.ipmap[lin]>=0 ) tensor = 0;
      else e.ipmap[lin] = ipoint;
    }
    if ( !tensor ) {
      pri( "Error: convection_intpnt_apply needs a tensor point rule; "
        "element", iel );
      exit(TN_EXIT_STATUS);
    }

    double *ip = db_dbl( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    old_ip[iel].assign( ip, ip + e.npoint*nuknwn );
    // a point state not yet initialised is the interpolation of node_dof
    // (the elem.cc start of global_element_dof_from_node_dof -yes); it is
    // built here so that the first step is convected too
    e.from_nodes = ( init!=1 );
    if ( e.from_nodes ) {
      for ( ipoint=0; ipoint<e.npoint; ipoint++ )
        for ( k=0; k<nuknwn; k++ ) {
          double value = 0.;
          for ( inol=0; inol<e.nnol; inol++ ) {
            if ( !db_active_index( NODE_DOF, e.nodes[inol], VERSION_NORMAL ) )
              continue;
            value += h[ipoint*e.nnol+inol] *
              db_dbl( NODE_DOF, e.nodes[inol], VERSION_NORMAL )[k];
          }
          old_ip[iel][ipoint*nuknwn+k] = value;
        }
    }
    x_ip[iel].assign( e.npoint*MDIM, 0. );
    v_ip[iel].assign( e.npoint*MDIM, 0. );
    for ( ipoint=0; ipoint<e.npoint; ipoint++ )
      for ( inol=0; inol<e.nnol; inol++ )
        for ( d=0; d<ndim; d++ ) {
          x_ip[iel][ipoint*MDIM+d] +=
            h[ipoint*e.nnol+inol]*e.coord[inol*ndim+d];
          v_ip[iel][ipoint*MDIM+d] +=
            h[ipoint*e.nnol+inol]*vnode[e.nodes[inol]*MDIM+d];
        }
    for ( inol=0; inol<e.nnol; inol++ )
      node_elems[e.nodes[inol]].push_back( iel );
    e.ok = 1;
  }
  check_element_shape_factor = save_shape_factor;
  delete[] h; delete[] old_d; delete[] new_d; delete[] new_b;
  delete[] volume;

  // the new point values
  std::vector<long int> stamp( max_element+1, 0 ), w_el, w_ip;
  std::vector<double> w;
  long int istamp = 0;
  std::vector< std::vector<double> > new_ip( old_ip );
  for ( iel=0; iel<=max_element; iel++ ) {
    const ConvIpElem &e = el[iel];
    if ( !e.ok ) continue;
    for ( ipoint=0; ipoint<e.npoint; ipoint++ ) {
      double xs[MDIM], iso[MDIM], speed = 0.;
      for ( d=0; d<MDIM; d++ ) xs[d] = 0.;
      for ( d=0; d<ndim; d++ ) {
        xs[d] = x_ip[iel][ipoint*MDIM+d] - v_ip[iel][ipoint*MDIM+d]*dtime;
        speed += scalar_dabs( v_ip[iel][ipoint*MDIM+d] );
      }
      if ( speed==0. ) continue;
      long int f = conv_ip_locate( el, node_elems, stamp, istamp, iel, xs,
        -1 );
      if ( f<0 ) continue; // inflow: the foot is outside the mesh
      const ConvIpElem &ef = el[f];
      conv_ip_inverse( ef, xs, iso );
      w_el.clear(); w_ip.clear(); w.clear();

      // directions in which the foot lies between the point hull and a face
      long int nviol = 0, vdim[MDIM], side[MDIM];
      for ( d=0; d<ndim; d++ ) {
        long int n = ef.ngrid[d];
        if ( iso[d]<ef.grid[d][0]-1.e-12 ) {
          vdim[nviol] = d; side[nviol] = -1; nviol++;
        }
        else if ( iso[d]>ef.grid[d][n-1]+1.e-12 ) {
          vdim[nviol] = d; side[nviol] = 1; nviol++;
        }
      }
      if ( nviol==0 )
        conv_ip_hull_weights( ef, iso, 1., f, w_el, w_ip, w );
      else {
        double t[MDIM], xc[MDIM], work[MDIM];
        long int nb_set[1<<MDIM];
        // the neighbour of every subset of the crossed faces
        for ( long int s=0; s<(1<<nviol); s++ ) {
          double iso_s[MDIM];
          for ( d=0; d<MDIM; d++ ) iso_s[d] = iso[d];
          for ( k=0; k<nviol; k++ )
            if ( ( s>>k ) & 1 )
              iso_s[vdim[k]] = side[k]*( 1.+CONV_IP_EPS_CROSS );
          if ( s==0 ) { nb_set[s] = f; continue; }
          conv_ip_map( ef, iso_s, xc );
          nb_set[s] = conv_ip_locate( el, node_elems, stamp, istamp, f, xc,
            f );
        }
        // the share of the neighbour across each face: distances from the
        // foot to the own hull and to the neighbour hull
        for ( k=0; k<nviol; k++ ) {
          t[k] = 0.;
          long int nb = nb_set[1<<k];
          if ( nb<0 ) continue;
          double iso_c[MDIM], iso_n[MDIM];
          for ( d=0; d<MDIM; d++ ) iso_c[d] = iso[d];
          iso_c[vdim[k]] = ( side[k]<0 ) ? ef.grid[vdim[k]][0] :
            ef.grid[vdim[k]][ef.ngrid[vdim[k]]-1];
          conv_ip_map( ef, iso_c, xc );
          double a = array_distance( xc, xs, work, ndim );
          if ( !conv_ip_inverse( el[nb], xs, iso_n ) ) continue;
          for ( d=0; d<ndim; d++ ) {
            long int n = el[nb].ngrid[d];
            if ( iso_n[d]<el[nb].grid[d][0] ) iso_n[d] = el[nb].grid[d][0];
            if ( iso_n[d]>el[nb].grid[d][n-1] ) iso_n[d] = el[nb].grid[d][n-1];
          }
          conv_ip_map( el[nb], iso_n, xc );
          double b = array_distance( xc, xs, work, ndim );
          if ( a+b>0. ) t[k] = a/( a+b );
        }
        for ( long int s=0; s<(1<<nviol); s++ ) {
          double ws = 1.;
          for ( k=0; k<nviol; k++ ) ws *= ( ( s>>k ) & 1 ) ? t[k] : 1.-t[k];
          if ( ws<=0. ) continue;
          long int es = nb_set[s];
          double iso_e[MDIM];
          if ( es<0 || ( es!=f && !conv_ip_inverse( el[es], xs, iso_e ) ) )
            es = f;
          if ( es==f ) for ( d=0; d<MDIM; d++ ) iso_e[d] = iso[d];
          conv_ip_hull_weights( el[es], iso_e, ws, es, w_el, w_ip, w );
        }
      }

      double *out = &new_ip[iel][ipoint*nuknwn];
      for ( k=0; k<nuknwn; k++ ) {
        if ( dof_principal[k]>=0 ) continue;
        double value = 0.;
        for ( long int m=0; m<(long int) w.size(); m++ )
          value += w[m]*old_ip[w_el[m]][w_ip[m]*nuknwn+k];
        out[k] = value;
      }
    }
  }

  for ( iel=0; iel<=max_element; iel++ ) {
    if ( !el[iel].ok ) continue;
    double *ip = db_dbl( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    for ( k=0; k<el[iel].npoint*nuknwn; k++ ) ip[k] = new_ip[iel][k];
    if ( el[iel].from_nodes ) {
      long int one = 1;
      db( ELEMENT_DOF_INITIALISED, iel, &one, ddum, one, VERSION_NORMAL, PUT );
    }
  }
}
