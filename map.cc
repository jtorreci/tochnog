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

void map_cache_free( void )

{
  auto &st = tn::current_run().solver.map;
  long int &map_cache_max = st.map_cache_max;
  long int *&map_cache_name = st.map_cache_name;
  long int *&map_cache_nnol = st.map_cache_nnol;
  long int *&map_cache_offset = st.map_cache_offset;
  long int *&map_cache_nodes = st.map_cache_nodes;
  double *&map_cache_coords = st.map_cache_coords;
  double *&map_cache_centroid = st.map_cache_centroid;
  double *&map_cache_radius = st.map_cache_radius;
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
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.map;
  long int &map_cache_max = st.map_cache_max;
  long int *&map_cache_name = st.map_cache_name;
  long int *&map_cache_nnol = st.map_cache_nnol;
  long int *&map_cache_offset = st.map_cache_offset;
  long int *&map_cache_nodes = st.map_cache_nodes;
  double *&map_cache_coords = st.map_cache_coords;
  double *&map_cache_centroid = st.map_cache_centroid;
  double *&map_cache_radius = st.map_cache_radius;
  long int iel=0, inol=0, idim=0, length=0, total=0, ldum=0, 
    old_el[MNOL+1];
  double tmp=0., work[MDIM];

  map_cache_free();
  db_max_index( ELEMENT, map_cache_max, ini.map_version_from, GET );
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
    if ( db_active_index( ELEMENT, iel, ini.map_version_from ) ) {
      db_get( ELEMENT, iel, old_el, length, ini.map_version_from );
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
    db_get( ELEMENT, iel, old_el, length, ini.map_version_from );
    for ( inol=0; inol<old_nnol; inol++ ) {
      nodes[inol] = old_el[1+inol];
      db_get( NODE, nodes[inol], &coords[inol*ini.ndim], ldum,
        ini.map_version_from );
    }
    double *centroid = &map_cache_centroid[iel*MDIM];
    array_set( centroid, 0., ini.ndim );
    for ( inol=0; inol<old_nnol; inol++ ) {
      for ( idim=0; idim<ini.ndim; idim++ ) centroid[idim] +=
        coords[inol*ini.ndim+idim]/old_nnol;
    }
    map_cache_radius[iel] = 0.;
    for ( inol=0; inol<old_nnol; inol++ ) {
      tmp = array_distance( centroid, &coords[inol*ini.ndim], work, ini.ndim );
      if ( tmp>map_cache_radius[iel] ) map_cache_radius[iel] = tmp;
    }
  }
}

// can point_el() find the point in the cached old element iel?
static long int map_cache_may_contain( long int iel, double point[] )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.map;
  long int *&map_cache_name = st.map_cache_name;
  double *&map_cache_centroid = st.map_cache_centroid;
  double *&map_cache_radius = st.map_cache_radius;
  double work[MDIM];
  long int name = map_cache_name[iel];
  if ( ini.ndim==3 && ( name==-TRIA3 || name==-TRIA6 ) ) return 1;
  double distance = array_distance( &map_cache_centroid[iel*MDIM], point,
    work, ini.ndim );
  return distance <= MAP_CACHE_FACTOR*map_cache_radius[iel] + 1.e-12;
}

void parallel_map_element( void )

{
  auto &ini = tn::current_run().init;
  long int element=0, max_map_element=0, iloop=0, nloop=0, swit=0,
    ithread=0, *next_of_loop=NULL;

  swit = set_swit(-1,-1,"parallel_map_element");
  if ( swit ) pri( "In routine PARALLEL_MAP_ELEMENT" );

    // loop over elements
  db_max_index( ELEMENT, max_map_element, ini.map_version_to, GET );
  if ( max_map_element>=0 ) {
    next_of_loop = get_new<long int>(1+max_map_element);
    parallel_sys_next_of_loop( next_of_loop, max_map_element, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      element = next_of_loop[iloop];
      if ( element>max_map_element )
        break;
      else if ( db_active_index( ELEMENT, element, ini.map_version_to ) )
        map_element( element );
    }
    delete[] next_of_loop;
  }

  if ( swit ) pri( "Out routine PARALLEL_MAP_ELEMENT" );
}

void parallel_map_node( void )

{
  auto &ini = tn::current_run().init;
  long int inod=0, max_map_node=0, iloop=0, nloop=0, swit=0,
    ithread=0, *next_of_loop=NULL;

  swit = set_swit(-1,-1,"parallel_map_node");
  if ( swit ) pri( "In routine PARALLEL_MAP_NODE" );

    // loop over elements
  db_max_index( NODE, max_map_node, ini.map_version_to, GET );
  if ( max_map_node>=0 ) {
    next_of_loop = get_new<long int>(1+max_map_node);
    parallel_sys_next_of_loop( next_of_loop, max_map_node, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      inod = next_of_loop[iloop];
      if ( inod>max_map_node )
        break;
      else if ( db_active_index( NODE, inod, ini.map_version_to ) )
        map_node( inod );
    }
    delete[] next_of_loop;
  }

  if ( swit ) pri( "Out routine PARALLEL_MAP_NODE" );
}

void map_element( long int element )

{
  auto &ini = tn::current_run().init;
  long int max_old_element=0, found=0, length=0, name=0, in=0, 
    iel=0, inol=0, old_nnol=0, tmp_nnol=0, idim=0,
    element_smallest_distance=0, use_smallest_distance=0,
    swit=0, ldum=0, old_el[MNOL+1], old_nodes[MNOL], 
    tmp_el[MNOL+1], tmp_nodes[MNOL];
  double distance=0., smallest_distance=DBL_MAX, 
    coord[MDIM], coords[MDIM*MNOL],
    average_coord[MDIM], weight[MNOL], tmp_coord[MDIM],
    work[MDIM];

  auto &st = tn::current_run().solver.map;
  long int &map_cache_max = st.map_cache_max;
  long int *&map_cache_name = st.map_cache_name;
  long int *&map_cache_nnol = st.map_cache_nnol;
  long int *&map_cache_offset = st.map_cache_offset;
  double *&map_cache_coords = st.map_cache_coords;
  double *&map_cache_centroid = st.map_cache_centroid;

  swit = set_swit(-1,-1,"map_element");
  if ( swit ) pri( "In routine MAP_ELEMENT" );

  start_of_map_element:

  db_get( ELEMENT, element, tmp_el, length, ini.map_version_to );
  tmp_nnol = length - 1; array_move( &tmp_el[1], tmp_nodes, tmp_nnol );
  array_set( average_coord, 0., ini.ndim );
  for ( inol=0; inol<tmp_nnol; inol++ ) {
    in = tmp_nodes[inol];
    db_get( NODE, in, coord, ldum, ini.map_version_to );
    for ( idim=0; idim<ini.ndim; idim++ ) 
      average_coord[idim] += coord[idim]/tmp_nnol;
  }
  found = 0;
  db_max_index( ELEMENT, max_old_element, ini.map_version_from, GET );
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
          old_nnol*ini.ndim );
        hit = point_el( average_coord, coords, weight, map_cache_name[iel],
          old_nnol );
      }
      if ( hit ) {
        found = 1;
        length = 1 + tmp_nnol;
        create_element( iel, element, tmp_el, length,
          ini.map_version_from, ini.map_version_to );
      }
      else {
        distance = array_distance( coord, &map_cache_centroid[iel*MDIM],
          work, ini.ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
      continue;
    }
    if ( db_active_index( ELEMENT, iel, ini.map_version_from ) ) {
      db_get( ELEMENT, iel, old_el, length, ini.map_version_from );
      name = old_el[0];
      old_nnol = length - 1; array_move( &old_el[1], old_nodes, old_nnol );
      for ( inol=0; inol<old_nnol; inol++ ) {
        in = old_nodes[inol];
        db_get( NODE, in, &coords[inol*ini.ndim], ldum, ini.map_version_from );
      }
      if ( (point_el(average_coord,coords,weight,name,old_nnol) && 
            !use_smallest_distance) ||
           (iel==element_smallest_distance && use_smallest_distance) 
         ) {
        found = 1;
        length = 1 + tmp_nnol;
        create_element( iel, element, tmp_el, length,
          ini.map_version_from, ini.map_version_to );
      }
      else {
        array_set( tmp_coord, 0., ini.ndim );
        for ( inol=0; inol<old_nnol; inol++ ) {
          for ( idim=0; idim<ini.ndim; idim++ ) tmp_coord[idim] += 
            coords[inol*ini.ndim+idim]/old_nnol;
        }
        distance = array_distance( coord, tmp_coord, work, ini.ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
    }
  }
  if ( !found && ini.map_always ) {
    use_smallest_distance = 1;
    goto start_of_map_element;
  }

  if ( swit ) pri( "Out routine MAP_ELEMENT" );
}

void map_node( long int inod )

{
  auto &ini = tn::current_run().init;
  long int max_old_element=0, found=0, length=0, name=0, in=0, 
    iel=0, inol=0, old_nnol=0, idim=0, iuknwn=0, tmp_node_number=0,
    element_smallest_distance=0, use_smallest_distance=0,
    ldum=0, weight_nnol=0, old_el[MNOL+1],
    old_nodes[MNOL], weight_nodes[MNOL];
  double total_weight=0., distance=0., smallest_distance=DBL_MAX,
    weight[MNOL], we[MNOL], coord[MDIM], coords[MDIM*MNOL],
    node[MDIM], node_dof[MUKNWN], 
    node_start_refined[MDIM], node_dof_start_refined[MUKNWN],
    tmp_node[MDIM], tmp_node_dof[MUKNWN], 
    tmp_node_start_refined[MDIM], tmp_node_dof_start_refined[MUKNWN],
    tmp_coord[MDIM], work[MDIM];

  auto &st = tn::current_run().solver.map;
  long int &map_cache_max = st.map_cache_max;
  long int *&map_cache_name = st.map_cache_name;
  long int *&map_cache_nnol = st.map_cache_nnol;
  long int *&map_cache_offset = st.map_cache_offset;
  long int *&map_cache_nodes = st.map_cache_nodes;
  double *&map_cache_coords = st.map_cache_coords;
  double *&map_cache_centroid = st.map_cache_centroid;

  start_of_map_node:

  found = 0;
  db_get( NODE, inod, coord, ini.ndim, ini.map_version_to );
  db_max_index( ELEMENT, max_old_element, ini.map_version_from, GET );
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
            old_nnol*ini.ndim );
          point_el( coord, coords, we, map_cache_name[iel], old_nnol );
        }
      }
      else if ( map_cache_may_contain( iel, coord ) ) {
        array_move( &map_cache_coords[map_cache_offset[iel]*MDIM], coords,
          old_nnol*ini.ndim );
        cached_hit = point_el( coord, coords, we, map_cache_name[iel],
          old_nnol ) ? 1 : 0;
      }
      else
        cached_hit = 0;
      if ( !cached_hit ) {
        distance = array_distance( coord, &map_cache_centroid[iel*MDIM],
          work, ini.ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
        continue;
      }
      array_move( &map_cache_nodes[map_cache_offset[iel]], old_nodes,
        old_nnol );
    }
    if ( cached_hit==1 || db_active_index( ELEMENT, iel, ini.map_version_from ) ) {
      if ( cached_hit!=1 ) {
      db_get( ELEMENT, iel, old_el, length, ini.map_version_from );
      name = old_el[0];
      old_nnol = length - 1; array_move( &old_el[1], old_nodes, old_nnol );
      for ( inol=0; inol<old_nnol; inol++ ) {
        in = old_nodes[inol];
        db_get( NODE, in, &coords[inol*ini.ndim], ldum, ini.map_version_from );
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
        array_set( tmp_node, 0., ini.ndim );
        array_set( tmp_node_dof, 0., ini.nuknwn );
        array_set( tmp_node_start_refined, 0., ini.ndim );
        array_set( tmp_node_dof_start_refined, 0., ini.nuknwn );
        for ( inol=0; inol<weight_nnol; inol++ ) {
          in = weight_nodes[inol];
          db_get( NODE, in, node, ldum, ini.map_version_from );
          db_get( NODE_START_REFINED, in, node_start_refined, 
            ldum, ini.map_version_from );
          for ( idim=0; idim<ini.ndim; idim++ ) {
            tmp_node[idim] += weight[inol] * node[idim];
            tmp_node_start_refined[idim] += weight[inol] * 
              node_start_refined[idim];
          }
          if ( ini.nuknwn>0 ) {
            db_get( NODE_DOF, in, node_dof, ldum, ini.map_version_from );
            db_get( NODE_DOF_START_REFINED, in, node_dof_start_refined, 
              ldum, ini.map_version_from );
            for ( iuknwn=0; iuknwn<ini.nuknwn; iuknwn++ ) {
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
          ini.map_version_from, ini.map_version_to );
      }
      else {
        array_set( tmp_coord, 0., ini.ndim );
        for ( inol=0; inol<old_nnol; inol++ ) {
          for ( idim=0; idim<ini.ndim; idim++ ) tmp_coord[idim] += 
            coords[inol*ini.ndim+idim]/old_nnol;
        }
        distance = array_distance( coord, tmp_coord, work, ini.ndim );
        if ( distance<smallest_distance ) {
          smallest_distance = distance;
          element_smallest_distance = iel;
        }
      }
    }
  }
  if ( !found && ini.map_always ) {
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
#include <algorithm>

#define CONV_IP_EPS_INSIDE 1.e-9
#define CONV_IP_EPS_CROSS 1.e-6
#define CONV_IP_EPS_POINT_EL 1.e-3 // point_el() tolerance (general path)
#define CONV_IP_EPS_NEWTON 1.e-12
#define CONV_IP_PATCH ( ini.ndim==3 ? 16 : 12 ) // general path: local candidates
#define CONV_IP_AXIS 0.1 // general path: off-axis limit of a bridge
#define CONV_IP_MARCH 16 // march steps per element size (general path)
#define CONV_IP_MAX_NEWTON 50

struct ConvIpElem {
  long int ok, from_nodes, tensor, rule, name, nnol, npoint, npol[MDIM],
    ngrid[MDIM], ipmap[MPOINT];
  long int nodes[MNOL];
  double coord[MNOL*MDIM], grid[MDIM][MPOINT], bmin[MDIM], bmax[MDIM],
    xip[MPOINT*MDIM], centroid[MDIM];
};

// General path (triangles, tetrahedra, prisms, and every element of a mesh
// that holds one of them): a Delaunay triangulation of the points of each
// point rule, in the pol() iso coordinates (affine to the reference cell),
// built once per rule by testing every (ndim+1)-subset for an empty
// circumsphere. Cospherical points (a 2 x 2 Gauss square) give overlapping
// simplices; any simplex that contains a point gives a valid linear
// interpolation.
using ConvIpRule = tn::SolverState::MapState::ConvIpRule;

// n x n system, n <= 3, Gauss elimination with partial pivoting
static long int conv_ip_solve( long int n, double A[MDIM][MDIM], double b[],
  double x[] )

{
  long int i=0, j=0, k=0, p=0;
  double M[MDIM][MDIM+1], scale=0.;
  for ( i=0; i<n; i++ ) {
    for ( j=0; j<n; j++ ) {
      M[i][j] = A[i][j];
      scale = scalar_dmax( scale, scalar_dabs(A[i][j]) );
    }
    M[i][n] = b[i];
  }
  if ( scale==0. ) return 0;
  for ( k=0; k<n; k++ ) {
    p = k;
    for ( i=k+1; i<n; i++ )
      if ( scalar_dabs(M[i][k])>scalar_dabs(M[p][k]) ) p = i;
    if ( scalar_dabs(M[p][k])<1.e-12*scale ) return 0;
    if ( p!=k )
      for ( j=0; j<=n; j++ ) {
        double t = M[k][j]; M[k][j] = M[p][j]; M[p][j] = t;
      }
    for ( i=k+1; i<n; i++ ) {
      double f = M[i][k]/M[k][k];
      for ( j=k; j<=n; j++ ) M[i][j] -= f*M[k][j];
    }
  }
  for ( i=n-1; i>=0; i-- ) {
    x[i] = M[i][n];
    for ( j=i+1; j<n; j++ ) x[i] -= M[i][j]*x[j];
    x[i] /= M[i][i];
  }
  return 1;
}

static long int conv_ip_rule_index( long int name, long int npoint,
  const double iso[] )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.map;
  std::vector<ConvIpRule> &conv_ip_rules = st.conv_ip_rules;
  long int r=0, k=0, d=0, i=0, nv=ini.ndim+1, c[MDIM+1];
  for ( r=0; r<(long int) conv_ip_rules.size(); r++ ) {
    const ConvIpRule &R = conv_ip_rules[r];
    if ( R.name!=name || R.npoint!=npoint ) continue;
    long int same = 1;
    for ( k=0; same && k<npoint*ini.ndim; k++ )
      if ( scalar_dabs( R.iso[k]-iso[k] )>1.e-12 ) same = 0;
    if ( same ) return r;
  }
  ConvIpRule R;
  R.name = name; R.npoint = npoint;
  for ( k=0; k<npoint*ini.ndim; k++ ) R.iso[k] = iso[k];
  if ( npoint>=nv ) {
    for ( k=0; k<nv; k++ ) c[k] = k;
    while ( 1 ) {
      // circumsphere: 2 (p_i - p_0) . x = |p_i|^2 - |p_0|^2
      double A[MDIM][MDIM], b[MDIM], x[MDIM], r2=0.;
      const double *p0 = &iso[c[0]*ini.ndim];
      for ( i=1; i<nv; i++ ) {
        const double *pi = &iso[c[i]*ini.ndim];
        b[i-1] = 0.;
        for ( d=0; d<ini.ndim; d++ ) {
          A[i-1][d] = 2.*( pi[d]-p0[d] );
          b[i-1] += pi[d]*pi[d] - p0[d]*p0[d];
        }
      }
      if ( conv_ip_solve( ini.ndim, A, b, x ) ) {
        for ( d=0; d<ini.ndim; d++ ) r2 += ( x[d]-p0[d] )*( x[d]-p0[d] );
        long int empty = 1;
        for ( long int q=0; empty && q<npoint; q++ ) {
          long int member = 0;
          for ( i=0; i<nv; i++ ) if ( c[i]==q ) member = 1;
          if ( member ) continue;
          double dq = 0.;
          for ( d=0; d<ini.ndim; d++ )
            dq += ( iso[q*ini.ndim+d]-x[d] )*( iso[q*ini.ndim+d]-x[d] );
          if ( dq<r2*( 1.-1.e-9 ) ) empty = 0;
        }
        if ( empty ) for ( i=0; i<nv; i++ ) R.simp.push_back( c[i] );
      }
      // next combination
      k = nv-1;
      while ( k>=0 && c[k]==npoint-nv+k ) k--;
      if ( k<0 ) break;
      c[k]++;
      for ( i=k+1; i<nv; i++ ) c[i] = c[i-1]+1;
    }
  }
  conv_ip_rules.push_back( R );
  return (long int) conv_ip_rules.size() - 1;
}

// barycentric coordinates of x on the simplex of the points idx[0..k] of e
// (least squares when k < ndim)
static long int conv_ip_bary( const ConvIpElem &e, const long int idx[],
  long int k, const double x[], double lam[] )

{
  auto &ini = tn::current_run().init;
  long int i=0, j=0, d=0;
  double G[MDIM][MDIM], r[MDIM], mu[MDIM];
  const double *v0 = &e.xip[idx[0]*MDIM];
  if ( k==0 ) { lam[0] = 1.; return 1; }
  for ( i=0; i<k; i++ ) {
    const double *vi = &e.xip[idx[i+1]*MDIM];
    r[i] = 0.;
    for ( d=0; d<ini.ndim; d++ ) r[i] += ( vi[d]-v0[d] )*( x[d]-v0[d] );
    for ( j=0; j<k; j++ ) {
      const double *vj = &e.xip[idx[j+1]*MDIM];
      G[i][j] = 0.;
      for ( d=0; d<ini.ndim; d++ ) G[i][j] += ( vi[d]-v0[d] )*( vj[d]-v0[d] );
    }
  }
  if ( !conv_ip_solve( k, G, r, mu ) ) return 0;
  lam[0] = 1.;
  for ( i=0; i<k; i++ ) { lam[i+1] = mu[i]; lam[0] -= mu[i]; }
  return 1;
}

// non-negative weights of the points of e at x: linear inside the point
// hull (distance 0); outside it the weights of the nearest point of the hull
// (the orthogonal projection on the nearest face, edge or vertex of its
// simplices), and the distance from x to that point
static double conv_ip_hull_eval( const ConvIpElem &e, const double x[],
  long int idx_out[], double lam_out[], long int &n_out, double P[] )

{
  auto &ini = tn::current_run().init;
  auto &conv_ip_rules = tn::current_run().solver.map.conv_ip_rules;
  const ConvIpRule &R = conv_ip_rules[e.rule];
  long int nsimp = (long int) R.simp.size()/(ini.ndim+1), s=0, i=0, d=0, k=0,
    nv=0, vert[MDIM+1], idx[MDIM+1];
  double best = -1., lam[MDIM+1], work[MDIM], Q[MDIM];
  n_out = 0;
  for ( s=0; s<( nsimp>0 ? nsimp : 1 ); s++ ) {
    if ( nsimp>0 ) {
      nv = ini.ndim+1;
      for ( i=0; i<nv; i++ ) vert[i] = R.simp[s*(ini.ndim+1)+i];
    }
    else {
      // fewer points than a simplex (1 point, the 2-point prism rule):
      // their own lower-dimensional simplex
      nv = ( e.npoint<ini.ndim+1 ? e.npoint : ini.ndim+1 );
      for ( i=0; i<nv; i++ ) vert[i] = i;
    }
    // every face of the simplex (vertex subsets), the full one first
    for ( long int mask=(1<<nv)-1; mask>=1; mask-- ) {
      k = 0;
      for ( i=0; i<nv; i++ ) if ( mask & (1<<i) ) idx[k++] = vert[i];
      if ( !conv_ip_bary( e, idx, k-1, x, lam ) ) continue;
      long int inside = 1;
      for ( i=0; i<k; i++ ) if ( lam[i]<-1.e-12 ) inside = 0;
      if ( !inside ) continue;
      for ( d=0; d<ini.ndim; d++ ) Q[d] = 0.;
      for ( i=0; i<k; i++ ) {
        if ( lam[i]<0. ) lam[i] = 0.;
        for ( d=0; d<ini.ndim; d++ ) Q[d] += lam[i]*e.xip[idx[i]*MDIM+d];
      }
      double dist = array_distance( Q, (double *) x, work, ini.ndim );
      if ( k==ini.ndim+1 ) dist = 0.;
      if ( best<0. || dist<best ) {
        best = dist;
        n_out = k;
        for ( i=0; i<k; i++ ) { idx_out[i] = idx[i]; lam_out[i] = lam[i]; }
        for ( d=0; d<ini.ndim; d++ ) P[d] = Q[d];
      }
      if ( k==ini.ndim+1 ) break; // inside this simplex
    }
    if ( best==0. ) break;
  }
  return best;
}

// nodes per iso direction of the supported tensor elements, 0 if not
static long int conv_ip_layout( long int name, long int npol[] )

{
  auto &ini = tn::current_run().init;
  long int n=0, d=0;
  if      ( ini.ndim==1 && name==-BAR2 ) n = 2;
  else if ( ini.ndim==1 && name==-BAR3 ) n = 3;
  else if ( ini.ndim==1 && name==-BAR4 ) n = 4;
  else if ( ini.ndim==2 && name==-QUAD4 ) n = 2;
  else if ( ini.ndim==2 && name==-QUAD9 ) n = 3;
  else if ( ini.ndim==2 && name==-QUAD16 ) n = 4;
  else if ( ini.ndim==2 && name==-QUAD6 ) n = 3;
  else if ( ini.ndim==3 && name==-HEX8 ) n = 2;
  else if ( ini.ndim==3 && name==-HEX27 ) n = 3;
  else if ( ini.ndim==3 && name==-HEX64 ) n = 4;
  if ( n==0 ) return 0;
  for ( d=0; d<MDIM; d++ ) npol[d] = ( d<ini.ndim ) ? n : 1;
  if ( name==-QUAD6 ) npol[1] = 2;
  return 1;
}

// shape functions and iso derivatives, node order xi fastest (pol())
static void conv_ip_shape( const ConvIpElem &e, const double iso[],
  double N[], double dN[] )

{
  auto &ini = tn::current_run().init;
  long int d=0, k0=0, k1=0, k2=0, inol=0;
  double h[MDIM][MPOINT], p[MDIM][MPOINT];
  for ( d=0; d<MDIM; d++ ) {
    if ( d<ini.ndim ) interpolation_polynomial( iso[d], e.npol[d], h[d], p[d] );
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
  auto &ini = tn::current_run().init;
  long int inol=0, d=0;
  double N[MNOL], dN[MNOL*MDIM];
  conv_ip_shape( e, iso, N, dN );
  for ( d=0; d<ini.ndim; d++ ) {
    x[d] = 0.;
    for ( inol=0; inol<e.nnol; inol++ ) x[d] += N[inol]*e.coord[inol*ini.ndim+d];
  }
}

// iso coordinates of x (also outside the element: extrapolated map)
static long int conv_ip_inverse( const ConvIpElem &e, const double x[],
  double iso[] )

{
  auto &ini = tn::current_run().init;
  long int iter=0, inol=0, d=0, j=0;
  double N[MNOL], dN[MNOL*MDIM], r[MDIM], J[MDIM][MDIM], dx[MDIM], det=0.,
    size=0.;
  for ( d=0; d<MDIM; d++ ) iso[d] = 0.;
  for ( d=0; d<ini.ndim; d++ )
    size = scalar_dmax( size, e.bmax[d]-e.bmin[d] );
  if ( size<=0. ) return 0;
  for ( iter=0; iter<CONV_IP_MAX_NEWTON; iter++ ) {
    conv_ip_shape( e, iso, N, dN );
    for ( d=0; d<ini.ndim; d++ ) {
      r[d] = x[d];
      for ( j=0; j<ini.ndim; j++ ) J[d][j] = 0.;
      for ( inol=0; inol<e.nnol; inol++ ) {
        r[d] -= N[inol]*e.coord[inol*ini.ndim+d];
        for ( j=0; j<ini.ndim; j++ )
          J[d][j] += dN[inol*MDIM+j]*e.coord[inol*ini.ndim+d];
      }
    }
    if      ( ini.ndim==1 ) {
      if ( J[0][0]==0. ) return 0;
      dx[0] = r[0]/J[0][0];
    }
    else if ( ini.ndim==2 ) {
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
    for ( d=0; d<ini.ndim; d++ ) {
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
  auto &ini = tn::current_run().init;
  long int d=0;
  double tol=0.;
  for ( d=0; d<ini.ndim; d++ ) {
    tol = 1.e-6*( e.bmax[d]-e.bmin[d] ) + 1.e-12;
    if ( x[d]<e.bmin[d]-tol || x[d]>e.bmax[d]+tol ) return 0;
  }
  if ( !e.tensor ) {
    double pt[MDIM], co[MNOL*MDIM], wn[MNOL];
    for ( d=0; d<ini.ndim; d++ ) pt[d] = x[d];
    for ( long int k=0; k<e.nnol*ini.ndim; k++ ) co[k] = e.coord[k];
    // point_el() also bounds the distance of its (finite-difference, for
    // prisms) Newton by eps_iso times the element size: its default 1e-3
    return point_el( pt, co, wn, e.name, e.nnol, CONV_IP_EPS_POINT_EL );
  }
  if ( !conv_ip_inverse( e, x, iso ) ) return 0;
  for ( d=0; d<ini.ndim; d++ )
    if ( scalar_dabs(iso[d])>1.+CONV_IP_EPS_INSIDE ) return 0;
  return 1;
}

// General path, gap of the point hull: the points of f and of its node
// neighbours are the candidates; among the simplices of the CONV_IP_PATCH
// candidates nearest to x that contain x, take one whose circumsphere holds
// no other of these candidates (a local Delaunay simplex), else the one with
// the smallest circumradius. Linear, non-negative weights; 0 when no simplex
// contains x (mesh boundary).
static long int conv_ip_patch_weights( const std::vector<ConvIpElem> &el,
  const std::vector< std::vector<long int> > &node_elems,
  std::vector<long int> &stamp, long int &istamp, long int f,
  const double x[], std::vector<long int> &w_el, std::vector<long int> &w_ip,
  std::vector<double> &w )

{
  auto &ini = tn::current_run().init;
  long int i=0, d=0, inol=0, nv=ini.ndim+1, nc=0, c[MDIM+1];
  std::vector<long int> ce, cp;
  std::vector<double> cd;
  const ConvIpElem &ef = el[f];
  istamp++;
  for ( inol=-1; inol<ef.nnol; inol++ ) {
    long int nlist = ( inol<0 ) ? 1 : (long int) node_elems[ef.nodes[inol]].size();
    for ( long int m=0; m<nlist; m++ ) {
      long int e = ( inol<0 ) ? f : node_elems[ef.nodes[inol]][m];
      if ( stamp[e]==istamp ) continue;
      stamp[e] = istamp;
      for ( long int ip=0; ip<el[e].npoint; ip++ ) {
        double dist = 0.;
        for ( d=0; d<ini.ndim; d++ ) {
          double t = el[e].xip[ip*MDIM+d]-x[d];
          dist += t*t;
        }
        ce.push_back( e ); cp.push_back( ip ); cd.push_back( dist );
      }
    }
  }
  // the CONV_IP_PATCH nearest candidates
  std::vector<long int> order( ce.size() );
  for ( i=0; i<(long int) order.size(); i++ ) order[i] = i;
  nc = (long int) order.size();
  if ( nc>CONV_IP_PATCH ) {
    std::partial_sort( order.begin(), order.begin()+CONV_IP_PATCH,
      order.end(), [&cd]( long int a, long int b ){ return cd[a]<cd[b]; } );
    nc = CONV_IP_PATCH;
  }
  if ( nc<nv ) return 0;
  double size = 0.;
  for ( d=0; d<ini.ndim; d++ ) size = scalar_dmax( size, ef.bmax[d]-ef.bmin[d] );
  double vtol = 1.e-10*pow( size, (double) ini.ndim );
  long int best_empty = 0, found = 0, best_c[MDIM+1];
  double best_r2 = 0., best_lam[MDIM+1];
  for ( i=0; i<nv; i++ ) c[i] = i;
  while ( 1 ) {
    const double *p[MDIM+1];
    for ( i=0; i<nv; i++ ) {
      long int k = order[c[i]];
      p[i] = &el[ce[k]].xip[cp[k]*MDIM];
    }
    // barycentric coordinates of x
    double A[MDIM][MDIM], b[MDIM], mu[MDIM], lam[MDIM+1];
    for ( d=0; d<ini.ndim; d++ ) {
      for ( i=0; i<ini.ndim; i++ ) A[d][i] = p[i+1][d]-p[0][d];
      b[d] = x[d]-p[0][d];
    }
    double vol = 0.;
    if ( ini.ndim==1 ) vol = scalar_dabs( A[0][0] );
    else if ( ini.ndim==2 ) vol = scalar_dabs( A[0][0]*A[1][1]-A[0][1]*A[1][0] );
    else vol = scalar_dabs(
      A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1]) -
      A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0]) +
      A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]) );
    if ( vol>vtol && conv_ip_solve( ini.ndim, A, b, mu ) ) {
      long int inside = 1;
      lam[0] = 1.;
      for ( i=0; i<ini.ndim; i++ ) { lam[i+1] = mu[i]; lam[0] -= mu[i]; }
      for ( i=0; i<nv; i++ ) if ( lam[i]<-1.e-12 ) inside = 0;
      if ( inside ) {
        // circumsphere
        double M[MDIM][MDIM], r[MDIM], cc[MDIM], r2 = 0.;
        for ( i=0; i<ini.ndim; i++ ) {
          r[i] = 0.;
          for ( d=0; d<ini.ndim; d++ ) {
            M[i][d] = 2.*( p[i+1][d]-p[0][d] );
            r[i] += p[i+1][d]*p[i+1][d] - p[0][d]*p[0][d];
          }
        }
        if ( conv_ip_solve( ini.ndim, M, r, cc ) ) {
          for ( d=0; d<ini.ndim; d++ ) r2 += ( cc[d]-p[0][d] )*( cc[d]-p[0][d] );
          long int empty = 1;
          for ( long int q=0; empty && q<nc; q++ ) {
            long int member = 0;
            for ( i=0; i<nv; i++ ) if ( c[i]==q ) member = 1;
            if ( member ) continue;
            const double *pq = &el[ce[order[q]]].xip[cp[order[q]]*MDIM];
            double dq = 0.;
            for ( d=0; d<ini.ndim; d++ ) dq += ( pq[d]-cc[d] )*( pq[d]-cc[d] );
            if ( dq<r2*( 1.-1.e-9 ) ) empty = 0;
          }
          if ( !found || ( empty && !best_empty ) ||
               ( empty==best_empty && r2<best_r2 ) ) {
            found = 1; best_empty = empty; best_r2 = r2;
            for ( i=0; i<nv; i++ ) {
              best_c[i] = order[c[i]];
              best_lam[i] = scalar_dmax( lam[i], 0. );
            }
          }
        }
      }
    }
    // next combination
    long int k = nv-1;
    while ( k>=0 && c[k]==nc-nv+k ) k--;
    if ( k<0 ) break;
    c[k]++;
    for ( i=k+1; i<nv; i++ ) c[i] = c[i-1]+1;
  }
  if ( !found ) return 0;
  double sum = 0.;
  for ( i=0; i<nv; i++ ) sum += best_lam[i];
  for ( i=0; i<nv; i++ ) {
    w_el.push_back( ce[best_c[i]] ); w_ip.push_back( cp[best_c[i]] );
    w.push_back( best_lam[i]/sum );
  }
  return 1;
}

// General path: the weights at the foot x in element f. Inside the point
// hull of f: the linear weights of its triangulation. Outside it (the gap
// between the hull and the element boundary): successive face bridges, at
// most ndim. The represented point X starts at the nearest hull point of f
// (distance a from x); each bridge marches from x along x - X until a node
// neighbour of f not yet used contains the march point, takes the nearest
// hull point of that neighbour (distance b) and blends the current weights
// with b/(a+b) and the neighbour weights with a/(a+b), moving X to the
// matching point between them (b measured along x - X when the neighbour
// point lies ahead, so a neighbour point off the bridge axis does not
// slow the transport). In 1D, and in each direction of a tensor
// mesh, one bridge equals the face bridge of the tensor path. Without a
// neighbour (mesh boundary) the bridge is skipped (the clamped hull).
static void conv_ip_general_weights( const std::vector<ConvIpElem> &el,
  const std::vector< std::vector<long int> > &node_elems,
  std::vector<long int> &stamp, long int &istamp, long int f,
  const double x[], std::vector<long int> &w_el, std::vector<long int> &w_ip,
  std::vector<double> &w )

{
  auto &ini = tn::current_run().init;
  long int idx[MPOINT], n=0, i=0, d=0, inol=0, k=0, stage=0, nused=1,
    used[MDIM+1];
  double lam[MPOINT], X[MDIM], Pn[MDIM], size=0., u[MDIM], y[MDIM], iso[MDIM],
    work[MDIM];
  const ConvIpElem &ef = el[f];
  for ( d=0; d<ini.ndim; d++ ) size = scalar_dmax( size, ef.bmax[d]-ef.bmin[d] );
  double tiny = 1.e-9*size + 1.e-300;
  long int start = (long int) w.size();
  double a = conv_ip_hull_eval( ef, x, idx, lam, n, X );
  if ( a>tiny && conv_ip_patch_weights( el, node_elems, stamp, istamp, f, x,
         w_el, w_ip, w ) ) return;
  for ( i=0; i<n; i++ ) {
    w_el.push_back( f ); w_ip.push_back( idx[i] ); w.push_back( lam[i] );
  }
  used[0] = f;
  for ( stage=0; stage<ini.ndim && a>tiny; stage++ ) {
    long int nb = -1;
    for ( d=0; d<ini.ndim; d++ ) u[d] = ( x[d]-X[d] )/a;
    for ( k=1; nb<0 && k<=CONV_IP_MARCH; k++ ) {
      for ( d=0; d<ini.ndim; d++ ) y[d] = x[d] + u[d]*size*k/CONV_IP_MARCH;
      if ( conv_ip_contains( ef, y, iso ) ) continue;
      istamp++;
      for ( i=0; i<nused; i++ ) stamp[used[i]] = istamp;
      long int found_any = 0;
      for ( inol=0; nb<0 && inol<ef.nnol; inol++ ) {
        const std::vector<long int> &ne = node_elems[ef.nodes[inol]];
        for ( long int m=0; nb<0 && m<(long int) ne.size(); m++ ) {
          long int e = ne[m];
          if ( stamp[e]==istamp ) {
            // a used neighbour holds the march point: keep marching
            if ( e!=f && conv_ip_contains( el[e], y, iso ) ) found_any = 1;
            continue;
          }
          stamp[e] = istamp;
          if ( conv_ip_contains( el[e], y, iso ) ) nb = e;
        }
      }
      if ( nb<0 && !found_any ) break; // left the mesh: boundary
    }
    if ( nb<0 ) break;
    long int idx_n[MPOINT], nn=0;
    double lam_n[MPOINT];
    double b = conv_ip_hull_eval( el[nb], x, idx_n, lam_n, nn, Pn );
    if ( b<0. ) break;
    // the distance along the bridge (the off-axis part of the neighbour
    // point is left to the next bridge)
    double bu = 0.;
    for ( d=0; d<ini.ndim; d++ ) bu += ( Pn[d]-x[d] )*u[d];
    if ( bu>CONV_IP_AXIS*b ) b = bu;
    double wc = b/(a+b), wn = a/(a+b);
    for ( i=start; i<(long int) w.size(); i++ ) w[i] *= wc;
    for ( i=0; i<nn; i++ ) {
      w_el.push_back( nb ); w_ip.push_back( idx_n[i] );
      w.push_back( wn*lam_n[i] );
    }
    for ( d=0; d<ini.ndim; d++ ) X[d] = wc*X[d] + wn*Pn[d];
    a = array_distance( X, (double *) x, work, ini.ndim );
    used[nused++] = nb;
  }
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
  auto &ini = tn::current_run().init;
  long int d=0, lo[MDIM], corner=0, g[MDIM];
  double t[MDIM];
  for ( d=0; d<MDIM; d++ ) { lo[d] = 0; t[d] = 0.; }
  for ( d=0; d<ini.ndim; d++ ) {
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
  for ( corner=0; corner<(1<<ini.ndim); corner++ ) {
    double wc = factor;
    for ( d=0; d<ini.ndim; d++ ) {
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
    for ( d=0; d<ini.ndim; d++ ) { lin += g[d]*stride; stride *= e.ngrid[d]; }
    w_el.push_back( iel );
    w_ip.push_back( e.ipmap[lin] );
    w.push_back( wc );
  }
}

// C73 side records at one point, with the weights of the point state:
// - undrained pressure: weighted sum (0 from an element without the
//   record: no excess pressure);
// - damage effective stress: weighted sum; a contributor whose flag is 0
//   (effective stress not stored yet) contributes its stress dofs, which
//   materi() takes as the effective stress then; the flag becomes 1 when
//   any contributor has it;
// - hardsoil initial gamma_p (per element): weighted sum over the
//   initialised contributors (>= 0), added to the element sum (the mean
//   over the points of the element is stored); not initialised anywhere:
//   the own value.
static void conv_ip_side_records( long int iel, long int ipoint,
  long int nuknwn, const std::vector<long int> &w_el,
  const std::vector<long int> &w_ip, const std::vector<double> &w,
  const std::vector< std::vector<double> > &old_ip,
  const std::vector< std::vector<double> > &old_und,
  const std::vector< std::vector<double> > &old_eff,
  const std::vector<double> &old_gp, const std::vector<char> &has_und,
  const std::vector<char> &has_eff, const std::vector<char> &has_gp,
  std::vector< std::vector<double> > &new_und,
  std::vector< std::vector<double> > &new_eff, std::vector<double> &gp_sum )

{
  auto &ini = tn::current_run().init;
  long int m=0, c=0, nw=(long int) w.size();
  if ( has_und[iel] && ipoint<(long int) new_und[iel].size() ) {
    double value = 0.;
    for ( m=0; m<nw; m++ ) {
      long int e = w_el[m], p = w_ip[m];
      if ( has_und[e] && p<(long int) old_und[e].size() )
        value += w[m]*old_und[e][p];
    }
    new_und[iel][ipoint] = value;
  }
  if ( has_eff[iel] &&
       (ipoint+1)*MSTRESS_EFF_SLOTS<=(long int) new_eff[iel].size() ) {
    double value[MSTRESS_EFF_SLOTS-1], flag = 0.;
    for ( c=0; c<MSTRESS_EFF_SLOTS-1; c++ ) value[c] = 0.;
    for ( m=0; m<nw; m++ ) {
      long int e = w_el[m], p = w_ip[m];
      long int stored = has_eff[e] &&
        (p+1)*MSTRESS_EFF_SLOTS<=(long int) old_eff[e].size() &&
        old_eff[e][p*MSTRESS_EFF_SLOTS]>0.5;
      if ( stored ) flag = 1.;
      for ( c=0; c<MSTRESS_EFF_SLOTS-1; c++ )
        value[c] += w[m]*( stored ? old_eff[e][p*MSTRESS_EFF_SLOTS+1+c] :
          old_ip[e][p*nuknwn+ini.stres_indx+c*ini.nder] );
    }
    if ( flag>0.5 ) {
      new_eff[iel][ipoint*MSTRESS_EFF_SLOTS] = 1.;
      for ( c=0; c<MSTRESS_EFF_SLOTS-1; c++ )
        new_eff[iel][ipoint*MSTRESS_EFF_SLOTS+1+c] = value[c];
    }
  }
  if ( has_gp[iel] ) {
    double value = 0., wsum = 0.;
    for ( m=0; m<nw; m++ ) {
      long int e = w_el[m];
      if ( has_gp[e] && old_gp[e]>=0. ) {
        value += w[m]*old_gp[e];
        wsum += w[m];
      }
    }
    gp_sum[iel] += ( wsum>0. ) ? value/wsum : old_gp[iel];
  }
}

void convect_intpnt_state( double dtime )

{
  auto &ini = tn::current_run().init;
  long int swit=-NO, ldum=0, max_element=-1, max_node=-1, iel=0,
    inol=0, d=0, ipoint=0, k=0, length=0, el_rec[1+MNOL],
    options_mesh[MDIM], node_mesh[MDIM], dof_principal[MUKNWN];

  db_get_if_exists( CONVECTION_INTPNT_APPLY, 0, &swit, ldum );
  if ( swit!=-YES ) return;
  if ( dtime<=0. || !ini.materi_velocity || convection_apply_switch()==-NO )
    return;

  for ( d=0; d<MDIM; d++ ) options_mesh[d] = -FIXED_IN_SPACE;
  db_get_if_exists( OPTIONS_MESH, 0, options_mesh, ldum );
  for ( k=0; k<MUKNWN; k++ ) dof_principal[k] = -1;
  db_get_if_exists( DOF_PRINCIPAL, 0, dof_principal, ldum );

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
      db_get( NODE_REMESH_VELOCITY, inod, remesh, ldum );
    long int nca = -YES;
    db_get_if_exists( NODE_CONVECTION_APPLY, inod, &nca, ldum );
    node_options_mesh( inod, options_mesh, node_mesh );
    for ( d=0; d<ini.ndim; d++ ) {
      if ( nca==-NO || node_mesh[d]==-FOLLOW_MATERIAL ) continue;
      vnode[inod*MDIM+d] = dof[ini.vel_indx+d*ini.nder] - remesh[d];
    }
  }

  // the elements: geometry, point grid, point coordinates and velocities,
  // and a copy of the old point values
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_element<0 ) return;
  std::vector<ConvIpElem> el( max_element+1 );
  // side records of the point state (C73 side records): undrained
  // pressure (one value per point), damage effective stress (flag + 6
  // stresses per point), hardsoil initial gamma_p (one value per element)
  std::vector< std::vector<double> > old_und( max_element+1 ),
    old_eff( max_element+1 );
  std::vector<double> old_gp( max_element+1, -1. );
  std::vector<char> has_und( max_element+1, 0 ), has_eff( max_element+1, 0 ),
    has_gp( max_element+1, 0 );
  std::vector< std::vector<double> > old_ip( max_element+1 ),
    x_ip( max_element+1 ), v_ip( max_element+1 );
  std::vector< std::vector<long int> > node_elems( max_node+1 );
  double *h = get_new<double>( MPOINT*MNOL );
  double *old_d = get_new<double>( MPOINT*MDIM*MNOL );
  double *new_d = get_new<double>( MPOINT*MDIM*MNOL );
  double *new_b = get_new<double>( MPOINT*MSTRAIN*MNOL*MDIM );
  double *volume = get_new<double>( MPOINT );
  double save_shape_factor = ini.check_element_shape_factor;
  ini.check_element_shape_factor = 0.;
  for ( iel=0; iel<=max_element; iel++ ) {
    ConvIpElem &e = el[iel];
    e.ok = 0; e.from_nodes = 0;
    if ( !db_active_index( ELEMENT, iel, VERSION_NORMAL ) ||
         !db_active_index( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL ) ||
         !db_active_index( ELEMENT_DOF_INITIALISED, iel, VERSION_NORMAL ) )
      continue;
    long int init = 0, group = 0;
    db_get( ELEMENT_DOF_INITIALISED, iel, &init, ldum );
    db_get_if_exists( ELEMENT_GROUP, iel, &group, ldum );
    if ( db_active_index( GROUP_INTERFACE, group, VERSION_NORMAL ) ) continue;
    db_get( ELEMENT, iel, el_rec, length );
    e.name = el_rec[0];
    e.nnol = length - 1;
    e.tensor = conv_ip_layout( e.name, e.npol );
    if ( !e.tensor && !element_intpnt_supported( ini, e.name, e.nnol ) )
      continue;
    for ( inol=0; inol<e.nnol; inol++ ) {
      e.nodes[inol] = el_rec[1+inol];
      db_get( NODE, e.nodes[inol], &e.coord[inol*ini.ndim], ldum );
    }
    for ( d=0; d<ini.ndim; d++ ) {
      e.bmin[d] = e.bmax[d] = e.coord[d];
      for ( inol=1; inol<e.nnol; inol++ ) {
        e.bmin[d] = scalar_dmin( e.bmin[d], e.coord[inol*ini.ndim+d] );
        e.bmax[d] = scalar_dmax( e.bmax[d], e.coord[inol*ini.ndim+d] );
      }
    }
    pol( iel, group, e.name, e.nnol, e.coord, e.coord, e.npoint, h, old_d,
      new_d, new_b, volume );
    long int len_ip = db_len( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    if ( e.npoint<1 || e.npoint*ini.nuknwn>len_ip ) continue;

    // the point rule of the general path (pol() iso coordinates)
    double rule_iso[MPOINT*MDIM];
    pol_iso_points( rule_iso, e.npoint );
    e.rule = conv_ip_rule_index( e.name, e.npoint, rule_iso );

    // node iso coordinates and the iso coordinates of the points (the
    // Lagrange shape functions reproduce the linear iso fields)
    double node_iso[MDIM][MPOINT], ip_iso[MPOINT][MDIM], wdum[MPOINT];
    if ( e.tensor ) {
    for ( d=0; d<ini.ndim; d++ ) {
      if ( e.npol[d]==2 ) { node_iso[d][0] = -1.; node_iso[d][1] = 1.; }
      else integration_lobatto( e.npol[d], node_iso[d], wdum );
    }
    for ( ipoint=0; ipoint<e.npoint; ipoint++ ) {
      for ( d=0; d<ini.ndim; d++ ) ip_iso[ipoint][d] = 0.;
      long int k0=0, k1=0, k2=0;
      inol = 0;
      for ( k2=0; k2<e.npol[2]; k2++ )
        for ( k1=0; k1<e.npol[1]; k1++ )
          for ( k0=0; k0<e.npol[0]; k0++ ) {
            long int kk[3] = { k0, k1, k2 };
            for ( d=0; d<ini.ndim; d++ )
              ip_iso[ipoint][d] += h[ipoint*e.nnol+inol]*node_iso[d][kk[d]];
            inol++;
          }
    }
    // the tensor grid of the points
    long int tensor = 1, total = 1;
    for ( d=0; d<ini.ndim; d++ ) {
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
      for ( d=0; d<ini.ndim; d++ ) {
        long int gk = 0;
        while ( gk<e.ngrid[d] &&
                scalar_dabs( e.grid[d][gk]-ip_iso[ipoint][d] )>=1.e-9 ) gk++;
        lin += gk*stride;
        stride *= e.ngrid[d];
      }
      if ( lin>=total || e.ipmap[lin]>=0 ) tensor = 0;
      else e.ipmap[lin] = ipoint;
    }
    if ( !tensor ) e.tensor = 0;
    }

    double *ip = db_dbl( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    old_ip[iel].assign( ip, ip + e.npoint*ini.nuknwn );
    if ( db_active_index( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, iel,
         VERSION_NORMAL ) ) {
      long int n = db_len( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, iel,
        VERSION_NORMAL );
      double *v = db_dbl( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, iel,
        VERSION_NORMAL );
      old_und[iel].assign( v, v + n );
      has_und[iel] = 1;
    }
    if ( db_active_index( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, iel,
         VERSION_NORMAL ) ) {
      long int n = db_len( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, iel,
        VERSION_NORMAL );
      double *v = db_dbl( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, iel,
        VERSION_NORMAL );
      old_eff[iel].assign( v, v + n );
      has_eff[iel] = 1;
    }
    if ( db_active_index( ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL,
         iel, VERSION_NORMAL ) ) {
      old_gp[iel] = db_dbl( ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL,
        iel, VERSION_NORMAL )[0];
      has_gp[iel] = 1;
    }
    // a point state not yet initialised is the interpolation of node_dof
    // (the elem.cc start of global_element_dof_from_node_dof -yes); it is
    // built here so that the first step is convected too
    e.from_nodes = ( init!=1 );
    if ( e.from_nodes ) {
      for ( ipoint=0; ipoint<e.npoint; ipoint++ )
        for ( k=0; k<ini.nuknwn; k++ ) {
          double value = 0.;
          for ( inol=0; inol<e.nnol; inol++ ) {
            if ( !db_active_index( NODE_DOF, e.nodes[inol], VERSION_NORMAL ) )
              continue;
            value += h[ipoint*e.nnol+inol] *
              db_dbl( NODE_DOF, e.nodes[inol], VERSION_NORMAL )[k];
          }
          old_ip[iel][ipoint*ini.nuknwn+k] = value;
        }
    }
    x_ip[iel].assign( e.npoint*MDIM, 0. );
    v_ip[iel].assign( e.npoint*MDIM, 0. );
    for ( ipoint=0; ipoint<e.npoint; ipoint++ )
      for ( inol=0; inol<e.nnol; inol++ )
        for ( d=0; d<ini.ndim; d++ ) {
          x_ip[iel][ipoint*MDIM+d] +=
            h[ipoint*e.nnol+inol]*e.coord[inol*ini.ndim+d];
          v_ip[iel][ipoint*MDIM+d] +=
            h[ipoint*e.nnol+inol]*vnode[e.nodes[inol]*MDIM+d];
        }
    for ( ipoint=0; ipoint<e.npoint; ipoint++ )
      for ( d=0; d<MDIM; d++ ) e.xip[ipoint*MDIM+d] = x_ip[iel][ipoint*MDIM+d];
    for ( d=0; d<MDIM; d++ ) {
      e.centroid[d] = 0.;
      if ( d<ini.ndim ) for ( inol=0; inol<e.nnol; inol++ )
        e.centroid[d] += e.coord[inol*ini.ndim+d]/e.nnol;
    }
    for ( inol=0; inol<e.nnol; inol++ )
      node_elems[e.nodes[inol]].push_back( iel );
    e.ok = 1;
  }
  ini.check_element_shape_factor = save_shape_factor;
  delete[] h; delete[] old_d; delete[] new_d; delete[] new_b;
  delete[] volume;

  // the tensor path needs a tensor grid in every element
  long int all_tensor = 1;
  for ( iel=0; iel<=max_element; iel++ )
    if ( el[iel].ok && !el[iel].tensor ) all_tensor = 0;

  // the new point values
  std::vector<long int> stamp( max_element+1, 0 ), w_el, w_ip;
  std::vector<double> w;
  long int istamp = 0;
  std::vector< std::vector<double> > new_ip( old_ip ), new_und( old_und ),
    new_eff( old_eff );
  std::vector<double> gp_sum( max_element+1, 0. );
  for ( iel=0; iel<=max_element; iel++ ) {
    const ConvIpElem &e = el[iel];
    if ( !e.ok ) continue;
    for ( ipoint=0; ipoint<e.npoint; ipoint++ ) {
      double xs[MDIM], iso[MDIM], speed = 0.;
      for ( d=0; d<MDIM; d++ ) xs[d] = 0.;
      for ( d=0; d<ini.ndim; d++ ) {
        xs[d] = x_ip[iel][ipoint*MDIM+d] - v_ip[iel][ipoint*MDIM+d]*dtime;
        speed += scalar_dabs( v_ip[iel][ipoint*MDIM+d] );
      }
      if ( speed==0. ) { gp_sum[iel] += old_gp[iel]; continue; }
      long int f = conv_ip_locate( el, node_elems, stamp, istamp, iel, xs,
        -1 );
      if ( f<0 ) gp_sum[iel] += old_gp[iel];
      if ( f<0 ) continue; // inflow: the foot is outside the mesh
      w_el.clear(); w_ip.clear(); w.clear();
      if ( !all_tensor )
        conv_ip_general_weights( el, node_elems, stamp, istamp, f, xs,
          w_el, w_ip, w );
      else {
      const ConvIpElem &ef = el[f];
      conv_ip_inverse( ef, xs, iso );

      // directions in which the foot lies between the point hull and a face
      long int nviol = 0, vdim[MDIM], side[MDIM];
      for ( d=0; d<ini.ndim; d++ ) {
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
          double a = array_distance( xc, xs, work, ini.ndim );
          if ( !conv_ip_inverse( el[nb], xs, iso_n ) ) continue;
          for ( d=0; d<ini.ndim; d++ ) {
            long int n = el[nb].ngrid[d];
            if ( iso_n[d]<el[nb].grid[d][0] ) iso_n[d] = el[nb].grid[d][0];
            if ( iso_n[d]>el[nb].grid[d][n-1] ) iso_n[d] = el[nb].grid[d][n-1];
          }
          conv_ip_map( el[nb], iso_n, xc );
          double b = array_distance( xc, xs, work, ini.ndim );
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
      }

      double *out = &new_ip[iel][ipoint*ini.nuknwn];
      for ( k=0; k<ini.nuknwn; k++ ) {
        if ( dof_principal[k]>=0 ) continue;
        double value = 0.;
        for ( long int m=0; m<(long int) w.size(); m++ )
          value += w[m]*old_ip[w_el[m]][w_ip[m]*ini.nuknwn+k];
        out[k] = value;
      }
      conv_ip_side_records( iel, ipoint, ini.nuknwn, w_el, w_ip, w, old_ip,
        old_und, old_eff, old_gp, has_und, has_eff, has_gp, new_und, new_eff,
        gp_sum );
    }
  }

  for ( iel=0; iel<=max_element; iel++ ) {
    if ( !el[iel].ok ) continue;
    double *ip = db_dbl( ELEMENT_INTPNT_DOF, iel, VERSION_NORMAL );
    for ( k=0; k<el[iel].npoint*ini.nuknwn; k++ ) ip[k] = new_ip[iel][k];
    if ( has_und[iel] ) {
      double *v = db_dbl( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, iel,
        VERSION_NORMAL );
      for ( k=0; k<(long int) new_und[iel].size(); k++ ) v[k] = new_und[iel][k];
    }
    if ( has_eff[iel] ) {
      double *v = db_dbl( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, iel,
        VERSION_NORMAL );
      for ( k=0; k<(long int) new_eff[iel].size(); k++ ) v[k] = new_eff[iel][k];
    }
    if ( has_gp[iel] && old_gp[iel]>=0. && el[iel].npoint>0 )
      db_dbl( ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL, iel,
        VERSION_NORMAL )[0] = gp_sum[iel]/el[iel].npoint;
    if ( el[iel].from_nodes ) {
      long int one = 1;
      db_put( ELEMENT_DOF_INITIALISED, iel, &one, one );
    }
  }
}
