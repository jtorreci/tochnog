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
/*  +++++++With contribution in post_global routine contributed by
    +++++++Roman Putanowicz dated September 5, 2013  +++++++++++*/

#include "tochnog.h"
#include "run_context.h"

// nodes of a post_node range -ra .. -ra (C175), filled in post().
// post_node_in_range, post_found_element and the post_point_search_*
// settings moved to tn::SerialState::post (serial_state.h, P3.4); the
// range marker pointer became a vector.


#define EPS_RHSIDE_FIXED 1.e-10
#define EPS_LARGE 1.e20
#define MGROUP 1000

// F5 T2 V9: search settings of parallel_post_point() for the point being
// located: the element group (-1 = any; post_point_element_group,
// post_quadrilateral_element_group), the isoparametric tolerance
// (post_point_eps_iso, default 1.e-3, the point_el() default) and the
// node coordinates (post_point_node_type, default -node_start_refined).
// post() sets them before each search; the parallel loop only reads them.

static void post_point_search_default( void )

{
  auto &st = tn::current_run().serial.post;
  st.post_point_search_group = -1;
  st.post_point_search_coord = NODE_START_REFINED;
  st.post_point_search_eps = 1.e-3;
}

long int post_item_requested( long int idat );

// post_point_locate - the element that holds post point ipost, with the
// same search settings as post() (post_point_element_group,
// post_point_eps_iso, post_point_node_type; the lowest-numbered element
// wins). Returns 1 and the element nodes and interpolation weights when
// found. Serial; used by post_calcul -materi_stress -force (C97), which
// interpolates its nodal results at the point.
long int post_point_locate( long int ipost, long int nodes[], double weight[],
  long int &nnol )

{
  auto &ini = tn::current_run().init;
  long int element=0, max_element=0, length=0, ldum=0, inol=0,
    group=-1, coord_key=NODE_START_REFINED, node_type=-NODE_START_REFINED,
    el[1+MNOL];
  double eps=1.e-3, point[MDIM], coords[MNOL*MDIM];

  nnol = 0;
  if ( !db_active_index( POST_POINT, ipost, VERSION_NORMAL ) ) return 0;
  array_set( point, 0., MDIM );
  db_get( POST_POINT, ipost, point, ldum );
  db_get_if_exists( POST_POINT_ELEMENT_GROUP, ipost, &group, ldum );
  db_get_if_exists( POST_POINT_EPS_ISO, ipost, &eps, ldum );
  db_get_if_exists( POST_POINT_NODE_TYPE, ipost, &node_type, ldum );
  if ( node_type==-NODE ) coord_key = NODE;
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    if ( group>=0 ) {
      long int element_group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
      if ( element_group!=group ) continue;
    }
    db_get( ELEMENT, element, el, length );
    long int n = length - 1;
    for ( inol=0; inol<n; inol++ ) {
      nodes[inol] = el[1+inol];
      db_get( coord_key, nodes[inol], &coords[inol*ini.ndim], ldum );
    }
    if ( point_el( point, coords, weight, el[0], n, eps ) ) {
      nnol = n;
      return 1;
    }
  }
  return 0;
}


// post_global *_summed items (C162, 2026-12-09), measured on the
// Professional 02-08-2026 (two groups of quad4, densities 2 and 3,
// gravity -10): node count, element count (non-empty elements, as
// post_group_volume_summed), elements per group, total volume, total
// mass (group density times element volume), total gravity force (mass
// times the current force_gravity) and the sum of node_dof over the
// active nodes. Computed on demand (target_item / control_print), as
// post_group_volume_summed; the Professional prints them in every .dbs.
static void post_global_summed( void )

{
  auto &ini = tn::current_run().init;
  long int i=0, element=0, max_element=0, max_node=0, inod=0, group=0,
    ngroup=0, nelement=0, nnode=0, ldum=0, element_empty=-NO, 
    group_count[DATA_ITEM_SIZE];
  double volume=0., density=0., total_volume=0., total_mass=0.,
    gravity[MDIM], *node_dof=NULL, dof_sum[DATA_ITEM_SIZE];
  long int want_node = post_item_requested( POST_NODE_SUMMED ),
    want_element = post_item_requested( POST_ELEMENT_SUMMED ),
    want_group = post_item_requested( POST_GROUP_SUMMED ),
    want_volume = post_item_requested( POST_ELEMENT_VOLUME_SUMMED ),
    want_mass = post_item_requested( POST_ELEMENT_MASS_SUMMED ),
    want_gravity = post_item_requested( POST_FORCE_GRAVITY_SUMMED ),
    want_dof = post_item_requested( POST_NODE_DOF_SUMMED );

  if ( want_element || want_group || want_volume || want_mass ||
       want_gravity ) {
    array_set( group_count, 0, DATA_ITEM_SIZE );
    db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      element_empty = -NO;
      db_get_if_exists( ELEMENT_EMPTY, element, &element_empty, ldum );
      if ( element_empty!=-NO && element_empty!=-FRONT ) continue;
      nelement++;
      group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &group, ldum );
      volume = 0.;
      db_get_if_exists( ELEMENT_VOLUME, element, &volume, ldum );
      total_volume += volume;
      density = 0.;
      db_get_if_exists( GROUP_MATERI_DENSITY, group, &density, ldum );
      total_mass += density * volume;
      if ( group>=0 && group<DATA_ITEM_SIZE ) {
        group_count[group]++;
        if ( group+1>ngroup ) ngroup = group+1;
      }
    }
    ldum = 1;
    if ( want_element )
      db_put( POST_ELEMENT_SUMMED, 0, &nelement, ldum );
    if ( want_group && ngroup>0 )
      db_put( POST_GROUP_SUMMED, 0, group_count, ngroup );
    ldum = 1;
    if ( want_volume )
      db_put( POST_ELEMENT_VOLUME_SUMMED, 0, &total_volume, ldum );
    if ( want_mass )
      db_put( POST_ELEMENT_MASS_SUMMED, 0, &total_mass, ldum );
    if ( want_gravity ) {
      force_gravity_calculate( gravity );
      for ( i=0; i<ini.ndim; i++ ) gravity[i] *= total_mass;
      ldum = ini.ndim;
      db_put( POST_FORCE_GRAVITY_SUMMED, 0, gravity, ldum );
    }
  }

  if ( want_node || want_dof ) {
    array_set( dof_sum, 0., DATA_ITEM_SIZE );
    db_max_index( NODE, max_node, VERSION_NORMAL, GET );
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
      nnode++;
      if ( want_dof && db_active_index( NODE_DOF, inod, VERSION_NORMAL ) ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
        for ( i=0; i<ini.nuknwn && i<DATA_ITEM_SIZE; i++ )
          dof_sum[i] += node_dof[i];
      }
    }
    ldum = 1;
    if ( want_node )
      db_put( POST_NODE_SUMMED, 0, &nnode, ldum );
    if ( want_dof && ini.nuknwn>0 ) {
      ldum = ini.nuknwn<DATA_ITEM_SIZE ? ini.nuknwn : DATA_ITEM_SIZE;
      db_put( POST_NODE_DOF_SUMMED, 0, dof_sum, ldum );
    }
  }
}

// 1 when a target_item or a control_print asks for the data item idat
// (the on-demand post results: post_force_edge_summed,
// post_group_volume_summed).
long int post_item_requested( long int idat )

{
  long int i=0, ind=0, imax=0, length=0, requested=0, *target=NULL,
    *cpr=NULL;

  db_max_index( TARGET_ITEM, imax, VERSION_NORMAL, GET );
  for ( ind=0; ind<=imax && !requested; ind++ ) {
    if ( !db_active_index( TARGET_ITEM, ind, VERSION_NORMAL ) ) continue;
    target = db_int( TARGET_ITEM, ind, VERSION_NORMAL );
    if ( labs(target[0])==idat ) requested = 1;
  }
  if ( !requested ) {
    db_max_index( CONTROL_PRINT, imax, VERSION_NORMAL, GET );
    for ( ind=0; ind<=imax && !requested; ind++ ) {
      if ( !db_active_index( CONTROL_PRINT, ind, VERSION_NORMAL ) ) continue;
      length = db_len( CONTROL_PRINT, ind, VERSION_NORMAL );
      cpr = db_int( CONTROL_PRINT, ind, VERSION_NORMAL );
      for ( i=0; i<length; i++ )
        if ( cpr[i]==-idat ) requested = 1;
    }
  }
  return requested;
}

// F5 T2 V9 post outputs, filled at every post():
//  - post_count (6.923): the number of active indices of each listed data
//    item, in post_count_result (Professional 02-08-2026: -element -node
//    -geometry_point gives 3 8 1 on the v9pro probe).
//  - post_data (6.924-6.926): sum of the data item entries (name, index,
//    number) times post_data_factor (1 when the record is absent), in
//    post_data_result (probe: 1*x2 + 2*x3 + 10*velx4 = 6).
//  - post_group_volume_summed (6.937): the volume of the non-empty
//    elements per element group (a post_global item of the Professional;
//    the GNU computes it on demand, as post_force_edge_summed).
//  - post_strain_volume_absolute / _relative (6.965, 6.967): the volume
//    increase of each strain_volume set (initial volume 6.966 from
//    strain_volume_setup).
static void post_count_data_volume( void )

{
  long int i=0, ind=0, imax=0, length=0, ncount=0, idat=0, index=0,
    entry=0, element=0, max_element=0, group=0, ngroup=0,
    element_empty=-NO, ldum=0;
  double value=0., result=0., volume=0., group_volume[DATA_ITEM_SIZE];

  std::vector<long int> post_count =
    db_get_vec_if_exists<long int>( POST_COUNT, 0 );
  ncount = post_count.size();
  if ( ncount>0 ) {
    std::vector<long int> count( ncount, 0 );
    for ( i=0; i<ncount; i++ ) {
      idat = labs( post_count[i] );
      db_max_index( idat, imax, VERSION_NORMAL, GET );
      for ( index=0; index<=imax; index++ )
        if ( db_active_index( idat, index, VERSION_NORMAL ) ) count[i]++;
    }
    db_put( POST_COUNT_RESULT, 0, count.data(), ncount );
  }

  db_max_index( POST_DATA, imax, VERSION_NORMAL, GET );
  for ( ind=0; ind<=imax; ind++ ) {
    if ( !db_active_index( POST_DATA, ind, VERSION_NORMAL ) ) continue;
    std::vector<long int> items = db_get_vec<long int>( POST_DATA, ind );
    length = items.size();
    if ( length%3!=0 ) db_error( POST_DATA, ind );
    std::vector<double> factor =
      db_get_vec_if_exists<double>( POST_DATA_FACTOR, ind );
    long int nfactor = factor.size();
    if ( nfactor>0 && nfactor<length/3 ) {
      pri( "Error: post_data_factor needs a factor for each data item "
        "of post_data." );
      db_error( POST_DATA_FACTOR, ind );
    }
    result = 0.;
    for ( i=0; i<length/3; i++ ) {
      idat = labs( items[i*3+0] );
      index = items[i*3+1];
      entry = items[i*3+2];
      value = 0.;
      if ( db_type(idat)==INTEGER ) {
        if ( db_active_index( idat, index, VERSION_NORMAL ) && entry>=0 &&
             entry<db_len( idat, index, VERSION_NORMAL ) )
          value = (double) db_int( idat, index, VERSION_NORMAL )[entry];
      }
      else
        data_item_value( idat, index, entry, value );
      result += ( nfactor>0 ? factor[i] : 1. ) * value;
    }
    ldum = 1;
    db_put( POST_DATA_RESULT, ind, &result, ldum );
  }

  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( post_item_requested( POST_GROUP_VOLUME_SUMMED ) ) {
    array_set( group_volume, 0., DATA_ITEM_SIZE );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      element_empty = -NO;
      db_get_if_exists( ELEMENT_EMPTY, element, &element_empty, ldum );
      if ( element_empty!=-NO && element_empty!=-FRONT ) continue;
      group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &group, ldum );
      volume = 0.;
      db_get_if_exists( ELEMENT_VOLUME, element, &volume, ldum );
      if ( group>=0 && group<DATA_ITEM_SIZE ) {
        group_volume[group] += volume;
        if ( group+1>ngroup ) ngroup = group+1;
      }
    }
    if ( ngroup>0 ) db_put( POST_GROUP_VOLUME_SUMMED, 0, group_volume,
      ngroup );
  }
  post_global_summed();

  // strain_volume_* (F5 T5 U8): the initial volume of each set is stored
  // by strain_volume_setup (materi.cc); the absolute result is the summed
  // element volume increase of the set, the relative one is a percentage.
  db_max_index( POST_STRAIN_VOLUME_INITIAL, imax, VERSION_NORMAL, GET );
  if ( imax>=0 ) db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( ind=0; ind<=imax; ind++ ) {
    if ( !db_active_index( POST_STRAIN_VOLUME_INITIAL, ind, VERSION_NORMAL ) )
      continue;
    double initial = 0.;
    ldum = 1;
    db_get( POST_STRAIN_VOLUME_INITIAL, ind, &initial, ldum );
    result = 0.;
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT_STRAIN_VOLUME, element,
           VERSION_NORMAL ) ) continue;
      group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &group, ldum );
      if ( !strain_volume_in_set( ind, element, group ) ) continue;
      db_get( ELEMENT_STRAIN_VOLUME, element, &volume, ldum );
      result += volume;
    }
    ldum = 1;
    db_put( POST_STRAIN_VOLUME_ABSOLUTE, ind, &result, ldum );
    value = initial>0. ? 100. * result / initial : 0.;
    db_put( POST_STRAIN_VOLUME_RELATIVE, ind, &value, ldum );
  }
}

void post( long int task )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.post;
  long int i=0, j=0, n=0, ipost=0, max_post=0,
    post_line_moment=0, post_line_operat=0, ldum=0, 
    post_point_move=0;
  double h0=0., h1=0., h2=0., h3=0., total_weight=0.,
    segment_size=0., line_size=0., tmp=0., dtime=0.,
    *xi=NULL, *eta=NULL, *weight_xi=NULL, *weight_eta=NULL, 
    vec0[MDIM], vec1[MDIM], vec2[MDIM], vec3[MDIM], 
    post_line[2*MDIM], post_quadrilateral[4*MDIM],
    post_line_dof[MUKNWN], post_quadrilateral_dof[MUKNWN], 
    line_middle[MDIM];

  if ( ini.nuknwn>0 ) {

    // -post_force_edge_summed (manual Professional 6.936): total force
    // following from the -force_edge records, integrated over the edges.
    // Computed on demand (target_item / control_print) at every
    // step_close, BEFORE the control_print section prints the record.
    post_force_edge_summed_calculate();

    db_get_if_exists( POST_POINT_MOVE, 0, &post_point_move, ldum );

    db_max_index( POST_POINT, max_post, VERSION_NORMAL, GET );
    for( ipost=0; ipost<=max_post; ipost++ ) {
      if ( db_active_index( POST_POINT, ipost, VERSION_NORMAL ) ) {
        db_get( POST_POINT, ipost, ini.post_point, ldum );
        array_set( ini.post_point_dof, 0., ini.nuknwn );
        post_point_search_default();
        db_get_if_exists( POST_POINT_ELEMENT_GROUP, ipost, &st.post_point_search_group,
          ldum );
        db_get_if_exists( POST_POINT_EPS_ISO, ipost, &st.post_point_search_eps, ldum );
        long int point_node_type = -NODE_START_REFINED;
        db_get_if_exists( POST_POINT_NODE_TYPE, ipost, &point_node_type, ldum );
        if      ( point_node_type==-NODE ) st.post_point_search_coord = NODE;
        else if ( point_node_type==-NODE_START_REFINED )
          st.post_point_search_coord = NODE_START_REFINED;
        else
          db_error( POST_POINT_NODE_TYPE, ipost );
        ini.post_found = 0; st.post_found_element = LONG_MAX;
        parallel_sys_routine( &parallel_post_point );
        if ( ini.post_found ) {
          db_put( POST_POINT_DOF, ipost, ini.post_point_dof, 
            ini.nuknwn );
          // let the post point follow the material particle,
          // using the interpolated velocity field
          if ( post_point_move==-YES && ini.materi_velocity ) {
            if ( db_get_if_exists( DTIME, 0, &dtime, ldum, VERSION_NEW ) ||
                 db_get_if_exists( DTIME, 0, &dtime, ldum ) ) {
              for ( i=0; i<ini.ndim; i++ )
                ini.post_point[i] += ini.post_point_dof[ini.vel_indx+i*ini.nder]*dtime;
              db_put( POST_POINT, ipost, ini.post_point, ini.ndim );
            }
          }
        }
      }
    }

    post_point_search_default();
    db_max_index( POST_LINE, max_post, VERSION_NORMAL, GET );
    for( ipost=0; ipost<=max_post; ipost++ ) {
      if ( db_active_index( POST_LINE, ipost, VERSION_NORMAL ) ) {
        db_get( POST_LINE, ipost, post_line, ldum );
        if ( db_active_index( POST_LINE_MOMENT, ipost, VERSION_NORMAL ) )
          db_get( POST_LINE_MOMENT, ipost, &post_line_moment, ldum );
        else
          post_line_moment = -NO;
        array_add( &post_line[0], &post_line[ini.ndim], line_middle, ini.ndim );
        array_multiply( line_middle, line_middle, 0.5, ini.ndim );
        array_subtract( &post_line[0], &post_line[ini.ndim], vec0, ini.ndim );
        line_size = array_size( vec0, ini.ndim );
        if ( db_active_index( POST_LINE_N, ipost, VERSION_NORMAL ) )
          db_get( POST_LINE_N, ipost, &n, ldum );
        else
          n = 5;
        if ( db_active_index( POST_LINE_OPERAT, ipost, VERSION_NORMAL ) )
          db_get( POST_LINE_OPERAT, ipost, &post_line_operat, 
            ldum );
        else
          post_line_operat = -AVERAGE;
        if      ( post_line_operat==-AVERAGE ) 
          segment_size = 1./n;
        else if ( post_line_operat==-SUM && n>1 )
          segment_size = line_size/(n-1);
        else
          db_error( POST_LINE_OPERAT, ipost );
        if ( n>0 ) {
          xi = get_new<double>(n);
          weight_xi = get_new<double>(n);
          if ( !integration_gauss(n,xi,weight_xi) ) {
            for ( i=0; i<n; i++ ) {
              xi[i] = -1. + i*2./(n-1);
              weight_xi[i] = 1./n;
            }
          }
          array_set( post_line_dof, 0., ini.nuknwn );
          total_weight = 0.;
          for ( i=0; i<n; i++ ) {
            h0 = (1.-xi[i])/2.; h1 = (1.+xi[i])/2.;
            array_set( ini.post_point, 0., ini.ndim );
            array_multiply( &post_line[0*ini.ndim], vec0, h0, ini.ndim );
            array_multiply( &post_line[1*ini.ndim], vec1, h1, ini.ndim );
            array_add( vec0, vec1, ini.post_point, ini.ndim );
            ini.post_found = 0; st.post_found_element = LONG_MAX;
            parallel_sys_routine( &parallel_post_point );
            if ( ini.post_found ) {
              if ( post_line_moment==-YES )
                array_multiply( ini.post_point_dof, ini.post_point_dof,
                  (weight_xi[i]*line_size)*(xi[i]*line_size/2.), 
                  ini.nuknwn );
              else {
                if      ( post_line_operat==-AVERAGE )
                  tmp = segment_size;
                else {
                  assert( post_line_operat==-SUM );
                  if ( i==0 || i==(n-1) )
                    tmp = 0.5 * segment_size;
                  else
                    tmp = segment_size;
                }
                array_multiply( ini.post_point_dof, ini.post_point_dof, tmp, ini.nuknwn );
              }
              array_add( ini.post_point_dof, post_line_dof, post_line_dof, ini.nuknwn);
            }
          }
          db_put( POST_LINE_DOF, ipost, post_line_dof, 
            ini.nuknwn );
          delete[] xi;
          delete[] weight_xi;
        }
      }
    }

    db_max_index( POST_QUADRILATERAL, max_post, VERSION_NORMAL, GET );
    for( ipost=0; ipost<=max_post; ipost++ ) {
      if ( db_active_index( POST_QUADRILATERAL, ipost, VERSION_NORMAL ) ) {
        db_get( POST_QUADRILATERAL, ipost, post_quadrilateral, ldum );
        post_point_search_default();
        db_get_if_exists( POST_QUADRILATERAL_ELEMENT_GROUP, ipost, &st.post_point_search_group, ldum );
        if ( db_active_index( POST_QUADRILATERAL_N, ipost, VERSION_NORMAL ) )
          db_get( POST_QUADRILATERAL_N, ipost, &n, ldum );
        else
          n = 5;
        if ( n>0 ) {
          xi = get_new<double>(n);
          weight_xi = get_new<double>(n);
          eta = get_new<double>(n);
          weight_eta = get_new<double>(n);
          if ( !integration_gauss(n,xi,weight_xi) ) {
            for ( i=0; i<n; i++ ) {
              xi[i] = -1. + i*2./(n-1);
              weight_xi[i] = 1./n;
            }
          }
          if ( !integration_gauss(n,eta,weight_eta) ) {
            for ( i=0; i<n; i++ ) {
              eta[i] = -1. + i*2./(n-1);
              weight_eta[i] = 1./n;
            }
          }
          array_set( post_quadrilateral_dof, 0., ini.nuknwn ); total_weight = 0.;
          for ( i=0; i<n; i++ ) {
            for ( j=0; j<n; j++ ) {
              h0 = (1.-xi[i])*(1.-eta[j])/4.; 
              h1 = (1.+xi[i])*(1.-eta[j])/4.;
              h2 = (1.-xi[i])*(1.+eta[j])/4.;
              h3 = (1.+xi[i])*(1.+eta[j])/4.;
              array_set( ini.post_point, 0., ini.ndim );
              array_multiply( &post_quadrilateral[0*ini.ndim], vec0, h0, ini.ndim );
              array_multiply( &post_quadrilateral[1*ini.ndim], vec1, h1, ini.ndim );
              array_multiply( &post_quadrilateral[2*ini.ndim], vec2, h2, ini.ndim );
              array_multiply( &post_quadrilateral[3*ini.ndim], vec3, h3, ini.ndim );
              array_add( vec0, ini.post_point, ini.post_point, ini.ndim );
              array_add( vec1, ini.post_point, ini.post_point, ini.ndim );
              array_add( vec2, ini.post_point, ini.post_point, ini.ndim );
              array_add( vec3, ini.post_point, ini.post_point, ini.ndim );
              ini.post_found = 0; st.post_found_element = LONG_MAX;
              parallel_sys_routine( &parallel_post_point );
              if ( ini.post_found ) {
                total_weight += weight_xi[i] * weight_eta[j];
                array_multiply( ini.post_point_dof, ini.post_point_dof, 
                  weight_xi[i]*weight_eta[j], ini.nuknwn );
                array_add( ini.post_point_dof, post_quadrilateral_dof,
                  post_quadrilateral_dof, ini.nuknwn );
              }
            }
          }
          delete[] xi;
          delete[] weight_xi;
          delete[] eta;
          delete[] weight_eta;
          if ( total_weight ) array_multiply( post_quadrilateral_dof, 
            post_quadrilateral_dof, 1./total_weight, ini.nuknwn );
          db_put( POST_QUADRILATERAL_DOF, ipost, post_quadrilateral_dof, 
            ini.nuknwn );
        }
      }
    }

  }

  db_max_index( POST_NODE, max_post, VERSION_NORMAL, GET );
  for( ipost=0; ipost<=max_post; ipost++ ) {
    if ( db_active_index( POST_NODE, ipost, VERSION_NORMAL ) ) {
      db_get( POST_NODE, ipost, ini.post_node, ldum );
// C54 (F4 T6f LOW queue Q4): the run-time record name is read into a
      // DOUBLE buffer with a 1-value integer dummy; an INTEGER record would
      // overflow the dummy, so it is an input error.
      if ( db_type(ini.post_node[0])!=DOUBLE_PRECISION ) {
        pri( "Error: a DOUBLE PRECISION data item is required here, not the INTEGER item", db_name(ini.post_node[0]) );
        db_error( POST_NODE, ipost );
      }
      // C213: the moment of node_rhside needs the velocity unknowns
      if ( ini.post_node[0]==-NODE_RHSIDE && ini.post_node[1]==-MOMENT &&
           !ini.materi_velocity ) {
        pri( "Error: post_node -node_rhside -moment needs materi_velocity." );
        db_error( POST_NODE, ipost );
      }
      ini.npost_node = 0;
      ini.post_node_result.clear();
      // a node range -ra .. -ra (manual 6.947, C175): mark its nodes
      if ( ini.post_node[2]==-RA ) {
        long int max_node_range=-1, range_len=0, range_length=0;
        std::vector<long int> range_list;
        db_max_index( NODE, max_node_range, VERSION_NORMAL, GET );
        st.post_node_in_range.assign( max_node_range+2, 0L );
        range_expand( &ini.post_node[2], range_list, range_len, range_length );
        for ( long int ir=0; ir<range_length; ir++ )
          if ( range_list[ir]>=0 && range_list[ir]<=max_node_range )
            st.post_node_in_range[range_list[ir]] = 1;
      }
      parallel_sys_routine( &parallel_post_node );
      st.post_node_in_range.clear();
      if ( ini.npost_node>0 ) {
        if      ( ini.post_node[1]==-AVERAGE )
          array_multiply( ini.post_node_result.data(), ini.post_node_result.data(),
            1./ini.npost_node, ini.post_node_length );
        else if ( ini.post_node[1]!=-SUM && ini.post_node[1]!=-MOMENT )
          db_error( POST_NODE, ipost );
          // post_node_factor (6.946), default 1
        double post_node_factor = 1.;
        db_get_if_exists( POST_NODE_FACTOR, ipost, &post_node_factor, ldum );
        array_multiply( ini.post_node_result.data(), ini.post_node_result.data(),
          post_node_factor, ini.post_node_length );
        db_put( POST_NODE_RESULT, ipost, ini.post_node_result.data(),
          ini.post_node_length );
      }
    }
  }

  post_count_data_volume();

  post_global();

  if ( task==YES ) post_integrate();

}

void parallel_post_point( void )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.post;
  long int element=0, length=0, max_element=0, name=0, inol=0, nnol=0, 
    inod=0, iloop=0, nloop=0, ithread=0, ldum=0, el[1+MNOL], nodes[MNOL],
    *next_of_loop=NULL;
  double coords[MNOL*MDIM], tmp_node_dof[MUKNWN], weight[MNOL];

  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_element>=0 ) {
    next_of_loop = get_new<long int>(1+max_element);
    parallel_sys_next_of_loop( next_of_loop, max_element, nloop, ithread );
    for ( iloop=0; iloop<nloop; iloop++ ) {
      element = next_of_loop[iloop];
      if ( element>max_element )
        break;
      else if ( element<st.post_found_element && db_active_index( ELEMENT,
          element, VERSION_NORMAL ) ) {
        if ( st.post_point_search_group>=0 ) {
          long int element_group = 0;
          db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
          if ( element_group!=st.post_point_search_group ) continue;
        }
        db_get( ELEMENT, element, el, length );
        name = el[0]; nnol = length - 1; array_move( &el[1], nodes, nnol );
        for ( inol=0; inol<nnol; inol++ ) {
          inod = nodes[inol];
          db_get( st.post_point_search_coord, inod, &coords[inol*ini.ndim], ldum );
        }
        if ( point_el( ini.post_point, coords, weight, name, nnol,
             st.post_point_search_eps ) ) {
          parallel_sys_lock();
          if ( element>st.post_found_element ) {
            parallel_sys_unlock();
            continue;
          }
          ini.post_found = 1;
          st.post_found_element = element;
          array_set( ini.post_point_dof, 0., ini.nuknwn );
          for ( inol=0; inol<nnol; inol++ ) {
            inod = nodes[inol];
            if ( db_active_index( NODE_DOF, inod, VERSION_NEW ) )
              db_get( NODE_DOF, inod, tmp_node_dof, ldum, VERSION_NEW );
            else
              db_get( NODE_DOF, inod, tmp_node_dof, ldum );
            array_multiply( tmp_node_dof, tmp_node_dof, weight[inol], ini.nuknwn );
            array_add( tmp_node_dof, ini.post_point_dof, ini.post_point_dof, ini.nuknwn );
          }
          parallel_sys_unlock();
        }
      }
    }
    delete[] next_of_loop;
  }

}

void parallel_post_node( void )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.post;
  long int inod=0, max_node=0, iloop=0, nloop=0, found=0,
    ithread=0, length=0, *next_of_loop=NULL;
  double rdum=0., ddum[MDIM], *coord=NULL;

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  next_of_loop = get_new<long int>(1+max_node);
  if ( max_node>=0 ) {
    for ( ;; ) {
      parallel_sys_next_of_loop( next_of_loop, max_node, nloop, ithread );
      for ( iloop=0; iloop<nloop; iloop++ ) {
        inod = next_of_loop[iloop];
        if ( inod>max_node )
          goto after_loop;
        else if ( db_active_index( ini.post_node[0], inod, VERSION_NORMAL ) ) {
          if      ( ini.post_node[2]>0 )
            found = inod==ini.post_node[2];
          else if ( ini.post_node[2]==-RA )
            found = !st.post_node_in_range.empty() && st.post_node_in_range[inod];
          else if ( ini.post_node[2]==-ALL )
            found = 1;
          else
            geometry( inod, ddum, &ini.post_node[2], found, rdum, ddum, rdum,
              ddum, NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
          if ( found ) {
            std::vector<double> work = db_get_vec<double>( ini.post_node[0], inod );
            length = work.size();
            parallel_sys_lock();
            ini.npost_node++;
            if ( ini.post_node[0]==-NODE_RHSIDE && ini.post_node[1]==-MOMENT ) {
              ini.post_node_length = MDIM;
              if ( (long int) ini.post_node_result.size()<ini.post_node_length )
                ini.post_node_result.resize( ini.post_node_length, 0. );
              coord = db_dbl( NODE, inod, VERSION_NORMAL );
              // C213: node_rhside holds one value per principal unknown
              // (npuknwn), so the force components start at the principal
              // index of velx, vel_indx/nder (as in area.cc); vel_indx+k*nder
              // is the node_dof offset and read past the force with
              // derivatives, and work[-1] without velocities (refused in
              // post_node before the loop)
              const long int fvel = ini.vel_indx/ini.nder;
              if ( ini.ndim>=3 ) {
                ini.post_node_result[1] -= work[fvel+2] * coord[0];
                ini.post_node_result[0] += work[fvel+2] * coord[1];
                ini.post_node_result[1] += work[fvel+0] * coord[2];
                ini.post_node_result[0] -= work[fvel+1] * coord[2];
              }
              if ( ini.ndim>=2 ) {
                ini.post_node_result[2] += work[fvel+1] * coord[0];
                ini.post_node_result[2] -= work[fvel+0] * coord[1];
              }
            }
            else {
              ini.post_node_length = length;
              if ( (long int) ini.post_node_result.size()<ini.post_node_length )
                ini.post_node_result.resize( ini.post_node_length, 0. );
              array_add( work.data(), ini.post_node_result.data(),
                ini.post_node_result.data(), ini.post_node_length );
            }
            parallel_sys_unlock();
          }
        }
      }
    }
  }
  after_loop:
  delete[] next_of_loop;
  return;
}

// post_node_rhside_fixed / _free (6.948, 6.949): the signed sum of
// node_rhside over the prescribed / free nodes, per principal dof.
// C182 (2026-12-11): the reported node_rhside of the incrementally
// recovered materi dofs. The GNU recovers the strain tensors (total,
// elastic, plastic, per-model plastic), f and work with the incremental
// lumped form (general.cc / materi.cc), so their node_rhside slot is the
// residual of that update (about 0). The Professional 02-08-2026 reports
// the absolute recovery numerator, the sum over the adjacent elements of
// their nodal values, as for the stress and kappa slots (2x2 quad4 mesh,
// elastic and von Mises: node_rhside = node_lhside * node_dof, node_lhside
// = number of elements). This sets those slots, after the step, to
// node_dof times the absolute stress-recovery denominator of the node
// (the stress slot of NODE_LHSIDE, the same weights). Only the reported
// values change: the solution never reads them again (bounda_time
// _until_force and post_node_rhside_ratio use principal dofs only).
// C184 (2026-12-12): the printed node_lhside of those slots is that
// denominator too (the incremental form left sum volume*weight/dt there),
// so node_rhside = node_lhside * node_dof holds for every recovered dof,
// as in the Professional.
void node_rhside_recovered_absolute( void )

{
  auto &ini = tn::current_run().init;
  long int inod=0, max_node=0, iuknwn=0, ipuknwn=0, ldum=0,
    dof_type[MUKNWN];

  if ( !ini.materi_stress || ini.stres_indx<0 || !stress_recovery_absolute ) return;
  if ( !db_get_if_exists( DOF_TYPE, 0, dof_type, ldum ) ) return;
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ||
         !db_active_index( NODE_RHSIDE, inod, VERSION_NORMAL ) ||
         !db_active_index( NODE_LHSIDE, inod, VERSION_NORMAL ) ) continue;
    double *node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
    double *node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
    double *node_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
    double denominator = node_lhside[ini.stres_indx/ini.nder];
    if ( denominator==0. ) continue;
    for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
      iuknwn = ipuknwn*ini.nder;
      long int t = dof_type[iuknwn];
      if ( t==-MATERI_STRAIN_TOTAL || t==-MATERI_STRAIN_ELASTI ||
           t==-MATERI_STRAIN_PLASTI || t==-MATERI_PLASTI_F ||
           t==-MATERI_WORK ||
           t==-MATERI_STRAIN_PLASTI_HARDSOIL ||
           t==-MATERI_STRAIN_PLASTI_CAP ||
           t==-MATERI_STRAIN_PLASTI_COMPRESSION ||
           t==-MATERI_STRAIN_PLASTI_DIPRISCO ||
           t==-MATERI_STRAIN_PLASTI_DRUCKPRAG ||
           t==-MATERI_STRAIN_PLASTI_CAMCLAY ||
           t==-MATERI_STRAIN_PLASTI_GENCAM_BONDED ||
           t==-MATERI_STRAIN_PLASTI_MOHR_COUL ||
           t==-MATERI_STRAIN_PLASTI_TENSION ||
           t==-MATERI_STRAIN_PLASTI_VONMISES )
      {
        node_rhside[ipuknwn] = node_dof[iuknwn] * denominator;
        node_lhside[ipuknwn] = denominator;
      }
    }
  }
}

// post_node_rhside_ratio (6.950): per principal dof the mean |node_rhside|
// of the free nodes over that of the fixed nodes (the mean free value when
// the fixed one is below EPS_RHSIDE_FIXED, and always with the method
// -post_node_rhside_free, 6.952); the largest over the dofs. Measured on
// the Professional 02-08-2026 (BACKLOG C110, owner 2026-11-05).
void post_node_rhside_fixed_free( void )

{
  auto &ini = tn::current_run().init;
  long int ipuknwn=0, iuknwn=0, inod=0, max_node=0, length=0, 
    length_unknowntypes=0, number=0, ldum=0, 
    node_bounded[MPUKNWN], dof_principal[MUKNWN], dof_type[MUKNWN],
    nfixed[MPUKNWN], nfree[MPUKNWN];
  double tmp=0., mean_fixed=0., mean_free=0., ratio=0.,
    post_node_rhside_ratio=0., post_node_rhside_free[MPUKNWN],
    post_node_rhside_fixed[MPUKNWN], abs_fixed[MPUKNWN], abs_free[MPUKNWN],
    *node_rhside=NULL;

  if ( ini.npuknwn>0 ) {
    array_set( post_node_rhside_fixed, 0., ini.npuknwn );
    array_set( post_node_rhside_free, 0., ini.npuknwn );
    array_set( abs_fixed, 0., ini.npuknwn );
    array_set( abs_free, 0., ini.npuknwn );
    array_set( nfixed, 0, ini.npuknwn );
    array_set( nfree, 0, ini.npuknwn );
    db_highest_index( NODE_RHSIDE, max_node, VERSION_NORMAL );
    db_get( DOF_PRINCIPAL, 0, dof_principal, ldum );
    db_get( DOF_TYPE, 0, dof_type, ldum );
    std::vector<long int> unknowntypes =
      db_get_vec_if_exists<long int>( POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES, 0 );
    if ( unknowntypes.empty() && ini.materi_velocity ) {
      // manual 6.951 (= Professional 02-08-2026): without the record and
      // with materi_velocity initialised only the velocity dofs count
      unknowntypes.push_back( -MATERI_VELOCITY );
    }
    length_unknowntypes = unknowntypes.size();
    long int ratio_method = 0;
    db_get_if_exists( POST_NODE_RHSIDE_RATIO_METHOD, 0, &ratio_method, ldum );
    if ( ratio_method!=0 && ratio_method!=-POST_NODE_RHSIDE_FREE )
      db_error( POST_NODE_RHSIDE_RATIO_METHOD, 0 );
    for ( inod=0; inod<=max_node; inod++ ) {
	    if ( db_active_index( NODE_RHSIDE, inod, VERSION_NORMAL ) ) {
        node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
        array_set( node_bounded, 0, ini.npuknwn );
        db_get_if_exists( NODE_BOUNDED, inod, node_bounded, ldum );
        for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
          iuknwn = ipuknwn*ini.nder;
          if ( dof_principal[iuknwn]>=0 ) {
            tmp = node_rhside[ipuknwn];
            if ( node_bounded[ipuknwn] ) {
              post_node_rhside_fixed[ipuknwn] += tmp;
              abs_fixed[ipuknwn] += scalar_dabs(tmp);
              nfixed[ipuknwn]++;
            }
            else {
              post_node_rhside_free[ipuknwn] += tmp;
              abs_free[ipuknwn] += scalar_dabs(tmp);
              nfree[ipuknwn]++;
            }
          }
        }
      }
    }
    db_put( POST_NODE_RHSIDE_FIXED, 0, post_node_rhside_fixed, 
      ini.npuknwn );
    db_put( POST_NODE_RHSIDE_FREE, 0, post_node_rhside_free, 
      ini.npuknwn );
    for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
      iuknwn = ipuknwn*ini.nder;
      if ( dof_principal[iuknwn]<0 ) continue;
      if ( length_unknowntypes>0 &&
           !array_member(unknowntypes.data(),dof_type[iuknwn],
             length_unknowntypes,number) ) continue;
      mean_free = nfree[ipuknwn]>0 ? abs_free[ipuknwn]/nfree[ipuknwn] : 0.;
      mean_fixed = nfixed[ipuknwn]>0 ? abs_fixed[ipuknwn]/nfixed[ipuknwn] : 0.;
      if ( ratio_method==-POST_NODE_RHSIDE_FREE || mean_fixed<EPS_RHSIDE_FIXED )
        ratio = mean_free;
      else
        ratio = mean_free/mean_fixed;
      if ( ratio>post_node_rhside_ratio ) post_node_rhside_ratio = ratio;
    }
    length = 1;
    db_put( POST_NODE_RHSIDE_RATIO, 0, &post_node_rhside_ratio, 
      length );
  }

}

void post_global( void )

{
  auto &ini = tn::current_run().init;
    long int ipost=0, npost=0, post_type=0, element=0, max_element=0,
    max_node=0, length=0, global_elements=0, global_nodes=0,
    global_unknown_number=0, element_empty=0, inod=0, ipuknwn=0, iuknwn=0,
    ldum=0, node_bounded[MUKNWN], dof_principal[MUKNWN];
    double element_mass=0., element_strainenergy=0.,
    global_mass=0., global_strainenergy=0.,
    element_volume=0., global_volume=0., 
    global_unknown_sum[MUKNWN], global_unknown_max[MUKNWN],
    global_unknown_average[MUKNWN], global_unknown_min[MUKNWN], node_dof[MUKNWN];
    
    if ( db_active_index( POST_GLOBAL, 0, VERSION_NORMAL ) ) {
        std::vector<long int> post_global =
          db_get_vec<long int>( POST_GLOBAL, 0 );
        npost = post_global.size();
        db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
        db_max_index( NODE, max_node, VERSION_NORMAL, GET );
        if ( max_element>=0 ) {
            for ( element=0; element<=max_element; element++ ) {
                element_empty = -NO;
                db_get_if_exists( ELEMENT_EMPTY, element, &element_empty,
                   ldum );
                if ( element_empty==-NO || element_empty==-FRONT ) {
                    if ( db_active_index( ELEMENT_MASS, element, VERSION_NORMAL ) ) {
                        db_get( ELEMENT_MASS, element, &element_mass,
                           ldum );
                        global_mass += element_mass;
                    }
                    if ( db_active_index( ELEMENT_STRAINENERGY, element, VERSION_NORMAL ) ) {
                        db_get( ELEMENT_STRAINENERGY, element, &element_strainenergy,
                           ldum );
                        global_strainenergy += element_strainenergy;
                    }
                    if ( db_active_index( ELEMENT_VOLUME, element, VERSION_NORMAL ) ) {
                        db_get( ELEMENT_VOLUME, element, &element_volume,
                           ldum );
                        global_volume += element_volume;
                    }
                    if ( db_active_index( ELEMENT, element, VERSION_NORMAL ) ) {
                        global_elements++;
                    }
                }
            }
        }
        if ( max_node>=0 ) {
            db_get_if_exists( DOF_PRINCIPAL, 0, dof_principal, ldum );
            array_set( global_unknown_sum, 0., ini.nuknwn );
            array_set( global_unknown_max, -EPS_LARGE, ini.nuknwn );
            array_set( global_unknown_min, +EPS_LARGE, ini.nuknwn );
            for ( inod=0; inod<=max_node; inod++ ) {
                if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
                    global_nodes++;
                    array_set( node_bounded, 0, ini.npuknwn );
                    db_get_if_exists( NODE_BOUNDED, inod, node_bounded, ldum );
                    db_get( NODE_DOF, inod, node_dof, ldum );
                    for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
                        iuknwn = ipuknwn*ini.nder;
                        if ( dof_principal[iuknwn]>=0 ) {
                            if ( !node_bounded[ipuknwn] ) global_unknown_number++;
                        }
                        global_unknown_sum[iuknwn] += node_dof[iuknwn];
                        if ( node_dof[iuknwn]>global_unknown_max[iuknwn] )
                            global_unknown_max[iuknwn] = node_dof[iuknwn];
                        if ( node_dof[iuknwn]<global_unknown_min[iuknwn] )
                            global_unknown_min[iuknwn] = node_dof[iuknwn];
                        /* calculate extreme values for derivatives */
                        { /* LOCAL_BLOCK */
                            int j;
                            for(j=0; j<ini.nder; j++) {
                                if ( node_dof[iuknwn+j]>global_unknown_max[iuknwn+j] )
                                    global_unknown_max[iuknwn+j] = node_dof[iuknwn+j];
                                if ( node_dof[iuknwn+j]<global_unknown_min[iuknwn+j] )
                                    global_unknown_min[iuknwn+j] = node_dof[iuknwn+j];
                            }
                        }  /* END_LOCAL_BLOCK */
                    }
                }
            }
        }
        for ( ipost=0; ipost<npost; ipost++ ) {
            post_type = post_global[ipost];
            length = ini.nuknwn;
            if ( post_type==-GLOBAL_UNKNOWN_AVERAGE && global_nodes>0 ) {
                array_multiply( global_unknown_sum, global_unknown_average,
                               1./global_nodes, length );
                db_put( -GLOBAL_UNKNOWN_AVERAGE, 0, global_unknown_average,
                   length );
            }
            if ( post_type==-GLOBAL_UNKNOWN_SUM ) db_put( -GLOBAL_UNKNOWN_SUM, 0, global_unknown_sum, length );
            if ( post_type==-GLOBAL_UNKNOWN_MAX ) db_put( -GLOBAL_UNKNOWN_MAX, 0, global_unknown_max, length );
            if ( post_type==-GLOBAL_UNKNOWN_MIN ) db_put( -GLOBAL_UNKNOWN_MIN, 0, global_unknown_min, length );
            length = 1;
            if ( post_type==-GLOBAL_MASS ) db_put( -GLOBAL_MASS, 0,
                                              &global_mass, length );
            if ( post_type==-GLOBAL_VOLUME ) db_put( -GLOBAL_VOLUME, 0,
                                                &global_volume, length );
            if ( post_type==-GLOBAL_ELEMENTS ) db_put( -GLOBAL_ELEMENTS, 0,
                                                  &global_elements, length );
            if ( post_type==-GLOBAL_NODES ) db_put( -GLOBAL_NODES, 0, &global_nodes, length );
            if ( post_type==-GLOBAL_UNKNOWN_NUMBER ) db_put( -GLOBAL_UNKNOWN_NUMBER, 0,
                                                        &global_unknown_number, length );
            if ( post_type==-GLOBAL_STRAINENERGY ) db_put( -GLOBAL_STRAINENERGY, 0,
                                                      &global_strainenergy, length );
        }
    }
}

// post_force_edge_summed_calculate - the Professional post_global item
// -post_force_edge_summed (manual 6.936): "total force following from
// -force_edge integrated over edges in x,y,z directions",
// number_of_space_dimensions values, stored in the flat record
// post_force_edge_summed (no index). The Professional computes it when
// post_global is -yes (the default); the GNU computes it ON DEMAND -
// when a target_item or a control_print asks for it (the corpus
// elasti6 checks target_item -post_force_edge_summed 0 1 = 10: the
// total vertical force 1.0*10 on the top edge).
//
// The integration mirrors the load assembly of area()
// (force_element_edge): for every element side whose nodes ALL lie on
// the record's geometry entity (or in its node list) and that passes
// the element/group/side/node restrictions, the total force vector
// accumulates, per side node,
//     w_lobatto * ar * load * factor * node_factor * values[dir]
// with the SAME quadrature that distributes the traction to the nodes
// (2D: side length x Lobatto; 3D: face area via triangle fan x tensor
// Lobatto) - so the summed value is exactly the total force the
// record applies. time/load factor: force_element_edge_time /
// _sine / _time_file, default 1; spatial factor:
// force_element_edge_factor (multi_linear_factor_x included via
// force_factor()).
static long int post_fee_border_tria3[] = { 0, 1,  1, 2,  2, 0 };
static long int post_fee_border_tria6[] = { 0, 1, 2,  2, 4, 5,  5, 3, 0 };
static long int post_fee_border_quad4[] = { 0, 1,  1, 3,  3, 2,  2, 0 };
static long int post_fee_border_quad9[] = { 0, 1, 2,  2, 5, 8,  8, 7, 6,  6, 3, 0 };
// continuum quad6 (C131): the two 3-node xi sides, then the two 2-node
// eta sides in a second pass (same tables and order as area.cc)
static long int post_fee_border_quad6_xi[] = { 0, 1, 2,  5, 4, 3 };
static long int post_fee_border_quad6_eta[] = { 2, 5,  3, 0 };
static long int post_fee_border_quad16[] =
  { 0, 1, 2, 3,  3, 7, 11, 15,  15, 14, 13, 12,  12, 8, 4, 0 };
static long int post_fee_border_tet4[] =
  { 0, 1, 2,  0, 1, 3,  0, 2, 3,  1, 2, 3 };
static long int post_fee_border_hex8[] =
  { 0, 1, 2, 3,  4, 5, 6, 7,  0, 1, 4, 5,  1, 3, 5, 7,
    2, 3, 6, 7,  0, 2, 4, 6 };
static long int post_fee_border_hex27[] =
  { 0, 1, 2, 3, 4, 5, 6, 7, 8,  18, 19, 20, 21, 22, 23, 24, 25, 26,
    0, 1, 2, 9, 10, 11, 18, 19, 20,  2, 5, 8, 11, 14, 17, 20, 23, 26,
    6, 7, 8, 15, 16, 17, 24, 25, 26,  0, 3, 6, 9, 12, 15, 18, 21, 24 };

void post_force_edge_summed_calculate( void )

{
  auto &ini = tn::current_run().init;
  long int i=0, j=0, inod=0, inol=0, iside=0, nside=0, nnol_side=0,
    inol_side=0, ind=0, imax=0, element=0, max_element=0, length=0,
    ldum=0, nnod=0, nnol=0, name=0, requested=0, found=0, swit=0,
    nfreq=0, ifreq=0, el[1+MNOL], nodes[MNOL],
    *area_int=NULL, *sides=NULL,
    dof_principal[MUKNWN];
  double values[DATA_ITEM_SIZE], total[MDIM], coord[MDIM],
    load=0., factor=0., node_factor=0., ar=0., time_start=0., time_end=0.,
    time_current=0., dtime=0., time_total=0., frequency=0., amplitude=0.,
    w[MNOL], normal_tmp[MDIM], rdum=0., geom_work[MDIM],
    iso_l[MNOL],
    wt_l[MNOL], *force_time_tab=NULL, *sine_tab=NULL, *force_vals=NULL,
    vec[MDIM];
  long int geometry_entity[DATA_ITEM_SIZE];

  swit = set_swit(-1,-1,"post_force_edge_summed_calculate");
  if ( swit ) pri( "In routine POST_FORCE_EDGE_SUMMED_CALCULATE" );

  // on demand: any target_item or control_print asking for the item
  requested = post_item_requested( POST_FORCE_EDGE_SUMMED );
  if ( !requested ) return;

  array_set( total, 0., MDIM );
  db_get_if_exists( DOF_PRINCIPAL, 0, dof_principal, ldum );
  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  db_get_if_exists( DTIME, 0, &dtime, ldum, VERSION_NEW );
  time_total = time_current + dtime;

  db_highest_index( ELEMENT, max_element, VERSION_NORMAL );

  db_max_index( FORCE_ELEMENT_EDGE, imax, VERSION_NORMAL, GET );
  for ( ind=0; ind<=imax; ind++ ) {
    if ( !db_active_index( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL ) )
      continue;
    force_vals = db_dbl( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL );
    length = db_len( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL );
    if ( length>DATA_ITEM_SIZE ) length = DATA_ITEM_SIZE;
    for ( i=0; i<length; i++ ) values[i] = force_vals[i];

    // the "area" record: node list (area[0]>0) or geometry entity
    area_int = db_int( FORCE_ELEMENT_EDGE_GEOMETRY, ind, VERSION_NORMAL );
    nnod = db_len( FORCE_ELEMENT_EDGE_GEOMETRY, ind, VERSION_NORMAL );
    if ( area_int[0]>0 ) {
      // node list: the load applies to the element sides whose nodes
      // are all members of the list
      geometry_entity[0] = 0;
    }
    else {
      geometry_entity[0] = area_int[0];
      geometry_entity[1] = area_int[1];
      if ( geometry_entity[0]>=0 ||
           db_data_class(geometry_entity[0])!=GEOMETRY ) continue;
    }

    // load factor over time (same resolution order as area(): sine,
    // time table, time file, default 1)
    load = 1.;
    if ( db_active_index( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL ) ) {
      sine_tab = db_dbl( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL );
      // Professional manual 6.465 (force_edge_sine): index start_time
      // end_time freq_0 amp_0 ... (mirror of the area() consumer).
      nfreq = ( db_len( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL ) - 2 ) / 2;
      time_start = sine_tab[0];
      time_end = sine_tab[1];
      load = 0.;
      if ( time_total>time_start && time_total<=time_end ) {
        for ( ifreq=0; ifreq<nfreq; ifreq++ ) {
          frequency = sine_tab[2+ifreq*2+0];
          amplitude  = sine_tab[2+ifreq*2+1];
          load += sine_term( frequency, amplitude, time_total );
        }
      }
    }
    else if ( db_active_index( FORCE_ELEMENT_EDGE_TIME, ind, VERSION_NORMAL ) ) {
      force_time_tab = db_dbl( FORCE_ELEMENT_EDGE_TIME, ind, VERSION_NORMAL );
      length = db_len( FORCE_ELEMENT_EDGE_TIME, ind, VERSION_NORMAL );
      load = 0.;
      force_time( force_time_tab, "FORCE_ELEMENT_EDGE_TIME", length, load );
    }
    else if ( db_active_index( FORCE_ELEMENT_EDGE_TIME_FILE, ind,
        VERSION_NORMAL ) ) {
      long int force_time_file = 0;
      db_get_if_exists( FORCE_ELEMENT_EDGE_TIME_FILE, ind, &force_time_file,
        ldum );
      if ( force_time_file==-YES ) {
        load = 0.;
        force_time_file_apply( ind, FORCE_ELEMENT_EDGE_TIME_FILE, load );
      }
    }

    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db_get( ELEMENT, element, el, length );
      name = el[0]; nnol = length - 1;
      for ( inol=0; inol<nnol; inol++ ) nodes[inol] = el[1+inol];
      nside = 0; sides = NULL;
      if      ( name==-TRIA3 ) { nside = 3; nnol_side = 2; sides = post_fee_border_tria3; }
      else if ( name==-TRIA6 ) { nside = 3; nnol_side = 3; sides = post_fee_border_tria6; }
      else if ( name==-QUAD4 ) { nside = 4; nnol_side = 2; sides = post_fee_border_quad4; }
      else if ( name==-QUAD9 ) { nside = 4; nnol_side = 3; sides = post_fee_border_quad9; }
      else if ( name==-QUAD6 ) { nside = 2; nnol_side = 3; sides = post_fee_border_quad6_xi; }
      else if ( name==-QUAD16 ){ nside = 4; nnol_side = 4; sides = post_fee_border_quad16; }
      else if ( name==-TET4  ) { nside = 4; nnol_side = 3; sides = post_fee_border_tet4; }
      else if ( name==-HEX8  ) { nside = 6; nnol_side = 4; sides = post_fee_border_hex8; }
      else if ( name==-HEX27 ) { nside = 6; nnol_side = 9; sides = post_fee_border_hex27; }
      if ( !sides ) continue;

      // element-level restrictions (same companion order as area.cc)
      long int grp = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &grp, ldum );
      // an interface quad6 carries no edge load
      if ( name==-QUAD6 && db_active_index( GROUP_INTERFACE, grp,
          VERSION_NORMAL ) ) continue;
      if ( db_active_index( FORCE_ELEMENT_EDGE_ELEMENT, ind, VERSION_NORMAL ) ) {
        std::vector<long int> elt =
          db_get_vec<long int>( FORCE_ELEMENT_EDGE_ELEMENT, ind );
        if ( !array_member( elt.data(), element, elt.size(), ldum ) ) continue;
      }
      if ( db_active_index( FORCE_ELEMENT_EDGE_ELEMENT_GROUP, ind,
          VERSION_NORMAL ) ) {
        std::vector<long int> gl =
          db_get_vec<long int>( FORCE_ELEMENT_EDGE_ELEMENT_GROUP, ind );
        if ( !array_member( gl.data(), grp, gl.size(), ldum ) ) continue;
      }

      long int npass = ( name==-QUAD6 ) ? 2 : 1;
      for ( long int ipass=0; ipass<npass; ipass++ ) {
      if ( ipass==1 ) {
        sides = post_fee_border_quad6_eta; nside = 2; nnol_side = 2;
      }
      for ( iside=0; iside<nside; iside++ ) {
        // side in the geometry / node list: EVERY side node must match
        found = 1;
        for ( inol_side=0; inol_side<nnol_side && found; inol_side++ ) {
          inol = sides[iside*nnol_side + inol_side];
          inod = nodes[inol];
          if ( geometry_entity[0]==0 ) {
            if ( !array_member( area_int, inod, nnod, ldum ) ) found = 0;
          }
          else {
            geometry( inod, geom_work, geometry_entity, found, rdum,
              normal_tmp, rdum, geom_work, NODE_START_REFINED, PROJECT_EXACT,
              VERSION_NORMAL );
          }
        }
        if ( !found ) continue;
        if ( db_active_index( FORCE_ELEMENT_EDGE_ELEMENT_SIDE, ind,
            VERSION_NORMAL ) ) {
          std::vector<long int> ss =
            db_get_vec<long int>( FORCE_ELEMENT_EDGE_ELEMENT_SIDE, ind );
          long int length_ss = ss.size(), ok_side = 0;
          for ( i=0; i+1<length_ss; i+=2 )
            if ( ss[i]==element && ss[i+1]==iside+1 ) ok_side = 1;
          if ( !ok_side ) continue;
        }

        // edge/face measure of the side (same quadrature as area())
        ar = 0.;
        array_set( w, 0., MNOL );
        if ( ini.ndim==2 ) {
          double *c0 = db_dbl( NODE, nodes[sides[iside*nnol_side+0]],
            VERSION_NORMAL );
          double *c1 = db_dbl( NODE, nodes[sides[iside*nnol_side+nnol_side-1]],
            VERSION_NORMAL );
          for ( i=0; i<ini.ndim; i++ ) vec[i] = c1[i] - c0[i];
          ar = array_size( vec, ini.ndim );
          integration_lobatto( nnol_side, iso_l, w );
        }
        else {
          assert( ini.ndim==3 );
          if ( name==-TET4 ) {
            double *c0 = db_dbl( NODE, nodes[sides[iside*3+0]], VERSION_NORMAL );
            double *c1 = db_dbl( NODE, nodes[sides[iside*3+1]], VERSION_NORMAL );
            double *c2 = db_dbl( NODE, nodes[sides[iside*3+2]], VERSION_NORMAL );
            double a=0., b=0., c=0.;
            for ( i=0; i<3; i++ ) {
              vec[i] = c1[i]-c0[i]; a += vec[i]*vec[i];
              vec[i] = c2[i]-c0[i]; b += vec[i]*vec[i];
              vec[i] = c2[i]-c1[i]; c += vec[i]*vec[i];
            }
            a = sqrt(a); b = sqrt(b); c = sqrt(c);
            ar = sqrt( (a+b+c)*(a+b-c)*(a-b+c)*(-a+b+c)/16 );
            w[0] = w[1] = w[2] = 1./3.;
          }
          else {
            long int ind1 = ( name==-HEX8 ) ? 1 : 2;
            long int ind2 = ( name==-HEX8 ) ? 2 : 6;
            long int nq  = ( name==-HEX8 ) ? 2 : 3;
            double *f0 = db_dbl( NODE, nodes[sides[iside*nnol_side+0]], VERSION_NORMAL );
            double *f1 = db_dbl( NODE, nodes[sides[iside*nnol_side+ind1]], VERSION_NORMAL );
            double *f2 = db_dbl( NODE, nodes[sides[iside*nnol_side+ind2]], VERSION_NORMAL );
            double *f3 = db_dbl( NODE, nodes[sides[iside*nnol_side+nnol_side-1]], VERSION_NORMAL );
            ar = triangle_area( f0, f1, f2 ) + triangle_area( f1, f2, f3 );
            integration_lobatto( nq, iso_l, wt_l );
            for ( j=0; j<nq; j++ )
              for ( i=0; i<nq; i++ ) w[j*nq+i] = wt_l[i]*wt_l[j];
          }
        }

        for ( inol_side=0; inol_side<nnol_side; inol_side++ ) {
          inol = sides[iside*nnol_side + inol_side];
          inod = nodes[inol];
          // node-level restriction + factor + per-node factor
          if ( db_active_index( FORCE_ELEMENT_EDGE_NODE, ind,
              VERSION_NORMAL ) ) {
            std::vector<long int> nds =
              db_get_vec<long int>( FORCE_ELEMENT_EDGE_NODE, ind );
            if ( !array_member( nds.data(), inod, nds.size(), ldum ) ) continue;
          }
          if ( db_active_index( FORCE_ELEMENT_EDGE_ELEMENT_NODE, ind,
              VERSION_NORMAL ) ) {
            std::vector<long int> en =
              db_get_vec<long int>( FORCE_ELEMENT_EDGE_ELEMENT_NODE, ind );
            long int length_en = en.size(), ok_en = 0;
            if ( en[0]==element )
              for ( i=1; i<length_en; i++ )
                if ( en[i]==inol ) ok_en = 1;
            if ( !ok_en ) continue;
          }
          db_get( NODE, inod, coord, ini.ndim );
          node_factor = 1.;
          if ( db_active_index( FORCE_ELEMENT_EDGE_NODE_FACTOR, ind,
              VERSION_NORMAL ) ) {
            std::vector<double> nf_vals =
              db_get_vec<double>( FORCE_ELEMENT_EDGE_NODE_FACTOR, ind );
            long int length_nf = nf_vals.size();
            if ( (long int)nf_vals[0]==element )
              for ( j=0; j+1<length_nf; j++ )
                if ( j==inol ) node_factor = nf_vals[j+1];
          }
          force_factor( FORCE_ELEMENT_EDGE_FACTOR, ind, coord, factor );
          // map the record values onto the space directions via the
          // principal unknowns (the same loop as the area() assembly)
          long int iprinc = 0;
          double nf = w[inol_side] * ar * load * factor * node_factor;
          for ( long int ipuknwn=0; ipuknwn<ini.npuknwn && iprinc<length;
              ipuknwn++ ) {
            long int iuknwn = ipuknwn*ini.nder;
            if ( dof_principal[iuknwn]>=0 ) {
              if ( iprinc<ini.ndim ) total[iprinc] += nf * values[iprinc];
              iprinc++;
            }
          }
        }
      }
      }
    }
  }
  length = ini.ndim;
  db_put( POST_FORCE_EDGE_SUMMED, 0, total, length );

  if ( swit ) pri( "Out function POST_FORCE_EDGE_SUMMED_CALCULATE" );
}

void post_integrate( void )
 
{
  auto &ini = tn::current_run().init;
  long int ipost=0, max_post=0, data_item_name=0, data_item_index=0, 
    data_item_number=0, length=0, number=0, ldum=0, 
    post_integrate[3], dof_label[MUKNWN];
  double dtime=0., post_integrate_result=0.;
  std::vector<double> dval;

  db_get_if_exists( DTIME, 0, &dtime, ldum );
  db_get_if_exists( DOF_LABEL, 0, dof_label, ldum );
  db_max_index( POST_INTEGRATE, max_post, VERSION_NORMAL, GET );
  for ( ipost=0; ipost<=max_post; ipost++ ) {
    if ( db_active_index( POST_INTEGRATE, ipost, VERSION_NORMAL ) ) {
      db_get( POST_INTEGRATE, ipost, post_integrate, ldum );
      data_item_name = post_integrate[0];
      data_item_index = post_integrate[1];
      data_item_number = post_integrate[2];
// C54 (F4 T6f LOW queue Q4): the run-time record name is read into a
      // DOUBLE buffer with a 1-value integer dummy; an INTEGER record would
      // overflow the dummy, so it is an input error.
      if ( db_type(data_item_name)!=DOUBLE_PRECISION ) {
        pri( "Error: a DOUBLE PRECISION data item is required here, not the INTEGER item", db_name(data_item_name) );
        db_error( POST_INTEGRATE, ipost );
      }
      if ( db_active_index( data_item_name, data_item_index, VERSION_NORMAL ) ) {
        if ( data_item_number<0 ) {
          array_member(dof_label,data_item_number,ini.nuknwn,number);
          if ( db_len(data_item_name,data_item_index,VERSION_NORMAL)==ini.npuknwn )
            data_item_number = number / ini.nder;
        }
        post_integrate_result = 0.;
        db_get_if_exists( POST_INTEGRATE_RESULT, ipost, &post_integrate_result, ldum );
        dval = db_get_vec<double>( data_item_name, data_item_index );
          // C209 T5: a number beyond the record read past it before
        if ( data_item_number<0 || data_item_number>=(long int) dval.size() )
          db_error( POST_INTEGRATE, ipost );
        post_integrate_result += dval[data_item_number] * dtime;
        length = 1;
        db_put( POST_INTEGRATE_RESULT, ipost, &post_integrate_result, length );
      }
    }
  }
}                          
