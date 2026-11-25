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

// History file name of the Professional 02-08-2026 (BACKLOG C90, owner
// decision 2026-11-25): <prefix><record>[_<index>][_<item>].his, where
// <item> is the dof name (-node_dof 4 -disy -> node_dof_4_disy.his) or
// the number (-node 2 0 -> node_2_0.his). The index is left out for a
// record without index (time_current.his) and the number for a record of
// length 1 (element_group_1.his, node_2.his in 1D).
static void print_history_filename( char filename[], const char prefix[],
  long int data_item_name, long int data_item_index, long int item )

{
  char str[MCHAR];

  strcpy( filename, prefix );
  strcat( filename, db_name(labs(data_item_name)) );
  if ( !db_no_index(data_item_name) ) {
    strcat( filename, "_" );
    strcat( filename, long_to_a(data_item_index,str) );
  }
  if ( item<0 ) {
    strcat( filename, "_" );
    strcat( filename, db_name(labs(item)) );
  }
  else if ( !( db_active_index(data_item_name,data_item_index,VERSION_NORMAL) &&
               db_len(data_item_name,data_item_index,VERSION_NORMAL)==1 ) ) {
    strcat( filename, "_" );
    strcat( filename, long_to_a(item,str) );
  }
  strcat( filename, ".his" );
}

// One history line "time value" in the Professional %.12e format.
static void print_history_line( const char filename[], double time,
  double value )

{
  FILE *fp = fopen( filename, "a" );
  if ( fp==NULL ) return;
  fprintf( fp, "%.12e %.12e\n", time, value );
  fclose( fp );
}

void print_history( long int ival[], long int nval )

{
  long int data_item_name=0, data_item_index=0, iset=0, nset=0,
    number=0, len=0, icontrol=0, swit=0, ldum=0, 
    idum[1], *idat=NULL, *dof_label=NULL;
  double time_current=0., ddum[1], *ddat=NULL, factor=1., *factor_d=NULL;
  char str[MCHAR], filename[MCHAR];

  swit = set_swit(-1,-1,"print_history");
  if ( swit ) pri( "In routine PRINT_HISTORY" );

  idat = get_new_int(DATA_ITEM_SIZE);
  dof_label = get_new_int(MUKNWN);
  ddat = get_new_dbl(DATA_ITEM_SIZE);

  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET );
  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
  nset = nval / 3;

  // control_print_history_relative_time (manual Professional 6.322): the
  // time printed in the history files is time_current - tr (relative time
  // axis). Applies to the same icontrol as control_print_history.
  {
    double time_relative=0.;
    db( CONTROL_PRINT_HISTORY_RELATIVE_TIME, icontrol, idum, &time_relative,
      ldum, VERSION_NORMAL, GET_IF_EXISTS );
    time_current -= time_relative;
  }

  // multiplication factors for the printed data values
  if ( db_active_index( CONTROL_PRINT_HISTORY_FACTOR, icontrol,
      VERSION_NORMAL ) ) {
    factor_d = get_new_dbl(DATA_ITEM_SIZE);
    array_set( factor_d, 1., DATA_ITEM_SIZE );
    db( CONTROL_PRINT_HISTORY_FACTOR, icontrol, idum, factor_d,
      ldum, VERSION_NORMAL, GET );
  }

  for ( iset=0; iset<nset; iset++ ) {

    data_item_name = ival[iset*3+0];
    data_item_index = labs(ival[iset*3+1]);
    if ( ival[iset*3+2]<0 ) {
      array_member(dof_label,ival[iset*3+2],nuknwn,number);
      if ( db_active_index(data_item_name,data_item_index,VERSION_NORMAL) &&
           db_len(data_item_name,data_item_index,VERSION_NORMAL)==npuknwn ) 
        number /= nder;
    }
    else
      number = ival[iset*3+2];

    print_history_filename( filename, "", data_item_name, data_item_index,
      ival[iset*3+2] );

    if ( db_active_index( data_item_name, data_item_index, VERSION_NORMAL ) ) {
      factor = ( factor_d ? factor_d[iset] : 1. );
      if ( db_type(data_item_name)==INTEGER ) {
        db( data_item_name, data_item_index, idat, ddum, len, VERSION_NORMAL, GET );
        if ( number<0 || number>len-1 )
          db_error( CONTROL_PRINT_HISTORY, icontrol );
        print_history_line( filename, time_current,
          (double)(long int)(factor*idat[number]) );
      }
      else {
        db( data_item_name, data_item_index, idum, ddat, len, VERSION_NORMAL, GET );
        if ( number<0 || number>len-1 )
          db_error( CONTROL_PRINT_HISTORY, icontrol );
        print_history_line( filename, time_current, factor*ddat[number] );
      }
    }

  }

  delete[] idat;
  delete[] dof_label;
  delete[] ddat;
  if ( factor_d ) delete[] factor_d;

  if ( swit ) pri( "Out routine PRINT_HISTORY" );
}

// print_history_smooth - control_print_history_smooth.
// Smooths the data values printed by control_print_history (same index)
// by averaging the last N values (moving average). Each smooth_N value
// applies to the corresponding data value of control_print_history; a
// single value applies to all. Results are written to a separate history
// file whose name starts with "smooth".
void print_history_smooth( long int ival[], long int nval )

{
  long int data_item_name=0, data_item_index=0, iset=0, nset=0,
    number=0, len=0, icontrol=0, swit=0, ldum=0, smooth=1, nsmooth=0,
    idum[1], *idat=NULL, *dof_label=NULL, *smooth_d=NULL;
  double time_current=0., ddum[1], *ddat=NULL;
  char str[MCHAR], filename[MCHAR];

  // persistent buffers of the last values per history set
  static double* smooth_buf[DATA_ITEM_SIZE];
  static long int smooth_count[DATA_ITEM_SIZE];
  static long int smooth_n[DATA_ITEM_SIZE];
  static int smooth_buf_init=0;

  swit = set_swit(-1,-1,"print_history_smooth");
  if ( swit ) pri( "In routine PRINT_HISTORY_SMOOTH" );

  idat = get_new_int(DATA_ITEM_SIZE);
  dof_label = get_new_int(MUKNWN);
  ddat = get_new_dbl(DATA_ITEM_SIZE);

  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET );
  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
  nset = nval / 3;

  // control_print_history_relative_time (manual Professional 6.322): the
  // time printed in the history files is time_current - tr. The smoothed
  // history file shares the same relative time axis.
  {
    double time_relative=0.;
    db( CONTROL_PRINT_HISTORY_RELATIVE_TIME, icontrol, idum, &time_relative,
      ldum, VERSION_NORMAL, GET_IF_EXISTS );
    time_current -= time_relative;
  }

  // smooth window sizes: one per data value, or a single value for all
  if ( db_active_index( CONTROL_PRINT_HISTORY_SMOOTH, icontrol,
      VERSION_NORMAL ) ) {
    smooth_d = get_new_int(DATA_ITEM_SIZE);
    db( CONTROL_PRINT_HISTORY_SMOOTH, icontrol, smooth_d, ddum,
      ldum, VERSION_NORMAL, GET );
    nsmooth = ( ldum>0 ) ? ldum : 0;
  }
  if ( nsmooth<=0 ) {
    if ( swit ) pri( "control_print_history_smooth: no data" );
    delete[] idat; delete[] dof_label; delete[] ddat;
    if ( smooth_d ) delete[] smooth_d;
    return;
  }

  if ( !smooth_buf_init ) {
    for ( long int k=0; k<DATA_ITEM_SIZE; k++ ) {
      smooth_buf[k] = NULL;
      smooth_count[k] = 0;
      smooth_n[k] = 1;
    }
    smooth_buf_init = 1;
  }

  for ( iset=0; iset<nset; iset++ ) {

    // window for this set: explicit value or the single value for all
    smooth = ( nsmooth>=nset ) ? smooth_d[iset] : smooth_d[0];
    if ( smooth<1 ) smooth = 1;
    if ( smooth>DATA_ITEM_SIZE ) smooth = DATA_ITEM_SIZE;

    data_item_name = ival[iset*3+0];
    data_item_index = labs(ival[iset*3+1]);
    if ( ival[iset*3+2]<0 ) {
      array_member(dof_label,ival[iset*3+2],nuknwn,number);
      if ( db_active_index(data_item_name,data_item_index,VERSION_NORMAL) &&
           db_len(data_item_name,data_item_index,VERSION_NORMAL)==npuknwn ) 
        number /= nder;
    }
    else
      number = ival[iset*3+2];

    print_history_filename( filename, "smooth_", data_item_name,
      data_item_index, ival[iset*3+2] );

    if ( !db_active_index( data_item_name, data_item_index, VERSION_NORMAL ) )
      continue;
    // the Professional 02-08-2026 writes no smoothed history of an
    // integer record (element_1_1 gets no smooth_element_1_1.his)
    if ( db_type(data_item_name)==INTEGER ) continue;

    // buffer for this set (allocate/reallocate on window change)
    if ( smooth_buf[iset]==NULL || smooth_n[iset]!=smooth ) {
      if ( smooth_buf[iset] ) delete[] smooth_buf[iset];
      smooth_buf[iset] = get_new_dbl(smooth);
      smooth_n[iset] = smooth;
      smooth_count[iset] = 0;
    }

    double value = 0.;
    if ( db_type(data_item_name)==INTEGER ) {
      db( data_item_name, data_item_index, idat, ddum, len, VERSION_NORMAL, GET );
      if ( number<0 || number>len-1 )
        db_error( CONTROL_PRINT_HISTORY_SMOOTH, icontrol );
      value = (double)idat[number];
    }
    else {
      db( data_item_name, data_item_index, idum, ddat, len, VERSION_NORMAL, GET );
      if ( number<0 || number>len-1 )
        db_error( CONTROL_PRINT_HISTORY_SMOOTH, icontrol );
      value = ddat[number];
    }

    // ring buffer
    long int idx = smooth_count[iset] % smooth;
    smooth_buf[iset][idx] = value;
    smooth_count[iset]++;
    long int nbuf = ( smooth_count[iset]<smooth ) ? smooth_count[iset] : smooth;
    double sum=0.;
    for ( long int k=0; k<nbuf; k++ ) sum += smooth_buf[iset][k];
    double avg = sum / ((double) nbuf);

    print_history_line( filename, time_current, avg );
  }

  delete[] idat;
  delete[] dof_label;
  delete[] ddat;
  if ( smooth_d ) delete[] smooth_d;

  if ( swit ) pri( "Out routine PRINT_HISTORY_SMOOTH" );
}

// print_dof_smooth_apply - control_print_dof_smooth_dof (manual
// Professional 6.271) + control_print_dof_smooth_n (6.272): nodal
// smoothing of the values printed by control_print_dof, computed BEFORE
// the lines are written. Each pass replaces the value of a node by the
// average of the values of its NEIGHBOUR nodes (nodes connected to it by
// at least one element; the node itself is NOT part of the average --
// documented decision, see manual-developer). The number of passes comes
// from control_print_dof_smooth_n (default 10). With -all every dof
// component is smoothed; otherwise the listed dof labels (e.g. -velx).
// smooth_field, when the routine returns 1, holds (max_node+1)*nuknwn
// doubles indexed [position*nuknwn+component]; the caller prints those
// values instead of the raw node_dof values. Nodes without an active
// NODE_DOF record are not smoothed (value 0.0; in practice every node
// has one).
static long int print_dof_smooth_apply( long int icontrol, long int /*max_node*/,
  long int nuknwn_, double *smooth_field )

{
  long int ldum=0, nsmooth=10, nval=0, iv=0, ncomp=0, ic=0, inod=0,
    pos=0, npos=0, max_node_raw=0, element=0, max_element=0, length=0,
    nnol=0, i=0, j=0, u=0, v=0, upos=0, vpos=0, nedge=0, edge=0,
    pass=0, *smooth_dof=NULL, *dof_label=NULL, *pos2orig=NULL,
    *orig2pos=NULL, *el=NULL, *nodes=NULL, *head=NULL, *to=NULL,
    *next_edge=NULL;
  double ddum[1], *tmp=NULL;

  // not an error: without the record no smoothing
  if ( !db_active_index( CONTROL_PRINT_DOF_SMOOTH_DOF, icontrol,
       VERSION_NORMAL ) ) return 0;
  smooth_dof = get_new_int(DATA_ITEM_SIZE);
  db( CONTROL_PRINT_DOF_SMOOTH_DOF, icontrol, smooth_dof, ddum, nval,
    VERSION_NORMAL, GET );
  if ( nval<=0 ) { delete[] smooth_dof; return 0; }
  db( CONTROL_PRINT_DOF_SMOOTH_N, icontrol, &nsmooth, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );
  if ( nsmooth<1 ) db_error( CONTROL_PRINT_DOF_SMOOTH_N, icontrol );

  // selected components: -all or the listed dof labels
  dof_label = get_new_int(MUKNWN);
  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  long int *comp = get_new_int(nuknwn_);
  for ( iv=0; iv<nval; iv++ ) {
    if ( smooth_dof[iv]==-ALL ) {
      for ( ic=0; ic<nuknwn_; ic++ ) comp[ncomp++] = ic;
      break;
    }
    else {
      long int idx=0;
      if ( array_member( dof_label, smooth_dof[iv], nuknwn_, idx ) &&
           ncomp<nuknwn_ ) comp[ncomp++] = idx;
    }
  }
  if ( ncomp==0 ) {
    delete[] smooth_dof; delete[] dof_label; delete[] comp;
    return 0;
  }

  // position mapping: position p <-> p-th active node (ascending), the
  // same order that renumbering() produced for VERSION_PRINT
  db_max_index( NODE, max_node_raw, VERSION_NORMAL, GET );
  pos2orig = get_new_int(max_node_raw+1);
  orig2pos = get_new_int(max_node_raw+1);
  array_set( orig2pos, -1, max_node_raw+1 );
  for ( inod=0; inod<=max_node_raw; inod++ ) {
    if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
      pos2orig[npos] = inod;
      orig2pos[inod] = npos++;
    }
  }
  if ( npos==0 ) {
    delete[] smooth_dof; delete[] dof_label; delete[] comp;
    delete[] pos2orig; delete[] orig2pos;
    return 0;
  }

  // element connectivity (VERSION_NORMAL; elements do not change within
  // a step): count the undirected node pairs, then fill the adjacency
  // lists (head/to/next_edge, indexed by position)
  el = get_new_int(MAXIMUM_NODE+1);
  nodes = get_new_int(MAXIMUM_NODE);
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    nnol = length - 1;
    if ( nnol>MAXIMUM_NODE ) nnol = MAXIMUM_NODE;
    array_move( &el[1], nodes, nnol );
    for ( i=0; i<nnol; i++ )
      for ( j=i+1; j<nnol; j++ )
        if ( nodes[i]!=nodes[j] ) nedge += 2;
  }
  head = get_new_int(npos);
  array_set( head, -1, npos );
  to = get_new_int(nedge);
  next_edge = get_new_int(nedge);
  edge = 0;
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    nnol = length - 1;
    if ( nnol>MAXIMUM_NODE ) nnol = MAXIMUM_NODE;
    array_move( &el[1], nodes, nnol );
    for ( i=0; i<nnol; i++ ) {
      for ( j=i+1; j<nnol; j++ ) {
        if ( nodes[i]==nodes[j] ) continue;
        u = nodes[i]; v = nodes[j];
        if ( u<0 || u>max_node_raw || v<0 || v>max_node_raw ) continue;
        upos = orig2pos[u]; vpos = orig2pos[v];
        if ( upos<0 || vpos<0 ) continue;
        to[edge] = vpos; next_edge[edge] = head[upos]; head[upos] = edge; edge++;
        to[edge] = upos; next_edge[edge] = head[vpos]; head[vpos] = edge; edge++;
      }
    }
  }

  // copy the raw values (by POSITION: node_dof in VERSION_PRINT is
  // indexed by the compacted node numbers, the same order as the write
  // loop of print_dof) and run the passes over the selected components
  for ( pos=0; pos<npos; pos++ ) {
    if ( db_active_index( NODE_DOF, pos, VERSION_PRINT ) ) {
      double *nd = db_dbl( NODE_DOF, pos, VERSION_PRINT );
      for ( ic=0; ic<nuknwn_; ic++ ) smooth_field[pos*nuknwn_+ic] = nd[ic];
    }
  }
  tmp = get_new_dbl(npos*nuknwn_);
  double *sum_comp = get_new_dbl(ncomp);
  for ( pass=0; pass<nsmooth; pass++ ) {
    array_move( smooth_field, tmp, npos*nuknwn_ );
    for ( pos=0; pos<npos; pos++ ) {
      long int count=0;
      array_set( sum_comp, 0., ncomp );
      for ( edge=head[pos]; edge>=0; edge=next_edge[edge] ) {
        count++;
        for ( ic=0; ic<ncomp; ic++ )
          sum_comp[ic] += tmp[to[edge]*nuknwn_+comp[ic]];
      }
      if ( count==0 ) continue; // isolated node: keep the value
      for ( ic=0; ic<ncomp; ic++ )
        smooth_field[pos*nuknwn_+comp[ic]] = sum_comp[ic] / ((double) count);
    }
  }

  delete[] sum_comp;

  delete[] smooth_dof;
  delete[] dof_label;
  delete[] comp;
  delete[] pos2orig;
  delete[] orig2pos;
  delete[] el;
  delete[] nodes;
  delete[] head;
  delete[] to;
  delete[] next_edge;
  delete[] tmp;
  return 1;
}

// print_dof - control_print_dof: print the primary dofs with the
// coordinates at which they hold. Lines like "x y z dof" per node; in 1D
// only x, etc. One file per dof, <dof>.<index> (-separate_index) or
// <dof>.<n> (-separate_sequential), and one coordinate file per direction
// coord_<idim>.<suffix> (layout of the Professional, BACKLOG C26).
void print_dof( long int icontrol, long int task )

{
  long int inod=0, idim=0, ipuknwn=0, iuknwn=0, nder_=0, nuknwn_=0,
    swit=0, ldum=0, nval=0, seq=0, dof_id=-YES, smooth_active=0;
  long int idum[1], *dof_label=NULL, *dof_scal_vec_mat=NULL,
    *node_number_of_position=NULL;
  double ddum[1], coord[MDIM], *node_dof=NULL, *smooth_field=NULL;
  char filename[MCHAR], str[MCHAR];

  swit = set_swit(-1,-1,"print_dof");
  if ( swit ) pri( "In routine PRINT_DOF" );

  // control_print_dof_id (manual Professional 6.270): -yes (default) also
  // writes the node number ('identity') - lines with x y z <dof> <node>.
  // The node number is the ORIGINAL node number: renumbering() below
  // compacts the node indices, so the old number is captured here.
  db( CONTROL_PRINT_DOF_ID, icontrol, &dof_id, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );
  if ( dof_id!=-YES && dof_id!=-NO )
    db_error( CONTROL_PRINT_DOF_ID, icontrol );
  if ( dof_id==-YES ) {
    long int max_node_raw=0, pos=0;
    db_max_index( NODE, max_node_raw, VERSION_NORMAL, GET );
    node_number_of_position = get_new_int( max_node_raw+1 );
    for ( inod=0; inod<=max_node_raw; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) )
        node_number_of_position[pos++] = inod;
    }
  }

  db_version_copy( VERSION_NORMAL, VERSION_PRINT );
  renumbering( VERSION_PRINT, NO, 0, 0, idum, idum );
  db_highest_index( NODE, inod, VERSION_PRINT );
  long int max_node = inod;
  if ( max_node<0 ) return;
  nder_ = nder;
  nuknwn_ = nuknwn;

  dof_label = get_new_int(MUKNWN);
  dof_scal_vec_mat = get_new_int(MUKNWN);
  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );

  // control_print_dof_smooth_dof / _n (manual Professional 6.271/6.272):
  // nodal smoothing of the printed values (see print_dof_smooth_apply).
  // The smoothed field substitutes the raw values in the write loop; the
  // node id column (control_print_dof_id) is NOT smoothed.
  if ( nuknwn_>0 && max_node>=0 ) {
    smooth_field = get_new_dbl((max_node+1)*nuknwn_);
    smooth_active = print_dof_smooth_apply( icontrol, max_node, nuknwn_,
      smooth_field );
    if ( !smooth_active ) {
      delete[] smooth_field;
      smooth_field = NULL;
    }
  }

  // Layout of the Professional 02-08-2026 (BACKLOG C26, owner decision
  // 2026-11-25): one file per dof <dof>.<suffix> and one coordinate file
  // per direction coord_<idim>.<suffix>, rewritten by every print; the
  // suffix is the control index (-separate_index, and the GNU -yes) or the
  // print sequence number (-separate_sequential). Lines "x y value " in
  // %.12e, or "x y value node" with control_print_dof_id -yes.
  if ( task==-SEPARATE_SEQUENTIAL ) {
    static long int dof_seq=0;
    seq = dof_seq++;
  }
  else
    seq = icontrol;
  long_to_a( seq, str );

  // write one file: the coordinates and the given value of every node
  auto write_file = [&]( const char *name, long int icoord, long int indx ) {
    strcpy( filename, name );
    strcat( filename, "." );
    strcat( filename, str );
    FILE *fp = fopen( filename, "w" );
    if ( fp==NULL ) return;
    for ( inod=0; inod<=max_node; inod++ ) {
      db( NODE, inod, idum, coord, ldum, VERSION_PRINT, GET );
      for ( idim=0; idim<ndim; idim++ )
        fprintf( fp, "%.12e ", coord[idim] );
      double value = 0.;
      if      ( icoord>=0 )
        value = coord[icoord];
      else if ( smooth_field )
        value = smooth_field[inod*nuknwn_+indx];
      else {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
        value = node_dof[indx];
      }
      if ( dof_id==-YES )
        fprintf( fp, "%.12e %ld\n", value, node_number_of_position[inod] );
      else
        fprintf( fp, "%.12e \n", value );
    }
    fclose( fp );
  };

  // (jdim, not idim: write_file loops over idim)
  for ( long int jdim=0; jdim<ndim; jdim++ ) {
    char cname[MCHAR], dstr[MCHAR];
    strcpy( cname, "coord_" );
    strcat( cname, long_to_a(jdim,dstr) );
    write_file( cname, jdim, -1 );
  }

  // one block per PRIMARY unknown (the print_vt.cc loop): the primary
  // unknown ipuknwn starts at iuknwn = ipuknwn*nder_, dof_scal_vec_mat is
  // indexed by iuknwn (it is set for every value AND derivative of the
  // dof), and a vector/matrix dof spans nval primary unknowns. Looping
  // ipuknwn over nuknwn_ (BACKLOG C23) printed every component block once
  // per value/derivative entry and, with derivatives, read node_dof past
  // the end of the record (heap garbage ~1e-310 for the last nodes).
  long int npuknwn_ = nder_>0 ? nuknwn_/nder_ : 0;
  for ( ipuknwn=0; ipuknwn<npuknwn_; ipuknwn+=nval ) {
    iuknwn = ipuknwn*nder_;
    nval = 1;
    if ( dof_scal_vec_mat[iuknwn]!=-SCALAR &&
         dof_scal_vec_mat[iuknwn]!=-VECTOR &&
         dof_scal_vec_mat[iuknwn]!=-MATRIX ) continue;
    if      ( dof_scal_vec_mat[iuknwn]==-VECTOR ) nval = ndim;
    else if ( dof_scal_vec_mat[iuknwn]==-MATRIX ) nval = 6;
    for ( long int k=0; k<nval; k++ ) {
      long int indx = iuknwn;
      if      ( dof_scal_vec_mat[iuknwn]==-VECTOR )
        indx = iuknwn + k*nder_;
      else if ( dof_scal_vec_mat[iuknwn]==-MATRIX ) {
        long int kk, ll;
        if      ( k==0 ) { kk=0; ll=0; }
        else if ( k==1 ) { kk=1; ll=1; }
        else if ( k==2 ) { kk=2; ll=2; }
        else if ( k==3 ) { kk=0; ll=1; }
        else if ( k==4 ) { kk=0; ll=2; }
        else              { kk=1; ll=2; }
        indx = iuknwn + stress_indx(kk,ll)*nder_;
      }
      write_file( db_name(labs(dof_label[indx])), -1, indx );
    }
  }

  db_version_delete( VERSION_PRINT );
  delete[] dof_label;
  delete[] dof_scal_vec_mat;
  if ( smooth_field ) delete[] smooth_field;
  if ( node_number_of_position ) delete[] node_number_of_position;

  if ( swit ) pri( "Out routine PRINT_DOF" );
}
