/*
    copyright (c) 1998  dennis roddeman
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

void print_gmv( long int icontrol, long int ival[] )

{
  long int inod=0, element=0, max_node=0, max_element=0, nnol=0, name=0, max=0, ngroup=0,
    element_group=0, length=0, idim=0, jdim=0, ipuknwn=0, iuknwn=0,
    icalcul=0, ncalcul=0, ieigen=0, neigen=0,
    igroup=0, control_print_gmv_mesh=0, itrace=0, ntrace=0, 
    swit=0, ldum=0, idum[1], *groups=NULL, *dof_label=NULL, 
    *nodes=NULL, *el=NULL, *dof_principal=NULL;
  double tmp=0., time_current=0., ddum[1], post_point[MDIM], coord[MDIM], 
    *post_point_dof=NULL, *node_eigen=NULL, 
    *node_dof=NULL, *node_dof_calcul=NULL;
  char filename[MCHAR], str[MCHAR];

  db_version_copy( VERSION_NORMAL, VERSION_PRINT );
  renumbering( VERSION_PRINT, NO, 1, 1, idum, idum );

  db_highest_index( NODE, max_node, VERSION_PRINT );
  db_highest_index( ELEMENT, max_element, VERSION_PRINT );
  if ( ndim==1 || max_element<0 ) return;

  swit = set_swit(-1,-1,"print_gmv");
  if ( swit ) pri( "In routine PRINT_GMV" );

  groups = get_new_int(DATA_ITEM_SIZE);
  dof_label = get_new_int(MUKNWN);
  nodes = get_new_int(MAXIMUM_NODE);
  el = get_new_int(MAXIMUM_NODE+1);
  dof_principal = get_new_int(MUKNWN);
  post_point_dof = get_new_dbl(MUKNWN);
  node_eigen = get_new_dbl(DATA_ITEM_SIZE);

  db( CONTROL_PRINT_GMV_MESH, 0, &control_print_gmv_mesh, ddum, 
    length, VERSION_NORMAL, GET_IF_EXISTS );
  control_print_gmv_mesh++; length=1;
  db( CONTROL_PRINT_GMV_MESH, 0, &control_print_gmv_mesh, ddum, 
    length, VERSION_NORMAL, PUT );
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );

  if ( db_max_index( POST_CALCUL_SCAL_VEC_MAT, ldum, VERSION_NORMAL, GET ) >=0 )
    ncalcul = db_len( POST_CALCUL_SCAL_VEC_MAT, 0, VERSION_NORMAL );
  if ( db_active_index( CONTROL_EIGEN_VALUES, 0, VERSION_NORMAL ) )
    neigen = db_len( CONTROL_EIGEN_VALUES, 0, VERSION_NORMAL );

  ieigen = ival[0];
  if ( ieigen>=0 && ieigen>(neigen-1) ) db_error( CONTROL_PRINT_PLOTMTV, icontrol );

  strcpy( filename, "gmv" );
  if ( icontrol>=0 ) {
    if      ( control_print_gmv_mesh<10 )
      strcat( filename, "00" );
    else if ( control_print_gmv_mesh<100 )
      strcat( filename, "0" );
    long_to_a( control_print_gmv_mesh, str );
    strcat( filename, str );
  }
  strcat( filename, ".inp" );
  ofstream out( filename );
  out.precision(TN_PRECISION);

  out << "gmvinput ascii\n\n";

  out << "nodes " << max_node << "\n";
  for ( idim=0; idim<MDIM; idim++ ) {
    for ( inod=1; inod<=max_node; inod++ ) {
      db( NODE, inod, idum, coord, ldum, VERSION_PRINT, GET );
      if ( ieigen>=0 ) {
        db( NODE_EIGEN, inod, idum, node_eigen, ldum, VERSION_PRINT, GET );
        for ( jdim=0; jdim<ndim; jdim++ )
          coord[jdim] += node_eigen[ieigen*nuknwn+vel_indx+jdim*nder];
      }
      if      ( ndim==2 && idim==2 )
        out << "0." << " ";
      else if ( materi_displacement ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
        out << coord[idim]+node_dof[dis_indx+idim*nder] << " ";
      }
      else
        out << coord[idim] << " ";
    }
    out << "\n";
  } 
  out << "\n";

  out << "cells " << max_element << "\n";
  for ( element=1; element<=max_element; element++ ) {
    db( ELEMENT, element, el, ddum, length, VERSION_PRINT, GET );
    name = el[0];
    nnol = length - 1; array_move( &el[1], nodes, nnol );
    if      ( name==-TRIA3 ) {
      out << "tri 3\n";
      out << nodes[0] << " " << nodes[1] << " " << nodes[2];
    }
    else if ( name==-QUAD4 ) {
      out << "quad 4\n";
      out << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2];
    }
    else if ( name==-QUAD9 ) {
      out << "quad 4\n";
      out << nodes[0] << " " << nodes[2] << " " << nodes[8] << " " << nodes[6];
    }
    else if ( name==-TET4 ) {
      out << "tet 4\n";
      out << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " << nodes[3];
    }
    else if ( name==-HEX8 ) {
      out << "hex 8\n";
      out << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2] << " " <<
             nodes[4] << " " << nodes[5] << " " << nodes[7] << " " << nodes[6];
    }
    else if ( name==-HEX27 ) {
      out << "hex 8\n";
      out << nodes[0] << " " << nodes[2] << " " << nodes[8] << " " << nodes[6] << " " <<
             nodes[18] << " " << nodes[20] << " " << nodes[26] << " " << nodes[24];
    }
    else {
      pri( "Error: illegal element type detected for CONTROL_PRINT_GMV.\n");
      exit(TN_EXIT_STATUS);
    }
    out << "\n";
  }
  out << "\n";

  if ( materi_velocity ) {
    out << "velocity 1\n";
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( inod=1; inod<=max_node; inod++ ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
        if      ( ndim==2 && idim==2 )
          out << "0." << " ";
        else {
          node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
          out << node_dof[vel_indx+idim*nder] << " ";
        }
      }
      out << "\n";
    } 
    out << "\n";
  }

  if ( npuknwn>0 ) {
    db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET );
    out << "variable\n";
    for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
      iuknwn = ipuknwn*nder;
      out << db_name(dof_label[iuknwn]) << " 1\n";
      for ( inod=1; inod<=max_node; inod++ ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
        out << node_dof[iuknwn] << " ";
      }
      if ( neigen>0 ) {
        if ( dof_principal[iuknwn]>=0 ) {
          for ( ieigen=0; ieigen<neigen; ieigen++ ) {
            long_to_a( ieigen, str );
            out << "E" << str << "_" << db_name(dof_label[iuknwn]) << " 1\n";
            for ( inod=1; inod<=max_node; inod++ ) {
              db( NODE_EIGEN, inod, idum, node_eigen, ldum, VERSION_PRINT, GET );
              out << node_eigen[ieigen*nuknwn+iuknwn] << " ";
            }
          }
        }
      }
      out << "\n";
    }
    for ( icalcul=0; icalcul<ncalcul; icalcul++ ) {
      out << post_calcul_names[icalcul] << " 1\n";
      for ( inod=1; inod<=max_node; inod++ ) {
        node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_PRINT );
        out << node_dof_calcul[icalcul] << " ";
      }
      out << "\n";
    }
    out << "endvars\n";
    out << "\n";
  }

  if ( db_max_index( ELEMENT_GROUP, max, VERSION_PRINT, GET ) >= 0 ) {
    array_set( groups, 0, DATA_ITEM_SIZE );
    for ( element=1; element<=max_element; element++ ) {
      if ( db_active_index( ELEMENT_GROUP, element, VERSION_PRINT ) )
        db( ELEMENT_GROUP, element, &element_group, 
          ddum, ldum, VERSION_PRINT, GET );
      else element_group = 0;
      groups[element_group] = 1;
    }
    for ( igroup=0; igroup<DATA_ITEM_SIZE; igroup++ ) {
      if ( groups[igroup] ) {
        ngroup++;
        groups[igroup] = ngroup;
      }
    }
    out << "material " << ngroup << " 0\n";
    for ( igroup=0; igroup<DATA_ITEM_SIZE; igroup++ ) {
      if ( groups[igroup] ) out << "group_" << igroup << " ";
    }
    out << "\n";
    for ( element=1; element<=max_element; element++ ) {
      if ( db_active_index( ELEMENT_GROUP, element, VERSION_PRINT ) )
        db( ELEMENT_GROUP, element, &element_group, 
          ddum, ldum, VERSION_PRINT, GET );
      else element_group = 0;
      out << groups[element_group] << " ";
    }
    out << "\n\n";
  }

  if ( db_max_index( POST_POINT, max, VERSION_NORMAL, GET ) >= 0 ) {
    for ( itrace=0; itrace<=max; itrace++ ) {
      if ( db_active_index( POST_POINT, itrace, VERSION_NORMAL ) ) ntrace++;
    }
    out << "tracers " << ntrace << "\n";
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( itrace=0; itrace<=max; itrace++ ) {
        if ( db_active_index( POST_POINT, itrace, VERSION_NORMAL ) ) {
          if ( idim>ndim-1 )
            tmp = 0.;
          else {
            db( POST_POINT, itrace, idum, post_point, 
              ldum, VERSION_NORMAL, GET );
            tmp = post_point[idim];
          }
          out << tmp << " ";
          ntrace++;
        }
      }
      out << "\n";
    }
    for ( ipuknwn=0; ipuknwn<npuknwn && ipuknwn<19; ipuknwn++ ) {
      iuknwn = ipuknwn*nder;
      out << db_name(dof_label[iuknwn]) << "\n";
      for ( itrace=0; itrace<=max; itrace++ ) {
        if ( db_active_index( POST_POINT_DOF, itrace, VERSION_NORMAL ) ) {
          db( POST_POINT_DOF, itrace, idum, post_point_dof, 
            ldum, VERSION_NORMAL, GET );
          out << post_point_dof[iuknwn] << " ";
        }
      }
      out << "\n";
    }
    out << "endtrace\n\n";
  }

  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET );
  out << "probtime " << time_current << "\n";
  out << "\n";

  out << "endgmv";
  out.close();

  db_version_delete( VERSION_PRINT );
  delete[] groups;
  delete[] dof_label;
  delete[] nodes;
  delete[] el;
  delete[] dof_principal;
  delete[] post_point_dof;
  delete[] node_eigen;

  if ( swit ) pri( "Out routine PRINT_GMV" );
}

// print_gmsh - control_print_gmsh: Gmsh 2.2 ASCII output (.msh).
//
// Layout of the Tochnog Professional 02-08-2026 (BACKLOG C27, owner
// 2026-11-25: follow the Professional except its defects; measured
// byte-level on the Professional probes):
//   file names: -yes and the end of the run (print_gmsh_calculation,
//     icontrol -1) <base>.msh, created on the first print of the run, the
//     later prints append $Comments + data blocks (mesh once);
//     -separate_index <base>_<icontrol %03ld>.msh, rewritten per print;
//     -separate_sequential <base>_<counter %04ld>.msh, one new file per
//     print. Other switch values GNU accepts (e.g. -yes_sequential) act as
//     -yes (GNU addition; the Professional rejects them).
//   step tag of a data block = number of previous prints into that file.
//   ids: the Tochnog node / element numbers as they are (no renumbering,
//     gaps kept); dummy point element of node n = highest element number
//     + n (Professional conventions; node 0 gives gmsh id 0).
//   values: %.12e; "id v v v \n" (trailing space) or "id v\n" for the
//     scalar record blocks node_bounda_dof_<scalar dof>, node_boundary and
//     the post_calcul blocks.
//   blocks, in this order: (a) node records node_bounda_dof_*,
//     node_boundary; (b) element records element_beam_*,
//     element_flux_temperature, element_group, element_truss_*; (c)
//     node_<dof> for every dof; (d) node_<principal dof>_rhside; (e)
//     element_<dof> for the integration-point dofs (unweighted mean over
//     the points); (f) node_<post_calcul name>.
// Deliberate divergences (Professional defects not copied, class D):
//   quad8 written in the gmsh node order (the Professional reuses the
//   quad4 map); rhside of the primary unknown with derivatives (the
//   Professional reads node_rhside with the full unknown index); 2D
//   beam_rotation_z bounda flag kept (the Professional prints only ndim
//   components of that record); control_print_gmsh_element_data -no
//   writes per element NODE in gmsh node order (the Professional writes
//   the integration points as nodes, the flux component-major).
// GNU additions: control_print_gmsh_node_method (-node,
// -node_deformed_mesh, -node_start_refined).
// Not written (not reproduced yet): node_bounda_force (the Professional
// writes the prescribed bounda_force components per node; GNU keeps no
// per-node record of them).

static void gmsh_block_begin( FILE *fp, const char *kind, const char *label,
  double time_current, long int step, long int ncomp, long int n )

{
  fprintf( fp, "$%s\n1\n\"%s\"\n1\n%.12e\n3\n%ld\n%ld\n%ld\n", kind, label,
    time_current, step, ncomp, n );
}

static void gmsh_block_end( FILE *fp, const char *kind )

{
  fprintf( fp, "$End%s\n", kind );
}

// one value line, "dof style": "id v v v \n"
static void gmsh_line( FILE *fp, long int id, const double *val,
  long int ncomp )

{
  fprintf( fp, "%ld ", id );
  for ( long int i=0; i<ncomp; i++ ) fprintf( fp, "%.12e ", val[i] );
  fprintf( fp, "\n" );
}

// gmsh element type and node order (0-based positions in the Tochnog
// element record); 0 when the element is not written
static long int gmsh_element_type( long int name, const long int **order )

{
  static const long int o_bar2[] = { 0, 1 };
  static const long int o_bar3[] = { 0, 2, 1 };
  static const long int o_tria3[] = { 0, 1, 2 };
  static const long int o_tria6[] = { 0, 2, 5, 1, 4, 3 };
  static const long int o_quad4[] = { 0, 1, 3, 2 };
  static const long int o_quad8[] = { 0, 2, 7, 5, 1, 4, 6, 3 };
  static const long int o_quad9[] = { 0, 2, 8, 6, 1, 5, 7, 3, 4 };
  static const long int o_tet4[] = { 0, 1, 2, 3 };
  static const long int o_tet10[] = { 0, 5, 9, 2, 3, 8, 6, 1, 7, 4 };
  static const long int o_prism6[] = { 0, 1, 2, 3, 4, 5 };
    // quadratic prisms (C168): gmsh corners, edges (0-1, 0-2, 0-3, 1-2,
    // 1-4, 2-5, 3-4, 3-5, 4-5) and, prism18, the quad face centres
    // (0-1-4-3, 0-2-5-3, 1-2-5-4); = Professional 02-08-2026
  static const long int o_prism15[] = { 0, 1, 2, 3, 4, 5, 9, 11, 6, 10, 7,
    8, 12, 14, 13 };
  static const long int o_prism18[] = { 0, 2, 5, 12, 14, 17, 1, 3, 6, 4, 8,
    11, 13, 15, 16, 7, 9, 10 };
  static const long int o_hex8[] = { 0, 1, 3, 2, 4, 5, 7, 6 };
  static const long int o_hex27[] = { 0, 6, 24, 18, 2, 8, 26, 20, 3, 9, 1,
    15, 7, 21, 25, 19, 5, 11, 17, 23, 12, 4, 10, 16, 22, 14, 13 };

  if ( name==-BAR2 || name==-TRUSS || name==-BEAM || name==-TRUSSBEAM ) {
    *order = o_bar2; return 1;
  }
  else if ( name==-BAR3 ) { *order = o_bar3; return 8; }
  else if ( name==-TRIA3 ) { *order = o_tria3; return 2; }
  else if ( name==-TRIA6 ) { *order = o_tria6; return 9; }
  else if ( name==-QUAD4 ) { *order = o_quad4; return 3; }
  else if ( name==-QUAD8 ) { *order = o_quad8; return 16; }
  else if ( name==-QUAD9 ) { *order = o_quad9; return 10; }
  else if ( name==-TET4 ) { *order = o_tet4; return 4; }
  else if ( name==-TET10 ) { *order = o_tet10; return 11; }
  else if ( name==-PRISM6 ) { *order = o_prism6; return 6; }
  else if ( name==-PRISM15 ) { *order = o_prism15; return 18; }
  else if ( name==-PRISM18 ) { *order = o_prism18; return 13; }
  else if ( name==-HEX8 ) { *order = o_hex8; return 5; }
  else if ( name==-HEX27 ) { *order = o_hex27; return 12; }
  *order = NULL;
  return 0;
}

// gmsh type of a Tochnog element: an interface element (its group has
// group_interface) is written as its side-1 entity, as the Professional
// 02-08-2026 (C168, 2026-12-09: a 2D -quad4 interface as a 2-node line,
// a 3D -hex8 interface as a quad4 of its first four nodes); the other
// elements by gmsh_element_type()
static long int gmsh_element_type_of( long int element, long int name,
  const long int **order )

{
  static const long int o_bar2[] = { 0, 1 };
  static const long int o_bar3[] = { 0, 2, 1 };
  static const long int o_tria3[] = { 0, 1, 2 };
  static const long int o_tria6[] = { 0, 2, 5, 1, 4, 3 };
  static const long int o_quad4[] = { 0, 1, 3, 2 };
  static const long int o_quad9[] = { 0, 2, 8, 6, 1, 5, 7, 3, 4 };
  long int gr=0, ldum=0;
  double ddum[1];

  db( ELEMENT_GROUP, element, &gr, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  if ( db_active_index( GROUP_INTERFACE, gr, VERSION_NORMAL ) &&
       db_int( GROUP_INTERFACE, gr, VERSION_NORMAL )[0]==-YES ) {
    if      ( name==-QUAD4 ) { *order = o_bar2; return 1; }
    else if ( name==-QUAD6 ) { *order = o_bar3; return 8; }
    else if ( name==-PRISM6 ) { *order = o_tria3; return 2; }
    else if ( name==-PRISM12 ) { *order = o_tria6; return 9; }
    else if ( name==-HEX8 ) { *order = o_quad4; return 3; }
    else if ( name==-HEX18 ) { *order = o_quad9; return 10; }
    *order = NULL;
    return 0;
  }
  return gmsh_element_type( name, order );
}

static long int gmsh_element_nnod( long int gtype )

{
  switch ( gtype ) {
    case 1: return 2;
    case 8: return 3;
    case 2: return 3;
    case 9: return 6;
    case 3: return 4;
    case 16: return 8;
    case 10: return 9;
    case 4: return 4;
    case 11: return 10;
    case 6: return 6;
    case 5: return 8;
    case 12: return 27;
    case 18: return 15;
    case 13: return 18;
  }
  return 0;
}

// number of primary unknowns of the dof starting at primary unknown ipuknwn
static long int gmsh_dof_count( long int ipuknwn, long int npuknwn_,
  long int nder_, const long int *dof_type )

{
  long int n = 1;
  while ( ipuknwn+n<npuknwn_ &&
          dof_type[(ipuknwn+n)*nder_]==dof_type[ipuknwn*nder_] ) n++;
  return n;
}

// gmsh components of a dof (1 scalar, 3 vector, 9 matrix; 0 = not
// printed) and the first component the n primary unknowns go to: the
// beam rotation is always written as a 3-vector, its single 2D unknown
// (rotz) in the z component (Professional layout)
static long int gmsh_dof_ncomp( long int type, long int dsvm, long int n,
  long int *offset )

{
  *offset = 0;
  if ( type==-BEAM_ROTATION && n<=3 ) { *offset = 3 - n; return 3; }
  if ( dsvm==-MATRIX && n==6 ) return 9;
  if ( dsvm==-VECTOR && n<=3 ) return 3;
  if ( n==1 ) return 1;
  if ( n<=3 ) return 3;
  return 0;
}

// values of a dof from a record holding its primary unknowns at stride
// `stride` (rec = record + first unknown); matrices (6 stored Voigt
// components) as the full 3x3 tensor row by row
static void gmsh_dof_values( const double *rec, long int stride,
  long int ncomp, long int n, long int offset, double *val )

{
  long int i=0, k=0, l=0;
  if ( ncomp==9 ) {
    for ( k=0; k<MDIM; k++ )
      for ( l=0; l<MDIM; l++ )
        val[k*MDIM+l] = rec[stress_indx(k,l)*stride];
  }
  else {
    for ( i=0; i<ncomp; i++ )
      val[i] = ( i>=offset && i-offset<n ) ? rec[(i-offset)*stride] : 0.;
  }
}

void print_gmsh( long int icontrol, long int task )

{
  long int inod=0, element=0, max_node=-1, max_element=-1, length=0,
    idim=0, ipuknwn=0, iuknwn=0, n=0, ncomp=0, i=0, k=0, swit=0, ldum=0,
    step=0, gtype=0, nwritten=0, nnode=0, icalcul=0, ncalcul=0, offset=0,
    dummy=-YES, element_data=-YES, node_method=-NODE, element_group=0;
  long int idum[1], *dof_type=NULL, *dof_scal_vec_mat=NULL,
    *dof_principal=NULL, *dof_element_dof=NULL, *el=NULL;
  const long int *order=NULL;
  double ddum[1], time_current=0., coord[MDIM], val[MDIM*MDIM],
    sum[MDIM*MDIM], *node_dof=NULL;
  char filename[MCHAR], label[MCHAR], kind[MCHAR];
  static long int gmsh_yes_prints=0, gmsh_sequential=0;
  static double gmsh_yes_time=0.;

  swit = set_swit(-1,-1,"print_gmsh");
  if ( swit ) pri( "In routine PRINT_GMSH" );

  // options (per control record): control_print_gmsh_dummy (default -yes),
  // control_print_gmsh_element_data (default -yes -> ElementData; -no ->
  // ElementNodeData), control_print_gmsh_node_method (default -node).
  // The global print_gmsh_dummy (6.992) / print_gmsh_node_type (6.993)
  // are the defaults of the control records (control index overrules).
  dummy = print_option( PRINT_GMSH_DUMMY, CONTROL_PRINT_GMSH_DUMMY,
    icontrol, -YES );
  if ( icontrol>=0 )
    db( CONTROL_PRINT_GMSH_ELEMENT_DATA, icontrol, &element_data, ddum, ldum,
      VERSION_NORMAL, GET_IF_EXISTS );
  node_method = print_option( PRINT_GMSH_NODE_TYPE,
    CONTROL_PRINT_GMSH_NODE_METHOD, icontrol, -NODE );

  db_highest_index( NODE, max_node, VERSION_NORMAL );
  db_highest_index( ELEMENT, max_element, VERSION_NORMAL );
  if ( max_node<0 || max_element<0 ) return;
  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET );

  // file name and step tag
  long int separate = ( task==-SEPARATE_INDEX || task==-SEPARATE_SEQUENTIAL )
    && icontrol>=0;
  if      ( separate && task==-SEPARATE_INDEX )
    snprintf( filename, MCHAR, "%s_%03ld.msh", data_file_base, icontrol );
  else if ( separate )
    snprintf( filename, MCHAR, "%s_%04ld.msh", data_file_base,
      gmsh_sequential++ );
  else {
    // print_gmsh_calculation (end of the run, icontrol -1): skip when the
    // <base>.msh file already holds the state at this time (a
    // control_print_gmsh -yes at the last time step; = Professional).
    if ( icontrol<0 && gmsh_yes_prints>0 && gmsh_yes_time==time_current ) {
      if ( swit ) pri( "Out routine PRINT_GMSH" );
      return;
    }
    snprintf( filename, MCHAR, "%s.msh", data_file_base );
  }
  long int write_mesh = separate || gmsh_yes_prints==0;
  if ( !separate ) {
    step = gmsh_yes_prints++;
    gmsh_yes_time = time_current;
  }
  FILE *fp = fopen( filename, write_mesh ? "w" : "a" );
  if ( fp==NULL ) {
    cout << "\nError: cannot open the control_print_gmsh file " << filename
      << "\n";
    exit_tn_on_error();
  }

  long int npuknwn_ = nder>0 ? nuknwn/nder : 0;
  dof_type = get_new_int(MUKNWN);
  dof_scal_vec_mat = get_new_int(MUKNWN);
  dof_principal = get_new_int(MUKNWN);
  dof_element_dof = get_new_int(MUKNWN);
  el = get_new_int(MAXIMUM_NODE+1);
  array_set( dof_principal, -1, MUKNWN );
  array_set( dof_element_dof, -NO, MUKNWN );
  db( DOF_TYPE, 0, dof_type, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  db( DOF_ELEMENT_DOF, 0, dof_element_dof, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );

  // written elements: the supported types, in element number order
  for ( inod=0; inod<=max_node; inod++ )
    if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) nnode++;
  long int any_beam=0, any_truss=0;
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    gtype = gmsh_element_type_of( element, el[0], &order );
    if ( gtype==0 || length-1<gmsh_element_nnod(gtype) ) continue;
    nwritten++;
    if ( el[0]==-BEAM || el[0]==-TRUSSBEAM ) any_beam = 1;
    if ( el[0]==-TRUSS || el[0]==-TRUSSBEAM ) any_truss = 1;
  }

  // header (every print) and mesh (once per file)
  fprintf( fp, "$Comments\ntochnog gmsh file from calculation %s\n"
    "$EndComments\n", data_file );
  if ( write_mesh ) {
    fprintf( fp, "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n" );
    fprintf( fp, "$Nodes\n%ld\n", nnode );
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
      array_set( coord, 0., MDIM );
      db( NODE, inod, idum, coord, ldum, VERSION_NORMAL, GET );
      if ( node_method==-NODE_DEFORMED_MESH && materi_displacement ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
        for ( idim=0; idim<ndim; idim++ )
          coord[idim] += node_dof[dis_indx+idim*nder];
      }
      else if ( node_method==-NODE_START_REFINED &&
                db_active_index( NODE_START_REFINED, inod, VERSION_NORMAL ) )
        db( NODE_START_REFINED, inod, idum, coord, ldum, VERSION_NORMAL, GET );
      fprintf( fp, "%ld", inod );
      for ( idim=0; idim<MDIM; idim++ ) {
        if ( idim<ndim ) fprintf( fp, " %.12e", coord[idim] );
        else fprintf( fp, " 0.0" );
      }
      fprintf( fp, " \n" );
    }
    fprintf( fp, "$EndNodes\n" );

    fprintf( fp, "$Elements\n%ld\n", nwritten + ( dummy!=-NO ? nnode : 0 ) );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      gtype = gmsh_element_type_of( element, el[0], &order );
      if ( gtype==0 || length-1<gmsh_element_nnod(gtype) ) continue;
      element_group = 0;
      db( ELEMENT_GROUP, element, &element_group, ddum, ldum,
        VERSION_NORMAL, GET_IF_EXISTS );
      fprintf( fp, "%ld %ld 2 %ld %ld", element, gtype, element_group,
        element_group );
      for ( i=0; i<gmsh_element_nnod(gtype); i++ )
        fprintf( fp, " %ld", el[1+order[i]] );
      fprintf( fp, " \n" );
    }
    if ( dummy!=-NO ) {
      // dummy point element per node for vector-field plots
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        fprintf( fp, "%ld 15 2 1234 1    %ld\n", max_element+inod, inod );
      }
    }
    fprintf( fp, "$EndElements\n" );

    // physical names: the groups with a group_type record (= Professional:
    // the group number is written as the physical dimension too)
    long int max_group=-1, ngroup=0, igroup=0;
    db_max_index( GROUP_TYPE, max_group, VERSION_NORMAL, GET );
    for ( igroup=0; igroup<=max_group; igroup++ )
      if ( db_active_index( GROUP_TYPE, igroup, VERSION_NORMAL ) ) ngroup++;
    fprintf( fp, "$PhysicalNames\n%ld\n", ngroup );
    for ( igroup=0; igroup<=max_group; igroup++ )
      if ( db_active_index( GROUP_TYPE, igroup, VERSION_NORMAL ) )
        fprintf( fp, "%ld %ld \"group_%ld\"\n", igroup, igroup, igroup );
    fprintf( fp, "$EndPhysicalNames\n" );
  }

  // (a) node record blocks. node_bounda_dof_<dof>: 1 where the primary
  // unknown is prescribed (node_bounded), one block per component of a
  // vector dof; dof families in the Professional record order
  // materi_velocity, beam_rotation, condif_temperature,
  // groundflow_pressure, then the other principal dofs.
  {
    long int family[4] = { -MATERI_VELOCITY, -BEAM_ROTATION,
      -CONDIF_TEMPERATURE, -GROUNDFLOW_PRESSURE };
    for ( long int pass=0; pass<5; pass++ ) {
      for ( ipuknwn=0; ipuknwn<npuknwn_; ipuknwn+=n ) {
        iuknwn = ipuknwn*nder;
        n = gmsh_dof_count( ipuknwn, npuknwn_, nder, dof_type );
        if ( dof_principal[iuknwn]<0 ) continue;
        long int fam = -1;
        for ( k=0; k<4; k++ ) if ( dof_type[iuknwn]==family[k] ) fam = k;
        if ( pass<4 ? fam!=pass : fam>=0 ) continue;
        ncomp = gmsh_dof_ncomp( dof_type[iuknwn], dof_scal_vec_mat[iuknwn],
          n, &offset );
        if ( ncomp!=1 && ncomp!=3 ) continue;
        for ( long int icomp=0; icomp<(ncomp==1 ? 1 : offset+n); icomp++ ) {
          if ( ncomp==1 )
            snprintf( label, MCHAR, "node_bounda_dof_%s",
              db_name(dof_type[iuknwn]) );
          else
            snprintf( label, MCHAR, "node_bounda_dof_%s_%c",
              db_name(dof_type[iuknwn]), (char)('x'+icomp) );
          gmsh_block_begin( fp, "NodeData", label, time_current, step,
            ncomp, nnode );
          for ( inod=0; inod<=max_node; inod++ ) {
            if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
            long int bounded = 0;
            if ( icomp>=offset &&
                 db_active_index( NODE_BOUNDED, inod, VERSION_NORMAL ) )
              bounded = db_int( NODE_BOUNDED, inod, VERSION_NORMAL )
                [ipuknwn+icomp-offset];
            if ( ncomp==1 )
              fprintf( fp, "%ld %.12e\n", inod, bounded ? 1. : 0. );
            else {
              array_set( val, 0., 3 );
              if ( bounded ) val[icomp] = 1.;
              gmsh_line( fp, inod, val, 3 );
            }
          }
          gmsh_block_end( fp, "NodeData" );
        }
      }
    }
  }
  // node_boundary: 1 on the mesh boundary (the node_boundary records when
  // they exist, else the sides no other element shares, as
  // mesh_boundary_set); written when the mesh has side-bearing elements
  // (= Professional: not for a truss / beam only mesh), also when none of
  // them is a written gmsh element (Professional: a -quad6 mesh, C168)
  {
    long int max_boundary = -1, max_node_alloc = -1, have_boundary = 0;
    db_max_index( NODE, max_node_alloc, VERSION_NORMAL, GET );
    long int *on_boundary = get_new_int( scalar_imax( max_node,
      max_node_alloc ) + 1 );
    db_max_index( NODE_BOUNDARY, max_boundary, VERSION_NORMAL, GET );
    if ( max_boundary>=0 ) {
      have_boundary = 1;
      for ( inod=0; inod<=max_node; inod++ ) {
        long int node_boundary = -NO;
        if ( inod<=max_boundary )
          db( NODE_BOUNDARY, inod, &node_boundary, ddum, ldum,
            VERSION_NORMAL, GET_IF_EXISTS );
        on_boundary[inod] = node_boundary==-YES;
      }
    }
    else
      have_boundary = mesh_boundary_nodes( on_boundary, NULL );
    if ( have_boundary ) {
      gmsh_block_begin( fp, "NodeData", "node_boundary", time_current, step,
        1, nnode );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        fprintf( fp, "%ld %.12e\n", inod, on_boundary[inod] ? 1. : 0. );
      }
      gmsh_block_end( fp, "NodeData" );
    }
    delete[] on_boundary;
  }
  // node_force_edge (C168): per node the sum of the force_edge values
  // whose geometry (or node list) holds the node, 3 components; the
  // value as given, not integrated (= Professional 02-08-2026, probe c168:
  // two records sharing a node add up)
  {
    long int max_fe=-1, any_fe=0;
    db_max_index( FORCE_ELEMENT_EDGE, max_fe, VERSION_NORMAL, GET );
    double *fe = NULL;
    for ( long int ind=0; ind<=max_fe; ind++ ) {
      if ( !db_active_index( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL ) ||
           !db_active_index( FORCE_ELEMENT_EDGE_GEOMETRY, ind,
             VERSION_NORMAL ) ) continue;
      if ( fe==NULL ) {
        fe = new double[(max_node+1)*3];
        array_set( fe, 0., (max_node+1)*3 );
      }
      any_fe = 1;
      double *val = db_dbl( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL );
      long int nval = db_len( FORCE_ELEMENT_EDGE, ind, VERSION_NORMAL );
      if ( nval>ndim ) nval = ndim;
      long int *area_fe = db_int( FORCE_ELEMENT_EDGE_GEOMETRY, ind,
        VERSION_NORMAL );
      long int nlist = db_len( FORCE_ELEMENT_EDGE_GEOMETRY, ind,
        VERSION_NORMAL );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        long int in = 0, ldum_fe=0;
        if ( area_fe[0]>0 )   // node list, as area()
          in = array_member( area_fe, inod, nlist, ldum_fe );
        else if ( area_fe[0]<0 &&
                  db_data_class( area_fe[0] )==GEOMETRY ) {
          double rdum_fe=0., dd_fe[MDIM*MDIM];
          geometry( inod, dd_fe, area_fe, in, rdum_fe, dd_fe, rdum_fe,
            dd_fe, NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
        }
        if ( in )
          for ( long int idim_fe=0; idim_fe<nval; idim_fe++ )
            fe[inod*3+idim_fe] += val[idim_fe];
      }
    }
    if ( any_fe ) {
      gmsh_block_begin( fp, "NodeData", "node_force_edge", time_current,
        step, 3, nnode );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        gmsh_line( fp, inod, &fe[inod*3], 3 );
      }
      gmsh_block_end( fp, "NodeData" );
    }
    delete[] fe;
  }
  // node_force_gravity: density * gravity averaged over the elements of the
  // node, 3 components (= Professional; same values as the FRD FORCE_GR)
  {
    double *fg = print_force_gravity_nodal( max_node );
    if ( fg!=NULL ) {
      gmsh_block_begin( fp, "NodeData", "node_force_gravity", time_current,
        step, 3, nnode );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        gmsh_line( fp, inod, &fg[inod*3], 3 );
      }
      gmsh_block_end( fp, "NodeData" );
      delete[] fg;
    }
  }

  // element blocks: ElementData (one line per written element) or, with
  // control_print_gmsh_element_data -no, ElementNodeData (the element
  // value repeated for every element node, written in gmsh node order)
  strcpy( kind, element_data==-NO ? "ElementNodeData" : "ElementData" );
  // (b) element record blocks. wk: 0..4 element_beam_force_y,
  // _force_z, _moment_x, _moment_y, _moment_z; 5 element_flux_temperature;
  // 6 element_group; 7 element_truss_force; 8 element_truss_strain
  // 100+i interface views (C168, = Professional 02-08-2026, after
  // element_group): i = kind*2*ndim + average*ndim + direction, kind 0
  // strain 1 stress; value = element_interface_<kind>_average[direction]
  // times that row of the first-point element_interface_intpnt_direction
  // (only the written interface elements, as the Professional)
  long int any_interface = 0;
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ||
         !db_active_index( ELEMENT_INTERFACE_STRAIN_AVERAGE, element,
           VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    gtype = gmsh_element_type_of( element, el[0], &order );
    if ( gtype==0 || length-1<gmsh_element_nnod(gtype) ) continue;
    any_interface++;
  }
  for ( long int which=0; which<9+4*ndim && nwritten>0; which++ ) {
    long int wk = which<7 ? which :
      ( which<7+4*ndim ? 100+(which-7) : which-4*ndim );
    if ( wk>=100 ) {
      if ( !any_interface ) continue;
      long int iv = wk-100, ikind = iv/(2*ndim), iavg = (iv/ndim)%2,
        idir = iv%ndim;
      const char *dn[3] = { "n", "t1", "t2" };
      sprintf( label, "element_interface_%s%s_%s",
        ikind==0 ? "strain" : "stress", iavg ? "_average" : "", dn[idir] );
      ncomp = 3;
    }
    else if ( wk<5 ) {
      if ( !any_beam ) continue;
      const char *bn[5] = { "element_beam_force_y", "element_beam_force_z",
        "element_beam_moment_x", "element_beam_moment_y",
        "element_beam_moment_z" };
      strcpy( label, bn[wk] );
      ncomp = 3;
    }
    else if ( wk==5 ) {
      if ( !condif_temperature ) continue;
      strcpy( label, "element_flux_temperature" );
      ncomp = 3;
    }
    else if ( wk==6 ) {
      strcpy( label, "element_group" );
      ncomp = 1;
    }
    else {
      if ( !any_truss ) continue;
      strcpy( label, wk==7 ? "element_truss_force" :
        "element_truss_strain" );
      ncomp = 3;
    }
    gmsh_block_begin( fp, kind, label, time_current, step, ncomp,
      wk>=100 ? any_interface : nwritten );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      if ( wk>=100 && !db_active_index( ELEMENT_INTERFACE_STRAIN_AVERAGE,
           element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      gtype = gmsh_element_type_of( element, el[0], &order );
      if ( gtype==0 || length-1<gmsh_element_nnod(gtype) ) continue;
      array_set( val, 0., MDIM*MDIM );
      if ( wk>=100 ) {
        long int iv = wk-100, ikind = iv/(2*ndim), idir = iv%ndim,
          rec = ikind==0 ? ELEMENT_INTERFACE_STRAIN_AVERAGE :
            ELEMENT_INTERFACE_STRESS_AVERAGE;
        if ( db_active_index( rec, element, VERSION_NORMAL ) &&
             db_active_index( ELEMENT_INTERFACE_INTPNT_DIRECTION, element,
               VERSION_NORMAL ) &&
             db_len( ELEMENT_INTERFACE_INTPNT_DIRECTION, element,
               VERSION_NORMAL )>=9 ) {
          double a = db_dbl( rec, element, VERSION_NORMAL )[idir];
          double *dir = db_dbl( ELEMENT_INTERFACE_INTPNT_DIRECTION, element,
            VERSION_NORMAL );
          for ( idim=0; idim<3; idim++ ) val[idim] = a * dir[idir*3+idim];
        }
      }
      else if ( wk<5 ) {
        // f = ( -end 1 + end 2 ) / 2 of local force_moment component
        // wk+1, along the local axis (rows of element_beam_direction)
        if ( ( el[0]==-BEAM || el[0]==-TRUSSBEAM ) &&
             db_active_index( ELEMENT_BEAM_FORCE_MOMENT, element,
               VERSION_NORMAL ) &&
             db_active_index( ELEMENT_BEAM_DIRECTION, element,
               VERSION_NORMAL ) ) {
          double *fm = db_dbl( ELEMENT_BEAM_FORCE_MOMENT, element,
            VERSION_NORMAL );
          double *dir = db_dbl( ELEMENT_BEAM_DIRECTION, element,
            VERSION_NORMAL );
          k = wk + 1;
          double f = ( -fm[k] + fm[6+k] ) / 2.;
          long int axis = k<3 ? k : k-3;
          for ( idim=0; idim<MDIM; idim++ )
            val[idim] = f * dir[axis*MDIM+idim];
        }
      }
      else if ( wk==5 ) {
        if ( db_active_index( ELEMENT_FLUX_TEMPERATURE, element,
             VERSION_NORMAL ) ) {
          double *flux = db_dbl( ELEMENT_FLUX_TEMPERATURE, element,
            VERSION_NORMAL );
          long int npoint = db_len( ELEMENT_FLUX_TEMPERATURE, element,
            VERSION_NORMAL ) / ndim;
          for ( long int ipoint=0; ipoint<npoint; ipoint++ )
            for ( idim=0; idim<ndim; idim++ )
              val[idim] += flux[ipoint*ndim+idim];
          if ( npoint>0 )
            for ( idim=0; idim<ndim; idim++ ) val[idim] /= npoint;
        }
      }
      else if ( wk==6 ) {
        element_group = 0;
        db( ELEMENT_GROUP, element, &element_group, ddum, ldum,
          VERSION_NORMAL, GET_IF_EXISTS );
        val[0] = (double) element_group;
      }
      else {
        if ( ( el[0]==-TRUSS || el[0]==-TRUSSBEAM ) &&
             db_active_index( ELEMENT_TRUSS_DIRECTION, element,
               VERSION_NORMAL ) ) {
          double scalar = 0.;
          db( wk==7 ? ELEMENT_TRUSS_FORCE : ELEMENT_TRUSS_STRAIN, element,
            idum, &scalar, ldum, VERSION_NORMAL, GET_IF_EXISTS );
          double *dir = db_dbl( ELEMENT_TRUSS_DIRECTION, element,
            VERSION_NORMAL );
          for ( idim=0; idim<ndim; idim++ ) val[idim] = scalar * dir[idim];
        }
      }
      if ( element_data==-NO ) {
        long int nnod = gmsh_element_nnod( gtype );
        fprintf( fp, "%ld %ld ", element, nnod );
        for ( i=0; i<nnod; i++ )
          for ( k=0; k<ncomp; k++ ) fprintf( fp, "%.12e ", val[k] );
        fprintf( fp, "\n" );
      }
      else
        gmsh_line( fp, element, val, ncomp );
    }
    gmsh_block_end( fp, kind );
  }

  // (c) node_<dof>: every dof, value entries of node_dof
  // (d) node_<principal dof>_rhside: node_rhside of the primary unknown
  for ( long int rhside=0; rhside<2; rhside++ ) {
    for ( ipuknwn=0; ipuknwn<npuknwn_; ipuknwn+=n ) {
      iuknwn = ipuknwn*nder;
      n = gmsh_dof_count( ipuknwn, npuknwn_, nder, dof_type );
      if ( rhside && dof_principal[iuknwn]<0 ) continue;
      ncomp = gmsh_dof_ncomp( dof_type[iuknwn], dof_scal_vec_mat[iuknwn], n,
        &offset );
      if ( ncomp==0 ) continue;
      snprintf( label, MCHAR, rhside ? "node_%s_rhside" : "node_%s",
        db_name(dof_type[iuknwn]) );
      gmsh_block_begin( fp, "NodeData", label, time_current, step, ncomp,
        nnode );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        array_set( val, 0., MDIM*MDIM );
        if ( rhside ) {
          if ( db_active_index( NODE_RHSIDE, inod, VERSION_NORMAL ) )
            gmsh_dof_values( db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL ) +
              ipuknwn, 1, ncomp, n, offset, val );
        }
        else if ( db_active_index( NODE_DOF, inod, VERSION_NORMAL ) )
          gmsh_dof_values( db_dbl( NODE_DOF, inod, VERSION_NORMAL ) + iuknwn,
            nder, ncomp, n, offset, val );
        gmsh_line( fp, inod, val, ncomp );
      }
      gmsh_block_end( fp, "NodeData" );
    }
  }

  // (e) element_<dof>: dofs with dof_element_dof -yes, unweighted mean over
  // the integration points of element_intpnt_dof (element nodes' node_dof
  // mean when the element has no integration-point record)
  for ( ipuknwn=0; ipuknwn<npuknwn_ && nwritten>0; ipuknwn+=n ) {
    iuknwn = ipuknwn*nder;
    n = gmsh_dof_count( ipuknwn, npuknwn_, nder, dof_type );
    if ( dof_element_dof[iuknwn]!=-YES ) continue;
    ncomp = gmsh_dof_ncomp( dof_type[iuknwn], dof_scal_vec_mat[iuknwn], n,
      &offset );
    if ( ncomp==0 ) continue;
    snprintf( label, MCHAR, "element_%s", db_name(dof_type[iuknwn]) );
    gmsh_block_begin( fp, kind, label, time_current, step, ncomp, nwritten );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      gtype = gmsh_element_type_of( element, el[0], &order );
      if ( gtype==0 || length-1<gmsh_element_nnod(gtype) ) continue;
      long int nnol = length - 1, npoint = 0, nmean = 0;
      array_set( sum, 0., MDIM*MDIM );
      if ( db_active_index( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL ) ) {
        npoint = db_len( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL ) /
          nuknwn;
        if ( db_active_index( ELEMENT_INTPNT_NPOINT, element,
             VERSION_NORMAL ) ) {
          long int np = 0;
          db( ELEMENT_INTPNT_NPOINT, element, &np, ddum, ldum,
            VERSION_NORMAL, GET );
          if ( np>0 && np<npoint ) npoint = np;
        }
      }
      if ( npoint>0 ) {
        double *ipdof = db_dbl( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL );
        for ( long int ipoint=0; ipoint<npoint; ipoint++ ) {
          gmsh_dof_values( ipdof + ipoint*nuknwn + iuknwn, nder, ncomp, n,
            offset, val );
          for ( k=0; k<ncomp; k++ ) sum[k] += val[k];
        }
        nmean = npoint;
      }
      else {
        for ( i=0; i<nnol; i++ ) {
          if ( !db_active_index( NODE_DOF, el[1+i], VERSION_NORMAL ) )
            continue;
          gmsh_dof_values( db_dbl( NODE_DOF, el[1+i], VERSION_NORMAL ) +
            iuknwn, nder, ncomp, n, offset, val );
          for ( k=0; k<ncomp; k++ ) sum[k] += val[k];
          nmean++;
        }
      }
      for ( k=0; k<ncomp; k++ ) val[k] = nmean>0 ? sum[k]/nmean : 0.;
      if ( element_data==-NO ) {
        long int nnod = gmsh_element_nnod( gtype );
        fprintf( fp, "%ld %ld ", element, nnod );
        for ( i=0; i<nnod; i++ )
          for ( k=0; k<ncomp; k++ ) fprintf( fp, "%.12e ", val[k] );
        fprintf( fp, "\n" );
      }
      else
        gmsh_line( fp, element, val, ncomp );
    }
    gmsh_block_end( fp, kind );
  }

  // (f) post_calcul: node_dof_calcul, named
  // node_<unknown>_<operator>_<result name>. Professional probes: q5many
  // post_calcul -groundflow_pressure -total_pressure ->
  // node_groundflow_pressure_total_pressure_to_pres (scalar line style);
  // c27/verify v5 -materi_stress -privec -> one 3-component block per
  // eigenvector, node_materi_stress_privec_<x name>_<y name>_<z name>, the
  // z value written as a literal 0.0 in 2D. The groundflow pressure
  // operators -total/-static/-dynamic are named <operator>_pressure.
  long int *unknown_operat = get_new_int( DATA_ITEM_SIZE );
  long int *calcul_svm = get_new_int( DATA_ITEM_SIZE );
  if ( db_max_index( POST_CALCUL_SCAL_VEC_MAT, ldum, VERSION_NORMAL, GET )>=0 )
    db( POST_CALCUL_SCAL_VEC_MAT, 0, calcul_svm, ddum, ncalcul,
      VERSION_NORMAL, GET );
  long int have_operat = ncalcul>0 && db( POST_CALCUL_UNKNOWN_OPERAT, 0,
    unknown_operat, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) &&
    ldum>=2*ncalcul;
  long int nc=1;
  for ( icalcul=0; icalcul<ncalcul; icalcul+=nc ) {
    nc = ( calcul_svm[icalcul]==-VECTOR && icalcul+3<=ncalcul ) ? 3 : 1;
    char names[3*MCHAR] = "";
    for ( k=0; k<nc; k++ ) {
      if ( k>0 ) strcat( names, "_" );
      strcat( names, post_calcul_names[icalcul+k] );
    }
    if ( have_operat ) {
      long int unknown = unknown_operat[icalcul*2+0],
        operat = labs( unknown_operat[icalcul*2+1] );
      char opname[MCHAR];
      strcpy( opname, db_name(operat) );
      if ( labs(unknown)==GROUNDFLOW_PRESSURE &&
           ( operat==TOTAL || operat==STATIC || operat==DYNAMIC ) )
        strcat( opname, "_pressure" );
      snprintf( label, MCHAR, "node_%s_%s_%s", db_name(unknown), opname,
        names );
    }
    else
      snprintf( label, MCHAR, "node_%s", names );
    gmsh_block_begin( fp, "NodeData", label, time_current, step, nc, nnode );
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
      array_set( val, 0., 3 );
      if ( db_active_index( NODE_DOF_CALCUL, inod, VERSION_NORMAL ) )
        for ( k=0; k<nc; k++ )
          val[k] = db_dbl( NODE_DOF_CALCUL, inod, VERSION_NORMAL )[icalcul+k];
      if ( nc==1 ) fprintf( fp, "%ld %.12e\n", inod, val[0] );
      else {
        fprintf( fp, "%ld ", inod );
        for ( k=0; k<3; k++ ) {
          if ( k>=ndim ) fprintf( fp, "0.0 " );
          else fprintf( fp, "%.12e ", val[k] );
        }
        fprintf( fp, "\n" );
      }
    }
    gmsh_block_end( fp, "NodeData" );
  }

  fclose( fp );

  delete[] unknown_operat;
  delete[] calcul_svm;
  delete[] dof_type;
  delete[] dof_scal_vec_mat;
  delete[] dof_principal;
  delete[] dof_element_dof;
  delete[] el;

  if ( swit ) pri( "Out routine PRINT_GMSH" );
}
