/*
    Copyright (C) 2026  Tochnog GNU contributors

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software
    Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

// control_mesh_rotate in a 2D run (manual Professional 6.238 / 6.239,
// BACKLOG C46c): the 2D (axisymmetric) state is swept around the y axis
// into a complete 3D input, which is then run as a new calculation. The
// dimension of a run never changes: the 2D run writes
//   <base>_rotate3d.dat       initialisation (3D), copied records
//                             (groups, remaining control indices, ...),
//                             an include of the generated part
//   <base>_rotate3d_mesh.dat  swept nodes / elements, rotated node_dof,
//                             time_current
// ends as usual (its own .dbs and plot files), and the program is
// re-executed on <base>_rotate3d.dat. Old y becomes z; a node at radius r
// and sweep angle t goes to (r cos t, r sin t, y). The theta 0 nodes and
// elements keep their 2D numbers, copy k gets number + k*offset (the
// Professional numbering); nodes on the axis are not copied. quad4 ->
// hex8 (prism6 with a side on the axis), tria3 -> prism6 (tet4 with a
// side on the axis). A record that is not translated stops the run with
// an error naming it; nothing is dropped silently.

#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"
#include "tn_format.h"
#ifndef _WIN32
#include <unistd.h>
#endif
#include <limits.h>
#ifndef PATH_MAX
#define PATH_MAX 4096
#endif
#include <cmath>
#include <string>
#include <vector>

#define ROTATE3D_EXTENT_TOL 1.e-8

// 2D dof layout (DOF_LABEL / DOF_SCAL_VEC_MAT), loaded by mesh_rotate_to_3d

void rotate3d_program_put( const char *argv0 )

{
  auto &rotate3d_program = tn::current_run().solver.rotate.rotate3d_program;
  long int n = -1;
#ifndef _WIN32
  n = (long int) readlink( "/proc/self/exe", rotate3d_program,
    sizeof(rotate3d_program)-1 );
#endif
  if ( n>0 )
    rotate3d_program[n] = '\0';
  else {
    std::string prog = tn::capped( tn::format( "%s", argv0 ),
      sizeof(rotate3d_program) );
    array_move( prog.data(), rotate3d_program, prog.size() );
    rotate3d_program[prog.size()] = '\0';
  }
}

// records present at the end of the input: only these (with their current
// values) are candidates for the 3D input; everything created by the
// calculation is output and is not copied
void rotate3d_mark_input( void )

{
  auto &rotate3d_given = tn::current_run().solver.rotate.rotate3d_given;
  long int idat=0, max=0;

  rotate3d_given.assign( MDAT, 0 );
  for ( idat=1; idat<MDAT-1; idat++ ) {
    if ( !db_version( idat, VERSION_NORMAL ) ) continue;
    db_max_index( idat, max, VERSION_NORMAL, GET );
    if ( max>=0 ) rotate3d_given[idat] = 1;
  }
}

long int rotate3d_pending( void )

{
  return tn::current_run().solver.rotate.rotate3d_file[0]!='\0';
}

void rotate3d_exec( void )

{
  auto &st = tn::current_run().solver.rotate;
  auto &rotate3d_file = st.rotate3d_file;
  auto &rotate3d_program = st.rotate3d_program;
  if ( !rotate3d_pending() ) return;
  ofstream log( "tn.log", ios::app );
  log << "\ncontrol_mesh_rotate: the calculation continues in 3D with data file "
      << rotate3d_file << ".\n";
  log.close();
  tn::out() << "\ncontrol_mesh_rotate: the calculation continues in 3D with data file "
       << rotate3d_file << ".\n" << flush;
  // run_main starts this input only after the 2D context, scope and guard
  // have been destroyed. Copies do not refer into that context.
  throw tn::rotate3d_request{rotate3d_program, rotate3d_file};
}

static void rotate3d_error( const char *what, const char *name )

{
  pri( "\nError in control_mesh_rotate (2D to 3D)." );
  if ( name==NULL )
    pri( what );
  else {
    std::string s = std::string(what) + " " + name;
    pri( s.c_str() );
  }
  tn::fatal(TN_EXIT_STATUS);
}

static long int name_starts( long int idat, const char *prefix )

{
  return !strncmp( db_name(idat), prefix, strlen(prefix) );
}

// 2D dof label -> 3D dof label: x stays x (radial at theta 0), y becomes z
// (axial), z becomes y (hoop at theta 0). Tensor names keep the canonical
// order of their two index letters. The 3D names are not defined in the
// 2D database, so the name is returned as text.
static std::string rotate3d_label( long int label )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.rotate;
  std::vector<long int> &r3_label = st.r3_label;
  std::vector<long int> &r3_svm = st.r3_svm;
  long int i=0, found=-1;
  std::string s = db_name( label );
  long int n = s.size();

  for ( i=0; i<ini.nuknwn; i++ ) {
    if ( labs(r3_label[i])==labs(label) ) { found = i; break; }
  }
  if ( found<0 || r3_svm[found]==-SCALAR ) return s;
  auto swap_letter = []( char c ) {
    if ( c=='y' ) return 'z';
    if ( c=='z' ) return 'y';
    return c;
  };
  if ( r3_svm[found]==-VECTOR ) {
    s[n-1] = swap_letter( s[n-1] );
  }
  else {
    char a = swap_letter( s[n-2] ), b = swap_letter( s[n-1] );
    if ( a>b ) { char t = a; a = b; b = t; }
    s[n-2] = a; s[n-1] = b;
  }
  return s;
}

// one 3D dof: its source in the 2D node_dof and how it is formed
struct Rotate3dDof {
  std::string name;
  long int kind;     // 0 scalar, 1 vector, 2 tensor
  long int src[6];   // 2D positions of the family (vector: x y; tensor:
                     // xx xy xz yy yz zz)
  long int comp;     // 3D component: vector 0..2, tensor 0..5
};

static long int tensor_slot( char a, char b )

{
  long int i = a-'x', j = b-'x';
  if ( i>j ) { long int t = i; i = j; j = t; }
  if ( i==0 ) return j;            // xx xy xz
  if ( i==1 ) return 2 + j;        // yy yz
  return 5;                        // zz
}

static void rotate3d_layout( std::vector<Rotate3dDof> &layout )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.rotate;
  std::vector<long int> &r3_label = st.r3_label;
  std::vector<long int> &r3_svm = st.r3_svm;
  long int i=0, j=0, c=0;

  layout.clear();
  for ( i=0; i<ini.nuknwn; ) {
    std::string s = db_name( r3_label[i] );
    long int n = s.size();
    if ( r3_svm[i]==-VECTOR ) {
      if ( i+1>=ini.nuknwn || s[n-1]!='x' )
        rotate3d_error( "unexpected vector dof", s.c_str() );
      std::string base = s.substr( 0, n-1 );
      for ( c=0; c<3; c++ ) {
        Rotate3dDof d;
        d.name = base + (char)('x'+c);
        d.kind = 1; d.comp = c;
        d.src[0] = i; d.src[1] = i+1;
        layout.push_back( d );
      }
      i += 2;
    }
    else if ( r3_svm[i]==-MATRIX ) {
      if ( i+5>=ini.nuknwn || s.substr(n-2)!="xx" )
        rotate3d_error( "unexpected tensor dof", s.c_str() );
      std::string base = s.substr( 0, n-2 );
      for ( j=0; j<6; j++ ) {
        std::string sj = db_name( r3_label[i+j] );
        long int nj = sj.size();
        if ( sj.substr(0,nj-2)!=base )
          rotate3d_error( "unexpected tensor dof", sj.c_str() );
      }
      const char *comps[6] = { "xx", "xy", "xz", "yy", "yz", "zz" };
      for ( c=0; c<6; c++ ) {
        Rotate3dDof d;
        d.name = base + comps[c];
        d.kind = 2; d.comp = c;
        for ( j=0; j<6; j++ ) {
          std::string sj = db_name( r3_label[i+j] );
          long int nj = sj.size();
          d.src[tensor_slot(sj[nj-2],sj[nj-1])] = i+j;
        }
        layout.push_back( d );
      }
      i += 6;
    }
    else {
      Rotate3dDof d;
      d.name = s; d.kind = 0; d.comp = 0; d.src[0] = i;
      layout.push_back( d );
      i += 1;
    }
  }
}

// value of 3D dof d at sweep angle t from the 2D dof values v
static double rotate3d_value( const Rotate3dDof &d, const double v[],
  double t )

{
  double c = cos(t), s = sin(t);
  if ( d.kind==0 ) return v[d.src[0]];
  if ( d.kind==1 ) {
    double vr = v[d.src[0]], vy = v[d.src[1]];
    if ( d.comp==0 ) return vr*c;
    if ( d.comp==1 ) return vr*s;
    return vy;
  }
  // tensor: 2D axes (r, axial, hoop) are the 2D (x, y, z) components;
  // in 3D e_r = (c, s, 0), e_axial = (0, 0, 1), e_hoop = (-s, c, 0)
  double S[3][3], e[3][3] = { { c, s, 0. }, { 0., 0., 1. }, { -s, c, 0. } };
  long int a=0, b=0;
  S[0][0] = v[d.src[0]]; S[0][1] = S[1][0] = v[d.src[1]];
  S[0][2] = S[2][0] = v[d.src[2]]; S[1][1] = v[d.src[3]];
  S[1][2] = S[2][1] = v[d.src[4]]; S[2][2] = v[d.src[5]];
  long int ii[6] = { 0, 0, 0, 1, 1, 2 }, jj[6] = { 0, 1, 2, 1, 2, 2 };
  double sum = 0.;
  for ( a=0; a<3; a++ )
    for ( b=0; b<3; b++ )
      sum += S[a][b] * e[a][ii[d.comp]] * e[b][jj[d.comp]];
  return sum;
}

// the sweep: copy k of a 2D node at angle k*dt; the axis nodes are shared

// geometry entities (they select nodes; resolved on the 2D mesh) and the
// geometry records that only change which nodes an entity selects (they are
// applied by the 2D resolution, so they are not copied)
static long int r3_is_entity( long int idat )

{
  static const long int entities[] = { GEOMETRY_BRICK, GEOMETRY_CIRCLE,
    GEOMETRY_CIRCLE_PART, GEOMETRY_CIRCLE_SEGMENT, GEOMETRY_CIRCLE_SMALLSEGMENT,
    GEOMETRY_CYLINDER, GEOMETRY_CYLINDER_PART, GEOMETRY_CYLINDER_SEGMENT,
    GEOMETRY_ELLIPSE, GEOMETRY_HEXAHEDRAL, GEOMETRY_LINE, GEOMETRY_LIST,
    GEOMETRY_POINT, GEOMETRY_POLYNOMIAL, GEOMETRY_QUADRILATERAL, GEOMETRY_SET,
    GEOMETRY_SPHERE, GEOMETRY_SPHERE_SEGMENT, GEOMETRY_TETRAHEDRAL,
    GEOMETRY_TRIANGLE, -1 };
  for ( long int i=0; entities[i]>=0; i++ )
    if ( labs(idat)==entities[i] ) return 1;
  return 0;
}

static long int r3_is_selection_modifier( long int idat )

{
  static const long int modifiers[] = { GEOMETRY_NODE_TYPE,
    GEOMETRY_PROJECTION_TYPE, GEOMETRY_METHOD, GEOMETRY_EXCLUDE,
    GEOMETRY_ELEMENT_GEOMETRY, GEOMETRY_ELEMENT_GEOMETRY_METHOD,
    GEOMETRY_ELEMENT_GROUP, GEOMETRY_ELEMENT_GROUP_METHOD,
    GEOMETRY_LINE_EPS_ISO, GEOMETRY_QUADRILATERAL_EPS_ISO,
    GEOMETRY_TRIANGLE_EPSISO, GEOMETRY_CYLINDER_PART_START_VECTOR, -1 };
  for ( long int i=0; modifiers[i]>=0; i++ )
    if ( labs(idat)==modifiers[i] ) return 1;
  return 0;
}

// the loads that are translated (T3): gravity and the edge / volume loads
// selected by a geometry, with their time tables
static long int r3_is_force( long int idat )

{
  static const long int forces[] = { FORCE_GRAVITY, FORCE_GRAVITY_TIME,
    FORCE_GRAVITY_GEOMETRY, FORCE_ELEMENT_EDGE, FORCE_ELEMENT_EDGE_GEOMETRY,
    FORCE_ELEMENT_EDGE_TIME, FORCE_ELEMENT_EDGE_NORMAL,
    FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY, FORCE_ELEMENT_EDGE_NORMAL_TIME,
    FORCE_ELEMENT_VOLUME, FORCE_ELEMENT_VOLUME_GEOMETRY,
    FORCE_ELEMENT_VOLUME_TIME, -1 };
  for ( long int i=0; forces[i]>=0; i++ )
    if ( labs(idat)==forces[i] ) return 1;
  return 0;
}

static long int r3_node_k( long int n, long int kk )

{
  auto &r3s = tn::current_run().solver.rotate.r3s;
  if ( r3s.on_axis[n] ) return n;
  if ( r3s.full && kk==r3s.nel ) kk = 0;
  return n + kk*r3s.node_offset;
}

// all 3D copies of a set of 2D nodes (an axis node once)
static void r3_swept( const std::vector<long int> &nodes2d,
  std::vector<long int> &nodes3d )

{
  auto &r3s = tn::current_run().solver.rotate.r3s;
  nodes3d.clear();
  for ( long int kk=0; kk<=r3s.ncopy; kk++ )
    for ( size_t j=0; j<nodes2d.size(); j++ )
      if ( kk==0 || !r3s.on_axis[nodes2d[j]] )
        nodes3d.push_back( r3_node_k( nodes2d[j], kk ) );
}

// the 2D nodes selected by a geometry entity (name, index)
static void r3_geometry_nodes( long int entity[], std::vector<long int> &nodes )

{
  long int inod=0, max_node=0, found=0;
  double rdum=0., ddum[MDIM];

  nodes.clear();
  db_highest_index( NODE, max_node, VERSION_NORMAL );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    found = 0;
    geometry( inod, ddum, entity, found, rdum, ddum, rdum, ddum,
      NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
    if ( found ) nodes.push_back( inod );
  }
}

// write 3D nodes as geometry_list records of at most DATA_ITEM_SIZE nodes;
// returns their indices
static void r3_geometry_lists( ofstream &out, const std::vector<long int> &nodes3d,
  std::vector<long int> &lists )

{
  long int &r3_geometry_next =
    tn::current_run().solver.rotate.r3_geometry_next;
  lists.clear();
  for ( size_t j=0; j<nodes3d.size(); j+=DATA_ITEM_SIZE ) {
    long int index = r3_geometry_next++;
    out << "geometry_list " << index;
    for ( size_t m=j; m<nodes3d.size() && m<j+DATA_ITEM_SIZE; m++ )
      out << " " << nodes3d[m];
    out << "\n";
    lists.push_back( index );
  }
}

// a geometry reference (name, index) in a copied record becomes one
// geometry_list of the swept nodes
static long int r3_geometry_reference( ofstream &out, long int idat,
  long int entity[] )

{
  long int &r3_geometry_next =
    tn::current_run().solver.rotate.r3_geometry_next;
  std::vector<long int> nodes2d, nodes3d, lists;
  r3_geometry_nodes( entity, nodes2d );
  r3_swept( nodes2d, nodes3d );
  if ( nodes3d.size()>DATA_ITEM_SIZE ) {
    std::string m = std::string(db_name(idat)) + " (" +
      db_name(labs(entity[0])) + " selects more than DATA_ITEM_SIZE swept nodes)";
    pri( "\nError in control_mesh_rotate (2D to 3D)." );
    pri( "cannot translate record", m.c_str() );
    tn::fatal(TN_EXIT_STATUS);
  }
  r3_geometry_lists( out, nodes3d, lists );
  if ( lists.empty() ) {
    long int index = r3_geometry_next++;
    out << "geometry_list " << index << " -1\n";
    return index;
  }
  return lists[0];
}

static void write_int_value( ofstream &out, long int v, long int map_labels )

{
  if ( v<0 ) {
    if ( map_labels )
      out << " -" << rotate3d_label( labs(v) );
    else
      out << " -" << db_name( labs(v) );
  }
  else
    out << " " << v;
}

// copy one record (all its indices, or the indices above icontrol for a
// control record) with the dof names translated
static void rotate3d_copy_record( ofstream &out, long int idat,
  long int min_index )

{
  long int index=0, max=0, i=0, l=0;

  db_max_index( idat, max, VERSION_NORMAL, GET );
  for ( index=min_index; index<=max; index++ ) {
    if ( !db_active_index( idat, index, VERSION_NORMAL ) ) continue;
    l = db_len( idat, index, VERSION_NORMAL );
    if ( db_type(idat)==INTEGER ) {
      std::vector<long int> ival( db_int( idat, index, VERSION_NORMAL ),
        db_int( idat, index, VERSION_NORMAL ) + l );
      std::vector<long int> list_of( l, -1 );
      for ( i=0; i+1<l; i++ ) {
        if ( ival[i]<0 && r3_is_entity( ival[i] ) ) {
          long int entity[2] = { ival[i], ival[i+1] };
          list_of[i] = r3_geometry_reference( out, idat, entity );
          i++;
        }
      }
      out << db_name(idat) << " ";
      if ( !db_no_index(idat) ) out << index;
      for ( i=0; i<l; i++ ) {
        if ( list_of[i]>=0 ) {
          out << " -geometry_list " << list_of[i];
          i++;
        }
        else
          write_int_value( out, ival[i], 1 );
      }
    }
    else {
      double *dval = db_dbl( idat, index, VERSION_NORMAL );
      out << db_name(idat) << " ";
      if ( !db_no_index(idat) ) out << index;
      for ( i=0; i<l; i++ ) out << " " << dval[i];
    }
    out << "\n";
  }
}

// records whose layout depends on the number of space dimensions or on
// the 2D geometry, and that are not translated yet
static long int rotate3d_untranslated( long int idat )

{
  static const char *prefixes[] = { "geometry_", "bounda_", "force_",
    "mpc_", "slide_", "contact_", "crack_", "tendon", "safety_slip_",
    "mesh_gid_", "post_point", "post_line", "post_quadrilateral",
    "dependency_", "nonlocal_", "wave_", NULL };
  static const char *names[] = { "group_condif_flow",
    "group_condif_conductivity", "group_groundflow_permeability",
    "group_spring_direction", "options_mesh", "node_damping",
    "node_force", "node_inertia", "node_mass", "node_stiffness",
    "node_remesh_allowed", "node_remesh_velocity", "node_print", NULL };
  long int i=0;
  if ( idat==BOUNDA_DOF || idat==BOUNDA_UNKNOWN || idat==BOUNDA_TIME )
    return 0;
  if ( r3_is_force( idat ) ) return 0;
  if ( r3_is_entity( idat ) || r3_is_selection_modifier( idat ) )
    return 0;
  for ( i=0; prefixes[i]!=NULL; i++ )
    if ( name_starts( idat, prefixes[i] ) ) return 1;
  for ( i=0; names[i]!=NULL; i++ )
    if ( !strcmp( db_name(idat), names[i] ) ) return 1;
  return 0;
}

// a load vector over the principal dofs (force_element_edge / _volume) or
// over the space directions (force_gravity): the radial component must be
// zero (in 3D it is not one direction), the axial one goes to z
static void r3_write_load( ofstream &out, long int idat )

{
  auto &ini = tn::current_run().init;
  auto &r3_svm = tn::current_run().solver.rotate.r3_svm;
  long int index=0, max=0, l=0, j=0, ldum=0;

  std::vector<long int> princ( ini.nuknwn>0 ? ini.nuknwn : 1, -1 );
  if ( ini.nuknwn>0 )
    db_get_if_exists( DOF_PRINCIPAL, 0, princ.data(), ldum );
  db_max_index( idat, max, VERSION_NORMAL, GET );
  for ( index=0; index<=max; index++ ) {
    if ( !db_active_index( idat, index, VERSION_NORMAL ) ) continue;
    l = db_len( idat, index, VERSION_NORMAL );
    double *v = db_dbl( idat, index, VERSION_NORMAL );
    std::vector<double> v3;
    if ( idat==FORCE_GRAVITY ) {
      if ( v[0]!=0. )
        rotate3d_error( "cannot translate a radial force_gravity (it is not "
          "one direction in 3D)", NULL );
      v3.push_back( 0. ); v3.push_back( 0. ); v3.push_back( v[1] );
    }
    else {
      // principal dofs in 2D order: a vector family gets its z slot
      long int p=0;
      for ( long int u=0; u<ini.nuknwn && p<l; u++ ) {
        if ( princ[u]!=p ) continue;
        if ( r3_svm[u]==-VECTOR ) {
          if ( v[p]!=0. ) {
            std::string m = std::string(db_name(idat)) + " " +
              std::to_string(index) + " (radial component)";
            rotate3d_error( "cannot translate record", m.c_str() );
          }
          v3.push_back( 0. ); v3.push_back( 0. ); v3.push_back( v[p+1] );
          p += 2; u++;
        }
        else {
          v3.push_back( v[p] );
          p++;
        }
      }
    }
    out << db_name(idat) << " ";
    if ( !db_no_index(idat) ) out << index;
    for ( j=0; j<(long int)v3.size(); j++ ) out << " " << v3[j];
    out << "\n";
  }
}

// the 2D nodes of a bounda node selection (as bounda.cc reads it) and the
// position of the first dof
static void r3_selection( long int val[], long int length,
  long int &iu_start, std::vector<long int> &nodes )

{
  long int inod=0, max_node=0, len=length, range_length=0;

  nodes.clear();
  db_highest_index( NODE, max_node, VERSION_NORMAL );
  if ( val[0]==-RA ) {
    std::vector<long int> integer_range;
    range_expand( val, integer_range, len, range_length );
    iu_start = len;
    for ( long int j=0; j<range_length; j++ )
      if ( db_active_index( NODE, integer_range[j], VERSION_NORMAL ) )
        nodes.push_back( integer_range[j] );
  }
  else if ( val[0]==-ALL || val[0]==-NODE_SET ) {
    iu_start = 1;
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
      if ( val[0]==-NODE_SET &&
           !db_active_index( NODE_SET, inod, VERSION_NORMAL ) ) continue;
      nodes.push_back( inod );
    }
  }
  else if ( val[0]<0 && r3_is_entity( val[0] ) ) {
    iu_start = 2;
    r3_geometry_nodes( val, nodes );
  }
  else if ( val[0]<0 )
    rotate3d_error( "cannot translate the node selection of a bounda_dof record:",
      db_name(labs(val[0])) );
  else {
    iu_start = 1;
    if ( db_active_index( NODE, val[0], VERSION_NORMAL ) )
      nodes.push_back( val[0] );
  }
}

// one 3D bounda_dof record per geometry_list chunk, with the bounda_time
// of the 2D record (or a zero time when time==NULL)
static void r3_write_bounda( ofstream &out, long int &next,
  const std::vector<long int> &nodes3d, const std::vector<std::string> &dofs,
  const double *time, long int ntime, long int cylindrical )

{
  std::vector<long int> lists;
  if ( nodes3d.empty() || dofs.empty() ) return;
  r3_geometry_lists( out, nodes3d, lists );
  for ( size_t j=0; j<lists.size(); j++ ) {
    long int index = next++;
    out << "bounda_dof " << index << " -geometry_list " << lists[j];
    for ( size_t d=0; d<dofs.size(); d++ ) out << " -" << dofs[d];
    out << "\n";
    if ( time!=NULL ) {
      out << "bounda_time " << index;
      for ( long int m=0; m<ntime; m++ ) out << " " << time[m];
      out << "\n";
    }
    else
      out << "bounda_time " << index << " 0. 0. 1.e30 0.\n";
    // radial to the z axis; bounda.cc needs a first point that is not the
    // origin
    if ( cylindrical )
      out << "bounda_dof_cylindrical " << index << " 0. 0. -1. 0. 0. 1.\n";
  }
}

// bounda_dof / bounda_unknown of the 2D run, and the symmetry of the cut
// planes of a sweep over less than 360 degrees
static void rotate3d_boundary( ofstream &out )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().solver.rotate;
  auto &r3s = st.r3s;
  std::vector<long int> &r3_label = st.r3_label;
  std::vector<long int> &r3_svm = st.r3_svm;
  long int item=0, iboun=0, max=0, length=0, iu_start=0, j=0, next=0,
    nmpc=0, max_node=0;
  std::vector<char> inplane;   // 3D node with both in-plane velocities set

  db_highest_index( NODE, max_node, VERSION_NORMAL );
  inplane.assign( max_node + (r3s.ncopy+1)*r3s.node_offset + 1, 0 );

  for ( long int pass=0; pass<2; pass++ ) {
    item = ( pass==0 ) ? BOUNDA_DOF : BOUNDA_UNKNOWN;
    db_max_index( item, max, VERSION_NORMAL, GET );
    for ( iboun=0; iboun<=max; iboun++ ) {
      if ( !db_active_index( item, iboun, VERSION_NORMAL ) ) continue;
      length = db_len( item, iboun, VERSION_NORMAL );
      std::vector<long int> val( db_int( item, iboun, VERSION_NORMAL ),
        db_int( item, iboun, VERSION_NORMAL ) + length );
      std::vector<long int> nodes2d, nodes3d, axis2d, off2d;
      r3_selection( val.data(), length, iu_start, nodes2d );
      const double *time = NULL;
      long int ntime = 0;
      if ( db_active_index( BOUNDA_TIME, iboun, VERSION_NORMAL ) ) {
        time = db_dbl( BOUNDA_TIME, iboun, VERSION_NORMAL );
        ntime = db_len( BOUNDA_TIME, iboun, VERSION_NORMAL );
      }
      long int time_zero = 1;
      for ( j=1; j<ntime; j+=2 ) if ( time[j]!=0. ) time_zero = 0;
      // dofs: scalars and tensors keep / permute their names, the axial
      // component (y) becomes z, the radial one (x) is radial to the z axis
      std::vector<std::string> plain, radial;
      for ( j=iu_start; j<length; j++ ) {
        long int d = val[j], found = -1;
        if ( d==-VELN )
          rotate3d_error( "cannot translate bounda_dof -veln (not yet available)", NULL );
        for ( long int u=0; u<ini.nuknwn; u++ )
          if ( labs(r3_label[u])==labs(d) ) { found = u; break; }
        std::string name = db_name( labs(d) );
        if ( found<0 || r3_svm[found]!=-VECTOR ) {
          plain.push_back( rotate3d_label( labs(d) ) );
          continue;
        }
        std::string base = name.substr( 0, name.size()-1 );
        if ( name[name.size()-1]=='y' )
          plain.push_back( base + "z" );
        else {
          if ( base!="vel" )
            rotate3d_error( "cannot translate a radial bounda_dof of", name.c_str() );
          radial.push_back( base + "x" );
          radial.push_back( base + "y" );
        }
      }
      r3_swept( nodes2d, nodes3d );
      r3_write_bounda( out, next, nodes3d, plain, time, ntime, 0 );
      if ( !radial.empty() ) {
        for ( j=0; j<(long int)nodes2d.size(); j++ ) {
          if ( r3s.on_axis[nodes2d[j]] ) axis2d.push_back( nodes2d[j] );
          else off2d.push_back( nodes2d[j] );
        }
        if ( !axis2d.empty() && !time_zero )
          rotate3d_error( "a non-zero radial bounda_dof on the axis:",
            db_name(item) );
        r3_swept( off2d, nodes3d );
        r3_write_bounda( out, next, nodes3d, radial, time, ntime, 1 );
        for ( j=0; j<(long int)nodes3d.size(); j++ ) inplane[nodes3d[j]] = 1;
        r3_swept( axis2d, nodes3d );
        r3_write_bounda( out, next, nodes3d, radial, NULL, 0, 0 );
        for ( j=0; j<(long int)nodes3d.size(); j++ ) inplane[nodes3d[j]] = 1;
      }
    }
  }

  // cut planes of a partial sweep: zero normal (hoop) velocity, as the
  // axisymmetric solution; a node whose in-plane velocity is already
  // prescribed is skipped
  if ( r3s.full || !ini.materi_velocity ) return;
  std::vector<long int> plane0, plane1, axis;
  for ( long int inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    if ( r3s.on_axis[inod] ) {
      if ( !inplane[inod] ) axis.push_back( inod );
      continue;
    }
    if ( !inplane[r3_node_k(inod,0)] ) plane0.push_back( r3_node_k(inod,0) );
    if ( !inplane[r3_node_k(inod,r3s.nel)] )
      plane1.push_back( r3_node_k(inod,r3s.nel) );
  }
  std::vector<std::string> vy( 1, "vely" ), vx( 1, "velx" ), vxy;
  vxy.push_back( "velx" ); vxy.push_back( "vely" );
  r3_write_bounda( out, next, plane0, vy, NULL, 0, 0 );
  r3_write_bounda( out, next, axis, vxy, NULL, 0, 0 );
  double a = r3s.nel * r3s.dt, sa = sin(a), ca = cos(a);
  if ( fabs(sa)<1.e-12 )
    r3_write_bounda( out, next, plane1, vy, NULL, 0, 0 );
  else if ( fabs(ca)<1.e-12 )
    r3_write_bounda( out, next, plane1, vx, NULL, 0, 0 );
  else {
    // hoop direction n = (-sin a, cos a): n_x velx + n_y vely = 0 as
    // velx = (cos a / sin a) vely (slave velx, as the -veln mpc)
    long int max_mpc = -1;
    db_max_index( MPC_NODE_NUMBER, max_mpc, VERSION_NORMAL, GET );
    nmpc = max_mpc + 1;
    for ( j=0; j<(long int)plane1.size(); j++ ) {
      out << "mpc_node_number " << nmpc << " " << plane1[j] << " -velx "
          << plane1[j] << " -vely\n";
      out << "mpc_node_factor " << nmpc << " " << ca/sa << "\n";
      nmpc++;
    }
  }
}

// integration-point transfer (C46c): the 3D points get the 2D point values
// instead of the nodal projection, which is smoothed and not in
// equilibrium (2D run of a cylinder with a partial top load: 9 % error in
// the radial displacement through node_dof, 5e-6 through the points). A
// hex8 point (i, j, l) of the default 2x2x2 rule IS the quad4 point (i, j)
// at the sweep angle of the point; a prism6 or tet4 point (elements on the
// axis) takes the 2D field at its (r, z), interpolated between the 2x2
// Gauss points of the quad4 (a tria3 has one point). Any other rule falls
// back to the node_dof initialisation (global_element_dof_from_node_dof).
static const double R3_GAUSS = 0.577350269189625764509148780502;

// 2D point values of element ielem; 0 when the default rule is not there
static long int r3_intpnt_2d( long int ielem, long int name, long int group,
  std::vector<double> &vals, long int &npoint )

{
  auto &ini = tn::current_run().init;
  long int ldum=0, value=0;

  if ( ini.nuknwn<1 ) return 0;
  value = -YES;
  db_get_if_exists( OPTIONS_ELEMENT_DOF, 0, &value, ldum );
  if ( value==-NO ) return 0;
  if ( db_active_index( GROUP_INTEGRATION_POINTS, group, VERSION_NORMAL ) ||
       db_active_index( GROUP_INTEGRATION_METHOD, group, VERSION_NORMAL ) )
    return 0;
  if ( !db_active_index( ELEMENT_INTPNT_DOF, ielem, VERSION_NORMAL ) ) return 0;
  long int len = db_len( ELEMENT_INTPNT_DOF, ielem, VERSION_NORMAL );
  npoint = len / ini.nuknwn;
  if ( npoint*ini.nuknwn!=len ) return 0;
  if ( name==-QUAD4 && npoint!=4 ) return 0;
  if ( name==-TRIA3 && npoint!=1 ) return 0;
  double *d = db_dbl( ELEMENT_INTPNT_DOF, ielem, VERSION_NORMAL );
  vals.assign( d, d+len );
  return 1;
}

// 2D field of a quad4 / tria3 at (r, z): inverse bilinear map, then the
// Lagrange interpolation through the Gauss abscissae
static void r3_intpnt_eval( long int name, const double c2[], const
  std::vector<double> &vals, long int npoint, double r, double z,
  std::vector<double> &out )

{
  auto &ini = tn::current_run().init;
  out.assign( ini.nuknwn, 0. );
  if ( name==-TRIA3 || npoint==1 ) {
    for ( long int u=0; u<ini.nuknwn; u++ ) out[u] = vals[u];
    return;
  }
  double xi = 0., eta = 0.;
  for ( long int iter=0; iter<50; iter++ ) {
    double h[4] = { (1-xi)*(1-eta)/4., (1+xi)*(1-eta)/4., (1-xi)*(1+eta)/4.,
      (1+xi)*(1+eta)/4. };
    double hx[4] = { -(1-eta)/4., (1-eta)/4., -(1+eta)/4., (1+eta)/4. };
    double he[4] = { -(1-xi)/4., -(1+xi)/4., (1-xi)/4., (1+xi)/4. };
    double f0 = -r, f1 = -z, j00=0., j01=0., j10=0., j11=0.;
    for ( long int n=0; n<4; n++ ) {
      f0 += h[n]*c2[n*2+0]; f1 += h[n]*c2[n*2+1];
      j00 += hx[n]*c2[n*2+0]; j01 += he[n]*c2[n*2+0];
      j10 += hx[n]*c2[n*2+1]; j11 += he[n]*c2[n*2+1];
    }
    double det = j00*j11 - j01*j10;
    if ( det==0. ) break;
    double dxi = -( j11*f0 - j01*f1 )/det, deta = -( -j10*f0 + j00*f1 )/det;
    xi += dxi; eta += deta;
    if ( fabs(dxi)+fabs(deta)<1.e-14 ) break;
  }
  double lx[2] = { (R3_GAUSS-xi)/(2.*R3_GAUSS), (xi+R3_GAUSS)/(2.*R3_GAUSS) };
  double le[2] = { (R3_GAUSS-eta)/(2.*R3_GAUSS), (eta+R3_GAUSS)/(2.*R3_GAUSS) };
  for ( long int j=0; j<2; j++ )
    for ( long int i=0; i<2; i++ )
      for ( long int u=0; u<ini.nuknwn; u++ )
        out[u] += lx[i]*le[j]*vals[(j*2+i)*ini.nuknwn+u];
}

// element_intpnt_dof of one swept element; X holds the coordinates of its
// 3D nodes in element order; returns 0 when the element falls back
static long int r3_write_intpnt( ofstream &out, long int inew, long int ielem,
  long int name2d, long int group, const char *type, const double c2[],
  const std::vector<double> &X, const std::vector<Rotate3dDof> &layout )

{
  auto &ini = tn::current_run().init;
  std::vector<double> vals, v2;
  long int npoint2=0, npoint3=0, u=0;
  if ( !r3_intpnt_2d( ielem, name2d, group, vals, npoint2 ) ) return 0;

  std::vector<double> pt;          // per 3D point: x y z, then 2D source
  std::vector<std::vector<double> > src;
  if ( !strcmp( type, "-hex8" ) ) {
    npoint3 = 8;
    for ( long int l=0; l<2; l++ )
      for ( long int j=0; j<2; j++ )
        for ( long int i=0; i<2; i++ ) {
          double g[3] = { (i?1:-1)*R3_GAUSS, (j?1:-1)*R3_GAUSS, (l?1:-1)*R3_GAUSS };
          double x[3] = { 0., 0., 0. };
          long int n = 0;
          for ( long int c=0; c<2; c++ )
            for ( long int b=0; b<2; b++ )
              for ( long int a=0; a<2; a++, n++ ) {
                double h = (1+(a?1:-1)*g[0])*(1+(b?1:-1)*g[1])*(1+(c?1:-1)*g[2])/8.;
                for ( long int d=0; d<3; d++ ) x[d] += h*X[n*3+d];
              }
          for ( long int d=0; d<3; d++ ) pt.push_back( x[d] );
          src.push_back( std::vector<double>( vals.begin()+(j*2+i)*ini.nuknwn,
            vals.begin()+(j*2+i+1)*ini.nuknwn ) );
        }
  }
  else if ( !strcmp( type, "-prism6" ) || !strcmp( type, "-tet4" ) ) {
    long int prism = !strcmp( type, "-prism6" );
    npoint3 = prism ? 6 : 1;
    double tL1[3] = { 2./3., 1./6., 1./6. }, tL2[3] = { 1./6., 2./3., 1./6. };
    double zp[2] = { 0.5 - 0.5/sqrt(3.), 0.5 + 0.5/sqrt(3.) };
    for ( long int ip=0; ip<npoint3; ip++ ) {
      double h[6];
      long int nn = prism ? 6 : 4;
      if ( prism ) {
        double L1 = tL1[ip%3], L2 = tL2[ip%3], L3 = 1.-L1-L2, zz = zp[ip/3];
        h[0] = (1-zz)*L1; h[1] = (1-zz)*L2; h[2] = (1-zz)*L3;
        h[3] = zz*L1; h[4] = zz*L2; h[5] = zz*L3;
      }
      else
        for ( long int n=0; n<4; n++ ) h[n] = 0.25;
      double x[3] = { 0., 0., 0. };
      for ( long int n=0; n<nn; n++ )
        for ( long int d=0; d<3; d++ ) x[d] += h[n]*X[n*3+d];
      for ( long int d=0; d<3; d++ ) pt.push_back( x[d] );
      r3_intpnt_eval( name2d, c2, vals, npoint2, sqrt(x[0]*x[0]+x[1]*x[1]),
        x[2], v2 );
      src.push_back( v2 );
    }
  }
  else
    return 0;

  out << "element_intpnt_dof " << inew;
  for ( long int ip=0; ip<npoint3; ip++ ) {
    double t = atan2( pt[ip*3+1], pt[ip*3+0] );
    for ( u=0; u<(long int)layout.size(); u++ )
      out << " " << rotate3d_value( layout[u], src[ip].data(), t );
  }
  out << "\n";
  // the points are initialised: without this marker the 3D run would
  // initialise them again in its first step (elem.cc)
  out << "element_dof_initialised " << inew << " 1\n";
  return 1;
}

void mesh_rotate_to_3d( long int icontrol )

{
  auto &ini = tn::current_run().init;
  long int i=0, k=0, inod=0, ielem=0, max_node=0, max_elem=0, nseg=1,
    length=0, ldum=0, el[1+MNOL], nnol=0, nel=0, ncopy=0,
    node_offset=0, elem_offset=0, idat=0, nfallback=0;
  double angle=360., co[MDIM], extent=0., tol=0.;
  char main_file[MCHAR], mesh_file[MCHAR];
  auto &st = tn::current_run().solver.rotate;
  auto &r3s = st.r3s;
  long int &r3_geometry_next = st.r3_geometry_next;
  std::vector<char> &rotate3d_given = st.rotate3d_given;
  std::vector<long int> &r3_label = st.r3_label;
  std::vector<long int> &r3_svm = st.r3_svm;
  char *rotate3d_file = st.rotate3d_file;

  if ( ini.ndim!=2 )
    rotate3d_error( "the 2D to 3D sweep needs number_of_space_dimensions 2",
      NULL );
  if ( ini.derivatives )
    rotate3d_error( "derivatives cannot be swept", NULL );
  if ( ini.beam_rotation )
    rotate3d_error( "beam_rotation cannot be swept", NULL );

  db_get( CONTROL_MESH_ROTATE, icontrol, &nseg, ldum );
  if ( nseg<1 ) db_error( CONTROL_MESH_ROTATE, icontrol );
  db_get_if_exists( CONTROL_MESH_ROTATE_ANGLE, icontrol, &angle, ldum );
  if ( angle<=0. || angle>360. ) db_error( CONTROL_MESH_ROTATE_ANGLE, icontrol );
  // nseg segments over 360 degrees; the angle takes its share of them
  nel = (long int) floor( nseg*angle/360. + 0.5 );
  if ( nel<1 ) nel = 1;
  long int full = ( fabs(angle-360.)<1.e-10 );
  if ( full && nel<3 ) db_error( CONTROL_MESH_ROTATE, icontrol );
  double dt = angle/nel * PIRAD/180.;
  ncopy = full ? nel-1 : nel;

  // highest active indices (db_max_index may include free room)
  db_highest_index( NODE, max_node, VERSION_NORMAL );
  db_highest_index( ELEMENT, max_elem, VERSION_NORMAL );
  if ( max_node<0 || max_elem<0 )
    rotate3d_error( "no mesh to sweep", NULL );
  node_offset = max_node + ( db_active_index( NODE, 0, VERSION_NORMAL ) ? 1 : 0 );
  elem_offset = max_elem + ( db_active_index( ELEMENT, 0, VERSION_NORMAL ) ? 1 : 0 );

  // axis nodes: x = 0 within a tolerance relative to the mesh extent
  r3s.on_axis.assign( max_node+1, 0 );
  std::vector<char> &on_axis = r3s.on_axis;
  r3s.nel = nel; r3s.ncopy = ncopy; r3s.full = full; r3s.dt = dt;
  r3s.angle = angle; r3s.node_offset = node_offset;
  r3_geometry_next = 0;
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    db_get( NODE, inod, co, length );
    for ( i=0; i<ini.ndim; i++ ) extent = scalar_dmax( extent, fabs(co[i]) );
  }
  tol = ROTATE3D_EXTENT_TOL * scalar_dmax( extent, 1. );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    db_get( NODE, inod, co, length );
    if ( co[0]<-tol )
      rotate3d_error( "a node lies at negative x (the sweep axis is y)", NULL );
    on_axis[inod] = ( fabs(co[0])<=tol );
  }
  // node of 2D node inod in copy k (k = nel is theta 0 for a full sweep)
  auto node_k = []( long int n, long int kk ) -> long int {
    return r3_node_k( n, kk );
  };

  // records of the 2D input that cannot be translated yet
  for ( idat=1; idat<MDAT-1; idat++ ) {
    if ( idat>=(long int)rotate3d_given.size() || !rotate3d_given[idat] )
      continue;
    if ( rotate3d_untranslated( idat ) )
      rotate3d_error( "cannot translate record (not yet available):",
        db_name(idat) );
  }

  r3_label.assign( ini.nuknwn>0 ? ini.nuknwn : 1, 0 );
  r3_svm.assign( ini.nuknwn>0 ? ini.nuknwn : 1, 0 );
  if ( ini.nuknwn>0 ) {
    db_get( DOF_LABEL, 0, r3_label.data(), ldum );
    db_get( DOF_SCAL_VEC_MAT, 0, r3_svm.data(), ldum );
  }
  std::vector<Rotate3dDof> layout;
  rotate3d_layout( layout );

  std::string main_file_str = tn::capped( tn::format( "%s_rotate3d.dat", ini.data_file_base ),
    sizeof(main_file) );
  array_move( main_file_str.data(), main_file, main_file_str.size() );
  main_file[main_file_str.size()] = '\0';
  std::string mesh_file_str = tn::capped( tn::format( "%s_rotate3d_mesh.dat", ini.data_file_base ),
    sizeof(mesh_file) );
  array_move( mesh_file_str.data(), mesh_file, mesh_file_str.size() );
  mesh_file[mesh_file_str.size()] = '\0';

  // generated part: nodes, node_dof, elements
  ofstream mesh( mesh_file );
  mesh.precision(TN_PRECISION);
  auto write_node = [&]( long int item, long int n, long int kk ) {
    double c2[MDIM];
    long int len=0;
    db_get( item, n, c2, len );
    double t = kk*dt;
    mesh << db_name(item) << " " << node_k(n,kk) << " " << c2[0]*cos(t)
         << " " << c2[0]*sin(t) << " " << c2[1] << "\n";
  };
  auto write_dof = [&]( long int item, long int n, long int kk ) {
    long int len=0;
    std::vector<double> v( ini.nuknwn );
    db_get( item, n, v.data(), len );
    double t = kk*dt;
    mesh << db_name(item) << " " << node_k(n,kk);
    for ( size_t j=0; j<layout.size(); j++ )
      mesh << " " << rotate3d_value( layout[j], v.data(), t );
    mesh << "\n";
  };
  for ( k=0; k<=ncopy; k++ ) {
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
      if ( k>0 && on_axis[inod] ) continue;
      write_node( NODE, inod, k );
      if ( db_active_index( NODE_START_REFINED, inod, VERSION_NORMAL ) )
        write_node( NODE_START_REFINED, inod, k );
      if ( db_active_index( NODE_DOF, inod, VERSION_NORMAL ) )
        write_dof( NODE_DOF, inod, k );
      if ( db_active_index( NODE_DOF_START_REFINED, inod, VERSION_NORMAL ) )
        write_dof( NODE_DOF_START_REFINED, inod, k );
    }
  }

  // coordinates of a 3D node (from the current 2D coordinates)
  auto coord3 = [&]( long int n, long int kk, double x[3] ) {
    double c2[MDIM];
    long int len=0;
    db_get( NODE, n, c2, len );
    double t = kk*dt;
    x[0] = c2[0]*cos(t); x[1] = c2[0]*sin(t); x[2] = c2[1];
  };
  auto triple = []( const double a[3], const double b[3], const double c[3] ) {
    return a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) +
      a[2]*(b[0]*c[1]-b[1]*c[0]);
  };

  for ( k=0; k<nel; k++ ) {
    for ( ielem=0; ielem<=max_elem; ielem++ ) {
      if ( !db_active_index( ELEMENT, ielem, VERSION_NORMAL ) ) continue;
      db_get( ELEMENT, ielem, el, length );
      nnol = length - 1;
      long int group = 0;
      db_get_if_exists( ELEMENT_GROUP, ielem, &group, ldum );
      long int *n2 = &el[1], naxis = 0, axis[MNOL];
      for ( i=0; i<nnol; i++ ) {
        axis[i] = on_axis[n2[i]];
        naxis += axis[i];
      }
      std::vector<long int> nodes;
      std::vector<double> X;
      const char *type = NULL;
      long int k0 = k, k1 = k+1;
      if ( el[0]==-QUAD4 && nnol==4 && naxis==0 ) {
        // hex8: quad at theta k, then at theta k+1; the layer order fixes
        // the orientation (positive volume)
        double x[8][3], d[3][3];
        for ( long int pass=0; pass<2; pass++ ) {
          nodes.clear();
          for ( i=0; i<4; i++ ) nodes.push_back( node_k(n2[i],k0) );
          for ( i=0; i<4; i++ ) nodes.push_back( node_k(n2[i],k1) );
          for ( i=0; i<4; i++ ) { coord3( n2[i], k0, x[i] ); coord3( n2[i], k1, x[4+i] ); }
          for ( i=0; i<3; i++ ) {
            d[0][i] = x[1][i]-x[0][i] + x[3][i]-x[2][i] + x[5][i]-x[4][i] + x[7][i]-x[6][i];
            d[1][i] = x[2][i]-x[0][i] + x[3][i]-x[1][i] + x[6][i]-x[4][i] + x[7][i]-x[5][i];
            d[2][i] = x[4][i]-x[0][i] + x[5][i]-x[1][i] + x[6][i]-x[2][i] + x[7][i]-x[3][i];
          }
          if ( triple( d[0], d[1], d[2] )>0. ) break;
          k0 = k+1; k1 = k;
        }
        X.assign( &x[0][0], &x[0][0]+24 );
        type = "-hex8";
      }
      else if ( ( el[0]==-QUAD4 && nnol==4 && naxis==2 ) ||
                ( el[0]==-TRIA3 && nnol==3 && naxis==0 ) ) {
        // prism6: triangle (a, b(k), b(k+1)) per axial side for a quad4
        // with a side on the axis (the Professional layout); triangle at
        // theta k then k+1 for a tria3 off the axis
        long int p[6];
        double x[6][3], e1[3], e2[3], e3[3];
        if ( el[0]==-QUAD4 ) {
          long int a1=-1, a2=-1, b1=-1, b2=-1;
          if      ( axis[0] && axis[1] ) { a1=0; a2=1; b1=2; b2=3; }
          else if ( axis[2] && axis[3] ) { a1=2; a2=3; b1=0; b2=1; }
          else if ( axis[0] && axis[2] ) { a1=0; a2=2; b1=1; b2=3; }
          else if ( axis[1] && axis[3] ) { a1=1; a2=3; b1=0; b2=2; }
          else rotate3d_error( "a quad4 has two opposite corners on the axis", NULL );
          for ( long int pass=0; pass<2; pass++ ) {
            p[0] = n2[a1]; p[1] = n2[b1]; p[2] = n2[b1];
            p[3] = n2[a2]; p[4] = n2[b2]; p[5] = n2[b2];
            nodes.clear();
            nodes.push_back( p[0] ); nodes.push_back( node_k(p[1],k0) );
            nodes.push_back( node_k(p[2],k1) ); nodes.push_back( p[3] );
            nodes.push_back( node_k(p[4],k0) ); nodes.push_back( node_k(p[5],k1) );
            coord3( p[0], 0, x[0] ); coord3( p[1], k0, x[1] ); coord3( p[2], k1, x[2] );
            coord3( p[3], 0, x[3] ); coord3( p[4], k0, x[4] ); coord3( p[5], k1, x[5] );
            for ( i=0; i<3; i++ ) {
              e1[i] = x[1][i]-x[0][i]; e2[i] = x[2][i]-x[0][i];
              e3[i] = (x[3][i]+x[4][i]+x[5][i]-x[0][i]-x[1][i]-x[2][i])/3.;
            }
            if ( triple( e1, e2, e3 )>0. ) break;
            k0 = k+1; k1 = k;
          }
          X.assign( &x[0][0], &x[0][0]+18 );
        }
        else {
          for ( long int pass=0; pass<2; pass++ ) {
            nodes.clear();
            for ( i=0; i<3; i++ ) { nodes.push_back( node_k(n2[i],k0) ); coord3( n2[i], k0, x[i] ); }
            for ( i=0; i<3; i++ ) { nodes.push_back( node_k(n2[i],k1) ); coord3( n2[i], k1, x[3+i] ); }
            for ( i=0; i<3; i++ ) {
              e1[i] = x[1][i]-x[0][i]; e2[i] = x[2][i]-x[0][i];
              e3[i] = (x[3][i]+x[4][i]+x[5][i]-x[0][i]-x[1][i]-x[2][i])/3.;
            }
            if ( triple( e1, e2, e3 )>0. ) break;
            k0 = k+1; k1 = k;
          }
          X.assign( &x[0][0], &x[0][0]+18 );
        }
        type = "-prism6";
      }
      else if ( el[0]==-TRIA3 && nnol==3 && naxis==2 ) {
        // tet4: the axis side and the off-axis node at theta k and k+1
        long int a1=-1, a2=-1, b=-1;
        for ( i=0; i<3; i++ ) {
          if ( !axis[i] ) b = i;
          else if ( a1<0 ) a1 = i;
          else a2 = i;
        }
        double x[4][3], e1[3], e2[3], e3[3];
        for ( long int pass=0; pass<2; pass++ ) {
          nodes.clear();
          nodes.push_back( n2[a1] ); nodes.push_back( n2[a2] );
          nodes.push_back( node_k(n2[b],k0) ); nodes.push_back( node_k(n2[b],k1) );
          coord3( n2[a1], 0, x[0] ); coord3( n2[a2], 0, x[1] );
          coord3( n2[b], k0, x[2] ); coord3( n2[b], k1, x[3] );
          for ( i=0; i<3; i++ ) {
            e1[i] = x[1][i]-x[0][i]; e2[i] = x[2][i]-x[0][i]; e3[i] = x[3][i]-x[0][i];
          }
          if ( triple( e1, e2, e3 )>0. ) break;
          k0 = k+1; k1 = k;
        }
        X.assign( &x[0][0], &x[0][0]+12 );
        type = "-tet4";
      }
      else if ( el[0]==-QUAD4 || el[0]==-TRIA3 ) {
        rotate3d_error( "an element touches the axis in a single corner "
          "(sweep needs a whole side on the axis or none):",
          db_name(labs(el[0])) );
      }
      else
        rotate3d_error( "element type cannot be swept:", db_name(labs(el[0])) );
      long int inew = ielem + k*elem_offset;
      mesh << "element " << inew << " " << type;
      for ( i=0; i<(long int)nodes.size(); i++ ) mesh << " " << nodes[i];
      mesh << "\n";
      mesh << "element_group " << inew << " " << group << "\n";
      double c2[2*MNOL];
      for ( i=0; i<nnol; i++ ) {
        double cc[MDIM];
        long int len=0;
        db_get( NODE, n2[i], cc, len );
        c2[i*2+0] = cc[0]; c2[i*2+1] = cc[1];
      }
      if ( !r3_write_intpnt( mesh, inew, ielem, el[0], group, type, c2, X,
             layout ) )
        nfallback++;
    }
  }
  if ( nfallback>0 && ini.nuknwn>0 ) {
    long int value = -YES;
    db_get_if_exists( OPTIONS_ELEMENT_DOF, 0, &value, ldum );
    if ( value!=-NO )
      pri( "Warning: control_mesh_rotate: integration points of swept elements "
        "initialised from node_dof (no default 2D rule):", nfallback );
  }
  {
    double time_current = 0.;
    db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
    mesh << "time_current " << time_current << "\n";
  }
  rotate3d_boundary( mesh );
  mesh << "end_data\n";
  mesh.close();

  // main part: initialisation, copied records, include
  ofstream out( main_file );
  out.precision(TN_PRECISION);
  {
    std::vector<long int> initialization_values =
      db_get_vec_if_exists<long int>( INITIALIZATION_VALUES, 0 );
    long int ninitia = initialization_values.size();
    // the initialisation names end with end_initia
    for ( i=0; i<ninitia; i++ ) {
      out << ini.initialization_names[i];
      if ( !strcmp( ini.initialization_names[i], "number_of_space_dimensions" ) ||
           !strcmp( ini.initialization_names[i], "ndim" ) )
        out << " 3";
      else if ( initialization_values[i]==-YES ) out << " -yes";
      else if ( initialization_values[i]==-NO ) out << " -no";
      else if ( initialization_values[i]!=-EMPTY )
        out << " " << initialization_values[i];
      out << "\n";
    }
  }
  out << "\n";
  out << "include " << mesh_file << "\n\n";
  // the integration points start from the transferred node_dof
  out << "global_element_dof_from_node_dof -yes\n";
  for ( idat=1; idat<MDAT-1; idat++ ) {
    if ( idat>=(long int)rotate3d_given.size() || !rotate3d_given[idat] )
      continue;
    if ( idat==BOUNDA_DOF || idat==BOUNDA_UNKNOWN || idat==BOUNDA_TIME ||
         r3_is_entity( idat ) || r3_is_selection_modifier( idat ) )
      continue;
    if ( idat==NODE || idat==ELEMENT || idat==ELEMENT_GROUP ||
         idat==NODE_DOF || idat==NODE_START_REFINED ||
         idat==NODE_DOF_START_REFINED || idat==GROUP_AXISYMMETRIC ||
         idat==TIME_CURRENT || idat==INITIALIZATION_VALUES ||
         idat==GLOBAL_ELEMENT_DOF_FROM_NODE_DOF ||
         idat==DOF_LABEL || idat==DOF_TYPE || idat==DOF_SCAL_VEC_MAT ||
         idat==DOF_PRINCIPAL || idat==DOF_AMOUNT || idat==ICONTROL )
      continue;
    if ( name_starts( idat, "node" ) || name_starts( idat, "element" ) )
      rotate3d_error( "cannot translate record (not yet available):",
        db_name(idat) );
    if ( idat==CONTROL_MESH_ROTATE || idat==CONTROL_MESH_ROTATE_ANGLE ) {
      long int max=0, index=0;
      db_max_index( idat, max, VERSION_NORMAL, GET );
      for ( index=icontrol+1; index<=max; index++ )
        if ( db_active_index( idat, index, VERSION_NORMAL ) )
          rotate3d_error( "a second control_mesh_rotate after the sweep "
            "is not available", NULL );
      continue;
    }
    if ( idat==FORCE_GRAVITY || idat==FORCE_ELEMENT_EDGE ||
         idat==FORCE_ELEMENT_VOLUME )
      r3_write_load( out, idat );
    else if ( name_starts( idat, "control_" ) )
      rotate3d_copy_record( out, idat, icontrol+1 );
    else
      rotate3d_copy_record( out, idat, 0 );
  }
  out << "end_data\n";
  out.close();

  array_move( main_file, rotate3d_file, strlen(main_file) + 1 );
}
