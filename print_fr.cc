/*
    print_fr.cc - control_print_frd (CalculiX .frd output format).

    Writes the mesh and nodal results in the CalculiX result format
    (.frd), readable by CGX, FreeCAD and prepomax, in the layout of the
    Professional 02-08-2026 (BACKLOG C27, owner 2026-11-25: follow the
    Professional except its derivative blocks). Measured layout:

    File naming (input file excavation.dat, index 100):
      -yes                   -> excavation.frd: truncated at the first
                                print of the run, mesh written once, later
                                prints appended, " 9999" at the end of the
                                run (print_frd_end, called from exit_tn)
      -separate_index        -> excavation_100.frd (%03ld), rewritten by
                                every print of that index
      -separate_sequential   -> excavation_0000.frd, _0001, ... (%04ld)
    The separate files hold the full header and end with " -3" (no 9999).

    Header: "1C" (no model name), 1UDATE, 1UTIME, "1UPGM CalculiX",
    "1UVERSION Version 9.99". Node and element numbers are the Tochnog
    indices (no renumbering). Elements are written as their linear corner
    element (tria 7, quad 9, tet 3, hex 1, prism 2, bar2 11); quad16 and
    other types are skipped. Column 4 of an element line is the
    element_group, column 5 a constant 1.

    Result blocks, one per field and print, each with its own 1PSTEP
    (running block counter, print number inside the control index, number
    of control indices that printed; 0 0 in separate files) and 100CL line:
      1. scalar dofs, 2. vector dofs, 3. matrix dofs (each in dof order);
      4. post_calcul values (one scalar per name);
      5. BOUNDA_X/BOUNDA_Y(/BOUNDA_Z) if materi_velocity (1 where the
         velocity or displacement component is prescribed);
      6. three BOUNDA_D blocks for beam_rotation x/y/z;
      7. BOUNDA_D of condif_temperature; 8. BOUNDA_D of groundflow_pressure;
      9. BOUNDARY (node_boundary); 10. FORCE_GR if force_gravity
         (density * gravity, averaged over the elements of the node);
      11. REACTION if materi_velocity (node_rhside where prescribed).
    Names: upper-case dof type without its first prefix, 8 characters
    (VELOCITY, STRESS, PRESSURE, PLASTI_K), with DISP, TOSTRAIN, NDTEMP as
    special names. Vectors get a 4th component ALL (the magnitude).

    Professional defects not copied (DIVERGENCES class D, C27-FRD):
      - with `derivatives` the Professional writes one block per value AND
        derivative, the vector/matrix ones holding values of other dofs;
        GNU writes the value block only;
      - matrix columns: the Professional writes xx yy zz xy xz yz under the
        labels 11 22 33 12 23 13; GNU writes xx yy zz xy yz zx (CalculiX);
      - the Professional leaves quad9/prism18 out of the 3C element count
        and writes tria6 as 4 nodes (first corner repeated); GNU counts
        every written element and writes 3 corners;
      - a negative zero is written as a 13-character field by the
        Professional; GNU writes 0.

    control_print_frd_freecad / print_frd_freecad (6.289, 6.979; default
    -no): -yes writes no file unless materi_displacement (or
    materi_velocity_integrated), materi_stress and materi_strain_total are
    initialised (manual 6.288; = Professional 02-08-2026).
    control_print_frd_prepomax / print_frd_prepomax (6.290, 6.980; default
    -no): -yes extrudes a 2D mesh to a thickness of 1 (prepomax cannot plot
    2D elements, manual 6.288): node n gets a copy n+max_node+1 at z = 1
    with the same results, tria3/tria6 -> penta6, quad4/quad9 -> hex8
    (corner nodes) (= Professional 02-08-2026).
*/

#include "tochnog.h"
#include <cstdio>
#include <cstring>
#include <cctype>
#include <ctime>
#include <cmath>
#include <vector>
#include <string>

// state of the -yes file of this run
static long int frd_yes_started=0, frd_yes_counter=0, frd_yes_last_icontrol=-2,
  frd_yes_incr=0, frd_yes_step=0;
static char frd_yes_filename[MCHAR] = "";

static void frd_real( FILE *fp, double v )
{
  if ( v==0. ) v = 0.;  // no negative zero (Professional: 13 characters)
  if ( v<0. ) fprintf( fp, "%12.5e", v );
  else        fprintf( fp, " %11.5e", v );
}

// frd type and corner nodes (positions in the Tochnog element) of an element
static long int frd_element( long int name, long int order[] )
{
  long int n=0;
  if      ( name==-TRIA3 || name==-TRIA6 ) {
    if ( name==-TRIA3 ) { order[0]=0; order[1]=1; order[2]=2; }
    else                { order[0]=0; order[1]=2; order[2]=5; }
    n = 3; order[MNOL] = 7;
  }
  else if ( name==-QUAD4 ) {
    order[0]=0; order[1]=1; order[2]=3; order[3]=2; n = 4; order[MNOL] = 9;
  }
  else if ( name==-QUAD9 ) {
    order[0]=0; order[1]=2; order[2]=8; order[3]=6; n = 4; order[MNOL] = 9;
  }
  else if ( name==-TET4 ) {
    order[0]=0; order[1]=1; order[2]=2; order[3]=3; n = 4; order[MNOL] = 3;
  }
  else if ( name==-TET10 ) {
    order[0]=0; order[1]=2; order[2]=5; order[3]=9; n = 4; order[MNOL] = 3;
  }
  else if ( name==-HEX8 ) {
    long int o[8] = {0,1,3,2,4,5,7,6};
    for ( long int k=0; k<8; k++ ) order[k] = o[k];
    n = 8; order[MNOL] = 1;
  }
  else if ( name==-HEX27 ) {
    long int o[8] = {0,2,8,6,18,20,26,24};
    for ( long int k=0; k<8; k++ ) order[k] = o[k];
    n = 8; order[MNOL] = 1;
  }
  else if ( name==-PRISM6 ) {
    for ( long int k=0; k<6; k++ ) order[k] = k;
    n = 6; order[MNOL] = 2;
  }
  else if ( name==-PRISM18 ) {
    long int o[6] = {0,2,5,12,14,17};
    for ( long int k=0; k<6; k++ ) order[k] = o[k];
    n = 6; order[MNOL] = 2;
  }
  else if ( name==-BAR2 || name==-TRUSS || name==-BEAM || name==-SPRING2 ) {
    order[0]=0; order[1]=1; n = 2; order[MNOL] = 11;
  }
  return n;
}

// result block name: dof type without its first prefix, upper case, 8 chars
static void frd_dof_name( long int dof_type, char dname[] )
{
  if      ( dof_type==-CONDIF_TEMPERATURE ) strcpy( dname, "NDTEMP" );
  else if ( dof_type==-MATERI_DISPLACEMENT ||
            dof_type==-MATERI_VELOCITY_INTEGRATED ) strcpy( dname, "DISP" );
  else if ( dof_type==-MATERI_STRAIN_TOTAL ) strcpy( dname, "TOSTRAIN" );
  else {
    const char *s = db_name( dof_type );
    const char *u = strchr( s, '_' );
    if ( u!=NULL ) s = u+1;
    long int k=0;
    for ( ; k<8 && s[k]!='\0'; k++ ) dname[k] = toupper( s[k] );
    dname[k] = '\0';
  }
}

// force_gravity per node: density * gravity (force_gravity record) averaged
// over the active elements of the node, 3 values per node 0..max_node; NULL
// without force_gravity; the caller deletes the array. FRD FORCE_GR and
// gmsh node_force_gravity (= Professional 02-08-2026, BACKLOG C27).
double *print_force_gravity_nodal( long int max_node )
{
  long int element=0, max_element=-1, length=0, element_group=0, ldum=0,
    idum[1], el[1+MNOL];
  double ddum[1], g[MDIM];
  if ( !db_active_index( FORCE_GRAVITY, 0, VERSION_NORMAL ) ) return NULL;
  array_set( g, 0., MDIM );
  db( FORCE_GRAVITY, 0, idum, g, ldum, VERSION_NORMAL, GET );
  double *fg = get_new_dbl( 3*(max_node+1) );
  array_set( fg, 0., 3*(max_node+1) );
  std::vector<long int> count( max_node+1, 0 );
  db_highest_index( ELEMENT, max_element, VERSION_NORMAL );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    element_group = 0;
    db( ELEMENT_GROUP, element, &element_group, ddum, ldum,
      VERSION_NORMAL, GET_IF_EXISTS );
    double density = 0.;
    db( GROUP_MATERI_DENSITY, element_group, idum, &density, ldum,
      VERSION_NORMAL, GET_IF_EXISTS );
    for ( long int k=1; k<length; k++ ) {
      long int n = el[k];
      if ( n<0 || n>max_node ) continue;
      count[n]++;
      for ( long int j=0; j<ndim; j++ ) fg[n*3+j] += density*g[j];
    }
  }
  for ( long int n=0; n<=max_node; n++ )
    if ( count[n]>0 ) for ( long int j=0; j<3; j++ ) fg[n*3+j] /= count[n];
  return fg;
}

void print_frd_end( void )
{
  if ( !frd_yes_started ) return;
  FILE *fp = fopen( frd_yes_filename, "a" );
  if ( fp==NULL ) return;
  fprintf( fp, " 9999\n" );
  fclose( fp );
  frd_yes_started = 0;
}

void print_frd( long int icontrol, long int task )

{
  long int inod=0, element=0, max_node=0, max_element=0, nnol=0, name=0,
    length=0, element_group=0, swit=0, ldum=0, idum[1];
  long int *dof_label=NULL, *dof_type=NULL, *dof_scal_vec_mat=NULL,
    *el=NULL;
  double ddum[1], time_current=0., coord[MDIM];
  char filename[MCHAR], str[MCHAR];

  swit = set_swit(-1,-1,"print_frd");
  if ( swit ) pri( "In routine PRINT_FRD" );

  long int freecad = print_option( PRINT_FRD_FREECAD,
    CONTROL_PRINT_FRD_FREECAD, icontrol, -NO );
  long int prepomax = print_option( PRINT_FRD_PREPOMAX,
    CONTROL_PRINT_FRD_PREPOMAX, icontrol, -NO );
  if ( freecad==-YES && !( ( materi_displacement ||
       materi_velocity_integrated ) && materi_stress &&
       materi_strain_total ) ) {
    if ( swit ) pri( "Out routine PRINT_FRD (freecad: no file)" );
    return;
  }
  long int extrude = ( prepomax==-YES && ndim==2 );

  db_highest_index( NODE, max_node, VERSION_NORMAL );
  db_highest_index( ELEMENT, max_element, VERSION_NORMAL );
  if ( max_node<0 || max_element<0 ) return;
  long int node_shift = max_node+1;
  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET );

  dof_label = get_new_int(MUKNWN);
  dof_type = get_new_int(MUKNWN);
  dof_scal_vec_mat = get_new_int(MUKNWN);
  el = get_new_int(MAXIMUM_NODE+1);
  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_TYPE, 0, dof_type, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );

  // written elements and nodes
  std::vector<long int> nodes_out;
  for ( inod=0; inod<=max_node; inod++ )
    if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) nodes_out.push_back( inod );
  long int nnode_out = (long int) nodes_out.size() * ( extrude ? 2 : 1 );

  // no written element (e.g. quad16 only): no file (= Professional)
  {
    long int order[MNOL+1], nwritten=0;
    for ( element=0; element<=max_element && nwritten==0; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      if ( frd_element( el[0], order )>0 ) nwritten++;
    }
    if ( nwritten==0 ) {
      delete[] dof_label; delete[] dof_type; delete[] dof_scal_vec_mat;
      delete[] el;
      if ( swit ) pri( "Out routine PRINT_FRD (no element)" );
      return;
    }
  }

  // file name and mode
  long int separate = ( task==-SEPARATE_INDEX || task==-SEPARATE_SEQUENTIAL );
  long int write_mesh=1;
  const char *mode = "w";
  strcpy( filename, data_file_base );
  if      ( task==-SEPARATE_INDEX ) {
    sprintf( str, "_%03ld", icontrol );
    strcat( filename, str );
  }
  else if ( task==-SEPARATE_SEQUENTIAL ) {
    static long int frd_seq=0;
    sprintf( str, "_%04ld", frd_seq++ );
    strcat( filename, str );
  }
  strcat( filename, ".frd" );
  if ( !separate ) {
    if ( frd_yes_started && strcmp( frd_yes_filename, filename )==0 ) {
      write_mesh = 0; mode = "a";
    }
    else {
      frd_yes_started = 1; frd_yes_counter = 0;
      frd_yes_last_icontrol = -2; frd_yes_incr = 0; frd_yes_step = 0;
      strcpy( frd_yes_filename, filename );
    }
    if ( icontrol!=frd_yes_last_icontrol ) {
      frd_yes_step++; frd_yes_incr = 0; frd_yes_last_icontrol = icontrol;
    }
    frd_yes_incr++;
  }
  long int counter = separate ? 0 : frd_yes_counter;
  long int incr = separate ? 0 : frd_yes_incr;
  long int step = separate ? 0 : frd_yes_step;

  FILE *fp = fopen( filename, mode );
  if ( fp==NULL ) {
    pri( "Error: cannot open the control_print_frd file ", filename );
    exit_tn_on_error();
  }

  if ( write_mesh ) {
    static const char *month[12] = { "january", "february", "march", "april",
      "may", "june", "july", "august", "september", "october", "november",
      "december" };
    time_t now = time( NULL );
    struct tm *lt = localtime( &now );
    fprintf( fp, "    1C\n" );
    fprintf( fp, "    1UDATE              %d.%s.%d\n", lt->tm_mday,
      month[lt->tm_mon], lt->tm_year+1900 );
    fprintf( fp, "    1UTIME              %02d:%02d:%02d\n", lt->tm_hour,
      lt->tm_min, lt->tm_sec );
    fprintf( fp, "    1UPGM               CalculiX\n" );
    fprintf( fp, "    1UVERSION           Version 9.99\n" );

    // nodes
    fprintf( fp, "    2C%18s%12ld%37s1\n", "", nnode_out, "" );
    for ( long int layer=0; layer<=extrude; layer++ ) {
      for ( size_t i=0; i<nodes_out.size(); i++ ) {
        inod = nodes_out[i];
        array_set( coord, 0., MDIM );
        db( NODE, inod, idum, coord, ldum, VERSION_NORMAL, GET );
        fprintf( fp, " -1%10ld", inod+layer*node_shift );
        frd_real( fp, coord[0] );
        frd_real( fp, ndim>1 ? coord[1] : 0. );
        frd_real( fp, layer ? 1. : ( ndim>2 ? coord[2] : 0. ) );
        fprintf( fp, "\n" );
      }
    }
    fprintf( fp, " -3\n" );

    // elements
    long int order[MNOL+1], nelem=0;
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      if ( frd_element( el[0], order )>0 ) nelem++;
    }
    fprintf( fp, "    3C%18s%12ld%37s1\n", "", nelem, "" );
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
      name = el[0];
      nnol = frd_element( name, order );
      if ( nnol==0 ) continue;
      element_group = 0;
      db( ELEMENT_GROUP, element, &element_group, ddum, ldum,
        VERSION_NORMAL, GET_IF_EXISTS );
      long int frd_type = order[MNOL];
      long int extruded = extrude && ( frd_type==7 || frd_type==9 );
      if ( extruded ) frd_type = ( frd_type==7 ) ? 2 : 1;
      fprintf( fp, " -1%10ld%5ld%5ld%5ld\n -2", element, frd_type,
        element_group, 1L );
      for ( long int layer=0; layer<=extruded; layer++ )
        for ( long int k=0; k<nnol; k++ )
          fprintf( fp, "%10ld", el[1+order[k]]+layer*node_shift );
      fprintf( fp, "\n" );
    }
    fprintf( fp, " -3\n" );
  }

  // one result block: values(inod, k) gives component k of node inod
  auto block = [&]( const char *bname, long int kind, const char comp[][9],
      const long int icind1[], const long int icind2[], auto values ) {
    long int ncomp = ( kind==2 ) ? 3 : ( kind==4 ? 6 : 1 );
    counter++;
    fprintf( fp, "    1PSTEP%14s%12ld%12ld%12ld\n", "", counter, incr, step );
    fprintf( fp, "  100CL%5d", 101 );
    frd_real( fp, time_current );
    fprintf( fp, "%12ld%20s%2d%5d%10s%2d\n", nnode_out, "", 0, 1, "", 1 );
    fprintf( fp, " -4  %-8s%5ld%5ld\n", bname, kind==2 ? 4L : ncomp, 1L );
    for ( long int k=0; k<ncomp; k++ )
      fprintf( fp, " -5  %-8s%5ld%5ld%5ld%5ld\n", comp[k], 1L, kind,
        icind1[k], icind2[k] );
    if ( kind==2 )
      fprintf( fp, " -5  %-8s%5ld%5ld%5ld%5ld%5ld%s\n", "ALL", 1L, 2L, 0L, 0L,
        1L, "ALL" );
    for ( long int layer=0; layer<=extrude; layer++ ) {
      for ( size_t i=0; i<nodes_out.size(); i++ ) {
        inod = nodes_out[i];
        fprintf( fp, " -1%10ld", inod+layer*node_shift );
        double sum=0.;
        for ( long int k=0; k<ncomp; k++ ) {
          double v = values( inod, k );
          sum += v*v;
          frd_real( fp, v );
        }
        if ( kind==2 ) frd_real( fp, sqrt(sum) );
        fprintf( fp, "\n" );
      }
    }
    fprintf( fp, " -3\n" );
  };

  const long int one[6] = {1,1,1,1,1,1}, zero[6] = {0,0,0,0,0,0},
    i123[3] = {1,2,3};
  const long int m1[6] = {1,2,3,1,2,3}, m2[6] = {1,2,3,2,3,1};

  // 1-3: dof blocks (value entries only), scalars, vectors, matrices
  long int npuknwn_ = nder>0 ? nuknwn/nder : 0;
  for ( long int kind=1; kind<=4; kind*=2 ) {
    long int nval=1;
    for ( long int ipuknwn=0; ipuknwn<npuknwn_; ipuknwn+=nval ) {
      long int iuknwn = ipuknwn*nder, dt = dof_type[iuknwn];
      long int dsvm = dof_scal_vec_mat[iuknwn];
      nval = 1;
      while ( ipuknwn+nval<npuknwn_ && dof_type[(ipuknwn+nval)*nder]==dt ) nval++;
      long int this_kind = ( dsvm==-SCALAR ) ? 1 : ( dsvm==-VECTOR ? 2 :
        ( dsvm==-MATRIX ? 4 : 0 ) );
      // beam_rotation: a vector of 3 (in 2D GNU has rotz only, written as
      // the third component; the Professional has rotx, roty, rotz)
      if ( dt==-BEAM_ROTATION ) this_kind = 2;
      if ( this_kind!=kind ) continue;
      char dname[9], comp[6][9];
      frd_dof_name( dt, dname );
      if ( kind==1 ) {
        if ( dt==-CONDIF_TEMPERATURE ) strcpy( comp[0], "NDTEMP" );
        else { strncpy( comp[0], dname, 2 ); comp[0][2] = '\0'; }
        block( dname, 1, comp, one, zero, [&]( long int n, long int ) {
          return db_dbl( NODE_DOF, n, VERSION_NORMAL )[iuknwn]; } );
      }
      else if ( kind==2 ) {
        for ( long int k=0; k<3; k++ ) sprintf( comp[k], "%c%ld", dname[0], k+1 );
        long int nv = nval, first = ( dt==-BEAM_ROTATION && nval==1 ) ? 2 : 0;
        block( dname, 2, comp, one, zero, [&]( long int n, long int k ) {
          return ( k>=first && k-first<nv ) ?
            db_dbl( NODE_DOF, n, VERSION_NORMAL )[iuknwn+(k-first)*nder] : 0.; } );
      }
      else {
        const char *ij[6] = { "11","22","33","12","23","13" };
        for ( long int k=0; k<6; k++ ) sprintf( comp[k], "%c%s", dname[0], ij[k] );
        // CalculiX order xx yy zz xy yz zx
        long int idx[6] = { stress_indx(0,0), stress_indx(1,1), stress_indx(2,2),
          stress_indx(0,1), stress_indx(1,2), stress_indx(2,0) };
        block( dname, 4, comp, m1, m2, [&]( long int n, long int k ) {
          return db_dbl( NODE_DOF, n, VERSION_NORMAL )[iuknwn+idx[k]*nder]; } );
      }
    }
  }

  // 4: post_calcul values
  {
    long int ncalcul=0, scal_vec_mat[DATA_ITEM_SIZE];
    if ( db_active_index( POST_CALCUL_SCAL_VEC_MAT, 0, VERSION_NORMAL ) )
      db( POST_CALCUL_SCAL_VEC_MAT, 0, scal_vec_mat, ddum, ncalcul,
        VERSION_NORMAL, GET );
    for ( long int icalcul=0; icalcul<ncalcul; icalcul++ ) {
      char dname[9], comp[1][9];
      long int k=0;
      for ( ; k<8 && post_calcul_names[icalcul][k]!='\0'; k++ )
        dname[k] = toupper( post_calcul_names[icalcul][k] );
      dname[k] = '\0';
      strncpy( comp[0], dname, 2 ); comp[0][2] = '\0';
      block( dname, 1, comp, one, zero, [&]( long int n, long int ) {
        return db_active_index( NODE_DOF_CALCUL, n, VERSION_NORMAL ) ?
          db_dbl( NODE_DOF_CALCUL, n, VERSION_NORMAL )[icalcul] : 0.; } );
    }
  }

  // node_bounded flag of primary unknown ipu (velocity: also displacement)
  auto bounded = [&]( long int n, long int ipu ) -> long int {
    if ( !db_active_index( NODE_BOUNDED, n, VERSION_NORMAL ) ) return 0;
    long int *b = db_int( NODE_BOUNDED, n, VERSION_NORMAL );
    return b[ipu]!=0;
  };
  auto vel_bounded = [&]( long int n, long int k ) -> long int {
    if ( k>=ndim ) return 0;
    if ( bounded( n, vel_indx/nder+k ) ) return 1;
    return materi_displacement && bounded( n, dis_indx/nder+k );
  };
  const char bcomp[3][9] = { "B1", "B2", "B3" };
  const char bo[1][9] = { "BO" };

  // 5: BOUNDA_X/Y/Z
  if ( materi_velocity ) {
    const char *bname[3] = { "BOUNDA_X", "BOUNDA_Y", "BOUNDA_Z" };
    for ( long int j=0; j<ndim; j++ )
      block( bname[j], 2, bcomp, i123, zero, [&]( long int n, long int k ) {
        return ( k==j && vel_bounded( n, j ) ) ? 1. : 0.; } );
  }
  // 6: beam rotation
  if ( beam_rotation ) {
    long int nrot = ( ndim==3 ) ? 3 : 1, first = 3-nrot;
    for ( long int j=0; j<3; j++ )
      block( "BOUNDA_D", 2, bcomp, i123, zero, [&]( long int n, long int k ) {
        return ( k==j && j>=first && bounded( n, rot_indx/nder+j-first ) ) ?
          1. : 0.; } );
  }
  // 7, 8: temperature, pressure
  if ( condif_temperature )
    block( "BOUNDA_D", 1, bo, one, zero, [&]( long int n, long int ) {
      return bounded( n, temp_indx/nder ) ? 1. : 0.; } );
  if ( groundflow_pressure )
    block( "BOUNDA_D", 1, bo, one, zero, [&]( long int n, long int ) {
      return bounded( n, pres_indx/nder ) ? 1. : 0.; } );
  // 9: BOUNDARY: the node_boundary record when it exists (input,
  // mesh_boundary, contact, geometry_boundary), else the mesh boundary
  // (the Professional always has the record)
  {
    long int max=-1, *on_boundary=NULL;
    if ( db_max_index( NODE_BOUNDARY, max, VERSION_NORMAL, GET )<0 ) {
      // mesh_boundary_nodes fills db_max_index(NODE)+1 entries, which can
      // exceed the highest active node
      long int max_node_alloc=-1;
      db_max_index( NODE, max_node_alloc, VERSION_NORMAL, GET );
      on_boundary = get_new_int( scalar_imax( max_node, max_node_alloc )+1 );
      mesh_boundary_nodes( on_boundary, NULL );
    }
    block( "BOUNDARY", 1, bo, one, zero, [&]( long int n, long int ) {
      if ( on_boundary!=NULL ) return on_boundary[n] ? 1. : 0.;
      long int b = -NO;
      db( NODE_BOUNDARY, n, &b, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
      return b==-YES ? 1. : 0.; } );
    delete[] on_boundary;
  }
  // 10: FORCE_GR, density * gravity averaged over the elements of a node
  {
    double *fg = print_force_gravity_nodal( max_node );
    if ( fg!=NULL ) {
      const char fcomp[3][9] = { "F1", "F2", "F3" };
      block( "FORCE_GR", 2, fcomp, i123, zero, [&]( long int n, long int k ) {
        return fg[n*3+k]; } );
      delete[] fg;
    }
  }
  // 11: REACTION
  if ( materi_velocity ) {
    const char rcomp[3][9] = { "R1", "R2", "R3" };
    block( "REACTION", 2, rcomp, i123, zero, [&]( long int n, long int k ) {
      return vel_bounded( n, k ) ?
        db_dbl( NODE_RHSIDE, n, VERSION_NORMAL )[vel_indx/nder+k] : 0.; } );
  }

  fclose( fp );
  if ( !separate ) frd_yes_counter = counter;

  delete[] dof_label;
  delete[] dof_type;
  delete[] dof_scal_vec_mat;
  delete[] el;

  if ( swit ) pri( "Out routine PRINT_FRD" );
}
