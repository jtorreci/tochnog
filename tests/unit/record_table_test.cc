// Unit test of the record table (wave 2 team A, P5/P6). db_initialize()
// resets the administration defaults, db_records_initialize() fills the
// record names from the static table in db_records.cc and computes the
// generated node_dof names, then db_initialize() builds the name index.
// The test pins the run-time state the split must keep: literal names,
// the last-wins order of repeated names, metadata of records whose
// definition moved, the generated dof names and labels, and the
// name -> number lookup. Linked with every object of the build except
// tn.o by scripts/unit_tests.sh.

#include "tochnog.h"
#include "run_context.h"
#include "db_records.h"
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

static long int n_fail = 0, n_pass = 0;

static void check( bool ok, const std::string &what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::cout << "FAIL: " << what << std::endl;
  }
}

static void check_name( long int idat, const char *expected )
{
  check( std::strcmp( name[idat], expected )==0,
    std::string("name[") + std::to_string( idat ) + "] is \"" + expected +
    "\", got \"" + name[idat] + "\"" );
}

static void reset_globals()
{
  auto &ini = tn::current_run().init;
  ini.ndim = 3;
  ini.derivatives = 0;
  ini.nder = 1;
  ini.npuknwn = 0;
  ini.nuknwn = 0;
  ini.beam_rotation = 0;
  ini.rot_indx = -1;
  ini.gvel_indx = -1;
  ini.pres_grad_indx = -1;
}

// Records below LAST_DUMMY with a literal name (the default filler is a
// single blank) and generated names at or above LAST_DUMMY.
static void count_names( long int &literal, long int &generated )
{
  literal = 0;
  generated = 0;
  for ( long int idat=0; idat<MDAT; idat++ ) {
    if ( name[idat][0]=='\0' || std::strcmp( name[idat], " " )==0 ) continue;
    if ( idat<LAST_DUMMY ) literal++;
    else generated++;
  }
}

using Names = std::vector<std::string>;

static Names with_suffixes( const std::string &prefix, const Names &suffixes )
{
  Names result;
  for ( const std::string &suffix : suffixes ) result.push_back( prefix+suffix );
  return result;
}

// Numbered names use the unchanged legacy conversion as an independent
// oracle, rather than tn::legacy_long_to_a used by the converted code.
static Names numbered_names( const std::string &prefix, long int count )
{
  Names result;
  for ( long int i=0; i<count; i++ ) {
    char number[MCHAR];
    result.push_back( prefix+long_to_a( i, number ) );
  }
  return result;
}

struct GeneratedNameCase {
  long int record;
  Names basenames;
  bool diprisco_history;
};

// Check every basename and every derivative generated for one dof type.
// The expected names are constructed in this test from the old literals and
// long_to_a, not read from the record table, a file, or Git history.
static void check_generated_case( const GeneratedNameCase &test )
{
  tn::RunContext context;
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  const std::string tag = db_name( test.record );

  reset_globals();
  ini.materi_plasti_diprisco_history = test.diprisco_history;
  ini.mstres_indx = test.record==MATERI_MAXWELL_STRESS ? 0 : -1;
  ini.npuknwn = test.basenames.size();
  ini.nuknwn = ini.npuknwn;
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );
  for ( size_t i=0; i<test.basenames.size(); i++ )
    dof_type[i] = -test.record;
  db_initialize( dof_type, dof_label );

  long int idat = LAST_DUMMY;
  for ( size_t i=0; i<test.basenames.size(); i++ ) {
    if ( test.record==MATERI_PLASTI_PHIMOB ) {
      check( dof_label[i]==-PHIMOB, tag+" keeps the literal phimob label" );
      continue;
    }
    idat++;
    check_name( idat, test.basenames[i].c_str() );
    check( dof_label[i]==-idat, tag+" basename label "+test.basenames[i] );
    check( db_number( test.basenames[i].c_str() )==idat,
      tag+" basename lookup "+test.basenames[i] );
  }
  check( std::strcmp( name[idat+1], " " )==0,
    tag+" generates no extra basename" );

  // A separate one-primary-unknown run covers x/y/z/t for every branch,
  // including the phimob branch whose basename reuses the literal record.
  reset_globals();
  ini.derivatives = 1;
  ini.nder = 4;
  ini.materi_plasti_diprisco_history = test.diprisco_history;
  ini.mstres_indx = test.record==MATERI_MAXWELL_STRESS ? 0 : -1;
  ini.npuknwn = 1;
  ini.nuknwn = 4;
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );
  dof_type[0] = -test.record;
  db_initialize( dof_type, dof_label );

  idat = LAST_DUMMY;
  if ( test.record==MATERI_PLASTI_PHIMOB )
    check( dof_label[0]==-PHIMOB, tag+" derivative run keeps phimob label" );
  else {
    idat++;
    check_name( idat, test.basenames[0].c_str() );
    check( dof_label[0]==-idat, tag+" derivative basename label" );
  }
  const char *prefix[] = { "x", "y", "z", "t" };
  for ( long int i=0; i<4; i++ ) {
    idat++;
    const std::string expected = prefix[i]+test.basenames[0];
    check_name( idat, expected.c_str() );
    check( dof_label[i+1]==-idat, tag+" derivative label "+expected );
    check( db_number( expected.c_str() )==idat,
      tag+" derivative lookup "+expected );
  }
  check( std::strcmp( name[idat+1], " " )==0,
    tag+" generates no extra derivative" );
}

static void test_every_generated_dof_name()
{
  const Names xyz = { "x", "y", "z" };
  const Names tensor = { "xx", "xy", "xz", "yy", "yz", "zz" };
  Names maxwell;
  for ( long int i=0; i<7; i++ ) {
    char number[MCHAR];
    maxwell.push_back( std::string( long_to_a( 1+i/6, number ) ) +
      "msig"+tensor[i%6] );
  }

  const GeneratedNameCase cases[] = {
    { BEAM_ROTATION, with_suffixes( "rot", xyz ), false },
    { CONDIF_TEMPERATURE, { "temp" }, false },
    { GROUNDFLOW_PRESSURE, { "pres" }, false },
    { GROUNDFLOW_VELOCITY, with_suffixes( "gvel", xyz ), false },
    { GROUNDFLOW_SATURATION, { "gsat" }, false },
    { GROUNDFLOW_PRESSURE_GRADIENT, with_suffixes( "pres_grad", xyz ), false },
    { MATERI_DAMAGE, { "dam" }, false },
    { MATERI_DENSITY, { "dens" }, false },
    { MATERI_DIFFUSION, { "diff" }, false },
    { MATERI_DISPLACEMENT, with_suffixes( "dis", xyz ), false },
    { MATERI_DISPLACEMENT_RELATIVE, with_suffixes( "disr", xyz ), false },
    { MATERI_HISTORY_VARIABLES, numbered_names( "hisv", 2 ), false },
    { MATERI_HISTORY_VARIABLES, numbered_names( "dipriscohis", 2 ), true },
    { MATERI_PLASTI_HYPO_HISTORY, numbered_names( "hyhis", 2 ), false },
    { MATERI_PLASTI_CAMCLAY_HISTORY, numbered_names( "cchis", 2 ), false },
    { MATERI_PLASTI_GENCAM_BONDED_HISTORY,
      numbered_names( "gencamhis", 2 ), false },
    { MATERI_MAXWELL_STRESS, maxwell, false },
    { MATERI_PLASTI_F, { "f" }, false },
    { MATERI_PLASTI_F_NONLOCAL, { "fn" }, false },
    { MATERI_PLASTI_INCREMENTAL_SUBSTEPS, { "substeps" }, false },
    { MATERI_PLASTI_KAPPA, { "kap" }, false },
    { MATERI_PLASTI_KAPPA_SHEAR, { "kapsh" }, false },
    { MATERI_PLASTI_CAP1_HISTORY, { "c1his" }, false },
    { MATERI_PLASTI_HARDSOIL_HISTORY, { "hshis" }, false },
    { MATERI_PLASTI_RHO, with_suffixes( "rho", tensor ), false },
    { MATERI_PLASTI_SOFTVAR_LOCAL, { "softvar_loc" }, false },
    { MATERI_PLASTI_SOFTVAR_NONLOCAL, { "softvar_nonloc" }, false },
    { MATERI_STRAINENERGY, { "ener" }, false },
    { MATERI_PLASTI_PHIMOB, { "phimob" }, false },
    { MATERI_STRAIN_ELASTI, with_suffixes( "epe", tensor ), false },
    { MATERI_STRAIN_INTERGRANULAR, with_suffixes( "epi", tensor ), false },
    { MATERI_STRAIN_ISA_C, with_suffixes( "episa_c", tensor ), false },
    { MATERI_STRAIN_ISA_EACC, { "episa_eacc" }, false },
    { MATERI_STRAIN_PLASTI, with_suffixes( "epp", tensor ), false },
    { MATERI_STRAIN_PLASTI_CAP, with_suffixes( "eppca", tensor ), false },
    { MATERI_STRAIN_PLASTI_COMPRESSION, with_suffixes( "eppco", tensor ), false },
    { MATERI_STRAIN_PLASTI_DIPRISCO, with_suffixes( "eppdi", tensor ), false },
    { MATERI_STRAIN_PLASTI_DRUCKPRAG, with_suffixes( "eppdr", tensor ), false },
    { MATERI_STRAIN_PLASTI_HARDSOIL, with_suffixes( "eppha", tensor ), false },
    { MATERI_STRAIN_PLASTI_CAMCLAY, with_suffixes( "eppcc", tensor ), false },
    { MATERI_STRAIN_PLASTI_GENCAM_BONDED,
      with_suffixes( "eppgencam", tensor ), false },
    { MATERI_STRAIN_PLASTI_MOHR_COUL, with_suffixes( "eppmo", tensor ), false },
    { MATERI_STRAIN_PLASTI_TENSION, with_suffixes( "eppte", tensor ), false },
    { MATERI_STRAIN_PLASTI_VONMISES, with_suffixes( "eppvo", tensor ), false },
    { MATERI_STRAIN_TOTAL_KAPPA, { "kapto" }, false },
    { MATERI_STRAIN_TOTAL_COMPRESSION_KAPPA, { "strtocokap" }, false },
    { MATERI_STRAIN_TOTAL_SHEAR_KAPPA, { "strtoshkap" }, false },
    { MATERI_STRAIN_TOTAL_TENSION_KAPPA, { "strtotekap" }, false },
    { MATERI_STRAIN_TOTAL, with_suffixes( "ept", tensor ), false },
    { MATERI_STRESS, with_suffixes( "sig", tensor ), false },
    { MATERI_STRESS_PRESSURE_HISTORY, { "sph" }, false },
    { MATERI_ACCELERATION, with_suffixes( "acc", xyz ), false },
    { MATERI_VELOCITY, with_suffixes( "vel", xyz ), false },
    { MATERI_VELOCITY_INTEGRATED, with_suffixes( "veli", xyz ), false },
    { MATERI_VOID_FRACTION, { "void" }, false },
    { MATERI_WORK, { "work" }, false },
    { MAXWELL_E, with_suffixes( "e", xyz ), false },
    { MAXWELL_EI, with_suffixes( "ei", xyz ), false },
    { MAXWELL_ER, with_suffixes( "er", xyz ), false },
    { MAXWELL_FE, with_suffixes( "fe", xyz ), false },
    { RESIDUE, { "res" }, false },
    { WAVE_SCALAR, { "scal" }, false },
    { WAVE_FSCALAR, { "fscal" }, false }
  };
  for ( const GeneratedNameCase &test : cases ) check_generated_case( test );
}

// Public db_number results must also match at the old strncat boundaries.
static long int legacy_alias_db_number( const std::string &str )
{
  char translated[MCHAR];
  if ( !std::strncmp( str.c_str(), "force_edge", 10 ) ) {
    std::strcpy( translated, "force_element_" );
    std::strncat( translated, str.c_str()+6, MCHAR-20 );
    return db_number( translated );
  }
  if ( !std::strncmp( str.c_str(), "force_volume", 12 ) ) {
    std::strcpy( translated, "force_element_volume" );
    std::strncat( translated, str.c_str()+12, MCHAR-40 );
    return db_number( translated );
  }
  if ( !std::strncmp( str.c_str(), "bounda_print_mesh_dof", 21 ) ) {
    std::strcpy( translated, "print_mesh_dof" );
    std::strncat( translated, str.c_str()+21, MCHAR-40 );
    return db_number( translated );
  }
  if ( !std::strncmp( str.c_str(), "control_print_mesh_dof", 22 ) ) {
    std::strcpy( translated, "print_mesh_dof" );
    std::strncat( translated, str.c_str()+22, MCHAR-40 );
    return db_number( translated );
  }
  return db_number( str.c_str() );
}

static void test_alias_translation_contract()
{
  check( db_number( "force_edge" )==FORCE_ELEMENT_EDGE,
    "force_edge exact-prefix translation" );
  check( db_number( "force_edge_normal" )==FORCE_ELEMENT_EDGE_NORMAL,
    "force_edge_normal translation" );
  check( db_number( "force_volume_time" )==FORCE_ELEMENT_VOLUME_TIME,
    "force_volume_time translation" );
  check( db_number( "bounda_print_mesh_dof_values" )==PRINT_MESH_DOF_VALUES,
    "bounda_print_mesh_dof_values translation" );
  check( db_number( "control_print_mesh_dof_geometry" )==PRINT_MESH_DOF_GEOMETRY,
    "control_print_mesh_dof_geometry translation" );

  const std::string padding( 2*MCHAR, 'x' );
  const std::string inputs[] = {
    "force_edge"+padding, "force_volume"+padding,
    "bounda_print_mesh_dof"+padding, "control_print_mesh_dof"+padding
  };
  for ( const std::string &input : inputs )
    check( db_number( input.c_str() )==legacy_alias_db_number( input ),
      "long alias keeps the legacy public result: "+input.substr( 0, 24 ) );
}

int main()
{
  tn::RunContext context;
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );

  // ---- 1. default initialisation: literal names only --------------------
  reset_globals();
  db_initialize( dof_type, dof_label );

  long int literal=0, generated=0;
  count_names( literal, generated );
  check( literal==1773, "1773 distinct literal record names, got " +
    std::to_string( literal ) );
  check( generated==0, "no generated dof name without unknowns, got " +
    std::to_string( generated ) );

  check_name( ABOVE, "above" );
  check_name( ELEMENT, "element" );
  check_name( GROUP_TYPE, "group_type" );
  check_name( BEAM_ROTATION, "beam_rotation" );

  // repeated literal names: the last assignment wins (table order)
  check_name( MATERI_DISPLACEMENT, "materi_displacement" );
  check_name( GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT,
    "group_interface_materi_plasti_mohr_coul_direct" );
  check_name( NODE_REMESH_ALLOWED, "node_remesh_allowed" );

  // unnamed records keep the default filler
  check_name( LAST_DUMMY, " " );
  check( std::strcmp( name[MDAT-1], " " )==0, "name[MDAT-1] is the blank filler" );

  // metadata of records defined in db_records.cc
  check( type[ELEMENT]==INTEGER, "type[ELEMENT] is INTEGER" );
  check( data_length[ELEMENT]==1+MNOL, "data_length[ELEMENT] is 1+MNOL in 3D" );
  check( fixed_length[ELEMENT]==0, "fixed_length[ELEMENT] is 0" );
  check( version_all[ELEMENT]==1, "version_all[ELEMENT] is 1" );
  check( data_class[ELEMENT]==ELEMENT, "data_class[ELEMENT] is ELEMENT" );
  check( type[NODE]==DOUBLE_PRECISION && data_length[NODE]==3,
    "node is a double record of length ndim" );
  check( type[GROUP_TYPE]==INTEGER && data_length[GROUP_TYPE]==MTYPE &&
    fixed_length[GROUP_TYPE]==0 && data_class[GROUP_TYPE]==-1 &&
    data_required[GROUP_TYPE]==GROUP_TYPE,
    "group_type metadata" );
  check( type[DTIME]==DOUBLE_PRECISION && data_length[DTIME]==1 &&
    no_index[DTIME]==1 && version_all[DTIME]==1 && external[DTIME]==0,
    "dtime metadata" );
  check( type[GROUP_SPRING_MEMORY]==INTEGER &&
    data_length[GROUP_SPRING_MEMORY]==1 &&
    data_class[GROUP_SPRING_MEMORY]==SPRING &&
    data_required[GROUP_SPRING_MEMORY]==GROUP_TYPE,
    "group_spring_memory metadata (appended record)" );

  // defaults of records without metadata
  check( external[LAST_DUMMY]==1 && fixed_length[LAST_DUMMY]==1 &&
    no_index[LAST_DUMMY]==0 && type[LAST_DUMMY]==0 &&
    data_class[LAST_DUMMY]==-1 && data_required[LAST_DUMMY]==-1 &&
    print_only[LAST_DUMMY]==0 && version_all[LAST_DUMMY]==0 &&
    variable_length[LAST_DUMMY]==0 && data_length[LAST_DUMMY]==1,
    "administration defaults of an undeclared record" );

  // the name index finds the literal names
  check( db_number( "above" )==ABOVE, "db_number(above)" );
  check( db_number( "group_type" )==GROUP_TYPE, "db_number(group_type)" );
  check( db_number( "node_remesh_allowed" )==NODE_REMESH_ALLOWED,
    "db_number(node_remesh_allowed)" );
  check( db_number( "temp" )<0, "temp is not a record without unknowns" );

  // ---- 2. generated dof names without derivatives ----------------------
  reset_globals();
  ini.npuknwn = 3;
  dof_type[0] = -CONDIF_TEMPERATURE;
  dof_type[1] = -MATERI_DENSITY;
  dof_type[2] = -GROUNDFLOW_PRESSURE_GRADIENT;
  ini.pres_grad_indx = 2;
  db_initialize( dof_type, dof_label );

  check_name( LAST_DUMMY+1, "temp" );
  check_name( LAST_DUMMY+2, "dens" );
  check_name( LAST_DUMMY+3, "pres_gradx" );
  check( dof_label[0]==-(LAST_DUMMY+1) && dof_label[1]==-(LAST_DUMMY+2) &&
    dof_label[2]==-(LAST_DUMMY+3), "dof_label points at the generated names" );
  check( std::strcmp( name[LAST_DUMMY+4], " " )==0,
    "no name is generated past the unknowns" );
  check( db_number( "temp" )==LAST_DUMMY+1, "db_number(temp) is generated" );

  // ---- 3. generated dof names with derivatives in 3D -------------------
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );
  reset_globals();
  ini.derivatives = 1;
  ini.nder = 4;
  ini.npuknwn = 1;
  dof_type[0] = -CONDIF_TEMPERATURE;
  db_initialize( dof_type, dof_label );

  check_name( LAST_DUMMY+1, "temp" );
  check_name( LAST_DUMMY+2, "xtemp" );
  check_name( LAST_DUMMY+3, "ytemp" );
  check_name( LAST_DUMMY+4, "ztemp" );
  check_name( LAST_DUMMY+5, "ttemp" );
  check( dof_label[0]==-(LAST_DUMMY+1) && dof_label[1]==-(LAST_DUMMY+2) &&
    dof_label[2]==-(LAST_DUMMY+3) && dof_label[3]==-(LAST_DUMMY+4) &&
    dof_label[4]==-(LAST_DUMMY+5), "dof_label with derivatives" );
  check( db_number( "ztemp" )==LAST_DUMMY+4, "db_number(ztemp) is generated" );

  // re-initialising the default state removes the generated names
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );
  reset_globals();
  db_initialize( dof_type, dof_label );
  count_names( literal, generated );
  check( literal==1773 && generated==0,
    "a second default initialisation has the same names" );

  // ---- 4. 2D beam_rotation registers rotx / roty as words -------------
  reset_globals();
  ini.ndim = 2;
  ini.beam_rotation = 1;
  db_initialize( dof_type, dof_label );
  check_name( LAST_DUMMY+1, "rotx" );
  check_name( LAST_DUMMY+2, "roty" );
  check( db_number( "rotx" )==LAST_DUMMY+1 && db_number( "roty" )==LAST_DUMMY+2,
    "db_number(rotx/roty)" );

  // ---- 5. exhaustive generated-name matrix and alias boundaries -------
  test_every_generated_dof_name();
  test_alias_translation_contract();

  std::cout << "record_table_test: " << n_pass << " passed, " << n_fail
    << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
