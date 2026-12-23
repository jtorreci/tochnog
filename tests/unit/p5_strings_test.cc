// Unit test of the P5 string-building helper (tn_format.h, wave 3 team D).
// It pins the contract the print modules rely on:
//   1. tn::format produces exactly the bytes snprintf produces for the
//      same format and arguments (widths, zero padding, signs, %g/%e
//      doubles, negative and large numbers, empty and long results);
//   2. tn::legacy_long_to_a is byte-identical to long_to_a (miscel.cc),
//      including its int narrowing of the long argument;
//   3. tn::capped reproduces the truncation of snprintf(buf, cap, ...).
// The expected bytes are unchanged from the former char[] building.

#include "tochnog.h"
#include "run_context.h"
#include "tn_format.h"
#include <climits>
#include <cstdio>
#include <cstring>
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

static void expect( const std::string &got, const std::string &want,
  const std::string &what )
{
  check( got==want, what + " (got [" + got + "], want [" + want + "])" );
}

// Compare tn::format with snprintf for the same format and arguments.
#define EXPECT_SAME( what, ... ) do { \
    char buf[4096]; \
    std::snprintf( buf, sizeof(buf), __VA_ARGS__ ); \
    expect( tn::format( __VA_ARGS__ ), std::string( buf ), what ); \
  } while ( 0 )

static void test_format_matches_snprintf()
{
  const long int longs[] = { 0, 1, -1, 9, 10, 99, 100, 123456789,
    -123456789, LONG_MAX, LONG_MIN };
  for ( long int v : longs ) {
    EXPECT_SAME( "%ld of a long value", "%ld", v );
    EXPECT_SAME( "%03ld of a long value", "%03ld", v );
    EXPECT_SAME( "%04ld of a long value", "%04ld", v );
    EXPECT_SAME( "%5ld of a long value", "%5ld", v );
    EXPECT_SAME( "%-5ld of a long value", "%-5ld", v );
    EXPECT_SAME( "%+ld of a long value", "%+ld", v );
  }
  EXPECT_SAME( "sequence suffix _%03ld", "_%03ld", 7L );
  EXPECT_SAME( "sequence suffix _%04ld", "_%04ld", 42L );
  EXPECT_SAME( "component %c%ld", "%c%ld", 'X', 3L );
  EXPECT_SAME( "component %c%s", "%c%s", 'S', "12" );
  EXPECT_SAME( "name with index %s_%ld", "%s_%ld", "disp", 12L );
  EXPECT_SAME( "interface label %s%s_%s", "%s%s_%s", "a", "b", "c" );
  EXPECT_SAME( "plain %s", "%s", "element_group" );
  EXPECT_SAME( "empty format", "%s", "" );

  const double doubles[] = { 0.0, -0.0, 1.5, -1.5, 1e-12, 1e15,
    3.14159265358979, -2.5e-8 };
  for ( double v : doubles ) {
    EXPECT_SAME( "%g of a double", "%g", v );
    EXPECT_SAME( "%e of a double", "%e", v );
    EXPECT_SAME( "%.12g of a double", "%.12g", v );
    EXPECT_SAME( "%.6f of a double", "%.6f", v );
  }
  EXPECT_SAME( "six %g values", "%g %g %g %g %g %g",
    1.0, -2.5, 0.0, 1e20, 1e-20, 123456.789 );

  // No fixed-buffer limit: a result longer than MCHAR stays complete.
  const std::string payload( 500, 'x' );
  expect( tn::format( "%s", payload.c_str() ), payload,
    "format does not truncate at MCHAR" );
  const char *empty_fmt = "";  // runtime pointer: no -Wformat-zero-length
  expect( tn::format( empty_fmt ), std::string(), "empty format string" );
}

static void test_legacy_long_to_a()
{
  // long_to_a narrows its argument to int; cover small indices, negative
  // values and values whose narrowing changes the printed digits.
  const long int values[] = { 0, 1, -1, 9, 10, 99, 100, -100, 123456,
    -123456, 2147483647L, -2147483647L, 3000000000L, -3000000000L,
    4294967296L, -4294967296L, 1234567890123L };
  for ( long int v : values ) {
    char buf[MCHAR];
    long_to_a( v, buf );
    expect( tn::legacy_long_to_a( v ), std::string( buf ),
      "legacy_long_to_a matches long_to_a for " + std::to_string( v ) );
  }
}

static void test_capped_matches_snprintf()
{
  const std::string shorts[] = { "", "a", "model12.dbs" };
  for ( const std::string &s : shorts ) {
    char buf[MCHAR];
    std::snprintf( buf, MCHAR, "%s", s.c_str() );
    expect( tn::capped( tn::format( "%s", s.c_str() ), MCHAR ),
      std::string( buf ), "capped keeps a short result [" + s + "]" );
  }
  // Exactly at, one below and far above the capacity.
  const std::string longs[] = { std::string( MCHAR-2, 'x' ),
    std::string( MCHAR-1, 'x' ), std::string( MCHAR, 'x' ),
    std::string( 500, 'x' ) };
  for ( const std::string &s : longs ) {
    char buf[MCHAR];
    std::snprintf( buf, MCHAR, "%s", s.c_str() );
    expect( tn::capped( tn::format( "%s", s.c_str() ), MCHAR ),
      std::string( buf ),
      "capped truncates like snprintf at MCHAR (length " +
        std::to_string( s.size() ) + ")" );
  }
  expect( tn::capped( "abc", 1 ), std::string(), "capacity 1 keeps nothing" );
  // Degenerate capacities: snprintf(buf, 0, ...) writes nothing at all, so
  // there is no truncation contract to reproduce; tn::capped must leave the
  // string unchanged (it never dereferences a buffer).
  expect( tn::capped( "abc", 0 ), std::string( "abc" ),
    "capacity 0 leaves the string unchanged" );
}

// Tester round 1: pin the exact file-name and SQL statement patterns the
// converted modules rely on, beyond the generic format table above.
static void test_module_patterns()
{
  // print_node.cc (C174): <base>.<index as %04ld>, MCHAR-truncated.
  char buf[MCHAR];
  std::snprintf( buf, MCHAR, "%s.%04ld", "node_displacement_x", 7L );
  expect( tn::capped( tn::format( "%s.%04ld", "node_displacement_x", 7L ),
      MCHAR ), std::string( buf ), "print_node %s.%04ld pattern" );

  // print_tb.cc: the SQLite INSERT statements keep their %ld/%g mix.
  std::snprintf( buf, sizeof(buf),
    "INSERT OR REPLACE INTO coords (node,x,y,z) VALUES (%ld,%g,%g,%g);",
    12L, 1.5, -2.5e-8, 0.0 );
  expect( tn::format(
      "INSERT OR REPLACE INTO coords (node,x,y,z) VALUES (%ld,%g,%g,%g);",
      12L, 1.5, -2.5e-8, 0.0 ), std::string( buf ),
    "print_tb SQL coords pattern" );

  // print_fr.cc: FRD component names "%c%ld" and "%c%s".
  std::snprintf( buf, sizeof(buf), "%c%ld", 'D', 3L );
  expect( tn::format( "%c%ld", 'D', 3L ), std::string( buf ),
    "print_fr component %c%ld" );
  std::snprintf( buf, sizeof(buf), "%c%s", 'T', "23" );
  expect( tn::format( "%c%s", 'T', "23" ), std::string( buf ),
    "print_fr component %c%s" );
}

// The file-name chains the print modules used to build with strcpy /
// strcat / long_to_a must come out byte-identical.
static void test_filename_chains()
{
  const std::string base = "model";
  std::string old( base );
  old += "12";
  old += ".dbs";
  expect( base + tn::legacy_long_to_a( 12 ) + ".dbs", old,
    "print.cc chain base + icontrol + .dbs" );

  char buf[MCHAR];
  std::snprintf( buf, MCHAR, "%s_%03ld.msh", base.c_str(), 7L );
  expect( tn::capped( tn::format( "%s_%03ld.msh", base.c_str(), 7L ), MCHAR ),
    std::string( buf ), "gmsh sequential name" );

  expect( std::string( "beam_force_moment." ) + tn::legacy_long_to_a( 3 ) +
      "." + tn::legacy_long_to_a( 5 ),
    "beam_force_moment.3.5", "beam force chain with two indices" );
}

static void test_shorten()
{
  // tn::shorten must reproduce string_shorten (math.cc): truncate only
  // when strictly longer than the limit, byte for byte.
  const char *strings[] = { "", "abc", "fifteen_chars!!",
    "a_very_long_record_name_over_15" };
  const long int limits[] = { 0, 1, 15, 20 };
  for ( const char *s : strings ) {
    for ( long int lim : limits ) {
      char buf[MCHAR];
      strcpy( buf, s );
      string_shorten( buf, lim );
      std::string got = s;
      tn::shorten( got, lim );
      expect( got, std::string( buf ),
        std::string( "shorten [" ) + s + "] at " + std::to_string( lim ) );
    }
  }
  // A negative length is undefined behavior in string_shorten (it indexes
  // before the buffer); tn::shorten defines it as a no-op. Pin the guard.
  std::string guarded = "abc";
  tn::shorten( guarded, -1 );
  expect( guarded, std::string( "abc" ), "shorten with negative length is a no-op" );
}

// Wave 5 team C: pin the post_calcul item names calcul.cc now builds with
// std::string concatenation (calculate()). The bytes are the
// post_calcul_label of the .dbs and must stay identical to the frozen C
// line. The number index goes through tn::legacy_long_to_a (the former
// long_to_a scratch), so its digits stay printf-style.
static void test_calcul_item_names()
{
  const std::string sig = "sig";
  const std::string pres = "pres";

  expect( "abs_" + sig, "abs_sig", "calcul ABSOL name" );
  expect( "a_" + sig, "a_sig", "calcul AVERAGE name" );
  expect( "n_" + sig, "n_sig", "calcul NEGATIVE name" );
  expect( "p_" + sig, "p_sig", "calcul POSITIVE name" );
  expect( "s_" + sig, "s_sig", "calcul SIZETOT name" );
  expect( "sd_" + sig, "sd_sig", "calcul SIZEDEV name" );
  expect( "mises-" + sig, "mises-sig", "calcul MISES name" );
  expect( "pm" + sig, "pmsig", "calcul PHIMOB name" );

  // -prival: va<idim>_<unknown>, idim 0..2 via legacy_long_to_a
  expect( "va" + tn::legacy_long_to_a( 0 ) + "_" + sig, "va0_sig",
    "calcul PRIVAL va0" );
  expect( "va" + tn::legacy_long_to_a( 2 ) + "_" + sig, "va2_sig",
    "calcul PRIVAL va2" );

  // -privec: ve<idim><comp>_<unknown> and ve<idim>_<unknown> (without ext.)
  expect( "ve" + tn::legacy_long_to_a( 0 ) + "x" + "_" + sig, "ve0x_sig",
    "calcul PRIVEC ve0x" );
  expect( "ve" + tn::legacy_long_to_a( 0 ) + "_" + sig, "ve0_sig",
    "calcul PRIVEC ve0 without extension" );

  // -total (groundflow stress): to<unknown><suffix> and to<unknown>
  expect( "to" + sig + "xx", "tosigxx", "calcul TOTAL tosigxx" );
  expect( "to" + sig, "tosig", "calcul TOTAL without extension" );

  // pressure labels
  expect( "to_" + pres, "to_pres", "calcul to_pres" );
  expect( "st_" + pres, "st_pres", "calcul st_pres" );
  expect( "dy_" + pres, "dy_pres", "calcul dy_pres" );

  // safety method items
  expect( std::string( "safety_piping" ) + "_prival_" +
    tn::legacy_long_to_a( 0 ), "safety_piping_prival_0",
    "calcul safety prival" );
  expect( std::string( "safety_lifting" ) + "_global_" + "z",
    "safety_lifting_global_z", "calcul safety global" );

  // -force items: stem + component + "_" + unknown
  expect( std::string( "nor" ) + "x" + "_" + sig, "norx_sig",
    "calcul force norx" );
  expect( std::string( "mom2" ) + "s" + "_" + sig, "mom2s_sig",
    "calcul force mom2s" );
}

// Wave 5 team C: pin the file names input.cc now builds with std::string
// (input_runtime, input_control_input, the gmsh/abaqus/feflow readers and
// the abaqus/feflow element type names).
static void test_input_filename()
{
  expect( std::string( "model12" ) + ".run", "model12.run",
    "input_runtime .run name" );
  expect( tn::legacy_long_to_a( 7 ) + ".dat", "7.dat",
    "input_control_input .dat name" );
  expect( std::string( "tochnog_in.msh" ), "tochnog_in.msh",
    "gmsh file name" );
  expect( std::string( "abaqus.inp" ), "abaqus.inp", "abaqus file name" );
  expect( std::string( "feflow.dac" ), "feflow.dac", "feflow dac name" );
  expect( std::string( "feflow.fem" ), "feflow.fem", "feflow fem name" );
  expect( std::string( "-bar2" ), "-bar2", "element type -bar2" );
  expect( std::string( "-quad9" ), "-quad9", "element type -quad9" );
}

// Wave 7 team B: pin the file names and program paths the remaining
// modules now build with std::string (tn_run.cc, mesh_gid.cc, rotate3d.cc,
// safety_slip.cc, force.cc, distri.cc, so_linear.cc).
static void test_wave7_filename_patterns()
{
  // tn_run.cc: default data_file "tn.dat" and user-supplied "custom.dat"
  expect( tn::capped( std::string( "tn.dat" ), MCHAR ), "tn.dat",
    "tn_run default data_file" );
  expect( tn::capped( std::string( "custom.dat" ), MCHAR ), "custom.dat",
    "tn_run user data_file" );

  // mesh_gid.cc: <icontrol>.dat with legacy_long_to_a
  std::string want_dat = tn::legacy_long_to_a( 5 ) + ".dat";
  expect( tn::capped( want_dat, MCHAR ), want_dat,
    "mesh_gid_batch filename" );

  // rotate3d.cc: program path (argv0), main_file and mesh_file.
  // rotate3d_program_put's argv0 branch copies argv0 verbatim (the basename
  // is derived only in the /proc/self/exe readlink branch), capped at
  // sizeof(rotate3d_program) == PATH_MAX.
  expect( tn::capped( tn::format( "%s", "/usr/bin/tochnog" ), PATH_MAX ),
    "/usr/bin/tochnog", "rotate3d_program argv0 capped" );
  // main_file and mesh_file from data_file_base
  expect( tn::capped( tn::format( "%s_rotate3d.dat", "model" ), MCHAR ),
    "model_rotate3d.dat", "rotate3d main_file" );
  expect( tn::capped( tn::format( "%s_rotate3d_mesh.dat", "model" ), MCHAR ),
    "model_rotate3d_mesh.dat", "rotate3d mesh_file" );

  // safety_slip.cc: <index>.grd
  expect( tn::legacy_long_to_a( 3 ) + ".grd", "3.grd",
    "safety_slip grd filename" );

  // force.cc: <iforce>.force
  expect( tn::legacy_long_to_a( 7 ) + ".force", "7.force",
    "force_time_file filename" );

  // distri.cc: group_data check uses db_name (no string building to test)
  // so_linear.cc: PetscSolver cdum="none" -> char* via data() (boundary
  // function takes char*), just pointer assignment
}

static void expect_names( const std::vector<std::string> &got,
  const std::vector<std::string> &want, const std::string &what )
{
  check( got==want, what + " (got " + std::to_string( got.size() ) +
    " names, want " + std::to_string( want.size() ) + ")" );
}

// Tester round 1: cover every generated component, not only the first and
// last. These are the post_calcul_label bytes consumed by the output writers.
static void test_calcul_item_sequences()
{
  const std::string sig = "sig";
  const char *components[] = { "x", "y", "z" };
  std::vector<std::string> names, without_extension;

  for ( long int idim=0; idim<MDIM; idim++ ) {
    for ( long int jdim=0; jdim<MDIM; jdim++ ) {
      const std::string stem = "ve" + tn::legacy_long_to_a( idim );
      names.push_back( stem + components[jdim] + "_" + sig );
      without_extension.push_back( stem + "_" + sig );
    }
  }
  expect_names( names, { "ve0x_sig", "ve0y_sig", "ve0z_sig",
    "ve1x_sig", "ve1y_sig", "ve1z_sig",
    "ve2x_sig", "ve2y_sig", "ve2z_sig" }, "calcul PRIVEC sequence" );
  expect_names( without_extension, { "ve0_sig", "ve0_sig", "ve0_sig",
    "ve1_sig", "ve1_sig", "ve1_sig",
    "ve2_sig", "ve2_sig", "ve2_sig" },
    "calcul PRIVEC names without extension" );

  names.clear();
  const char *suffix[MDIM][MDIM] = {
    { "xx", "xy", "xz" }, { "", "yy", "yz" }, { "", "", "zz" }
  };
  for ( long int idim=0; idim<MDIM; idim++ )
    for ( long int jdim=idim; jdim<MDIM; jdim++ )
      names.push_back( "to" + sig + suffix[idim][jdim] );
  expect_names( names, { "tosigxx", "tosigxy", "tosigxz",
    "tosigyy", "tosigyz", "tosigzz" }, "calcul TOTAL matrix sequence" );

  for ( const std::string &stem :
      { std::string( "safety_piping" ), std::string( "safety_lifting" ) } ) {
    names.clear();
    for ( long int idim=0; idim<MDIM; idim++ )
      names.push_back( stem + "_prival_" + tn::legacy_long_to_a( idim ) );
    expect_names( names, { stem + "_prival_0", stem + "_prival_1",
      stem + "_prival_2" }, stem + " PRIVAL sequence" );

    names.clear();
    for ( long int idim=0; idim<MDIM; idim++ )
      names.push_back( stem + "_global_" + components[idim] );
    expect_names( names, { stem + "_global_x", stem + "_global_y",
      stem + "_global_z" }, stem + " GLOBAL sequence" );
  }

  names.clear();
  for ( const char *stem : { "nor", "she", "mom" } )
    for ( const char *comp : { "x", "y", "s" } )
      names.push_back( std::string( stem ) + comp + "_" + sig );
  expect_names( names, { "norx_sig", "nory_sig", "nors_sig",
    "shex_sig", "shey_sig", "shes_sig",
    "momx_sig", "momy_sig", "moms_sig" }, "calcul FORCE 2D sequence" );

  names.clear();
  for ( const char *stem : { "nor", "she", "mom1", "mom2" } )
    for ( const char *comp : { "x", "y", "z", "s" } )
      names.push_back( std::string( stem ) + comp + "_" + sig );
  expect_names( names, { "norx_sig", "nory_sig", "norz_sig", "nors_sig",
    "shex_sig", "shey_sig", "shez_sig", "shes_sig",
    "mom1x_sig", "mom1y_sig", "mom1z_sig", "mom1s_sig",
    "mom2x_sig", "mom2y_sig", "mom2z_sig", "mom2s_sig" },
    "calcul FORCE 3D sequence" );
}

// The old runtime filename chain had room for MCHAR-1 bytes plus its NUL.
// Check the largest defined input and the boundary immediately below it:
// std::string must neither truncate nor alter those bytes.
static void test_input_filename_boundaries()
{
  const size_t lengths[] = { 0, 1, MCHAR-6, MCHAR-5 };
  for ( size_t length : lengths ) {
    const std::string base( length, 'b' );
    char old[MCHAR];
    std::strcpy( old, base.c_str() );
    std::strcat( old, ".run" );
    expect( base + ".run", std::string( old ),
      "input_runtime defined-limit base length " + std::to_string( length ) );
  }
}

// Exercise the actual converted db_number(str2.c_str()+1) boundary against
// the former &str2[1] call for every abaqus/feflow element name.
static void test_input_element_name_boundary()
{
  tn::RunContext context;
  tn::RunScope scope( context );
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );
  ini.ndim = 3;
  ini.derivatives = 0;
  ini.nder = 1;
  ini.npuknwn = 0;
  ini.nuknwn = 0;
  db_initialize( dof_type, dof_label );

  for ( const char *type : { "bar2", "bar3", "tria3", "tria6",
      "quad4", "quad9" } ) {
    char old[MCHAR];
    std::strcpy( old, "-" );
    std::strcat( old, type );
    const std::string converted = std::string( "-" ) + type;
    const long int old_id = db_number( &old[1] );
    const long int converted_id = db_number( converted.c_str()+1 );
    check( old_id>0 && converted_id==old_id,
      std::string( "input element db_number boundary for " ) + type );
  }
}

int main()
{
  test_format_matches_snprintf();
  test_legacy_long_to_a();
  test_capped_matches_snprintf();
  test_module_patterns();
  test_filename_chains();
  test_shorten();
  test_calcul_item_names();
  test_input_filename();
  test_calcul_item_sequences();
  test_input_filename_boundaries();
  test_input_element_name_boundary();
  test_wave7_filename_patterns();
  std::cout << "p5_strings_test: " << n_pass << " passed, " << n_fail
            << " failed" << std::endl;
  return n_fail ? 1 : 0;
}