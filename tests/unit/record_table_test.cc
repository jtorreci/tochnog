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

  std::cout << "record_table_test: " << n_pass << " passed, " << n_fail
    << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
