// Unit test of the enum values P7 keeps plain (odd/factory/w2-team-c.md,
// ProjectDocs/manual-developer/small_enums.md). The record enum and the
// version enum stay plain integers because their values index database
// arrays and are written to .dbs; the scoped-enum conversions elsewhere
// must not renumber them. The converted local labels (PrismFace,
// Tskh_mode) pin their ordinals with static_assert in area.cc and
// plasti_i.cc, since they are file-local.

#include "tochnog.h"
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

int main( void )
{
    // record enum: values are stored in .dbs and index the database tables
  check( MINUS_ONE==1, "record enum starts at 1 after the dummy 0" );
  check( ABSOL==3, "record value ABSOL" );
  check( AREA==13, "record value AREA" );
  check( GROUP_MATERI_PLASTI_TSKH==928, "record value GROUP_MATERI_PLASTI_TSKH" );
  check( PRISM15==1640, "record value PRISM15" );
  check( MESH_INTERFACE_TRIANGLE_COORDINATE==1641,
    "record value MESH_INTERFACE_TRIANGLE_COORDINATE" );
  check( INCREMENTAL_NTIME==1648, "record value INCREMENTAL_NTIME" );
  check( LAST_DUMMY==1814,
    "record enum keeps its last value (order and count frozen)" );
  check( MDAT==LAST_DUMMY+DATA_ITEM_SIZE,
    "MDAT keeps the record table as LAST_DUMMY plus the item reserve" );

    // version enum: the values are array versions, MVERSION is the bound
  check( VERSION_NORMAL==0, "version value VERSION_NORMAL" );
  check( VERSION_START==1, "version value VERSION_START" );
  check( VERSION_EXTRUDE==8, "version value VERSION_EXTRUDE" );
  check( MVERSION==9, "version count MVERSION stays the array bound" );

  std::cout << "small_enums_test: " << n_pass << " passed, " << n_fail
    << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
