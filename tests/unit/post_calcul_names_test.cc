// Unit test of the post_calcul item names (C209 T3, initia.cc
// post_calcul_name / post_calcul_name_set / post_calcul_names_clear). They
// replaced the fixed post_calcul_names[MCALCUL][MCHAR] arrays and keep their
// reading rules: an item that was never named reads as "", a later
// calculate() with fewer items leaves the former names readable.

#include "tochnog.h"
#include "run_context.h"
#include <cstring>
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
  tn::RunContext context;
  tn::RunScope scope(context);
  post_calcul_names_clear();
  check( !strcmp( post_calcul_name( 0 ), "" ) &&
    !strcmp( post_calcul_name_without_extension( 0 ), "" ),
    "an unnamed item reads as an empty name" );
  check( !strcmp( post_calcul_name( -1 ), "" ),
    "a negative item index reads as an empty name" );

  post_calcul_name_set( 0, "abs_temp", "abs_temp" );
  post_calcul_name_set( 2, "vexx_sig", "ve0_sig" );
  check( !strcmp( post_calcul_name( 0 ), "abs_temp" ),
    "a named item reads its name" );
  check( !strcmp( post_calcul_name( 1 ), "" ),
    "a gap below a named item reads as an empty name" );
  check( !strcmp( post_calcul_name( 2 ), "vexx_sig" ) &&
    !strcmp( post_calcul_name_without_extension( 2 ), "ve0_sig" ),
    "the name and the name without extension are kept apart" );

    // a later calculate() names fewer items: the former ones stay
  post_calcul_name_set( 0, "a_temp", "a_temp" );
  check( !strcmp( post_calcul_name( 0 ), "a_temp" ) &&
    !strcmp( post_calcul_name( 2 ), "vexx_sig" ),
    "renaming an item keeps the names above it" );

    // more items than the former MCALCUL arrays could hold
  post_calcul_name_set( MCALCUL+5, "k0_sig", "k0_sig" );
  check( !strcmp( post_calcul_name( MCALCUL+5 ), "k0_sig" ) &&
    !strcmp( post_calcul_name( MCALCUL+6 ), "" ),
    "the names are not limited to MCALCUL items" );

  post_calcul_names_clear();
  check( !strcmp( post_calcul_name( 2 ), "" ),
    "clearing the names empties them" );

  std::cout << "post_calcul_names_test: " << n_pass << " passed, " << n_fail
    << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
