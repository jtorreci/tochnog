// Unit test of the typed database access (C209 T2, tochnog.h db_get / db_put
// / db_get_vec). Linked with every object of the build except tn.o by
// scripts/unit_tests.sh. Fatal paths (db_error -> exit) run in a child
// process whose exit status and output are checked.

#include "tochnog.h"
#include <sys/wait.h>
#include <unistd.h>
#include <functional>
#include <string>
#include <cstring>

static long int n_fail = 0, n_pass = 0;

static void check( bool ok, const std::string &what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::cout << "FAIL: " << what << std::endl;
  }
}

// Runs f in a child; returns its exit status (-1 if it did not exit) and its
// stdout in out.
static int run_child( const std::function<void()> &f, std::string &out )
{
  int fd[2];
  if ( pipe( fd )!=0 ) return -1;
  std::cout.flush();
  pid_t pid = fork();
  if ( pid==0 ) {
    close( fd[0] );
    dup2( fd[1], STDOUT_FILENO );
    f();
    std::cout.flush();
    _exit( 0 );
  }
  close( fd[1] );
  char buf[512];
  ssize_t n;
  out.clear();
  while ( (n=read( fd[0], buf, sizeof(buf) ))>0 ) out.append( buf, n );
  close( fd[0] );
  int status = 0;
  waitpid( pid, &status, 0 );
  return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
}

int main()
{
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ndim = 3;
  db_initialize( dof_type, dof_label );

  // integer record: put / get / vector, same values as db()
  const long int el[4] = { -HEX8, 1, 2, 3 };
  db_put( ELEMENT, 7, el, 4 );
  long int got[1+MNOL], len = 0;
  check( db_get( ELEMENT, 7, got, len )==1, "db_get integer returns 1" );
  check( len==4 && got[0]==-HEX8 && got[3]==3, "db_get integer values" );
  long int raw[1+MNOL], rlen = 0;
  db( ELEMENT, 7, raw, NULL, rlen, VERSION_NORMAL, GET );
  std::vector<long int> v = db_get_vec<long int>( ELEMENT, 7 );
  check( v.size()==4 && (long int) v.size()==rlen &&
         std::equal( v.begin(), v.end(), raw ), "db_get_vec integer = db()" );

  // absent records
  len = 99;
  check( db_get_if_exists( ELEMENT, 8, got, len )==0 && len==0,
    "db_get_if_exists absent: returns 0, length 0" );
  check( db_get_vec_if_exists<long int>( ELEMENT, 8 ).empty(),
    "db_get_vec_if_exists absent: empty" );
  check( db_get_vec_if_exists<long int>( ELEMENT, 7 ).size()==4,
    "db_get_vec_if_exists present" );

  // C209 T4: a read of an absent record is decided by db() whatever the
  // value type (an item that is never defined, so it has no type, too)
  long int never = 0;
  len = 99;
  check( db_get_if_exists( OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE, 0,
           &never, len )==0 && len==0,
    "db_get_if_exists of an item never defined returns 0" );
  double dabsent[1];
  check( db_get_if_exists( ELEMENT, 8, dabsent, len )==0,
    "db_get_if_exists absent with the other value type returns 0" );

  // double record, also longer than its data length (C129 long record)
  const long int nlong = DATA_ITEM_SIZE + 10;
  std::vector<double> times( nlong );
  for ( long int i=0; i<nlong; i++ ) times[i] = 0.5*i;
  db_put( BOUNDA_TIME, 3, times.data(), nlong );
  std::vector<double> t = db_get_vec<double>( BOUNDA_TIME, 3 );
  check( t==times, "db_get_vec double returns the whole long record" );
  const double shortrec[3] = { 1., 2., 3. };
  db_put( BOUNDA_TIME, 4, shortrec, 3 );
  double dgot[DATA_ITEM_SIZE];
  check( db_get( BOUNDA_TIME, 4, dgot, len )==1 && len==3 && dgot[2]==3.,
    "db_get double values" );
  check( db_get_check( BOUNDA_TIME, 4, dgot, 3 )==1, "db_get_check length ok" );

  // fatal paths: exit status TN_EXIT_STATUS and a clear message
  std::string out;
  int rc = run_child( [&]{ double d[1+MNOL]; long int l=0;
    db_get( ELEMENT, 7, d, l ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "wrong value type in a database access of" )!=
           std::string::npos && out.find( "element" )!=std::string::npos,
    "db_get with a double buffer on an integer item stops" );
  rc = run_child( [&]{ double d[1+MNOL]; long int l=0;
    db_get_if_exists( ELEMENT, 7, d, l ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "wrong value type" )!=std::string::npos,
    "db_get_if_exists with a double buffer on an existing integer record stops" );
  rc = run_child( [&]{ long int l[DATA_ITEM_SIZE];
    db_get_check( BOUNDA_TIME, 4, l, 3 ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "wrong value type" )!=std::string::npos,
    "db_get_check with an integer buffer on an existing double record stops" );
  rc = run_child( [&]{ db_get_vec<double>( ELEMENT, 7 ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "wrong value type" )!=std::string::npos,
    "db_get_vec<double> on an integer item stops" );
  rc = run_child( [&]{ const double d[1] = { 1. };
    db_put( ELEMENT, 9, d, 1 ); }, out );
  check( rc==TN_EXIT_STATUS && out.find( "wrong value type" )!=std::string::npos &&
         !db_active_index( ELEMENT, 9, VERSION_NORMAL ),
    "db_put with a double buffer on an integer item stops" );
  rc = run_child( [&]{ long int l[1]; long int ll=0;
    db_get( ELEMENT, 8, l, ll ); }, out );
  check( rc==TN_EXIT_STATUS, "db_get of an absent record stops (as db() GET)" );
  rc = run_child( [&]{ double d[1]; long int ll=0;
    db_get( ELEMENT, 8, d, ll ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "wrong value type" )==std::string::npos &&
         out.find( "Error detected for data item" )!=std::string::npos,
    "db_get of an absent record with the other value type stops as db()" );
  rc = run_child( [&]{ db_get_check( BOUNDA_TIME, 4, dgot, 2 ); }, out );
  check( rc==TN_EXIT_STATUS, "db_get_check with a wrong length stops" );
  rc = run_child( [&]{ db_get( BOUNDA_TIME, 3, dgot, len ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "reads at most DATA_ITEM_SIZE" )!=std::string::npos,
    "db_get of a long record stops (use db_get_vec)" );
  rc = run_child( [&]{ db_get_vec<long int>( ELEMENT, 7, MVERSION ); }, out );
  check( rc==TN_EXIT_STATUS && out.find( "Version failure" )!=std::string::npos,
    "db_get_vec with a version out of range stops" );

  // C216: integer long records (element_distribute, variable_length)
  long int pairs[6] = { -GROUP_MATERI_ELASTI_YOUNG, 0,
    -GROUP_MATERI_ELASTI_POISSON, 0, -GROUP_MATERI_DENSITY, 0 };
  long int npairs = 6, onepair = 2;
  db_put( ELEMENT_DISTRIBUTE, 5, pairs, npairs );
  check( db_len( ELEMENT_DISTRIBUTE, 5, VERSION_NORMAL )==6 &&
         db_int( ELEMENT_DISTRIBUTE, 5, VERSION_NORMAL )[4]==
           -GROUP_MATERI_DENSITY,
    "db_int / db_len return the whole integer long record" );
  check( db_get_vec<long int>( ELEMENT_DISTRIBUTE, 5 )==
           std::vector<long int>( pairs, pairs+6 ),
    "db_get_vec integer returns the whole long record" );
  db_version_copy_data( ELEMENT_DISTRIBUTE, VERSION_NORMAL, VERSION_NEW );
  check( db_len( ELEMENT_DISTRIBUTE, 5, VERSION_NEW )==6,
    "version copy keeps the integer long record" );
  db_put( ELEMENT_DISTRIBUTE, 5, pairs, onepair );
  check( db_len( ELEMENT_DISTRIBUTE, 5, VERSION_NORMAL )==2,
    "a short put replaces the integer long record" );
  rc = run_child( [&]{ db_put( ELEMENT_DISTRIBUTE, 5, pairs, npairs );
    db_get( ELEMENT_DISTRIBUTE, 5, got, len ); }, out );
  check( rc==TN_EXIT_STATUS &&
         out.find( "reads at most DATA_ITEM_SIZE" )!=std::string::npos,
    "db_get of an integer long record stops (use db_get_vec)" );

  // C218: codes with a name, and values that are not codes (node numbers
  // above the name table, as in node_node) that must print as numbers
  check( db_name_known( -YES )==1 && std::string(db_name(-YES))=="yes",
    "db_name_known of a data item name" );
  check( db_name_known( -(MDAT+5) )==0 && std::string(db_name(MDAT+5))=="",
    "db_name of a value past the name table is empty, not out of bounds" );
  check( db_name_known( -100009 )==0,
    "a node number past the name table has no name" );

  // C209 T8 helpers: get_new<T> gives at least one element; array_set and
  // array_move take the value type from the array
  long int *one = get_new<long int>( 0 );
  one[0] = 5;
  check( one[0]==5, "get_new of 0 elements gives one usable element" );
  delete[] one;
  double dset[3] = { 1., 2., 3. };
  array_set( dset, 0, 3 );
  check( dset[0]==0. && dset[2]==0., "array_set of an int value fills a double array" );
  long int iset[2] = { 1, 2 };
  array_set( iset, -ALL, 2 );
  check( iset[0]==-ALL && iset[1]==-ALL, "array_set of a long int array" );
  double dmov[3] = { 0., 0., 0. };
  const double dsrc[3] = { 1.5, 2.5, 3.5 };
  array_move( dsrc, dmov, 2 );
  check( dmov[0]==1.5 && dmov[1]==2.5 && dmov[2]==0., "array_move copies n values" );

  // db_number (C209 T10): the name index returns what the linear search
  // over db_name() returns, the first data number of each name
  long int index_mismatch = 0;
  for ( long int idat=0; idat<MDAT; idat++ ) {
    const char *nm = db_name( idat );
    if ( nm[0]=='\0' || !strcmp( nm, " " ) ) continue;
    long int first = idat;
    for ( long int j=0; j<idat; j++ )
      if ( !strcmp( db_name( j ), nm ) ) { first = j; break; }
    if ( !strcmp( nm, "mesh" ) || !strcmp( nm, "nonlocal" ) ) continue;
    if ( db_number( nm )!=first ) index_mismatch++;
  }
  check( index_mismatch==0, "db_number of every name = first data number" );
  check( db_number( "node" )==NODE && db_number( "element" )==ELEMENT,
    "db_number of record names" );
  check( db_number( "group_type" )==GROUP_TYPE &&
    db_number( "control_print_gid_method" )==CONTROL_PRINT_GID_METHOD,
    "db_number of an early and a late registered name" );
  check( db_number( "mesh" )==OPTIONS_MESH, "db_number keeps the mesh alias" );
  check( db_number( "force_edge_normal" )==db_number( "force_element_edge_normal" ),
    "db_number keeps the force_edge translation" );
  check( db_number( "0.5" )<0 && db_number( "no_such_record" )<0 &&
    db_number( "" )<0, "db_number of a value or unknown word is negative" );

  std::cout << "db_api_test: " << n_pass << " passed, " << n_fail
            << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
