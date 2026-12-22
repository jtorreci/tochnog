// Unit test of the typed database access (C209 T2, tochnog.h db_get / db_put
// / db_get_vec). Linked with every object of the build except tn.o by
// scripts/unit_tests.sh. Fatal paths (db_error -> exit) run in a child
// process whose exit status and output are checked.

#include "tochnog.h"
#include "run_context.h"
#include "db_storage.h"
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
  tn::RunContext context;
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 3;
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

  // P3.2: Database owns dense storage without changing its allocation
  // contract. Inspect the internal owner for exact vector sizes/sentinels,
  // and use the free db_* API for every value operation.
  tn::Database &storage = tn::current_database();
  storage.clear();
  db_initialize( dof_type, dof_label );
  const long int element_length = db_data_length( ELEMENT );
  long int max = -1;
  db_allocate( ELEMENT, 2, VERSION_NORMAL, MINIMAL );
  db_max_index( ELEMENT, max, VERSION_NORMAL, GET );
  check( max==2 && storage.int_data[ELEMENT][VERSION_NORMAL].size()==
    (size_t) 3*element_length, "MINIMAL allocation uses exactly index+1 slots" );
  bool sentinels = true;
  for ( size_t i=0; i<storage.int_data[ELEMENT][VERSION_NORMAL].size(); i++ )
    if ( storage.int_data[ELEMENT][VERSION_NORMAL][i]!=LONG_MIN )
      sentinels = false;
  check( sentinels, "new integer dense slots are LONG_MIN" );

  db_put( ELEMENT, 2, el, 4 );
  const long int *dense_int = db_int( ELEMENT, 2, VERSION_NORMAL );
  db_allocate( ELEMENT, 2, VERSION_NORMAL, MAXIMAL );
  check( dense_int==db_int( ELEMENT, 2, VERSION_NORMAL ),
    "an allocation already covered by max_index keeps its dense pointer" );
  check( db_int( ELEMENT, 2, VERSION_NORMAL )==
      storage.int_data[ELEMENT][VERSION_NORMAL].data()+2*element_length,
    "db_int() addresses the owning dense vector slot of the record" );
  check( storage.max_index[ELEMENT][VERSION_NORMAL]==2 &&
    (size_t) storage.int_data[ELEMENT][VERSION_NORMAL].size()==
      (size_t) (1+storage.max_index[ELEMENT][VERSION_NORMAL])*element_length,
    "max_index and the dense logical size agree after allocation" );
  db_allocate( ELEMENT, 10, VERSION_NORMAL, MINIMAL );
  db_max_index( ELEMENT, max, VERSION_NORMAL, GET );
  check( max==10 && storage.int_data[ELEMENT][VERSION_NORMAL].size()==
    (size_t) 11*element_length &&
    std::equal( el, el+4, db_int( ELEMENT, 2, VERSION_NORMAL ) ),
    "integer growth keeps the old prefix and its exact logical size" );
  sentinels = true;
  for ( long int index=0; index<=10; index++ ) {
    for ( long int i=0; i<element_length; i++ ) {
      long int expected = index==2 && i<4 ? el[i] : LONG_MIN;
      if ( storage.int_data[ELEMENT][VERSION_NORMAL]
             [index*element_length+i]!=expected ) sentinels = false;
    }
  }
  check( sentinels, "integer growth preserves values and sentinel activity" );
  db_allocate( ELEMENT, 20, VERSION_NORMAL, MAXIMAL );
  db_max_index( ELEMENT, max, VERSION_NORMAL, GET );
  check( max==22 && storage.int_data[ELEMENT][VERSION_NORMAL].size()==
    (size_t) 23*element_length,
    "MAXIMAL allocation adds the legacy ten-percent growth" );

  const long int processors = 4;
  db_put( OPTIONS_PROCESSORS, 0, &processors, 1 );
  db_max_index( OPTIONS_PROCESSORS, max, VERSION_NORMAL, GET );
  check( max==0 && storage.int_data[OPTIONS_PROCESSORS][VERSION_NORMAL].size()==1,
    "MAXIMAL allocation adds no growth to a no-index record" );

  const long int double_length = db_data_length( BOUNDA_TIME );
  db_allocate( BOUNDA_TIME, 1, VERSION_NORMAL, MINIMAL );
  sentinels = true;
  for ( size_t i=0; i<storage.dbl_data[BOUNDA_TIME][VERSION_NORMAL].size(); i++ )
    if ( storage.dbl_data[BOUNDA_TIME][VERSION_NORMAL][i]!=DBL_MAX )
      sentinels = false;
  check( storage.dbl_data[BOUNDA_TIME][VERSION_NORMAL].size()==
    (size_t) 2*double_length && sentinels,
    "new double dense slots are DBL_MAX with the exact logical size" );
  db_put( BOUNDA_TIME, 1, shortrec, 3 );
  db_allocate( BOUNDA_TIME, 12, VERSION_NORMAL, MAXIMAL );
  db_max_index( BOUNDA_TIME, max, VERSION_NORMAL, GET );
  check( max==13 && storage.dbl_data[BOUNDA_TIME][VERSION_NORMAL].size()==
    (size_t) 14*double_length &&
    std::equal( shortrec, shortrec+3, db_dbl( BOUNDA_TIME, 1, VERSION_NORMAL ) ),
    "double MAXIMAL growth keeps values and the ten-percent rule" );

  // The record-length migration also remains dense and sentinel-filled.
  const double xyz[3] = { 1.25, 2.5, 5. };
  db_put( NODE, 1, xyz, ini.ndim );
  db_data_length_increase( NODE, ini.ndim+2 );
  const double *grown_node = db_dbl( NODE, 1, VERSION_NORMAL );
  check( std::equal( xyz, xyz+ini.ndim, grown_node ) &&
    grown_node[ini.ndim]==DBL_MAX && grown_node[ini.ndim+1]==DBL_MAX,
    "double record-length growth preserves each dense prefix" );
  db_data_length_increase( ELEMENT, element_length+2 );
  const long int *grown_element = db_int( ELEMENT, 2, VERSION_NORMAL );
  check( std::equal( el, el+4, grown_element ) &&
    grown_element[element_length]==LONG_MIN &&
    grown_element[element_length+1]==LONG_MIN,
    "integer record-length growth preserves each dense prefix" );

  // Restore immutable schema before checking long-record ownership.
  db_initialize( dof_type, dof_label );
  db_put( BOUNDA_TIME, 3, times.data(), nlong );
  const tn::Database::LongKey double_key =
    std::make_pair( BOUNDA_TIME*MVERSION+VERSION_NORMAL, 3L );
  check( storage.db_long.count( double_key )==1 &&
    storage.db_long.at( double_key )==times,
    "a double long record keeps its item/version/index key and full vector" );
  check( std::equal( times.begin(), times.begin()+db_data_length( BOUNDA_TIME ),
    storage.dbl_data[BOUNDA_TIME][VERSION_NORMAL].begin()+3*double_length ) &&
    db_dbl( BOUNDA_TIME, 3, VERSION_NORMAL )==
      storage.db_long.at( double_key ).data(),
    "a long record keeps its dense prefix and returns its complete vector" );
  db_delete_index( BOUNDA_TIME, 3, VERSION_NORMAL );
  check( !db_active_index( BOUNDA_TIME, 3, VERSION_NORMAL ) &&
    storage.db_long.count( double_key )==0,
    "deleting an index erases its dense and long-record state" );
  db_put( BOUNDA_TIME, 3, shortrec, 3 );
  check( db_len( BOUNDA_TIME, 3, VERSION_NORMAL )==3 &&
    storage.db_long.count( double_key )==0,
    "a short replacement leaves no stale long record" );
  db_put( BOUNDA_TIME, 3, times.data(), nlong );
  db_delete( BOUNDA_TIME, VERSION_NORMAL );
  db_max_index( BOUNDA_TIME, max, VERSION_NORMAL, GET );
  check( max==-1 && storage.db_long.empty(),
    "deleting an item releases its dense and long-record versions" );

  const long int value_length = db_data_length( ELEMENT_DISTRIBUTE_VALUES );
  std::vector<double> long_values( value_length+3 );
  for ( size_t i=0; i<long_values.size(); i++ ) long_values[i] = 10.+i;
  db_put( ELEMENT_DISTRIBUTE_VALUES, 5, long_values.data(), long_values.size() );
  db_version_copy_data( ELEMENT_DISTRIBUTE_VALUES, VERSION_NORMAL, VERSION_NEW );
  check( db_get_vec<double>( ELEMENT_DISTRIBUTE_VALUES, 5, VERSION_NEW )==
    long_values, "version rotation copies the complete double long record" );
  db_delete_index( ELEMENT_DISTRIBUTE_VALUES, 5, VERSION_NEW );
  check( db_get_vec<double>( ELEMENT_DISTRIBUTE_VALUES, 5, VERSION_NORMAL )==
    long_values &&
    !db_active_index( ELEMENT_DISTRIBUTE_VALUES, 5, VERSION_NEW ),
    "deleting a rotated long-record version leaves the source unchanged" );
  db_put( ELEMENT_DISTRIBUTE, 5, pairs, npairs );
  db_version_copy_data( ELEMENT_DISTRIBUTE, VERSION_NORMAL, VERSION_NEW );
  check( db_get_vec<long int>( ELEMENT_DISTRIBUTE, 5, VERSION_NEW )==
    std::vector<long int>( pairs, pairs+6 ),
    "version rotation copies the complete integer long record" );

  // Dense copy, holes and deletion use the same slots as before.
  db_put( NODE, 1, xyz, ini.ndim );
  db_put( NODE, 3, xyz, ini.ndim );
  db_copy( NODE, NODE_START_REFINED, VERSION_NORMAL );
  db_max_index( NODE_START_REFINED, max, VERSION_NORMAL, GET );
  check( max==4 &&
    std::equal( xyz, xyz+ini.ndim,
      db_dbl( NODE_START_REFINED, 1, VERSION_NORMAL ) ) &&
    !db_active_index( NODE_START_REFINED, 2, VERSION_NORMAL ) &&
    std::equal( xyz, xyz+ini.ndim,
      db_dbl( NODE_START_REFINED, 3, VERSION_NORMAL ) ),
    "db_copy preserves dense values, holes and the MAXIMAL max_index" );
  db_delete_index( NODE_START_REFINED, 1, VERSION_NORMAL );
  check( !db_active_index( NODE_START_REFINED, 1, VERSION_NORMAL ) &&
    db_active_index( NODE_START_REFINED, 3, VERSION_NORMAL ),
    "dense index deletion changes only the requested slot" );

  // Rule 4: the integer store keeps its (item*MVERSION+version, index) key
  // and complete vector. (db_copy works between two records of one version;
  // cross-version copies are covered by the db_version_copy_data checks.)
  db_put( ELEMENT_DISTRIBUTE, 7, pairs, npairs );
  const tn::Database::LongKey int_key =
    std::make_pair( ELEMENT_DISTRIBUTE*MVERSION+VERSION_NORMAL, 7L );
  check( storage.db_long_int.count( int_key )==1 &&
    storage.db_long_int.at( int_key )==std::vector<long int>( pairs, pairs+npairs ) &&
    db_int( ELEMENT_DISTRIBUTE, 7, VERSION_NORMAL )==
      storage.db_long_int.at( int_key ).data(),
    "an integer long record keeps its key, vector and dense return pointer" );

  // A default-constructed Database starts cleared for every record and
  // version (plan section 5 item 5: clear versus fresh).
  {
    tn::Database fresh_empty;
    bool empty = fresh_empty.db_long.empty() &&
      fresh_empty.db_long_int.empty() && fresh_empty.db_name_index.empty() &&
      fresh_empty.db_name_index_ready==0 && fresh_empty.ncalcul_name_input==0 &&
      fresh_empty.post_calcul_names.empty();
    for ( long int idat=0; idat<MDAT && empty; idat++ ) {
      if ( fresh_empty.db_read[idat]!=0 ) empty = false;
      for ( long int version=0; version<MVERSION; version++ )
        if ( fresh_empty.max_index[idat][version]!=-1 ||
             !fresh_empty.int_data[idat][version].empty() ||
             !fresh_empty.dbl_data[idat][version].empty() ) empty = false;
    }
    check( empty, "a default-constructed Database is cleared for all records" );
    fresh_empty.initialize( dof_type, dof_label );
    check( fresh_empty.db_name_index_ready==1 &&
      db_number( "node" )==NODE,
      "initialize() rebuilds the name cache of a fresh Database" );
  }

  // Name/read/calculated-name administration belongs to the same run owner.
  long int got_length = 0;
  double got_xyz[3];
  db_get( NODE, 1, got_xyz, got_length );
  check( storage.db_read[NODE]==1, "a read marks the owning Database read flags" );
  const long int calcul_code = db_calcul_name_code( "va0_sig" );
  check( calcul_code==MDAT+1 &&
    db_calcul_name_code( "va0_sig" )==calcul_code &&
    !strcmp( db_name( calcul_code ), "va0_sig" ) &&
    db_name_known( calcul_code ),
    "calculated input names keep stable run-local numeric codes" );
  post_calcul_name_set( 2, "va0_sig", "va0_sig" );
  storage.clear();
  check( storage.db_long.empty() && storage.db_long_int.empty() &&
    storage.ncalcul_name_input==0 && storage.db_name_index_ready==0 &&
    storage.db_read[NODE]==0 && storage.max_index[NODE][VERSION_NORMAL]==-1 &&
    !strcmp( post_calcul_name( 2 ), "" ) && !db_name_known( calcul_code ),
    "Database::clear releases storage and all run-mutable administration" );

  // A clear/re-initialized owner and a fresh owner accept the same dense and
  // long records. This is a component lifecycle check, not a full run reset.
  tn::Database fresh;
  fresh.initialize( dof_type, dof_label );
  storage.initialize( dof_type, dof_label );
  db_put( NODE, 1, xyz, ini.ndim );
  db_put( BOUNDA_TIME, 2, times.data(), nlong );
  const std::vector<double> reset_node = db_get_vec<double>( NODE, 1 );
  const std::vector<double> reset_long = db_get_vec<double>( BOUNDA_TIME, 2 );
  storage = fresh;
  db_put( NODE, 1, xyz, ini.ndim );
  db_put( BOUNDA_TIME, 2, times.data(), nlong );
  check( db_get_vec<double>( NODE, 1 )==reset_node &&
    db_get_vec<double>( BOUNDA_TIME, 2 )==reset_long &&
    db_number( "node" )==NODE && db_number( "element" )==ELEMENT,
    "clear/re-initialize matches a fresh Database for values and name lookup" );

  std::cout << "db_api_test: " << n_pass << " passed, " << n_fail
            << " failed" << std::endl;
  return n_fail==0 ? 0 : 1;
}
