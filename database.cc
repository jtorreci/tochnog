/*
    Copyright (C) 1998  Dennis Roddeman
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

/* Modified on April 1st 2011 by Fernando Lorenzo to get the Von Mises Stresses 
 in the .res file
*/

#include "tochnog.h" 
#include "db_records.h"
#include "db_storage.h"
#include "run_context.h"
#include "tn_error.h"
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

// Immutable record metadata is initialized by db_records.cc and remains
// shared. Run-owned values and mutable administration live in tn::Database.
long int no_index[MDAT];       // 0: index in datafile, 1: no index in data file
long int type[MDAT];           // INTEGER or DOUBLE_PRECISION
char     name[MDAT][MCHAR];    // "element", "node", ...
long int external[MDAT];       // 0: internal in TOCHNOG only, 1: also for datafile
long int data_length[MDAT];    // length (maximum for actual length)
long int fixed_length[MDAT];   // 0: all records same length; 1: records diff. length
long int data_class[MDAT];     // ELEMENT or NODE or so
long int data_required[MDAT];  // data required for this data (for the same index)
long int print_only[MDAT];     // 0: for reading and printing; 1: for printing only
long int version_all[MDAT];    // 1: with versions, 0: without versions

// C129: an item with variable_length set (bounda_time, element_intpnt_h,
// element_distribute(_values)) may hold records longer than its
// data_length. The dense slot keeps the first data_length values, so
// db_active_index() and the dense layout of every item are unchanged; the
// whole record lives in db_long (double items) or db_long_int (integer
// items, C216), keyed by (item*MVERSION+version, index). db_dbl() /
// db_int() and db_len() return the whole record; db() GET refuses it (its
// callers have fixed buffers).
long int variable_length[MDAT];

typedef tn::Database::LongKey db_long_key;

template <class T> static std::vector<T> *db_long_find_in(
  std::map< db_long_key, std::vector<T> > &store, long int data_number,
  long int index, long int version )
{
  if ( !variable_length[data_number] || store.empty() ) return NULL;
  typename std::map< db_long_key, std::vector<T> >::iterator it =
    store.find( std::make_pair( data_number*MVERSION+version, index ) );
  return ( it==store.end() ) ? NULL : &it->second;
}

static std::vector<double> *db_long_find( long int data_number,
  long int index, long int version )
{
  auto &database = tn::current_database();
  auto &db_long = database.db_long;
  return db_long_find_in( db_long, data_number, index, version );
}

static std::vector<long int> *db_long_int_find( long int data_number,
  long int index, long int version )
{
  auto &database = tn::current_database();
  auto &db_long_int = database.db_long_int;
  return db_long_find_in( db_long_int, data_number, index, version );
}

static void db_long_erase( long int data_number, long int index,
  long int version )
{
  auto &database = tn::current_database();
  auto &db_long = database.db_long;
  auto &db_long_int = database.db_long_int;
  if ( !variable_length[data_number] ) return;
  db_long.erase( std::make_pair( data_number*MVERSION+version, index ) );
  db_long_int.erase( std::make_pair( data_number*MVERSION+version, index ) );
}

template <class T> static void db_long_erase_item_in(
  std::map< db_long_key, std::vector<T> > &store, long int key )
{
  store.erase( store.lower_bound( std::make_pair( key, LONG_MIN ) ),
    store.lower_bound( std::make_pair( key+1, LONG_MIN ) ) );
}

static void db_long_erase_item( long int data_number, long int version )
{
  auto &database = tn::current_database();
  auto &db_long = database.db_long;
  auto &db_long_int = database.db_long_int;
  if ( !variable_length[data_number] ) return;
  long int key = data_number*MVERSION+version;
  db_long_erase_item_in( db_long, key );
  db_long_erase_item_in( db_long_int, key );
}

// Copy the long records of item data_from (version_from) to item data_to
// (version_to), replacing those of the target (C216: db_copy and
// db_version_copy_data copied the dense slots only, so a long record of a
// version_all item was lost on a version copy).
template <class T> static void db_long_copy_item_in(
  std::map< db_long_key, std::vector<T> > &store, long int key_from,
  long int key_to )
{
  db_long_erase_item_in( store, key_to );
  std::vector< std::pair<db_long_key, std::vector<T> > > copies;
  typename std::map< db_long_key, std::vector<T> >::iterator it =
    store.lower_bound( std::make_pair( key_from, LONG_MIN ) );
  for ( ; it!=store.end() && it->first.first==key_from; ++it )
    copies.push_back( std::make_pair(
      std::make_pair( key_to, it->first.second ), it->second ) );
  for ( size_t i=0; i<copies.size(); i++ )
    store[ copies[i].first ] = copies[i].second;
}

static void db_long_copy_item( long int data_from, long int version_from,
  long int data_to, long int version_to )
{
  auto &database = tn::current_database();
  auto &db_long = database.db_long;
  auto &db_long_int = database.db_long_int;
  if ( !variable_length[data_from] && !variable_length[data_to] ) return;
  long int key_from = data_from*MVERSION+version_from,
    key_to = data_to*MVERSION+version_to;
  if ( key_from==key_to ) return;
  if ( !variable_length[data_from] || !variable_length[data_to] ) {
    pri( "Program error: a copy between a variable_length item and a fixed "
      "item, ", db_name(data_from) );
    db_error( data_to, -1 );
  }
  db_long_copy_item_in( db_long, key_from, key_to );
  db_long_copy_item_in( db_long_int, key_from, key_to );
}

namespace tn {

Database::Database()
{
  clear();
}

void Database::clear()
{
  for ( long int idat=0; idat<MDAT; idat++ ) {
    db_read[idat] = 0;
    for ( long int version=0; version<MVERSION; version++ ) {
      std::vector<double>().swap( dbl_data[idat][version] );
      std::vector<long int>().swap( int_data[idat][version] );
      max_index[idat][version] = -1;
    }
  }
  db_long.clear();
  db_long_int.clear();
  db_name_index.clear();
  db_name_index_ready = 0;
  for ( long int i=0; i<kCalculNameInput; i++ )
    calcul_name_input[i][0] = '\0';
  ncalcul_name_input = 0;
  post_calcul_names.clear();
  post_calcul_names_without_extension.clear();
}

void Database::initialize( long int dof_type[], long int dof_label[] )
{
  clear();

    // fill data base administration with defaults 
  for ( long int idat=0; idat<MDAT; idat++ ) {
    name[idat][0] = ' ';
    name[idat][1] = '\0';
  }
  array_set( version_all, 0, MDAT );
  array_set( data_class, -1, MDAT );
  array_set( data_required, -1, MDAT );
  array_set( data_length, 0, MDAT );
  array_set( external, 1, MDAT );
  array_set( fixed_length, 1, MDAT );
  array_set( no_index, 0, MDAT );
  array_set( type, 0, MDAT );
  array_set( print_only, 0, MDAT );
  array_set( variable_length, 0, MDAT );

  db_records_initialize( dof_type, dof_label );

    // emplace keeps the first data number of a repeated name, the one
    // the linear search returns
  db_name_index.reserve( MDAT );
  for ( long int idat=0; idat<MDAT; idat++ )
    db_name_index.emplace( name[idat], idat );
  db_name_index_ready = 1;
}

Database &current_database()
{
  return current_run().database;
}

}  // namespace tn

void db_initialize( long int dof_type[], long int dof_label[] )

{
  tn::current_database().initialize( dof_type, dof_label );
}

long int db( long int idat, long int index, long int *ival,
  double *dval, long int &length, long int version, long int task )

{
  auto &ini = tn::current_run().init;
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  auto &db_read = database.db_read;
  auto &db_long = database.db_long;
  auto &db_long_int = database.db_long_int;
  long int i=0, l=0, data_ptr=0, data_number=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  if      ( task==GET ) {
    if ( !db_active_index(data_number,index,version) ) db_error( idat, index );
    db_read[data_number] = 1;
    length = db_len( data_number, index, version );
  }
  else if ( task==GET_IF_EXISTS ) {
    if ( !db_active_index(data_number,index,version) ) {
      length = 0;
      return 0;
    }
    db_read[data_number] = 1;
    length = db_len( data_number, index, version );
  }
  else if ( task==GET_AND_CHECK ) {
    if ( !db_active_index(data_number,index,version) ) db_error( idat, index );
    l = db_len( data_number, index, version );
    if ( l!=length ) db_error( idat, index );
  }
  else if ( task==PUT ) {
    if ( index<0 )
      db_error( idat, index );
    if ( index>0 && db_no_index(idat) )
      db_error( idat, index );
    if ( length<1 )
      db_error( idat, index );
      // C138: post_calcul records of a database file read as input
    if ( length>db_data_length(data_number) && length<=MCALCUL &&
         !ini.parallel_active &&
         ( data_number==NODE_DOF_CALCUL ||
           data_number==POST_POINT_DOF_CALCUL ||
           data_number==POST_LINE_DOF_CALCUL ||
           data_number==POST_QUADRILATERAL_DOF_CALCUL ) )
      db_data_length_increase( data_number, length );
    if ( length>db_data_length(data_number) &&
         !variable_length[data_number] && data_number==POST_CALCUL ) {
      // C138: an input limit, as the Professional 02-08-2026 (300 pairs)
      pri( "Error: too many unknown / operator pairs in post_calcul; the "
        "maximum (MCALCUL_PAIRS in tochnog.h) is ", MCALCUL_PAIRS );
      db_error( idat, index );
    }
    if ( length>db_data_length(data_number) &&
         !variable_length[data_number] ) {
      pri( "Length too small of ", db_name(data_number) );
      pri( "The length is ", db_data_length(data_number) );
      pri( "It should become at least", length );
      pri( "Increase it and recompile." );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( db_fixed_length( idat ) && length!=db_data_length(data_number) )
      db_error( idat, index );
    db_allocate( data_number, index, version, MAXIMAL );
  }
  data_ptr = db_data_length(data_number) * index;

  // C129: a record longer than data_length (variable_length items only)
  // keeps its first data_length values in the dense slot and the whole
  // record in db_long; db() GET cannot return it (fixed caller buffers)
  long int ncopy = length;
  if ( length>db_data_length(data_number) ) {
    if ( task!=PUT ) {
      pri( "Error: this function reads at most DATA_ITEM_SIZE values of ",
        db_name(data_number) );
      pri( "The record has ", length );
      db_error( idat, index );
    }
      // C216: integer items (element_distribute) have a store of their own
    if ( type[data_number]==INTEGER )
      db_long_int[ std::make_pair( data_number*MVERSION+version, index ) ] =
        std::vector<long int>( ival, ival+length );
    else
      db_long[ std::make_pair( data_number*MVERSION+version, index ) ] =
        std::vector<double>( dval, dval+length );
    ncopy = db_data_length(data_number);
  }
  else if ( task==PUT )
    db_long_erase( data_number, index, version );

  if ( db_type(data_number)==INTEGER ) {
    for ( i=0; i<ncopy; i++ ) {
      if ( task==PUT )
        int_data[data_number][version][data_ptr+i] = ival[i];
      else
        ival[i] = int_data[data_number][version][data_ptr+i];
    }
  }
  else {
    for ( i=0; i<ncopy; i++ ) {
      if ( task==PUT )
        dbl_data[data_number][version][data_ptr+i] = dval[i];
      else
        dval[i] = dbl_data[data_number][version][data_ptr+i];
    }
  }

  if ( task==PUT ) {
      // terminator, and clear the stale tail of a longer previous record:
      // db_len() bisects for the terminator and assumes only terminators
      // follow it (a 1-point rule written over a copied 5-point one gave
      // the old length with a DBL_MAX inside, 2026-12-01)
    for ( i=ncopy; i<db_data_length(data_number); i++ ) {
      if ( db_type(data_number)==INTEGER ) {
        if ( i>ncopy && int_data[data_number][version][data_ptr+i]==LONG_MIN )
          break;
        int_data[data_number][version][data_ptr+i] = LONG_MIN;
      }
      else {
        if ( i>ncopy && dbl_data[data_number][version][data_ptr+i]==DBL_MAX )
          break;
        dbl_data[data_number][version][data_ptr+i] = DBL_MAX;
      }
    }
  }

  return 1;

}


// C209 (2026-12-21): typed access over db(), see tochnog.h.
// The value type of a typed call against the record. As db() picks the
// buffer, a record is integer when its type is INTEGER and double
// otherwise (an item never defined has no type and reads as double).
static void db_check_value_type( long int idat, long int index,
  long int wanted )
{
  long int is_integer = ( type[labs(idat)]==INTEGER );
  if ( is_integer!=( wanted==INTEGER ) ) {
    pri( "Program error: wrong value type in a database access of ",
      db_name(idat) );
    db_error( idat, index );
  }
}

static void db_check_version( long int idat, long int index,
  long int version )
{
  if ( version<0 || version>=MVERSION ||
       (!version_all[labs(idat)]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }
}

// A read checks the type only of a record that exists: for an absent
// record (or a wrong version) db() decides as before, returning 0 for
// GET_IF_EXISTS or stopping with its own message (C209 T4: a reference to
// an item that is never defined reads as absent, as with db()).
static void db_check_read_type( long int idat, long int index,
  long int version, long int wanted )
{
  long int data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) return;
  if ( db_active_index( data_number, index, version ) )
    db_check_value_type( idat, index, wanted );
}

long int db_get( long int idat, long int index, long int *val,
  long int &length, long int version )
{
  db_check_read_type( idat, index, version, INTEGER );
  return db( idat, index, val, NULL, length, version, GET );
}

long int db_get( long int idat, long int index, double *val,
  long int &length, long int version )
{
  db_check_read_type( idat, index, version, DOUBLE_PRECISION );
  return db( idat, index, NULL, val, length, version, GET );
}

long int db_get_if_exists( long int idat, long int index, long int *val,
  long int &length, long int version )
{
  db_check_read_type( idat, index, version, INTEGER );
  return db( idat, index, val, NULL, length, version, GET_IF_EXISTS );
}

long int db_get_if_exists( long int idat, long int index, double *val,
  long int &length, long int version )
{
  db_check_read_type( idat, index, version, DOUBLE_PRECISION );
  return db( idat, index, NULL, val, length, version, GET_IF_EXISTS );
}

long int db_get_check( long int idat, long int index, long int *val,
  long int length, long int version )
{
  db_check_read_type( idat, index, version, INTEGER );
  return db( idat, index, val, NULL, length, version, GET_AND_CHECK );
}

long int db_get_check( long int idat, long int index, double *val,
  long int length, long int version )
{
  db_check_read_type( idat, index, version, DOUBLE_PRECISION );
  return db( idat, index, NULL, val, length, version, GET_AND_CHECK );
}

void db_put( long int idat, long int index, const long int *val,
  long int length, long int version )
{
  db_check_value_type( idat, index, INTEGER );
  db( idat, index, const_cast<long int*>(val), NULL, length, version, PUT );
}

void db_put( long int idat, long int index, const double *val,
  long int length, long int version )
{
  db_check_value_type( idat, index, DOUBLE_PRECISION );
  db( idat, index, NULL, const_cast<double*>(val), length, version, PUT );
}

template <> std::vector<long int> db_get_vec<long int>( long int idat,
  long int index, long int version )
{
  db_check_version( idat, index, version );
  if ( db_active_index( idat, index, version ) )
    db_check_value_type( idat, index, INTEGER );
  const long int *ptr = db_int( idat, index, version );
  return std::vector<long int>( ptr, ptr+db_len( idat, index, version ) );
}

template <> std::vector<double> db_get_vec<double>( long int idat,
  long int index, long int version )
{
  db_check_version( idat, index, version );
  if ( db_active_index( idat, index, version ) )
    db_check_value_type( idat, index, DOUBLE_PRECISION );
  const double *ptr = db_dbl( idat, index, version );
  return std::vector<double>( ptr, ptr+db_len( idat, index, version ) );
}

template <> std::vector<long int> db_get_vec_if_exists<long int>(
  long int idat, long int index, long int version )
{
  db_check_version( idat, index, version );
  if ( !db_active_index( idat, index, version ) )
    return std::vector<long int>();
  return db_get_vec<long int>( idat, index, version );
}

template <> std::vector<double> db_get_vec_if_exists<double>( long int idat,
  long int index, long int version )
{
  db_check_version( idat, index, version );
  if ( !db_active_index( idat, index, version ) )
    return std::vector<double>();
  return db_get_vec<double>( idat, index, version );
}

long int db_active_index( long int idat, long int index, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  auto &max_index = database.max_index;
  long int result=1, max=-1, data_number=0, data_ptr=0;

  data_number = labs(idat);
  max = max_index[data_number][version];
  data_ptr = db_data_length(data_number) * index;

  if      ( index<0 || index>max )
    result = 0;
  else if ( type[data_number]==DOUBLE_PRECISION )
    result = (dbl_data[data_number][version][data_ptr]!=DBL_MAX);
  else {
    result = (int_data[data_number][version][data_ptr]!=LONG_MIN);
  }
  return result;

}

void db_allocate( long int idat, long int index, long int version, long int task )

{
  auto &ini = tn::current_run().init;
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  long int n=0, max_old=0, data_number=0,
    max=0, length=0, increase=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  db_max_index( data_number, max_old, version, GET );
  if ( index<=max_old ) return;

  if ( ini.parallel_active ) {
    pri( "Program error detected for data", -idat );
    pri( "Data is allocated in a parallel loop.");
    pri( "Please report this error with the input file.");
    exit_tn_on_error();
  }

  max = index;
  if ( task==MAXIMAL && !db_no_index(data_number) ) {
    increase = index/10; // a bit extra for future use, heuristic
    if ( increase<1 ) increase = 1;
    max += increase; 
  }
  db_max_index( data_number, max, version, PUT );

  length = db_data_length( data_number );
  n     = (1+max    ) * length;
  if ( db_type(data_number)==INTEGER ) {
    std::vector<long int> &values = int_data[data_number][version];
    if ( max_old>=0 )
      values.resize( n, LONG_MIN );
    else
      values.assign( n, LONG_MIN );
  }
  else if ( db_type(data_number)==DOUBLE_PRECISION ) {
    std::vector<double> &values = dbl_data[data_number][version];
    if ( max_old>=0 )
      values.resize( n, DBL_MAX );
    else
      values.assign( n, DBL_MAX );
  }
  else {
    db_error( data_number, version );
  }

}

void db_allocate_class( long int cl, long int index, long int version )

{
  long int idat=0, ic=0;

  ic = labs( cl );

  for ( idat=0; idat<MDAT; idat++ ) {
    if ( db_data_class(idat)==ic && db_version( idat, version ) )
      db_allocate( idat, index, version, -MINIMAL );
  }
}

long int db_partialname( long int idat, char *str )

{
  long int return_value=0;
  char *name;

  name = db_name( idat );
  if ( strstr(name,str)!=NULL ) return_value = 1;

  return return_value;
}

long int db_partialname_any( const char *str )

{
  long int idat=0, max=0, return_value=0;
  char *name;

  for ( idat=0; idat<MDAT; idat++ ) {
    name = db_name( idat );
    if ( strstr(name,str)!=NULL ) {
      db_highest_index( idat, max, VERSION_NORMAL );
      if ( max>=0 ) return_value = 1;
    }
  }

  return return_value;
}

long int db_partialname_any_index( const char *str, long int index )

{
  long int idat=0, return_value=0;
  char *name;

  for ( idat=0; idat<MDAT; idat++ ) {
    name = db_name( idat );
    if ( strstr(name,str)!=NULL ) {
      if ( db_active_index( idat, index, VERSION_NORMAL ) )
        return_value = 1;
    }
  }

  return return_value;
}

long int db_data_class( long int idat )

{
  long int data_number=0;

  data_number = labs(idat);
  return data_class[data_number];
}

long int db_data_required( long int idat )

{
  long int data_number=0;

  data_number = labs(idat);
  return data_required[data_number];
}

void db_close( )

{
  long int idat=0, version=0, data_number=0;

  for ( version=0; version<MVERSION; version++ ) {
    for ( idat=0; idat<MDAT; idat++ ) {
     data_number = labs(idat);
      if ( version==0 || version_all[data_number] ) db_delete( idat, version );
    }
  }
}

void db_copy( long int idat, long int jdat, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  long int n=0, max=0, data_numberi=0, data_numberj=0;

  data_numberi = labs(idat);
  data_numberj = labs(jdat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_numberi]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_numberj]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( jdat, -1 );
  }

  db_max_index( data_numberi, max, version, GET );
  if ( max>=0 ) {
    if ( db_data_length(data_numberi)!=db_data_length(data_numberj) )
      db_error( data_numberj, -1 );
    db_delete( data_numberj, version );
    db_allocate( data_numberj, max, version, MINIMAL );
    n = (1+max)*db_data_length(data_numberi);
    if ( db_type(data_numberi)==INTEGER )
      array_move( int_data[data_numberi][version].data(),
        int_data[data_numberj][version].data(), n );
    else
      array_move( dbl_data[data_numberi][version].data(),
        dbl_data[data_numberj][version].data(), n );
    db_long_copy_item( data_numberi, version, data_numberj, version );
  }

}

long int db_data_length( long int idat )

{

  long int data_number=0;

  data_number = labs(idat);

  return data_length[data_number];

}

void db_data_length_put( long int idat, long int length )

{

  long int data_number=0, version=0;

  data_number = labs(idat);

  for ( version=0; version<MVERSION; version++ ) {
    if ( db_version( idat, version ) ) db_delete( idat, version );
  }
  data_length[data_number] = length;

}

// Make the records of a data item longer and keep their values, in all the
// versions (db_data_length_put deletes them). Not in a parallel loop.
void db_data_length_increase( long int idat, long int length )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;

  long int data_number=0, version=0, index=0, max=0, n_old=0, n_new=0,
    old_length=0;

  data_number = labs(idat);
  old_length = data_length[data_number];
  if ( length<=old_length ) return;

  for ( version=0; version<MVERSION; version++ ) {
    if ( !db_version( data_number, version ) ) continue;
    db_max_index( data_number, max, version, GET );
    if ( max<0 ) continue;
    n_old = old_length; n_new = (1+max)*length;
    if ( type[data_number]==INTEGER ) {
      std::vector<long int> int_new( n_new, LONG_MIN );
      for ( index=0; index<=max; index++ )
        array_move( &int_data[data_number][version][index*n_old],
          &int_new[index*length], n_old );
      int_data[data_number][version].swap( int_new );
    }
    else {
      assert( type[data_number]==DOUBLE_PRECISION );
      std::vector<double> dbl_new( n_new, DBL_MAX );
      for ( index=0; index<=max; index++ )
        array_move( &dbl_data[data_number][version][index*n_old],
          &dbl_new[index*length], n_old );
      dbl_data[data_number][version].swap( dbl_new );
    }
  }
  data_length[data_number] = length;

}

double *db_dbl( long int idat, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &db_read = database.db_read;
  long int data_number=0, ldum=0;
  double *ptr=NULL;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }

  if ( db_max_index(data_number,ldum,version,GET)<0 ) db_error( idat, -1 );
  if ( db_type(data_number)!=DOUBLE_PRECISION ) db_error( idat, -1 );
  db_read[data_number] = 1;

  ptr = &dbl_data[data_number][version][0];

  return ptr;

}

double *db_dbl( long int idat, long int index, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &db_read = database.db_read;
  long int data_ptr=0, data_number=0;
  double *ptr=NULL;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  if ( !db_active_index(data_number,index,version) ) db_error( idat, index );
  if ( db_type(data_number)!=DOUBLE_PRECISION ) db_error( idat, index );
  db_read[data_number] = 1;

  std::vector<double> *long_record = db_long_find( data_number, index,
    version );
  if ( long_record!=NULL ) return &(*long_record)[0];

  data_ptr = data_length[data_number] * index;
  ptr = &dbl_data[data_number][version][data_ptr];

  return ptr;

}

void db_delete( long int idat, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  long int data_number=0, max=-1, ldum=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }

  if ( db_max_index(idat,ldum,version,GET)>=0 ) {
    db_long_erase_item( data_number, version );
    if      ( db_type(data_number)==INTEGER )
      std::vector<long int>().swap( int_data[data_number][version] );
    else
      std::vector<double>().swap( dbl_data[data_number][version] );
    db_max_index(idat,max,version,PUT);
  }

}

void db_delete_index( long int idat, long int index, long int version )

{
  long int length=0, data_number=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  if ( db_active_index(idat,index,version) ) {
    db_long_erase( data_number, index, version );
    length = db_data_length( idat );
    if      ( db_type(idat)==INTEGER )
      array_set( db_int(idat,index,version), LONG_MIN, length );
    else
      array_set( db_dbl(idat,index,version), DBL_MAX, length );
  }
}

void db_error( long int idat, long int index )

{
  pri( "Error detected for data item ", db_name(idat) );
  if ( index>=0 && !db_no_index(idat) )
    pri( "Error detected for record ", index );

  tn::fatal(TN_EXIT_STATUS);
}


long int db_external( long int idat )

{
  long int data_number = 0;

  data_number = labs(idat);

  return external[data_number];

}

long int db_fixed_length( long int idat )

{
  long int data_number=0;

  data_number = labs(idat);

  return fixed_length[data_number];

}

void db_highest_index( long int idat, long int &max, long int version )

{
  long int index=0, data_number=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }

  db_max_index( idat, max, version, GET );

  index = max;
  while ( index>=0 && !db_active_index(idat,index,version) ) index--;
  max = index;

}

long int *db_int( long int idat, long int version )

{
  auto &database = tn::current_database();
  auto &int_data = database.int_data;
  auto &db_read = database.db_read;
  long int data_number=0, ldum=0, *ptr=NULL;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }

  if ( db_max_index(data_number,ldum,version,GET)<0 ) db_error( idat, -1 );
  if ( db_type(data_number)!=INTEGER ) db_error( idat, -1 );
  db_read[data_number] = 1;

  ptr = &int_data[data_number][version][0];

  return ptr;

}

long int *db_int( long int idat, long int index, long int version )

{
  auto &database = tn::current_database();
  auto &int_data = database.int_data;
  auto &db_read = database.db_read;
  long int data_ptr=0, data_number=0, *ptr=NULL;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  if ( !db_active_index(data_number,index,version) ) db_error( idat, index );
  if ( db_type(data_number)!=INTEGER ) db_error( idat, index );
  db_read[data_number] = 1;

  std::vector<long int> *long_record = db_long_int_find( data_number, index,
    version );
  if ( long_record!=NULL ) return &(*long_record)[0];

  data_ptr = data_length[data_number] * index;
  ptr = &int_data[data_number][version][data_ptr];

  return ptr;

}

long int db_len( long int idat, long int index, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  auto &int_data = database.int_data;
  long int i=0, l=0, data_ptr=0, data_number=0, length=0, left=0, right=0;

  data_number = labs( idat );
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, index );
  }

  l = data_length[data_number];
  std::vector<double> *long_record = NULL;
  std::vector<long int> *long_int_record = NULL;
  if ( type[data_number]==INTEGER )
    long_int_record = db_long_int_find( data_number, index, version );
  else
    long_record = db_long_find( data_number, index, version );
  if ( long_record!=NULL )
    length = (long int) long_record->size();
  else if ( long_int_record!=NULL )
    length = (long int) long_int_record->size();
  else if ( fixed_length[data_number] )
    length = l;
  else if ( db_active_index( idat, index, version ) ) {
    data_ptr = l * index;
    length = -1;
    left = 0;
    right = l;
    do {
      i = ( left + right ) / 2;
      if      ( left==right-1 )
        length = right;
      else if ( type[data_number]==INTEGER ) {
        if ( int_data[data_number][version][data_ptr+i]==LONG_MIN ) 
          right = i;
        else
          left = i;
      }
      else {
        if ( dbl_data[data_number][version][data_ptr+i]==DBL_MAX  ) 
          right = i;
        else
          left = i;
      }
    }
    while ( length<0 );
  }
  else {
    db_error( idat, index );
  }

  return length;
}


long int db_max_index( long int idat, long int &max, long int version, long int task )

{
  auto &database = tn::current_database();
  auto &max_index = database.max_index;
  long int data_number=0;

  data_number = labs(idat);
  if ( version<0 || version>=MVERSION ||
       (!version_all[data_number]&&version!=VERSION_NORMAL) ) {
    pri( "Version failure for version ", version );
    db_error( idat, -1 );
  }

  assert( data_number>=0 || data_number<MDAT );

  if ( task==GET ) 
    max = max_index[data_number][version];
  else {
    assert( task==PUT );
    max_index[data_number][version] = max;
  }

  return max;
}

// post_calcul item names given as input words (C139): the Professional
// 02-08-2026 registers every <operator>_<unknown> item name of its
// post_calcul_label as a keyword (-va0_sig, -ve0x_sig, ...) and accepts
// them in target_item / control_print_node. The GNU builds these names at
// run time (calcul.cc), so the input stores such a word in this table and
// gives it a code above every data item and dof name; db_name() returns
// the word, and the consumers match it against post_calcul_names.
long int db_calcul_name_code( const char *word )

{
  auto &database = tn::current_database();
  auto &calcul_name_input = database.calcul_name_input;
  auto &ncalcul_name_input = database.ncalcul_name_input;
  static const char *prefix[] = { "abs_", "a_", "n_", "p_", "s_", "sd_",
    "va0_", "va1_", "va2_", "ve0x_", "ve0y_", "ve0z_", "ve1x_", "ve1y_",
    "ve1z_", "ve2x_", "ve2y_", "ve2z_", "mises-", "pm", NULL };
  long int i=0, ok=0;

  for ( i=0; prefix[i] && !ok; i++ )
    if ( !strncmp( word, prefix[i], strlen(prefix[i]) ) &&
         strlen(word)>strlen(prefix[i]) ) ok = 1;
  if ( !ok || strlen(word)>=MCHAR ) return -1;
  for ( i=0; i<ncalcul_name_input; i++ )
    if ( !strcmp( calcul_name_input[i], word ) )
      return tn::Database::kCalculNameCodeBase+i;
  if ( ncalcul_name_input>=tn::Database::kCalculNameInput ) return -1;
  strcpy( calcul_name_input[ncalcul_name_input], word );
  ncalcul_name_input++;
  return tn::Database::kCalculNameCodeBase+ncalcul_name_input-1;
}

char *db_name( long int idat )

{
  auto &database = tn::current_database();
  auto &calcul_name_input = database.calcul_name_input;
  auto &ncalcul_name_input = database.ncalcul_name_input;
  long int data_number=0;

  data_number = labs(idat);
  if ( data_number>=tn::Database::kCalculNameCodeBase &&
       data_number<tn::Database::kCalculNameCodeBase+ncalcul_name_input )
    return calcul_name_input[data_number-tn::Database::kCalculNameCodeBase];
    // C218: a code outside the name table has no name (it was read past
    // name[MDAT], e.g. a negative node number of node_node)
  if ( data_number>=MDAT ) {
    static char no_name[] = "";
    return no_name;
  }
  return name[data_number];
}

// db_name_known - 1 if idat (sign ignored) is a code with a name: a data
// item or dof name, or an input calcul name. Integer values that are not
// codes (node numbers, counts) must be printed as numbers (C218).
long int db_name_known( long int idat )

{
  auto &database = tn::current_database();
  auto &ncalcul_name_input = database.ncalcul_name_input;
  long int data_number = labs(idat);

  if ( data_number>=tn::Database::kCalculNameCodeBase &&
       data_number<tn::Database::kCalculNameCodeBase+ncalcul_name_input ) return 1;
  return data_number<MDAT && name[data_number][0]!='\0';
}

long int db_no_index( long int idat )
{
  long int data_number=0;

  data_number = labs(idat);
  return no_index[data_number];
}

long int db_number( const char str[] )

{
  auto &database = tn::current_database();
  auto &db_name_index = database.db_name_index;
  auto &db_name_index_ready = database.db_name_index_ready;
  long int data_number=0, found=-1;

  // "mesh" is the Professional short alias of options_mesh (the GNU
  // MESH record is a dead placeholder with no type/class; routing it
  // through the exact-name loop would return MESH with no_index=0 and
  // the parser would read "-fixed_in_space" as an illegal index).
  if ( !strcmp( str, "mesh" ) )
    return OPTIONS_MESH;
  // "nonlocal" (manual Professional 6.897) is the short name of
  // options_nonlocal: the radius of the nonlocal averaging (the GNU
  // machinery reads OPTIONS_NONLOCAL in nonloc.cc).
  if ( !strcmp( str, "nonlocal" ) )
    return OPTIONS_NONLOCAL;
  // the Professional writes the visco exponential table with the
  // singular "value"; the GNU canonical name is ..._values.
  if ( !strcmp( str, "group_materi_plasti_visco_exponential_value" ) )
    return GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES;
  // control_mesh_refine_locally_dof (manual Professional 6.222) is the
  // Professional name of the legacy control_mesh_refine_locally_unknown.
  if ( !strcmp( str, "control_mesh_refine_locally_dof" ) )
    return CONTROL_MESH_REFINE_LOCALLY_UNKNOWN;
  // control_mesh_merge_not: legacy GNU spelling of the Professional
  // control_mesh_merge_geometry_not (manual 6.215)
  if ( !strcmp( str, "control_mesh_merge_not" ) )
    return CONTROL_MESH_MERGE_NOT;
  // control_mesh_cut_force (manual Professional 6.164): the manual
  // name of the record the corpus/Professional write as
  // control_mesh_cut_node_force (6.163 companion; the .dbs of the
  // Professional 25-10-2023 stores control_mesh_cut_node_force).
  if ( !strcmp( str, "control_mesh_cut_force" ) )
    return CONTROL_MESH_CUT_NODE_FORCE;
  // control_mesh_merge_eps_coord (manual 6.212): Professional spelling
  // of the legacy control_mesh_merge_epscoord
  if ( !strcmp( str, "control_mesh_merge_eps_coord" ) )
    return CONTROL_MESH_MERGE_EPSCOORD;

  if ( db_name_index_ready ) {
    std::unordered_map<std::string,long int>::const_iterator it =
      db_name_index.find( str );
    if ( it!=db_name_index.end() ) found = it->second;
  }
  else {
    for ( data_number=0; data_number<MDAT && found<0; data_number++ ) {
      if ( !strcmp(str,db_name(data_number)) ) found = data_number;
    }
  }
  if ( found>=0 ) return found;

  // Professional manual names of GNU keywords with another prefix:
  // force_edge_* -> force_element_edge_*, force_volume_* ->
  // force_element_volume_*. Resolve here so that BOTH the keyword
  // detection and the end-of-variable-values detection (input.cc
  // checks db_number(str)>=0 to stop reading data values) see the
  // translated item. Equivalence table in SEGUIMIENTO-CONVERGENCIA.md.
  {
    static char translated[MCHAR];
    if ( !strncmp( str, "force_edge", 10 ) ) {
      strcpy( translated, "force_element_" );
      strncat( translated, &str[6], MCHAR-20 );
      return db_number( translated );
    }
    else if ( !strncmp( str, "force_volume", 12 ) ) {
      strcpy( translated, "force_element_volume" );
      strncat( translated, &str[12], MCHAR-40 );
      return db_number( translated );
    }
    else if ( !strcmp( str, "control_solver" ) )
      return CONTROL_OPTIONS_SOLVER;
    else if ( !strcmp( str, "group_truss_elasti_young" ) )
      return GROUP_TRUSS_YOUNG;
    else if ( !strcmp( str, "control_mesh_delete_geometry_move_node" ) )
      // Professional spelling (manual 6.19x) of the GNU canonical
      // control_mesh_delete_geometry_movenodes record
      return CONTROL_MESH_DELETE_GEOMETRY_MOVENODES;
    else if ( !strcmp( str, "control_mesh_delete_geometry_element_group" ) )
      // Professional name (manual 6.169); GNU canonical elementgroup
      return CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP;
    else if ( !strcmp( str, "geometry_triangle_eps_iso" ) )
      // Professional name (manual 6.551); GNU canonical epsiso
      return GEOMETRY_TRIANGLE_EPSISO;
    else if ( !strcmp( str, "mesh_interface_triangle_coordinates" ) )
      // manual name (6.854); GNU canonical is the singular spelling the
      // Professional .dbs and the corpus use
      return MESH_INTERFACE_TRIANGLE_COORDINATE;
    else if ( !strcmp( str, "repeat_save_calculate_result" ) )
      // Professional name of the GNU canonical repeat_calculate_result
      // record (the average/variance analysis of control_repeat_save)
      return REPEAT_CALCULATE_RESULT;
    else if ( !strcmp( str, "group_materi_hyper_reduced_polynomial" ) )
      // Professional name (manual 6.678); GNU canonical reducedpolynomial
      return GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL;
    else if ( !strcmp( str, "group_materi_hyper_volumetric_simo_taylor" ) )
      // Professional name (manual 6.683); GNU canonical simotaylor
      return GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR;
    else if ( !strcmp( str, "group_materi_umat" ) )
      // Professional name (manual 6.757) of the GNU group_user_umat
      return GROUP_USER_UMAT;
    else if ( !strcmp( str, "group_materi_umat_parameters" ) )
      // Professional name (manual 6.758): the umat props, which GNU
      // takes from group_user_data (stress_umat)
      return GROUP_USER_DATA;
    else if ( !strcmp( str, "group_materi_plasti_hypo_wolffersdorff" ) )
      // Professional spelling (double f); GNU canonical is wolfersdorff
      return GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF;
    else if ( !strcmp( str, "group_materi_plasti_hypo_strain_intergranular" ) )
      // Professional name of the GNU canonical intergranularstrain record
      return GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN;
    else if ( !strcmp( str, "group_materi_plasti_hypo_masin_clay_advanced_direction" ) )
      // Professional spelling; GNU canonical has the avanced typo
      return GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION;
    else if ( !strcmp( str, "truss_beam" ) )
      return TRUSSBEAM;
    else if ( !strcmp( str, "mesh" ) )
      // Professional manual 6.799? "mesh" is the short alias of
      // options_mesh: mesh -fixed_in_space -fixed_in_space sets the
      // mesh motion (manual Professional 6.10xx). The GNU parser had a
      // dead MESH record (no type/class); route it to OPTIONS_MESH.
      return OPTIONS_MESH;
    else if ( !strcmp( str, "groundflow_phreatic_level" ) )
      return GROUNDFLOW_PHREATICLEVEL;
    else if ( !strcmp( str, "groundflow_phreatic_bounda" ) )
      // 2026 manual name (6.570), F5 T5 U1b.
      return GROUNDFLOW_PHREATICLEVEL_BOUNDA;
    else if ( !strcmp( str, "groundflow_phreatic_level_n" ) )
      // 2026 manual name (6.572), F5 T5 U1.
      return GROUNDFLOW_PHREATICLEVEL_N;
    else if ( !strcmp( str, "group_porosity" ) )
      // Professional short name (6.637 area) of the GNU canonical
      // group_groundflow_porosity record
      return GROUP_GROUNDFLOW_POROSITY;
    else if ( !strcmp( str, "size_dev" ) )
      return SIZEDEV;
    else if ( !strcmp( str, "contact_spring" ) )
      return CONTACTSPRING;
    else if ( !strcmp( str, "contact_spring2" ) )
      return CONTACTSPRING;
    else if ( !strcmp( str, "control_mesh_generate_contact_spring" ) )
      return CONTROL_MESH_GENERATE_CONTACTSPRING;
    else if ( !strcmp( str, "control_mesh_generate_contact_spring_element" ) )
      return CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT;
    else if ( !strcmp( str, "control_mesh_generate_contact_spring_element_group" ) )
      return CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT_GROUP;
    else if ( !strcmp( str, "group_contact_spring_direction_automatic" ) )
      return GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC;
    else if ( !strcmp( str, "group_contact_spring_direction_automatic_planes" ) )
      // 2026 manual name (6.606), F5 T5 U6.
      return GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES;
    else if ( !strcmp( str, "element_contact_spring_force" ) )
      return ELEMENT_CONTACTSPRING_FORCE;
    else if ( !strcmp( str, "element_contact_spring_strain" ) )
      return ELEMENT_CONTACTSPRING_FORCE;
    else if ( !strcmp( str, "group_contact_spring_stiffness" ) )
      return db_number( "group_contactspring_stiffness" );
    else if ( !strcmp( str, "group_contact_spring_direction" ) )
      return db_number( "group_contactspring_direction" );
    else if ( !strcmp( str, "group_contact_spring_plasti_friction" ) )
      return db_number( "group_contactspring_friction" );
    else if ( !strcmp( str, "group_contact_spring_friction_automatic" ) )
      return db_number( "group_contactspring_friction_automatic" );
    else if ( !strcmp( str, "group_contact_spring_cohesion" ) )
      return db_number( "group_contactspring_cohesion" );
    else if ( !strcmp( str, "group_contact_spring_plasti_cohesion" ) )
      // 2026 manual name (6.603), F5 T5 U1.
      return db_number( "group_contactspring_cohesion" );
    else if ( !strcmp( str, "group_contact_spring_plasti_friction_automatic" ) )
      // 2026 manual name (6.605), F5 T5 U1.
      return db_number( "group_contactspring_friction_automatic" );
    else if ( !strcmp( str, "group_contact_spring_memory" ) )
      return db_number( "group_contactspring_memory" );
    else if ( !strcmp( str, "total_pressure" ) )
      return TOTAL;
    else if ( !strcmp( str, "static_pressure" ) )
      return STATIC;
    else if ( !strcmp( str, "dynamic_pressure" ) )
      return DYNAMIC;
    else if ( !strcmp( str, "topres" ) )
      return GROUNDFLOW_PRESSURE;
    else if ( !strcmp( str, "tpres" ) )
      // corpus spelling (undrained1/2 of the sfnet suite) of the same
      // total-pressure dof of bounda_dof (manual Professional 2.4.1)
      return GROUNDFLOW_PRESSURE;
    else if ( !strcmp( str, "inertia_apply" ) )
      return OPTIONS_INERTIA;
    else if ( !strcmp( str, "control_inertia_apply" ) )
      return CONTROL_OPTIONS_INERTIA;
    // convection_apply (manual Professional 6.395) is the input name of
    // options_convection; control_convection_apply (6.113) the indexed
    // per-timestep form; convection_stabilization (6.396) maps to
    // options_stabilization (-no/-yes/-maximal, default -yes).
    else if ( !strcmp( str, "convection_apply" ) )
      return OPTIONS_CONVECTION;
    else if ( !strcmp( str, "control_convection_apply" ) )
      return CONTROL_OPTIONS_CONVECTION;
    else if ( !strcmp( str, "convection_stabilization" ) )
      return OPTIONS_STABILIZATION;
    else if ( !strcmp( str, "materi_elasti_young_power_apply" ) )
      return CONTROL_MATERI_ELASTI_YOUNG_POWER_APPLY;
    else if ( !strcmp( str, "control_solver_bicg_error" ) )
      return CONTROL_OPTIONS_SOLVER_BICG_ERROR;
    else if ( !strcmp( str, "axisymmetric" ) )
      return GROUP_AXISYMMETRIC;
    else if ( !strcmp( str, "group_materi_plasti_druck_prag" ) )
      return GROUP_MATERI_PLASTI_DRUCKPRAG;
    else if ( !strcmp( str, "group_materi_plasti_cap2" ) )
      return GROUP_MATERI_PLASTI_CAP;
    else if ( !strcmp( str, "group_materi_failure_cruching" ) )
      return GROUP_MATERI_FAILURE_CRUCHING;
    else if ( !strcmp( str, "group_materi_failure_voidfraction" ) )
      return GROUP_MATERI_FAILURE_VOIDFRACTION;
    else if ( !strcmp( str, "group_materi_plasti_bounda" ) )
      return GROUP_MATERI_PLASTI_BOUNDARY;
    else if ( !strcmp( str, "group_materi_plasti_bounda_factor" ) )
      return GROUP_MATERI_PLASTI_BOUNDARY_FACTOR;
    else if ( !strncmp( str, "bounda_print_mesh_dof", 21 ) ) {
      strcpy( translated, "print_mesh_dof" );
      strncat( translated, &str[21], MCHAR-40 );
      return db_number( translated );
    }
    else if ( !strcmp( str, "control_print_dof_rhside" ) )
      return CONTROL_PRINT_UNKNOWNSRHSIDE;
    else if ( !strcmp( str, "print_gid_contact_spring2" ) )
      // Professional short alias (tutorial_3 of the corpus) of
      // control_print_gid_contact_spring2 (manual Professional 6.297)
      return CONTROL_PRINT_GID_CONTACT_SPRING2;
    else if ( !strcmp( str, "control_mesh_generate_truss_beam" ) )
      // Professional spelling (with underscores) of the GNU canonical
      // control_mesh_generate_trussbeam (tutorial_3 of the corpus)
      return CONTROL_MESH_GENERATE_TRUSSBEAM;
    else if ( !strcmp( str, "size_tot" ) )
      // Professional spelling (manual 6.266) of the GNU switch "sizetot".
      return SIZETOT;
    else if ( !strncmp( str, "control_print_mesh_dof", 22 ) ) {
      strcpy( translated, "print_mesh_dof" );
      strncat( translated, &str[22], MCHAR-40 );
      return db_number( translated );
    }
    else if ( !strcmp( str, "geometry_factor" ) )
      // Professional manual 6.527: spatial weighting factors of
      // boundary/force_edge loads along a geometry entity. Same record
      // as the GNU geometry_bounda_factor (read by geometry()): same
      // index as the geometry entity, 2 values = linear, 3 = quadratic.
      return GEOMETRY_BOUNDA_FACTOR;
    else if ( !strcmp( str, "control_print_dof_line_node_type" ) )
      // 2026 manual names (6.279, 6.319, 6.345) of the *_node_method
      // records: same values (-node, -node_start_refined,
      // -node_deformed_mesh for vtk)
      return CONTROL_PRINT_DOF_LINE_METHOD;
    else if ( !strcmp( str, "control_print_gmsh_node_type" ) )
      return CONTROL_PRINT_GMSH_NODE_METHOD;
    else if ( !strcmp( str, "control_print_vtk_node_type" ) )
      return CONTROL_PRINT_VTK_NODE_METHOD;
    else if ( !strcmp( str, "print_gmsh_node_method" ) )
      // older manual names of print_gmsh_node_type / print_vtk_node_type
      // (6.993, 6.1002), as the control_print_*_node_method records
      return PRINT_GMSH_NODE_TYPE;
    else if ( !strcmp( str, "print_vtk_node_method" ) )
      return PRINT_VTK_NODE_TYPE;
    else if ( !strcmp( str, "element_contact_spring_direction" ) )
      // 2026 manual name (6.418) of element_contactspring_direction
      return ELEMENT_CONTACTSPRING_DIRECTION;
    else if ( !strcmp( str, "element_interface_intpnt_strain_average" ) )
      // 2026 manual names (6.434, 6.436) of the interface averages
      return ELEMENT_INTERFACE_STRAIN_AVERAGE;
    else if ( !strcmp( str, "element_interface_intpnt_stress_average" ) )
      return ELEMENT_INTERFACE_STRESS_AVERAGE;
    else if ( !strcmp( str, "element_print_group_data_value" ) )
      // singular name written by the Professional 02-08-2026 (manual
      // 6.446: element_print_group_data_values)
      return ELEMENT_PRINT_GROUP_DATA_VALUES;
    else if ( !strcmp( str, "post_node_rhside_ratio_dof_type" ) )
      // 2026 manual name (6.951) of post_node_rhside_ratio_unknowntypes
      return POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES;
    else if ( !strcmp( str, "global_element_dof_apply" ) )
      // Professional name (manual 6.553) of the GNU options_element_dof:
      // -yes (default) / -no, and -only (element_dof_only, top.cc).
      return OPTIONS_ELEMENT_DOF;
    else if ( !strcmp( str, "control_reset_value_logarithmic_first" ) )
      // Professional 02-08-2026 name (manual 6.362) of the GNU
      // control_reset_value_logarithmic.
      return CONTROL_RESET_VALUE_LOGARITHMIC;
    else if ( !strcmp( str, "processors" ) )
      // Professional short name of options_processors: number of
      // solver threads (consumed in area.cc/elem.cc).
      return OPTIONS_PROCESSORS;
  }

  return found;

}

long int db_print_only( long int idat )

{
  long int data_number=0, return_value=0;

  data_number = labs(idat);

  return_value = print_only[data_number];
  return return_value;
}

void db_set_dbl( long int jdat, long int version )

{
  auto &database = tn::current_database();
  auto &dbl_data = database.dbl_data;
  long int k=0, max=0, length=0, index=0, data_ptr=0, data_numberi=0, 
    data_numberj=0, idat=0, ldum=0;

  assert( db_type(jdat)==DOUBLE_PRECISION );

  assert( version>=0 && version<MVERSION );
  idat = db_data_class( jdat );
  if ( db_max_index(idat,ldum,version,GET)<0 ) return;

  data_numberi = labs(idat);
  data_numberj = labs(jdat);
  if ( !version_all[data_numberi] ) assert( version==VERSION_NORMAL );

  db_max_index( data_numberi, max, version, GET ); 
  db_delete( data_numberj, version );
  db_allocate( data_numberj, max, version, MINIMAL );

  length = db_data_length(data_numberj);
  for ( index=0; index<=max; index++ ) {
    data_ptr = length * index;
    if ( db_active_index(data_numberi,index,version) ) {
      for ( k=0; k<length; k++ )
        dbl_data[data_numberj][version][data_ptr+k] = 0.;
    }
    else {
      for ( k=0; k<length; k++ ) {
        dbl_data[data_numberj][version][data_ptr+k] = DBL_MAX;
      }
    }
  }

}

void db_set_int( long int jdat, long int version )

{
  auto &database = tn::current_database();
  auto &int_data = database.int_data;
  long int k=0, max=0, length=0, index=0, data_ptr=0, data_numberi=0, 
    data_numberj=0, idat=0, ldum=0;

  assert( db_type(jdat)==INTEGER );

  assert( version>=0 && version<MVERSION );
  idat = db_data_class( jdat );
  if ( db_max_index(idat,ldum,version,GET)<0 ) return;

  data_numberi = labs(idat);
  data_numberj = labs(jdat);
  if ( !version_all[data_numberi] ) assert( version==VERSION_NORMAL );

  db_max_index( data_numberi, max, version, GET );
  db_delete( data_numberj, version );
  db_allocate( data_numberj, max, version, MINIMAL );

  length = db_data_length(data_numberj);
  for ( index=0; index<=max; index++ ) {
    data_ptr = length * index;
    if ( db_active_index(data_numberi,index,version) ) {
      for ( k=0; k<length; k++ )
        int_data[data_numberj][version][data_ptr+k] = 0;
    }
    else {
      for ( k=0; k<length; k++ )
        int_data[data_numberj][version][data_ptr+k] = LONG_MIN;
    }
  }

}

long int db_type( long int idat )

{
  long int data_number=0;

  data_number = labs(idat);

  return type[data_number];

}

long int db_version( long int idat, long int version )

{
  long int data_number=0, return_value=0;

  data_number = labs(idat);
  assert( version>=0 && version<MVERSION );

  if      ( version_all[data_number] )
    return_value = 1;
  else
    return_value = (version==VERSION_NORMAL);

  return return_value;
}

void db_version_copy( long int version_from, long int version_to )

{
  long int idat=0;

  for ( idat=0; idat<MDAT; idat++ ) {
    if ( version_all[idat] )
      db_version_copy_data( idat, version_from, version_to );
  }

}

void db_version_copy_data( long int idat, long int version_from, long int version_to )

{
  long int max_from=0, max_to=0, max=0, n=0, *int_ptr_from=NULL, *int_ptr_to=NULL;
  double *dbl_ptr_from=NULL, *dbl_ptr_to=NULL;

  assert( version_all[idat] );
  assert( version_from>=0 && version_from<MVERSION );
  assert( version_to>=0 && version_to<MVERSION );

  db_max_index( idat, max_from, version_from, GET );
  db_max_index( idat, max_to, version_to, GET );
  if ( max_from>max_to ) 
    max = max_from;
  else 
    max = max_to;

  if ( max_from>=0 ) {
    db_delete( idat, version_to );
    if ( db_type(idat)==INTEGER ) {
      int_ptr_from = db_int( idat, version_from );
      db_allocate( idat, max, version_to, MINIMAL );
      int_ptr_to = db_int( idat, version_to );
      n = (1+max_from)*db_data_length(idat);
      array_move( int_ptr_from, int_ptr_to, n );
    }
    else { 
      assert( db_type(idat)==DOUBLE_PRECISION );
      dbl_ptr_from = db_dbl( idat, version_from );
      db_allocate( idat, max, version_to, MINIMAL );
      dbl_ptr_to = db_dbl( idat, version_to );
      n = (1+max_from)*db_data_length(idat);
      array_move( dbl_ptr_from, dbl_ptr_to, n );
    }
    db_max_index( idat, max, version_to, PUT );
    db_long_copy_item( idat, version_from, idat, version_to );
  }

}

void db_version_delete( long int version )

{
  long int idat=0;

  assert( version>=0 && version<MVERSION );
  for ( idat=0; idat<MDAT; idat++ ) {
    if ( db_version(idat,version) ) db_delete( idat, version );
  }

}

void check_used_report( void )

{
  auto &database = tn::current_database();
  auto &max_index = database.max_index;
  auto &db_read = database.db_read;
  long int idat=0, nused=0;

  // report data items that were defined in the data file
  // but never read during the calculation
  for ( idat=0; idat<MDAT; idat++ ) {
    if ( external[idat] && max_index[idat][VERSION_NORMAL]>=0 &&
         !db_read[idat] ) {
      if ( nused==0 )
        tn::out() << "\nCheck_used: data items defined in data file but not used:\n";
      tn::out() << "  " << db_name(idat) << "\n";
      nused++;
    }
  }
  if ( nused==0 )
    tn::out() << "\nCheck_used: all data items from data file were used.\n";
  else
    tn::out() << "Check_used: " << nused << " data items not used.\n";
}


void check_data_integrity( void )

{
  // check_data -yes: verify that data items required by active items exist
  // (data_required refers to another data item that must be active).
  long int idat=0, ireq=0, max=0, index=0;
  long int nmissing=0;

  for ( idat=0; idat<MDAT; idat++ ) {
    if ( data_required[idat]>0 && external[idat] ) {
      ireq = data_required[idat];
      db_max_index( idat, max, VERSION_NORMAL, GET );
      for ( index=0; index<=max; index++ ) {
        if ( db_active_index( idat, index, VERSION_NORMAL ) &&
             !db_active_index( ireq, index, VERSION_NORMAL ) ) {
          tn::out() << "Warning: data item " << db_name(idat) << " (index "
               << index << ") requires " << db_name(ireq)
               << " which is not specified.\n";
          nmissing++;
        }
      }
    }
  }
  if ( nmissing>0 )
    tn::out() << "check_data: " << nmissing
         << " data item(s) have a missing required item.\n";
  else
    tn::out() << "check_data: no missing required data items.\n";
}
