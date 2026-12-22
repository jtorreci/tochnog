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

#include "tochnog.h"
#include "db_storage.h"
#include "run_context.h"

  // this routine is only meant to initialize static variables

// post_calcul item names (C209 T3): grown on demand, never shrunk, so a
// name of a former calculate() call stays readable as before

const char *post_calcul_name( long int icalcul )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  if ( icalcul<0 || icalcul>=(long int) post_calcul_names.size() ) return "";
  return post_calcul_names[icalcul].c_str();
}

const char *post_calcul_name_without_extension( long int icalcul )
{
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  if ( icalcul<0 ||
       icalcul>=(long int) post_calcul_names_without_extension.size() )
    return "";
  return post_calcul_names_without_extension[icalcul].c_str();
}

void post_calcul_name_set( long int icalcul, const char *name,
  const char *name_without_extension )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  if ( icalcul>=(long int) post_calcul_names.size() ) {
    post_calcul_names.resize( icalcul+1 );
    post_calcul_names_without_extension.resize( icalcul+1 );
  }
  post_calcul_names[icalcul] = name;
  post_calcul_names_without_extension[icalcul] = name_without_extension;
}

void post_calcul_names_clear( void )
{
  auto &post_calcul_names = tn::current_database().post_calcul_names;
  auto &post_calcul_names_without_extension = tn::current_database().post_calcul_names_without_extension;
  post_calcul_names.clear();
  post_calcul_names_without_extension.clear();
}
thread_local long int 
  swit_element_stack=-1, swit_node_stack=-1;
thread_local char 
  swit_routine_stack[MSTACK][MCHAR];
void initialize( void )

{
  auto &ini = tn::current_run().init;
  long int i=0;

  strcpy( ini.data_file, "" );
  strcpy( ini.data_file_base, "" );
  post_calcul_names_clear();
  for ( i=0; i<DATA_ITEM_SIZE; i++ )
    strcpy( ini.initialization_names[i], "" );
  for ( i=0; i<MSTACK; i++ ) {
    strcpy( swit_routine_stack[i], "" );
  }

}
