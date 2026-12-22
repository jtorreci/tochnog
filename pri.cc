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
#include "run_context.h"

void pri( const char *s )
{
  auto &ini = tn::current_run().init;
  // suppress error/warning messages if requested (check_error / check_warning)
  if ( ini.check_error==-NO && strstr( s, "Error" ) ) return;
  if ( ini.check_warning==-NO && strstr( s, "Warning" ) ) return;
  tn::out() << s;
  tn::out() << "\n";
  tn::out() << flush;
}

void pri( const char *s, const char *st )
{
  tn::out() << s << ": " << st;
  tn::out() << "\n";
  tn::out() << flush;
}

// One value: a negative integer is a database name (-NODE, -HEX8, ...),
// any other value prints as it is (C209 T9: shared by every overload below).
template <class T> static void pri_value( T v )
{
  if ( v<0 )
    tn::out() << db_name(v);
  else
    tn::out() << v;
}

static void pri_value( double d )
{
  tn::out() << d;
}

template <class T> static void pri_scalar( const char *s, T v )
{
  tn::out() << s;
  tn::out() << ": ";
  pri_value( v );
  tn::out() << "\n";
  tn::out() << flush;
}

// n rows of m values, each value followed by a space, each row by a
// newline; a vector is one row.
template <class T> static void pri_matrix( const char *s, const T *v,
  long int n, long int m )
{
  tn::out() << s;
  tn::out() << ":\n";
  for ( long int i=0; i<n; i++ ) {
    for ( long int j=0; j<m; j++ ) {
      pri_value( v[i*m+j] );
      tn::out() << " ";
    }
    tn::out() << "\n";
  }
  tn::out() << flush;
}

void pri( const char *s, int i ) { pri_scalar( s, i ); }  // short integer
void pri( const char *s, long int i ) { pri_scalar( s, i ); }  // integer
void pri( const char *s, double d ) { pri_scalar( s, d ); }

void pri( const char *s, int *i, int n ) { pri_matrix( s, i, 1, n ); }
void pri( const char *s, long int *i, long int n ) { pri_matrix( s, i, 1, n ); }
void pri( const char *s, double *d, long int n ) { pri_matrix( s, d, 1, n ); }

void pri( const char *s, long int *iar, long int n, long int m )
{
  pri_matrix( s, iar, n, m );
}

void pri( const char *s, double *d, long int n, long int m )
{
  pri_matrix( s, d, n, m );
}
