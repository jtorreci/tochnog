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

void pri( const char *s )
{
  // suppress error/warning messages if requested (check_error / check_warning)
  if ( check_error==-NO && strstr( s, "Error" ) ) return;
  if ( check_warning==-NO && strstr( s, "Warning" ) ) return;
  cout << s;
  cout << "\n";
  cout << flush;
}

void pri( const char *s, const char *st )
{
  cout << s << ": " << st;
  cout << "\n";
  cout << flush;
}

// One value: a negative integer is a database name (-NODE, -HEX8, ...),
// any other value prints as it is (C209 T9: shared by every overload below).
template <class T> static void pri_value( T v )
{
  if ( v<0 )
    cout << db_name(v);
  else
    cout << v;
}

static void pri_value( double d )
{
  cout << d;
}

template <class T> static void pri_scalar( const char *s, T v )
{
  cout << s;
  cout << ": ";
  pri_value( v );
  cout << "\n";
  cout << flush;
}

// n rows of m values, each value followed by a space, each row by a
// newline; a vector is one row.
template <class T> static void pri_matrix( const char *s, const T *v,
  long int n, long int m )
{
  cout << s;
  cout << ":\n";
  for ( long int i=0; i<n; i++ ) {
    for ( long int j=0; j<m; j++ ) {
      pri_value( v[i*m+j] );
      cout << " ";
    }
    cout << "\n";
  }
  cout << flush;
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
