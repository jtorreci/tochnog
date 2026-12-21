/*
    Copyright (C) 2000  Dennis Roddeman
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

void print_element( long int data_item_name )

{
  long int element=0, max_element=0, ival=0, nval=0, inol=0, nnol=2,
    icontrol=0, test=0, idim=0, inod=0, ok=0, length_print_filter_index=0, 
    length=0, ldum=0, nodes[MNOL], el[1+MNOL], method=-MIDDLE;
  double *coord=NULL;
  std::vector<double> dval;
  char filename[MCHAR], str[MCHAR];

  set_swit(-1,-1,"print_element");

  db_get( ICONTROL, 0, &icontrol, ldum );
// C54 (F4 T6f LOW queue Q4): the run-time record name is read into a
  // DOUBLE buffer with a 1-value integer dummy; an INTEGER record would
  // overflow the dummy, so it is an input error.
  if ( db_type(data_item_name)!=DOUBLE_PRECISION ) {
    pri( "Error: a DOUBLE PRECISION data item is required here, not the INTEGER item", db_name(data_item_name) );
    db_error( CONTROL_PRINT_ELEMENT, icontrol );
  }
  std::vector<long int> print_filter_index =
    db_get_vec_if_exists<long int>( CONTROL_PRINT_FILTER, icontrol );
  if ( print_filter_index.empty() ) print_filter_index.push_back( -ALL );
  length_print_filter_index = print_filter_index.size();

  // control_print_element_method (manual Professional 6.286): -middle
  // (default) prints the average value of the element data with the
  // coordinate of the middle of the element, one line per element;
  // -node prints the nodal values with the nodal coordinates per element.
  db_get_if_exists( CONTROL_PRINT_ELEMENT_METHOD, icontrol, &method, ldum );
  if ( method!=-MIDDLE && method!=-NODE )
    db_error( CONTROL_PRINT_ELEMENT_METHOD, icontrol );

  nval = db_data_length( data_item_name );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( ival=0; ival<nval; ival++ ) {
    test = filter( print_filter_index.data(), length_print_filter_index,
      data_item_name, element, ival, CHECK_NUMBER );
    if ( test ) {
      strcpy( filename, db_name(data_item_name) );
      strcat( filename, "_" );
      long_to_a( ival, str );
      strcat( filename, str );
      strcat( filename, "." );
      long_to_a( icontrol, str );
      strcat( filename, str );
      ofstream out( filename );
      out.precision(TN_PRECISION);
      for ( element=0; element<=max_element; element++ ) {
        if ( db_active_index( ELEMENT, element, VERSION_NORMAL ) ) {
          test = filter( print_filter_index.data(), length_print_filter_index,
            data_item_name, element, ival, CHECK_INDEX );
          if ( test ) {
            if ( db_active_index( data_item_name, element, VERSION_NORMAL ) ) {
              dval = db_get_vec<double>( data_item_name, element );
              db_get( ELEMENT, element, el, length );
              nnol = length - 1;
              array_move( &el[1], nodes, nnol );
              if ( data_item_name!=-ELEMENT_TRUSS_FORCE &&
                   data_item_name!=-ELEMENT_BEAM_MOMENT )
                db_error( CONTROL_PRINT_ELEMENT, icontrol );
              if ( method==-MIDDLE ) {
                // average value + coordinate of the middle of the element
                for ( idim=0; idim<ndim; idim++ ) {
                  double middle=0.;
                  for ( inol=0; inol<nnol; inol++ ) {
                    inod = nodes[inol];
                    coord = db_dbl( NODE, inod, VERSION_NORMAL );
                    middle += coord[idim];
                  }
                  out << middle/nnol << " ";
                }
                out << dval[ival] << "\n";
              }
              else {
                // -node: nodal values and nodal coordinates per element
                for ( inol=0; inol<nnol; inol++ ) {
                  ok = 0;
                  if      ( data_item_name==-ELEMENT_TRUSS_FORCE )
                    ok = 1;
                  else if ( data_item_name==-ELEMENT_BEAM_MOMENT ) {
                    if      ( inol==0 && ival<nval/2 )
                      ok = 1;
                    else if ( inol==1 && ival>=nval/2 )
                      ok = 1;
                  }
                  if ( ok ) {
                    inod = nodes[inol];
                    coord = db_dbl( NODE, inod, VERSION_NORMAL );     
                    for ( idim=0; idim<ndim; idim++ ) out << coord[idim] << " ";
                    out << dval[ival] << "\n";
                  }
                }
              }
            }
          }
        }
      }
      out.close();
    }
  }

}
