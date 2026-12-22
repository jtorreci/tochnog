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
#include "tn_format.h"

void print_data_versus_data( long int ival[], long int length )

{
  auto &ini = tn::current_run().init;
  long int data_item_name=0, data_item_index=0, number=0,
    len=0, icontrol=0, swit=0, idata=0, ndata=0, ldum=0, *dof_label=NULL;
  double factor=1.;
  std::vector<double> ddat;
  std::string filename = "tn.dvd";

  swit = set_swit(-1,-1,"print_data_versus_data");
  if ( swit ) pri( "In routine PRINT_DATA_VERSUS_DATA" );

  dof_label = get_new<long int>(MUKNWN);

  db_get_if_exists( DOF_LABEL, 0, dof_label, ldum );
  db_get( ICONTROL, 0, &icontrol, ldum );

  // multiplication factors for the printed data values (1 for a data
  // item without a factor)
  std::vector<double> factor_d = db_get_vec_if_exists<double>(
    CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR, icontrol );

  if ( length%3!=0 ) db_error( CONTROL_PRINT_DATA_VERSUS_DATA, icontrol );
  ndata = length / 3;

  ofstream out( filename.c_str(), ios::app );
  out.precision(TN_PRECISION);

  for ( idata=0; idata<ndata; idata++ ) {

    data_item_name = ival[idata*3+0];
    data_item_index = ival[idata*3+1];
    if ( ival[idata*3+2]<0 ) {
      array_member(dof_label,ival[idata*3+2],ini.nuknwn,number);
      if ( db_len(data_item_name,data_item_index,VERSION_NORMAL)==ini.npuknwn ) 
        number /= ini.nder;
    }
    else 
      number = ival[idata*3+2];

    if ( db_active_index( data_item_name, data_item_index, VERSION_NORMAL ) ) {
      factor = ( idata<(long int) factor_d.size() ? factor_d[idata] : 1. );
      if ( db_type(data_item_name)==INTEGER ) {
        std::vector<long int> idat =
          db_get_vec<long int>( data_item_name, data_item_index );
        len = (long int) idat.size();
        if ( number<0 || number>len-1 )
          db_error( CONTROL_PRINT_DATA_VERSUS_DATA, icontrol );
        out << (long int)(factor*idat[number]) << "  ";
      }
      else {
        ddat = db_get_vec<double>( data_item_name, data_item_index );
        len = (long int) ddat.size();
        if ( number<0 || number>len-1 )
          db_error( CONTROL_PRINT_DATA_VERSUS_DATA, icontrol );
        out << factor*ddat[number] << "  ";
      }
    }

  }

  out << "\n";

  out.close();

  delete[] dof_label;

  if ( swit ) pri( "Out routine PRINT_DATA_VERSUS_DATA" );
}
