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
#include "tn_error.h"
#include "tn_format.h"

void print_matlab( void )

{
  auto &ini = tn::current_run().init;
  long int nnol=0, inod=0, ipuknwn=0, iuknwn=0, icontrol=0, 
    icalcul=0, ncalcul=0, swit=0, element=0, max_element=0, 
    itask=0, ntask=0, length=0, name=0, iplot=0, nplot=0,
    print_coord=0, print_unknown=0, print_calcul=0, ready=0, ldum=0, 
    *plot_nodes=NULL, *dof_label=NULL, *nodes=NULL, *el=NULL;
  double *coord=NULL, *node_dof=NULL, *node_dof_calcul=NULL;
  std::string x_name, y_name, z_name, unknown_name;

  swit = set_swit(-1,-1,"print_matlab");
  if ( swit ) pri( "In routine PRINT_MATLAB" );

  plot_nodes = get_new<long int>(MAXIMUM_NODE);
  dof_label = get_new<long int>(MUKNWN);
  nodes = get_new<long int>(MAXIMUM_NODE);
  el = get_new<long int>(1+MNOL);

  db_get( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( DOF_LABEL, 0, dof_label, ldum );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( db_max_index( POST_CALCUL_SCAL_VEC_MAT, ldum, VERSION_NORMAL, GET ) >=0 )
    ncalcul = db_len( POST_CALCUL_SCAL_VEC_MAT, 0, VERSION_NORMAL );
  const std::string suffix = tn::legacy_long_to_a( icontrol );

  ntask = 1; // coordinates
  ntask += ini.npuknwn; // primary unknowns
  ntask += ncalcul; // calcul results

    // empty the files
  for ( itask=0; itask<ntask; itask++ ) {
    if      ( itask>=0 && itask<1 ) {
      ;
    }
    else if ( itask>=1 && itask<1+ini.npuknwn ) {
      ipuknwn = itask - 1;
      iuknwn = ipuknwn*ini.nder;
    }
    else {
      icalcul = itask - (1+ini.npuknwn);
    }
    x_name = "x." + suffix;
    ofstream x_out( x_name.c_str() );
    x_out.precision(TN_PRECISION);
    y_name = "y." + suffix;
    ofstream y_out( y_name.c_str() );
    y_out.precision(TN_PRECISION);
    z_name = "z." + suffix;
    ofstream z_out( z_name.c_str() );
    z_out.precision(TN_PRECISION);
    unknown_name = db_name(dof_label[iuknwn]);
    unknown_name += "." + suffix;
    ofstream unknown_out( unknown_name.c_str() );
    unknown_out.precision(TN_PRECISION);
    unknown_name = post_calcul_name(icalcul);
    unknown_name += "." + suffix;
    ofstream calcul_out( unknown_name.c_str() );
    calcul_out.precision(TN_PRECISION);
    x_out.close();
    y_out.close();
    z_out.close();
    unknown_out.close();
    calcul_out.close();
  }

    // print
  for ( itask=0; itask<ntask; itask++ ) {
    if ( swit ) pri( "itask", itask );
    print_coord = print_unknown = print_calcul = 0;
    if      ( itask>=0 && itask<1 ) {
      print_coord = 1;
      if ( swit ) pri( "print_coord" );
    }
    else if ( itask>=1 && itask<1+ini.npuknwn ) {
      ipuknwn = itask - 1;
      iuknwn = ipuknwn*ini.nder;
      print_unknown = 1;
      if ( swit ) pri( "print_unknown" );
    }
    else {
      icalcul = itask - (1+ini.npuknwn);
      print_calcul = 1;
      if ( swit ) pri( "print_calcul" );
    }
    x_name = "x." + suffix;
    ofstream x_out( x_name.c_str(), ios::app );
    x_out.precision(TN_PRECISION);
    y_name = "y." + suffix;
    ofstream y_out( y_name.c_str(), ios::app );
    y_out.precision(TN_PRECISION);
    z_name = "z." + suffix;
    ofstream z_out( z_name.c_str(), ios::app );
    z_out.precision(TN_PRECISION);
    unknown_name = db_name(dof_label[iuknwn]);
    unknown_name += "." + suffix;
    ofstream unknown_out( unknown_name.c_str(), ios::app );
    unknown_out.precision(TN_PRECISION);
    unknown_name = post_calcul_name(icalcul);
    unknown_name += "." + suffix;
    ofstream calcul_out( unknown_name.c_str(), ios::app );
    calcul_out.precision(TN_PRECISION);
    ready = 0;
    for ( iplot=0; !ready; iplot++ ) {
      if ( swit ) pri( "iplot", iplot );
      for ( element=0; element<=max_element; element++ ) {
        if ( db_active_index( ELEMENT, element, VERSION_NORMAL ) ) {
          if ( swit ) pri( "element", element );
          db_get( ELEMENT, element, el, length );
          name = el[0]; nnol = length - 1; array_move( &el[1], nodes, nnol );
          if      ( name==-BAR2 ) {
            nplot = 2;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[1];
          }
          else if ( name==-BAR3 ) {
            nplot = 2;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[2];
          }
          else if ( name==-BAR4 ) {
            nplot = 2;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[3];
          }
          else if ( name==-TRIA3 ) {
            nplot = 4;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[0];
            plot_nodes[2] = nodes[1];
            plot_nodes[3] = nodes[2];
          }
          else if ( name==-QUAD4 ) {
            nplot = 4;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[1];
            plot_nodes[2] = nodes[3];
            plot_nodes[3] = nodes[2];
          }
          else if ( name==-QUAD9 ) {
            nplot = 4;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[2];
            plot_nodes[2] = nodes[8];
            plot_nodes[3] = nodes[6];
          }
          else if ( name==-QUAD16 ) {
            nplot = 4;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[3];
            plot_nodes[2] = nodes[15];
            plot_nodes[3] = nodes[12];
          }
          else if ( name==-TET4 ) {
            nplot = 8;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[0];
            plot_nodes[2] = nodes[0];
            plot_nodes[3] = nodes[0];
            plot_nodes[4] = nodes[1];
            plot_nodes[5] = nodes[1];
            plot_nodes[6] = nodes[2];
            plot_nodes[7] = nodes[3];
          }
          else if ( name==-HEX8 ) {
            nplot = 8;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[1];
            plot_nodes[2] = nodes[3];
            plot_nodes[3] = nodes[2];
            plot_nodes[4] = nodes[4];
            plot_nodes[5] = nodes[5];
            plot_nodes[6] = nodes[7];
            plot_nodes[7] = nodes[6];
          }
          else if ( name==-HEX27 ) {
            nplot = 8;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[2];
            plot_nodes[2] = nodes[8];
            plot_nodes[3] = nodes[6];
            plot_nodes[4] = nodes[18];
            plot_nodes[5] = nodes[20];
            plot_nodes[6] = nodes[26];
            plot_nodes[7] = nodes[24];
          }
          else if ( name==-HEX64 ) {
            nplot = 8;
            plot_nodes[0] = nodes[0];
            plot_nodes[1] = nodes[3];
            plot_nodes[2] = nodes[15];
            plot_nodes[3] = nodes[12];
            plot_nodes[4] = nodes[48];
            plot_nodes[5] = nodes[51];
            plot_nodes[6] = nodes[63];
            plot_nodes[7] = nodes[60];
          }
          else {
            pri( "Error: CONTROL_PRINT_MATLAB not available for ", name );
            tn::fatal(TN_EXIT_STATUS);
          }
          if ( swit ) pri( "plot_nodes", plot_nodes, nplot );
          inod = plot_nodes[iplot];
          if ( swit ) pri( "inod", inod );
          if ( print_coord ) {
            coord = db_dbl( NODE, inod, VERSION_NORMAL );
            if ( db_active_index( NODE_DOF, inod, VERSION_NORMAL ) )
              node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
            if ( ini.ndim>0 ) {
              if ( ini.materi_displacement )
                x_out << coord[0]+node_dof[ini.dis_indx+0*ini.nder] << " ";
              else
                x_out << coord[0] << " ";
            }
            if ( ini.ndim>1 ) {
              if ( ini.materi_displacement )
                y_out << coord[1]+node_dof[ini.dis_indx+1*ini.nder] << " ";
              else
                y_out << coord[1] << " ";
            }
            if ( ini.ndim>2 ) {
              if ( ini.materi_displacement )
                z_out << coord[2]+node_dof[ini.dis_indx+2*ini.nder] << " ";
              else
                z_out << coord[2] << " ";
            }
          }
          else if ( print_unknown ) {
            node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
            unknown_out << node_dof[iuknwn] << " ";
          }
          else {
            assert( print_calcul );
            node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_NORMAL );
            calcul_out << node_dof_calcul[icalcul] << " ";
          }
        }
      }
      ready = ( iplot==(nplot-1) );
      if      ( print_coord ) {
        x_out << "\n";
        y_out << "\n";
        z_out << "\n";
      }
      else if ( print_unknown ) {
        unknown_out << "\n";
      }
      else {
        assert( print_calcul );
        calcul_out << "\n";
      }
    }
    x_out.close();
    y_out.close();
    z_out.close();
    unknown_out.close();
    calcul_out.close();
  }

  delete[] plot_nodes;
  delete[] dof_label;
  delete[] nodes;
  delete[] el;

  if ( swit ) pri( "Out routine PRINT_MATLAB" );
}
