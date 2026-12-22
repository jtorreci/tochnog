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

#define MCURVE 8
#define SOLID 1
#define DOTTED 3

void print_plotmtv( long int icontrol, long iarg[] )

{
  auto &ini = tn::current_run().init;
  long int ival=0, nval=0, element=0, inol=0, nnol=0, inod=0, print_mesh=0,
    print_displacement=0, print_velocity=0, print_unknown=0,
    print_mesh_deformed=0, print_calcul_unknown=0, print_calcul_vector=0,
    print_eigen_unknown=0, idim=0, length=0, indx=0,
    name=0, max_element=0, ipuknwn=0, iuknwn=0, icalcul=0, 
    icurve=0, ncurve=0, ncurve_nodes=0, ncalcul=0,
    ieigen=0, neigen=0, eigen_mode=0,
    control_print_plotmtv_mesh=0, swit=0, ldum=0, 
    *dof_principal=NULL, *dof_label=NULL, *el=NULL, 
    *nodes=NULL, *curve_nodes=NULL;
  double time_current=0., work[MDIM], node[MDIM], 
    *node_eigen=NULL, 
    *node_dof=NULL, *node_dof_calcul=NULL;
  std::string filename;

  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_element<0 ) return;

  swit = set_swit(-1,-1,"print_plotmtv");
  if ( swit ) pri( "In routine PRINT_PLOTMTV" );

  dof_principal = get_new<long int>(MUKNWN);
  dof_label = get_new<long int>(MUKNWN);
  el = get_new<long int>(MNOL+1);
  nodes = get_new<long int>(MNOL);
  curve_nodes = get_new<long int>(MCURVE*MNOL);
  node_eigen = get_new<double>(DATA_ITEM_SIZE);

  std::vector<long int> post_calcul_scal_vec_mat =
    db_get_vec_if_exists<long int>( POST_CALCUL_SCAL_VEC_MAT, 0 );
  ncalcul = post_calcul_scal_vec_mat.size();
  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  db_get_if_exists( DOF_LABEL, 0, dof_label, ldum );
  db_get_if_exists( DOF_PRINCIPAL, 0, dof_principal, ldum );

  db_get_if_exists( CONTROL_PRINT_PLOTMTV_MESH, 0, &control_print_plotmtv_mesh, 
    length );
  control_print_plotmtv_mesh++; length=1;
  db_put( CONTROL_PRINT_PLOTMTV_MESH, 0, &control_print_plotmtv_mesh, 
    length );
  std::vector<double> control_eigen_values =
    db_get_vec_if_exists<double>( CONTROL_EIGEN_VALUES, 0 );
  neigen = control_eigen_values.size();

  ieigen = iarg[0];
  if ( ieigen>=0 && ieigen>(neigen-1) ) db_error( CONTROL_PRINT_PLOTMTV, icontrol );

  filename = "plotmtv";
  if ( icontrol>=0 )
    filename += tn::legacy_long_to_a( control_print_plotmtv_mesh );
  filename += ".dat";
  ofstream out( filename.c_str() );
  out.precision(TN_PRECISION);

  nval += 1; // mesh
  nval += 1; // deformed mesh
  nval += 1; // displacement vector
  nval += 1; // velocity vector
  nval += ini.npuknwn; // unknowns
  nval += ncalcul; // calcul
  nval += neigen; // deformed mesh eigen
  nval += neigen*ini.npuknwn; // eigen modes of principal unknowns

  for ( ival=0; ival<nval; ival++ ) {

    print_mesh = print_mesh_deformed = print_displacement =
      print_velocity = print_unknown = print_calcul_unknown = 
      print_calcul_vector = print_eigen_unknown = 0;
    indx = 0;
    if ( ival==indx ) {
      print_mesh = 1;
    }
    indx += 1;
    if ( ival==indx && ini.materi_displacement ) {
      print_mesh_deformed = 1;
    }
    indx += 1;
    if ( ival==indx && ini.materi_displacement ) {
      print_displacement = 1;
    }
    indx += 1;
    if ( ival==indx && ini.materi_velocity ) {
      print_velocity = 1;
    }
    indx += 1;
    if ( ival>=indx && ival<indx+ini.npuknwn && ini.npuknwn>0 ) {
      ipuknwn = ival - indx;
      iuknwn = ipuknwn * ini.nder;
      if ( ini.ndim<MDIM ) print_unknown = 1;
    }
    indx += ini.npuknwn;
    if ( ival>=indx && ival<indx+ncalcul && ncalcul>0 ) {
      icalcul = ival - indx;
      if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
        if ( ini.ndim<MDIM ) print_calcul_unknown = 1;
      }
      else if ( post_calcul_scal_vec_mat[icalcul]==-VECTOR )
        print_calcul_vector = 1;
    }
    indx += ncalcul;
    if ( ival>=indx && ival<indx+neigen*ini.npuknwn && neigen>0 ) {
      ipuknwn = ival - indx - eigen_mode*ini.npuknwn;
      if ( ival==indx )
        eigen_mode = 0;
      else if ( ipuknwn==ini.npuknwn ) {
        ipuknwn = 0;
        eigen_mode++;
      }
      iuknwn = ipuknwn * ini.nder;
      if ( ini.ndim<MDIM && eigen_mode<neigen && dof_principal[iuknwn]>=0 )
        print_eigen_unknown = 1;
    }
    indx += neigen*ini.npuknwn;

    if ( print_mesh || print_mesh_deformed || print_displacement ||
         print_velocity || print_unknown || print_calcul_unknown ||
         print_calcul_vector || print_eigen_unknown ) {

      if      ( print_mesh ) {
        out << "$ DATA=CURVE3D\n";
        out << "% linetype=" << SOLID << "\n";
        out << "% equalscale=true\n";
        if ( ini.ndim!=3 ) out << "% applyfill=false\n";
      }
      else if ( print_mesh_deformed ) {
        out << "$ DATA=CURVE3D\n";
        out << "% linetype=" << SOLID << "\n";
        out << "% equalscale=true\n";
        if ( ini.ndim!=3 ) out << "% applyfill=false\n";
      }
      else if ( print_displacement || print_velocity ) {
        out << "$ DATA=VECTOR\n";
        out << "% equalscale=true\n";
        out << "% vlog=false\n";
      }
      else if ( print_calcul_vector ) {
        out << "$ DATA=VECTOR\n";
        out << "% equalscale=true\n";
        out << "% vlog=false\n";
        out << "% vhead=false\n";
      }
      else if ( print_unknown || print_calcul_unknown ||
                print_eigen_unknown ) {
        if ( ini.ndim==1 )
          out << "$ DATA=CURVE2D\n"; 
        else if ( ini.ndim==2 ) {
          out << "$ DATA=CONTCURVE\n";
          out << "% contstyle=2\n";
          out << "% contfill=true\n";
          out << "% equalscale=true\n";
        }
      }

      out << "% toplabel=\"";
      if      ( print_unknown )
        out << db_name(dof_label[iuknwn]);
      else if ( print_calcul_unknown )
        out << "calcul " << post_calcul_name(icalcul);
      else if ( print_eigen_unknown )
        out << "eigen mode " << control_eigen_values[eigen_mode] << 
          " for " << db_name(dof_label[iuknwn]);
      else if ( print_calcul_vector ) {
        std::string label = post_calcul_name(icalcul);
        length = label.size();
        label.pop_back(); // drop the trailing character, as before
        out << label;
      }
      else if ( print_displacement )
        out << "displacement vectors";
      else if ( print_velocity )
        out << "velocity vectors";
      else if ( print_mesh )
        out << "mesh";
      else if ( print_mesh_deformed )
        out << "deformed mesh";
      out << " at time_current=" << time_current << "\"\n";

      out << "% xlabel=\" \"\n";
      out << "% ylabel=\" \"\n";
      out << "% zlabel=\" \"\n";
      out << "\n";

      for ( element=0; element<=max_element; element++ ) {
        if ( db_active_index(ELEMENT,element,VERSION_NORMAL) ) {
          db_get( ELEMENT, element, el, length );
          name = el[0];
          nnol = length - 1; array_move( &el[1], nodes, nnol );
          ncurve = 0;
          if      ( ini.ndim==1 ) {
            ncurve = 1; ncurve_nodes = nnol;
            array_move( nodes, curve_nodes, nnol );
          }
          else if ( name==-TRIA3 ) {
            if ( print_unknown || print_calcul_unknown || print_eigen_unknown ) {
              ncurve = 1; ncurve_nodes = 3;
              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[1];
              curve_nodes[2] = nodes[2];
            }
            else {
              ncurve = 1; ncurve_nodes = 4;
              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[1];
              curve_nodes[2] = nodes[2];
              curve_nodes[3] = nodes[0];

            }
          }
          else if ( name==-TRIA6 ) {
            if ( print_unknown || print_calcul_unknown || print_eigen_unknown ) {
              ncurve = 1; ncurve_nodes = 3;
              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[2];
              curve_nodes[2] = nodes[5];
            }
            else {
              ncurve = 1; ncurve_nodes = 4;
              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[2];
              curve_nodes[2] = nodes[5];
              curve_nodes[3] = nodes[0];

            }
          }
          else if ( name==-QUAD4 ) {
            if ( print_unknown || print_calcul_unknown || print_eigen_unknown ) {
              ncurve = 4; ncurve_nodes = 3;

              curve_nodes[0+0] = nodes[0];
              curve_nodes[0+1] = nodes[1];
              curve_nodes[0+2] = -1;

              curve_nodes[3+0] = nodes[1];
              curve_nodes[3+1] = nodes[3];
              curve_nodes[3+2] = -1;

              curve_nodes[6+0] = nodes[3];
              curve_nodes[6+1] = nodes[2];
              curve_nodes[6+2] = -1;

              curve_nodes[9+0] = nodes[2];
              curve_nodes[9+1] = nodes[0];
              curve_nodes[9+2] = -1;

            }
            else {
              ncurve = 1; ncurve_nodes = 5;

              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[1];
              curve_nodes[2] = nodes[3];
              curve_nodes[3] = nodes[2];
              curve_nodes[4] = nodes[0];

            }

          }
          else if ( name==-QUAD9 ) {
            if ( print_unknown || print_calcul_unknown || print_eigen_unknown ) {
              ncurve = 8; ncurve_nodes = 3;

              curve_nodes[0+0] = nodes[0];
              curve_nodes[0+1] = nodes[1];
              curve_nodes[0+2] = nodes[4];

              curve_nodes[3+0] = nodes[0];
              curve_nodes[3+1] = nodes[4];
              curve_nodes[3+2] = nodes[3];

              curve_nodes[6+0] = nodes[1];
              curve_nodes[6+1] = nodes[2];
              curve_nodes[6+2] = nodes[5];

              curve_nodes[9+0] = nodes[1];
              curve_nodes[9+1] = nodes[5];
              curve_nodes[9+2] = nodes[4];

              curve_nodes[12+0] = nodes[3];
              curve_nodes[12+1] = nodes[4];
              curve_nodes[12+2] = nodes[7];

              curve_nodes[15+0] = nodes[3];
              curve_nodes[15+1] = nodes[7];
              curve_nodes[15+2] = nodes[6];

              curve_nodes[18+0] = nodes[4];
              curve_nodes[18+1] = nodes[5];
              curve_nodes[18+2] = nodes[8];

              curve_nodes[21+0] = nodes[4];
              curve_nodes[21+1] = nodes[8];
              curve_nodes[21+2] = nodes[7];

            }
            else {
              ncurve = 1; ncurve_nodes = 9;

              curve_nodes[0] = nodes[0];
              curve_nodes[1] = nodes[1];
              curve_nodes[2] = nodes[2];
              curve_nodes[3] = nodes[5];
              curve_nodes[4] = nodes[8];
              curve_nodes[5] = nodes[7];
              curve_nodes[6] = nodes[6];
              curve_nodes[7] = nodes[3];
              curve_nodes[8] = nodes[0];

            }
          }
          else if ( name==-TET4 ) {
            ncurve = 4; ncurve_nodes = 4;

            curve_nodes[0+0] = nodes[0];
            curve_nodes[0+1] = nodes[1];
            curve_nodes[0+2] = nodes[2];
            curve_nodes[0+3] = nodes[0];

            curve_nodes[4+0] = nodes[0];
            curve_nodes[4+1] = nodes[1];
            curve_nodes[4+2] = nodes[3];
            curve_nodes[4+3] = nodes[0];

            curve_nodes[8+0] = nodes[1];
            curve_nodes[8+1] = nodes[2];
            curve_nodes[8+2] = nodes[3];
            curve_nodes[8+3] = nodes[1];

            curve_nodes[12+0] = nodes[2];
            curve_nodes[12+1] = nodes[3];
            curve_nodes[12+2] = nodes[0];
            curve_nodes[12+3] = nodes[2];

          }
          else if ( name==-HEX8 ) {
            ncurve = 6; ncurve_nodes = 5;

            curve_nodes[0+0] = nodes[0];
            curve_nodes[0+1] = nodes[1];
            curve_nodes[0+2] = nodes[3];
            curve_nodes[0+3] = nodes[2];
            curve_nodes[0+4] = nodes[0];

            curve_nodes[5+0] = nodes[4];
            curve_nodes[5+1] = nodes[5];
            curve_nodes[5+2] = nodes[7];
            curve_nodes[5+3] = nodes[6];
            curve_nodes[5+4] = nodes[4];

            curve_nodes[10+0] = nodes[0];
            curve_nodes[10+1] = nodes[1];
            curve_nodes[10+2] = nodes[5];
            curve_nodes[10+3] = nodes[4];
            curve_nodes[10+4] = nodes[0];

            curve_nodes[15+0] = nodes[1];
            curve_nodes[15+1] = nodes[3];
            curve_nodes[15+2] = nodes[7];
            curve_nodes[15+3] = nodes[5];
            curve_nodes[15+4] = nodes[1];

            curve_nodes[20+0] = nodes[2];
            curve_nodes[20+1] = nodes[3];
            curve_nodes[20+2] = nodes[7];
            curve_nodes[20+3] = nodes[6];
            curve_nodes[20+4] = nodes[2];

            curve_nodes[25+0] = nodes[0];
            curve_nodes[25+1] = nodes[2];
            curve_nodes[25+2] = nodes[6];
            curve_nodes[25+3] = nodes[4];
            curve_nodes[25+4] = nodes[0];

          }
          else {
            pri( "Error: CONTROL_PRINT_PLOTMTV not available for ", name );
            tn::fatal(TN_EXIT_STATUS);
          }      

          if ( ncurve==0 ) db_error( CONTROL_PRINT_PLOTMTV, icontrol );
          assert( ncurve<=MCURVE );
          for ( icurve=0; icurve<ncurve; icurve++ ) {
            for ( inol=0; inol<ncurve_nodes; inol++ ) {
              inod = curve_nodes[icurve*ncurve_nodes+inol];
              if ( inod==-1 ) {
                array_set( node, 0., ini.ndim );
                for ( inol=0; inol<nnol; inol++ ) {
                  inod = nodes[inol];
                  db_get( NODE, inod, work, ldum );
                  if ( ieigen>=0 ) {
                    db_get( NODE_EIGEN, inod, node_eigen, ldum );
                    for ( idim=0; idim<ini.ndim; idim++ )
                      node[idim] += node_eigen[ieigen*ini.nuknwn+ini.vel_indx+idim*ini.nder];
                  }
                  array_add( node, work, node, ini.ndim );
                }
                array_multiply( node, node, 1./nnol, ini.ndim );
              }
              else {
                db_get( NODE, inod, node, ldum );
                if ( ieigen>=0 ) {
                  db_get( NODE_EIGEN, inod, node_eigen, ldum );
                  for ( idim=0; idim<ini.ndim; idim++ )
                    node[idim] += node_eigen[ieigen*ini.nuknwn+ini.vel_indx+idim*ini.nder];
                }
              }
              // C25: a node without the record prints zeros, not the
              // previous node's eigen values
              array_set( node_eigen, 0., DATA_ITEM_SIZE );
              db_get_if_exists( NODE_EIGEN, inod, node_eigen, ldum );
              if ( db_active_index( NODE_DOF, inod, VERSION_NORMAL ) )
                node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
              if ( db_active_index( NODE_DOF_CALCUL, inod, VERSION_NORMAL ) )
                node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_NORMAL );
              for ( idim=0; idim<MDIM; idim++ ) {
                if     ( print_unknown || print_calcul_unknown || print_eigen_unknown ) {
                  if ( idim<=ini.ndim-1 ) {
                    if ( ini.materi_displacement )
                      out << node[idim]+node_dof[ini.dis_indx+idim*ini.nder] << " ";
                    else
                      out << node[idim] << " ";
                  }
                }
                else if ( print_mesh ) {
                  if ( idim>ini.ndim-1 ) 
                    out << "0 ";
                  else
                    out << node[idim] << " ";
                }
                else if ( print_mesh_deformed ) {
                  if ( idim>ini.ndim-1 ) 
                    out << "0 ";
                  else
                    out << node[idim]+node_dof[ini.dis_indx+idim*ini.nder] << " ";
                }
                else {
                  assert( print_displacement || print_velocity ||
                    print_calcul_vector );
                  if ( idim>ini.ndim-1 ) 
                    out << "0 ";
                  else
                    out << node[idim] << " ";
                }
              }
              if      ( print_displacement ) {
                for ( idim=0; idim<MDIM; idim++ ) {
                  if ( idim>ini.ndim-1 )
                    out << "0" << " ";
                  else
                    out << node_dof[ini.dis_indx+idim*ini.nder] << " ";
                }
              }
              else if ( print_velocity ) {
                for ( idim=0; idim<MDIM; idim++ ) {
                  if ( idim>ini.ndim-1 )
                    out << "0" << " ";
                  else
                    out << node_dof[ini.vel_indx+idim*ini.nder] << " ";
                }
              }
              else if ( print_calcul_vector ) {
                for ( idim=0; idim<MDIM; idim++ )
                  out << node_dof_calcul[icalcul+idim] << " ";
              }
              else if ( print_unknown )
                out << node_dof[iuknwn] << " ";
              else if ( print_calcul_unknown )
                out << node_dof_calcul[icalcul] << " ";
              else if ( print_eigen_unknown )
                out << node_eigen[eigen_mode*ini.nuknwn+iuknwn] << " ";
              out << "\n";
            }
            out << "\n";
          }
        }
      }
    }
  }

  out << "$ END\n";
  out << "$ QUIT\n";
  out.close();

  delete[] dof_principal;
  delete[] dof_label;
  delete[] el;
  delete[] nodes;
  delete[] curve_nodes;
  delete[] node_eigen;

  if ( swit ) pri( "Out routine PRINT_PLOTMTV" );
}
