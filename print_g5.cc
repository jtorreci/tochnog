/*
    copyright (c) 1998  dennis roddeman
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

long int print_gid_5( long int task )

{
  auto &ini = tn::current_run().init;
  long int inol=0, inod=0, element=0, max_node=0, max_element=0, name=0,
    element_group=0, length=0, idim=0, jdim=0, ipuknwn=0, iuknwn=0,
    icalcul=0, nval=0, ready=0, indx=0, eigen_analysis=0, neigen=0,
    isoparametric_name=0, length_post_calcul_scal_vec_mat=0,
    load_type=0, data_type=0, data_loc=0, desc_comp=0,
    n=0, swit=0, ldum=0, nnol=0, type=0, ieigen=0,
    mesh_elements=0, bound_elements=0, bound_nodes=0, 
    intersection=0, itmp=0, itendon=0, ntendon=0, 
    nmesh=0, nbound=0, first_time_gid=0,
    print_deformation=0, element_empty=-NO, icontrol=0, 
    control_print_gid_mesh=0, idum[1], 
    *dof_amount=NULL, *dof_label=NULL, *dof_type=NULL,
    *dof_scal_vec_mat=NULL, 
    *nodes=NULL, *el=NULL;
  double time_current=0., control_print_gid_time=0.,
     step_val=0., tmp=0., coord[MDIM],
     coord_start_refined[MDIM], 
     element_tendon_intersections[MTENDON*2*MDIM], 
     *node_eigen=NULL, *node_dof=NULL, 
     *node_dof_calcul=NULL;
  std::string descr_menu, filename, filename_with_number, outname;

  if ( ini.ndim==1 ) return 1;

  swit = set_swit(-1,-1,"print_gid_5");
  if ( swit ) pri( "In routine PRINT_GID_5" );

  if ( task!=-YES && task!=-SEPARATE ) {
    pri( "Error detected in gid 5 printing." );
    pri( "Gid 5 printing doesn't understand ", task );
    exit_tn_on_error();
  }

  dof_amount = get_new<long int>(MUKNWN);
  dof_label = get_new<long int>(MUKNWN);
  dof_type = get_new<long int>(MUKNWN);
  dof_scal_vec_mat = get_new<long int>(MUKNWN);
  std::vector<long int> post_calcul_scal_vec_mat;
  nodes = get_new<long int>(MAXIMUM_NODE);
  el = get_new<long int>(MAXIMUM_NODE+1);

  db_get_if_exists( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  if ( db_get_if_exists( CONTROL_PRINT_GID_TIME, 0, &control_print_gid_time, 
       ldum ) ) {
    if ( time_current<=control_print_gid_time && task!=-SEPARATE ) return 1;
  }
  else {
    first_time_gid = 1;
  }
  length = 1;
  db_put( CONTROL_PRINT_GID_TIME, 0, &time_current, length );

  db_copy( NODE_RHSIDE, NODE_RHSIDE_PRINT, VERSION_NORMAL );
  db_version_copy( VERSION_NORMAL, VERSION_PRINT );
  renumbering( VERSION_PRINT, NO, 1, 1, idum, idum );

  db_highest_index( NODE, max_node, VERSION_PRINT );
  if ( max_node<0 ) return 1;
  db_highest_index( ELEMENT, max_element, VERSION_PRINT );
  if ( max_element<0 ) return 1;

  std::vector<double> control_eigen_values =
    db_get_vec_if_exists<double>( CONTROL_EIGEN_VALUES, 0 );
  if ( !control_eigen_values.empty() ) {
    eigen_analysis = 1;
    neigen = control_eigen_values.size();
  }
  else {
    eigen_analysis = 0;
    neigen = 1;
  }

  filename_with_number = ini.data_file_base;
  if ( task==-SEPARATE ) {
    db_get_if_exists( CONTROL_PRINT_GID_MESH, 0, &control_print_gid_mesh, 
      length );
    if      ( control_print_gid_mesh<10 )
      filename_with_number += "00";
    else if ( control_print_gid_mesh<100 )
      filename_with_number += "0";
    filename_with_number += tn::legacy_long_to_a( control_print_gid_mesh );
    control_print_gid_mesh++; length=1;
    db_put( CONTROL_PRINT_GID_MESH, 0, &control_print_gid_mesh, 
      length );
  }                    

  filename = filename_with_number;
  if ( ini.ndim==2 ) 
    filename += "5.flavia.dat";
  else 
    filename += "5.flavia.msh";
  if ( first_time_gid || task==-SEPARATE ) {
    ofstream outmesh( filename.c_str() );
    outmesh.close();
  }
  ofstream outmesh( filename.c_str(), ios::app );
  outmesh.precision(TN_PRECISION);

  filename = filename_with_number;
  filename += "5.flavia.res";
  if ( first_time_gid || task==-SEPARATE ) {
    ofstream outres( filename.c_str() );
    outres.close();
  }
  ofstream outres( filename.c_str(), ios::app );
  outres.precision(TN_PRECISION);
  outres.setf(ios::showpoint);

    // determine the type of the isoparametric elements in the mesh
  for ( element=1; element<=max_element; element++ ) {
    if ( db_active_index(  ELEMENT, element, VERSION_PRINT ) ) {
      db_get( ELEMENT, element, el, length, VERSION_PRINT );
      name = el[0];
      if      ( name==-TRIA3 ) itmp = 3;
      else if ( name==-TRIA6 ) itmp = 6;
      else if ( name==-QUAD4 ) itmp = 4;
      else if ( name==-QUAD9 ) itmp = 9;
      else if ( name==-TET4  ) itmp = 3;
      else if ( name==-TET10 ) itmp = 3;
      else if ( name==-HEX8  ) itmp = 1;
      else if ( name==-HEX27 ) itmp = 1;
      else itmp = -1;
      if ( itmp>0 ) {
        type = itmp;
        isoparametric_name = name;
      }
    }
  }

    // determine the number of elements
  mesh_elements = bound_elements = 0;
  bound_nodes = max_node;
  for ( element=1; element<=max_element; element++ ) {
    if ( db_active_index(  ELEMENT, element, VERSION_PRINT ) ) {
      db_get( ELEMENT, element, el, length, VERSION_PRINT );
      name = el[0];
      element_empty=-NO;
      db_get_if_exists( ELEMENT_EMPTY, element, &element_empty,
        ldum, VERSION_PRINT );
      if ( element_empty==-NO || element_empty==-FRONT ) {       
        if ( name==isoparametric_name ) mesh_elements++;
        if ( name==-TRUSS || name==-BEAM ) bound_elements++;
        if ( db_active_index( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT ) ) {
          ntendon = db_len( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT );
          bound_elements += ntendon;
          bound_nodes += ntendon * 2;
        }
      }
    }
  }

  if ( bound_elements )
    filename = "lines.bon";
  else
    filename = "tn.tmp";
  if ( first_time_gid ) {
    ofstream outbound( filename.c_str() );
    outbound.close();
  }
  ofstream outbound( filename.c_str(), ios::app );

    // free initial lines for mesh file
  outmesh << " \n";
  outmesh << " \n";
  outmesh << " \n";
  outmesh << " \n";
  outmesh << " \n";
  outmesh << "n_mesh_element n_mesh_points n_element_type:\n";
  outmesh << mesh_elements << " " << max_node << " " << type << "\n";

    // free initial lines for boundary file
  if ( bound_elements ) {
    outbound << " \n";
    outbound << " \n";
    outbound << " \n";
    outbound << " \n";
    outbound << " \n";
    outbound << "n_bound_element n_bound_points n_element_type:\n";
    outbound << bound_elements << " " << bound_nodes << " 11" << "\n";
  }

  outmesh << "Coordinates:\n";
  if ( bound_elements ) outbound << "Coordinates:\n";
  for ( inod=1; inod<=max_node; inod++ ) {
    if ( db_active_index( NODE_START_REFINED, inod, VERSION_PRINT ) ) {
      outmesh << inod << " ";
      if ( bound_elements ) outbound << inod << " ";
      db_get( NODE_START_REFINED, inod, coord_start_refined, ldum, VERSION_PRINT );
      for ( idim=0; idim<ini.ndim; idim++ ) {
        outmesh << coord_start_refined[idim] << " ";
        if ( bound_elements ) outbound << coord_start_refined[idim] << " ";
      }
      outmesh << "\n";
      if ( bound_elements ) outbound << "\n";
    }
  }
    // tendon coordinates
  for ( element=1; element<=max_element; element++ ) {
    if ( db_active_index(  ELEMENT, element, VERSION_PRINT ) ) {
      db_get( ELEMENT, element, el, length, VERSION_PRINT );
      if ( db_active_index( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT ) ) {
        ntendon = db_len( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT );
        ldum =ntendon * 2 * ini.ndim;
        db_get_check( ELEMENT_TENDON_INTERSECTIONS, element,
          element_tendon_intersections, ldum, VERSION_PRINT );
        for ( itendon=0; itendon<ntendon; itendon++ ) {
          for ( intersection=0; intersection<2; intersection++ ) {
            outbound << inod << " ";
            for ( idim=0; idim<ini.ndim; idim++ ) {
              outbound << 
                element_tendon_intersections[itendon*2*ini.ndim+intersection*ini.ndim+idim] << " ";
            }
            outbound << "\n";
            inod++;
          }
        }
      }
    }
  }

    // connectivity
  nmesh = nbound = 0;
  outmesh << "Connectivities:\n";
  if ( bound_elements ) outbound << "Connectivities:\n";
  for ( element=1; element<=max_element; element++ ) {
    if ( db_active_index( ELEMENT, element, VERSION_PRINT ) ) {
      if ( db_active_index( ELEMENT_GROUP, element, VERSION_PRINT ) )
        db_get( ELEMENT_GROUP, element, &element_group, ldum, VERSION_PRINT );
      else
        element_group = 0;
      element_empty = -NO;
      db_get_if_exists( ELEMENT_EMPTY, element, &element_empty, 
        ldum, VERSION_PRINT );
      if ( element_empty==-NO || element_empty==-FRONT ) {
        db_get( ELEMENT, element, el, length, VERSION_PRINT );
        name = el[0];
        nnol = length - 1; array_move( &el[1], nodes, nnol );
        if      ( name==-TRIA3 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[2] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-TRIA6 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " <<
                     nodes[4] << " " << nodes[5] << " " << nodes[3] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-QUAD4 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-QUAD9 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " << 
                     nodes[5] << " " << nodes[8] << " " << nodes[7] << " " << 
                     nodes[6] << " " << nodes[3] << " " << nodes[4] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-TET4 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " << nodes[3] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-TET10 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[2] << " " << nodes[5] << " " << nodes[9] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-HEX8 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2] << " " <<
                     nodes[4] << " " << nodes[5] << " " << nodes[7] << " " << nodes[6] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-HEX27 ) {
          nmesh++;
          outmesh << nmesh << " ";
          outmesh << nodes[0] << " " << nodes[2] << " " << nodes[8] << " " << nodes[6] << " " <<
                     nodes[18] << " " << nodes[20] << " " << nodes[26] << " " << nodes[24] << " ";
          outmesh << element_group << "\n";
        }
        else if ( name==-TRUSS ) {
          nbound++;
          outbound << nbound << " ";
          outbound << nodes[0] << " " << nodes[1] << " ";
          outbound << element_group << "\n";
        }
        else if ( name==-BEAM ) {
          nbound++;
          outbound << nbound << " ";
          outbound << nodes[0] << " " << nodes[1] << " ";
          outbound << element_group << "\n";
        }
      }
    }
  }
    // tendon connectivity
  inod = max_node;
  for ( element=1; element<=max_element; element++ ) {
    if ( db_active_index(  ELEMENT, element, VERSION_PRINT ) ) {
      db_get( ELEMENT, element, el, length, VERSION_PRINT );
      if ( db_active_index( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT ) ) {
        ntendon = db_len( ELEMENT_TENDON_NUMBER, element, VERSION_PRINT );
        for ( itendon=0; itendon<ntendon; itendon++ ) {
          nbound++;
          outbound << nbound << " ";
          for ( inol=0; inol<2; inol++ ) {
            inod++;
            outbound << inod << " ";
          }
          outbound << "100" << "\n";
        }
      }
    }
  }

    // results
  load_type = 1;
  data_loc = 1;
  for ( ieigen=0; ieigen<neigen; ieigen++ ) {
    if ( eigen_analysis ) step_val = ieigen;
    else step_val = time_current;

    if ( ini.npuknwn>0 ) {

      db_get( DOF_LABEL, 0, dof_label, ldum );
      db_get( DOF_TYPE, 0, dof_type, ldum );
      db_get( DOF_AMOUNT, 0, dof_amount, ldum );
      db_get( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ldum );

        // write scalars, vectors and tensors for primary unknowns
      ipuknwn = 0; ready = 0;
      while ( !ready ) {
        iuknwn = ipuknwn*ini.nder;
        if      ( print_deformation ) {
          nval = ini.ndim;
          data_type = 2;
          desc_comp = 1;
          descr_menu = "mesh_deform";
          outres << descr_menu << "                    " << load_type << " " << step_val;
          outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
          for ( idim=0; idim<ini.ndim; idim++ ) {
            if      ( idim==0 )
              outres << "mesh_deform-x" << "\n";
            else if ( idim==1 )
              outres << "mesh_deform-y" << "\n";
            else {
              assert( idim==2 );
              outres << "mesh_deform-z" << "\n";
            }
          }
        }
        else if ( dof_scal_vec_mat[iuknwn]==-SCALAR ) {
          nval = 1;
          data_type = 1;
          desc_comp = 1;
          descr_menu = db_name(dof_label[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres << descr_menu << "                    " << load_type << " " << step_val;
          outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
        }
        else if ( dof_scal_vec_mat[iuknwn]==-VECTOR ) {
          nval = dof_amount[iuknwn];
          data_type = 2;
          desc_comp = 1;
          if ( dof_type[iuknwn]==-MATERI_VELOCITY_INTEGRATED )
            descr_menu = "materi_velint";
          else
            descr_menu = db_name(dof_type[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres << descr_menu << "                    " << load_type << " " << step_val;
          outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
          for ( idim=0; idim<nval; idim++ ) {
            indx = iuknwn + idim*ini.nder;
            outres << db_name(dof_label[indx]) << "\n";
          }
        }
        else {
          assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
          nval = 6;
          data_type = 3;
          desc_comp = 1;
          descr_menu = db_name(dof_type[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres << descr_menu << "                    " << load_type << " " << step_val;
          outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
          for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ ) {
              indx = iuknwn + stress_indx(idim,jdim)*ini.nder;
              outres << db_name(dof_label[indx]) << "\n";
            }
          }
        }
        for ( inod=1; inod<=max_node; inod++ ) {
          outres << inod << " ";
          if ( eigen_analysis )
            node_eigen = db_dbl( NODE_EIGEN, inod, VERSION_PRINT );
          else
            node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
          if      ( print_deformation ) {
            db_get( NODE, inod, 
              coord, ldum, VERSION_PRINT );
            db_get( NODE_START_REFINED, inod, 
              coord_start_refined, ldum, VERSION_PRINT );
            for ( idim=0; idim<ini.ndim; idim++ ) {
              if ( ini.materi_displacement )
                tmp = coord[idim] + node_dof[ini.dis_indx+idim*ini.nder];
              else
                tmp = coord[idim];
              outres << tmp-coord_start_refined[idim] << " ";
            }
          }
          else if ( dof_scal_vec_mat[iuknwn]==-SCALAR ) {
            if ( eigen_analysis )
              tmp = node_eigen[ieigen*ini.nuknwn+iuknwn];
            else
              tmp = node_dof[iuknwn];
            outres << tmp;
          }
          else if ( dof_scal_vec_mat[iuknwn]==-VECTOR ) {
            n = dof_amount[iuknwn];
            for ( idim=0; idim<n; idim++ ) {
              indx = iuknwn+idim*ini.nder;
              if ( eigen_analysis )
                tmp = node_eigen[ieigen*ini.nuknwn+indx];
              else
                tmp = node_dof[indx];
              outres << tmp << " ";
            }
          }
          else {
            assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=idim; jdim<MDIM; jdim++ ) {
                indx = iuknwn + stress_indx(idim,jdim)*ini.nder;
                if ( eigen_analysis )
                  tmp = node_eigen[ieigen*ini.nuknwn+indx];
                else
                  tmp = node_dof[indx];
                outres << tmp << " ";
              }
            }
          }
          outres << "\n";
        }
        ipuknwn += nval;
        if ( ipuknwn>=ini.npuknwn ) {
          if      ( ini.materi_velocity && !print_deformation ) {
            print_deformation = 1;
          }
          else
            ready = 1;
        }
      }

      if ( !eigen_analysis && db_active_index( POST_CALCUL, 0, VERSION_NORMAL ) ) {

        post_calcul_scal_vec_mat =
          db_get_vec<long int>( POST_CALCUL_SCAL_VEC_MAT, 0 );
        length_post_calcul_scal_vec_mat = post_calcul_scal_vec_mat.size();

          // write scalars, vectors and tensors for calculated data
        icalcul = idim = ready = 0;
        while ( !ready ) {
          outname = post_calcul_name_without_extension(icalcul);
          if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
            nval = 1;
            data_type = 1;
            desc_comp = 0;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres << descr_menu << "                    " << load_type << " " << step_val;
            outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
          }
          else if ( post_calcul_scal_vec_mat[icalcul]==-VECTOR ) {
            nval = MDIM;
            data_type = 2;
            desc_comp = 1;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres << descr_menu << "                    " << load_type << " " << step_val;
            outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
            for ( idim=0; idim<MDIM; idim++ ) {
              outres << post_calcul_name(icalcul+idim) << "\n";
            }
          }
          else {
            assert( post_calcul_scal_vec_mat[icalcul]==-MATRIX );
            nval = 6;
            data_type = 3;
            desc_comp = 1;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres << descr_menu << "                    " << load_type << " " << step_val;
            outres << " " << data_type << " " << data_loc << " " << desc_comp << "\n";
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=idim; jdim<MDIM; jdim++ ) {
                indx = icalcul + stress_indx(idim,jdim)*ini.nder;
                outres << post_calcul_name(icalcul+indx) << "\n";
              }
            }
          }
          for ( inod=1; inod<=max_node; inod++ ) {
            outres << inod << " ";
            node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_PRINT );
            if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
              tmp = node_dof_calcul[icalcul];
              outres << tmp;
            }
            else if ( post_calcul_scal_vec_mat[icalcul]==-VECTOR ) {
              for ( idim=0; idim<MDIM; idim++ ) {
                indx = icalcul+idim;
                tmp = node_dof_calcul[indx];
                outres << tmp << " ";
              }
            }
            else {
              assert( post_calcul_scal_vec_mat[icalcul]==-MATRIX );
              for ( idim=0; idim<MDIM; idim++ ) {
                for ( jdim=idim; jdim<MDIM; jdim++ ) {
                  indx = icalcul + stress_indx(idim,jdim)*ini.nder;
                  tmp = node_dof_calcul[indx];
                  outres << tmp << " ";
                }
              }
            }
            outres  << "\n";
          }
          icalcul += nval;
          ready = (icalcul>=length_post_calcul_scal_vec_mat);
        }

      }

    }

  }

  delete[] dof_amount;
  delete[] dof_label;
  delete[] dof_type;
  delete[] dof_scal_vec_mat;
  delete[] nodes;
  delete[] el;

  outmesh.close();
  outbound.close();
  outres.close();
  db_version_delete( VERSION_PRINT );

  if ( swit ) pri( "Out routine PRINT_GID_5" );

  return 1;
}

