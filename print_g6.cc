/***************************************************************************
                          print_g6.cc  -  description
                             -------------------
    begin                : Thu Apr 4 2002
    copyright            : (Cl) 2002 by Jesús Torrecilla
    email                : jtorreci@unex.es
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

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

/* Comment: Jesús Torrecilla Pinero
            I have begun with just the code from Dennis, cleaning the code
						for Gid 6
*/
#include "tochnog.h"
#include "run_context.h"
#include "tn_format.h"
#include <map>
#include <utility>
#define MTYPES 12 //In print_g5.cc this is set to 10, so, no trussbeam are printed
                  //spring2 (the 12th): 1 node by default, 2 with control_print_gid_spring2 2


int print_coordinates (ofstream & outmesh)
{
  auto &ini = tn::current_run().init;
double coord_start_refined[MDIM];
long int max_node=0;
int inod,idim;

 db_highest_index( NODE, max_node, VERSION_PRINT );
 outmesh <<"# node number   coordinate_x  coordinate_y  coordinate_z"<<endl;	      		
   for ( inod=1; inod<=max_node; inod++ )
   {
	if ( db_active_index( NODE_START_REFINED, inod, VERSION_PRINT ) )
	{
 		outmesh << inod << "\t";      		
 		// control_print_gid_node_type: -node_start_refined (default), -node
 		// or -node_deformed_mesh coordinates
 		print_gid_node_coord( inod, coord_start_refined );
 		for ( idim=0; idim<ini.ndim; idim++ )
   		outmesh << coord_start_refined[idim] << "\t";      						
 		outmesh << "\n";
    	} //end if
   }	//end for	

return 1;

}


long int print_gid_6( long int task, long int icontrol )

{
  auto &ini = tn::current_run().init;
  long int gid_node=0, gid_element=0,
    inod=0, element=0, max_node=0, max_element=0, name=0, itype,
    eltype[MTYPES],
    element_group=0, length=0, idim=0, jdim=0, ipuknwn=0, iuknwn=0,
    icalcul=0, nval=0, ready=0, indx=0, eigen_analysis=0, neigen=0,
    length_post_calcul_scal_vec_mat=0,
    load_type=0, data_type=0, data_loc=0, desc_comp=0,
    n=0, swit=0, ldum=0, nnol=0, ieigen=0,
    bound_elements=0,
    nmesh=0,first_time_gid=0,
    print_deformation=0, element_empty=-NO, max_node_old=-1,
    max_element_old=-1, *old_node_numbers=NULL, *old_element_numbers=NULL,
    control_print_gid_mesh=0, 
    *dof_amount=NULL, *dof_label=NULL, *dof_type=NULL,
    *dof_scal_vec_mat=NULL,
    *nodes=NULL, *el=NULL;
  double time_current=0., control_print_gid_time=0.,
     step_val=0., tmp=0., coord[MDIM],
     coord_start_refined[MDIM],
     *node_eigen=NULL, *node_dof=NULL,
     *node_dof_calcul=NULL;
  std::string descr_menu, filename, filename_with_number, outname;
  auto &st = tn::current_run().print;

  if ( ini.ndim==1 ) return 1;

  swit = set_swit(-1,-1,"print_gid_6");
  if ( swit ) pri( "In routine PRINT_GID_6" );

  if ( task!=-YES && task!=-SEPARATE ) {
    pri( "Error detected in gid 6 printing." );
    pri( "Gid 6 printing doesn't understand ", task );
    exit_tn_on_error();
  }

  dof_amount = get_new<long int>(MUKNWN);
  dof_label = get_new<long int>(MUKNWN);
  dof_type = get_new<long int>(MUKNWN);
  dof_scal_vec_mat = get_new<long int>(MUKNWN);
  std::vector<long int> post_calcul_scal_vec_mat;
  nodes = get_new<long int>(MAXIMUM_NODE);
  el = get_new<long int>(MAXIMUM_NODE+1);

  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  if ( st.print_gid_error_file ) {
    // ERROR-EXIT-PRINT: a fresh <name>_error_flavia.* with the mesh
    first_time_gid = 1;
  }
  else if ( db_get_if_exists( CONTROL_PRINT_GID_TIME, 0, &control_print_gid_time,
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

  // the old node numbers map the print version back to the records that
  // are kept only in the normal version (node_bounded, mpc_node_number)
  db_max_index( NODE, max_node_old, VERSION_PRINT, GET );
  db_max_index( ELEMENT, max_element_old, VERSION_PRINT, GET );
  old_node_numbers = get_new<long int>( max_node_old+2 );
  old_element_numbers = get_new<long int>( max_element_old+2 );
  array_set( old_node_numbers, -1, max_node_old+2 );
  array_set( old_element_numbers, -1, max_element_old+2 );
  renumbering( VERSION_PRINT, YES, 1, 1, old_node_numbers, old_element_numbers );

  db_highest_index( NODE, max_node, VERSION_PRINT );
  db_highest_index( ELEMENT, max_element, VERSION_PRINT );
  if ( max_node<0 || max_element<0 ) {
    delete[] old_node_numbers;
    delete[] old_element_numbers;
    return 1;
  }

  // GiD output options of this control index (control_print_gid_* and the
  // global print_gid_*), print_gi.cc; nodal smoothing of the print version
  tn::GiDOptionsScope gid_options_scope;
  print_gid_options_get( icontrol, max_node, old_node_numbers,
    max_element_old+2, old_element_numbers );
  print_gid_smooth( max_node, old_node_numbers );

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
  if ( st.print_gid_error_file ) filename_with_number += "_error";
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

  /*If number of dimensions == 2 or number of dimensions == 3, anyway, the mesh
    is stored in  .flavia.msh file. The stream for this file is outmesh.
    Next, create, or open the files for postprocessing.*/
  filename = filename_with_number;
  filename += st.print_gid_error_file ? "_flavia.msh" : ".flavia.msh";
  if ( first_time_gid || task==-SEPARATE ) {
    ofstream outmesh( filename.c_str() );
    outmesh.close();
  }
  ofstream outmesh( filename.c_str(), ios::app );
  outmesh.precision(TN_PRECISION);

  filename = filename_with_number;
  filename += st.print_gid_error_file ? "_flavia.res" : ".flavia.res";
  if ( first_time_gid || task==-SEPARATE ) {
    ofstream outres( filename.c_str() );
    outres << "GiD Post Results File 1.0" <<endl;
    outres.close();
  }
  ofstream outres( filename.c_str(), ios::app );
  outres.precision(TN_PRECISION);
  outres.setf(ios::showpoint);

    /* In the original prin_g5.cc, here we determined the type of the isoparametric
       elements in mesh, but, in fact, there may be more than one type, so, in this
       .cc file, we first write all the .msh file, with all the elements and then we
       write the .res file */

int number_of_meshes=0;
eltype[0]=  -TRIA3;
eltype[1]=  -TRIA6;
eltype[2]=  -QUAD4;
eltype[3]=  -QUAD9;
eltype[4]=  -TET4;
eltype[5]=  -TET10;
eltype[6]=  -HEX8;
eltype[7]=  -HEX27;
eltype[8]=  -TRUSS;
eltype[9]=  -BEAM;
eltype[10]= -TRUSSBEAM;
eltype[11]= -SPRING2;

if(first_time_gid || task==-SEPARATE) {//prints mesh only once 
  // C209 T15 (2026-12-21): the mesh is written per (element type, element
  // group) pair, in type order, then group order, then element number.
  // The elements are sorted into these pairs in one pass; before, every
  // element was read again for each of the MTYPES * (max_group+1) pairs
  // (max_group was the highest element index with an element_group
  // record): about 7 * 10^8 database reads for 5389 elements (safety1).
  // Only the pairs with elements are visited.
  // C219 (2026-12-21): every group number is written; before, a group
  // number above that max_group was left out of the mesh without a
  // message, while its results were still written to the .flavia.res.
  std::map< std::pair<long int,long int>, std::vector<long int> >
    gid_mesh_elements;
  for ( element=1; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_PRINT ) ) continue;
    db_get( ELEMENT, element, el, length, VERSION_PRINT );
    if ( db_active_index( ELEMENT_GROUP, element, VERSION_PRINT ) )
      db_get( ELEMENT_GROUP, element, &element_group, ldum, VERSION_PRINT );
    else
      element_group = 0;
    if ( element_group<0 ) continue;
    for ( itype=0; itype<MTYPES; itype++ ) {
      if ( el[0]==eltype[itype] ) {
        gid_mesh_elements[ std::make_pair( itype, element_group ) ].
          push_back( element );
        break;
      }
    }
  }
for ( const auto &gid_mesh : gid_mesh_elements )
{
  itype = gid_mesh.first.first;
  long int igroup = gid_mesh.first.second;
{
  nmesh=0;
  for ( long int ielement=0; ielement<(long int)gid_mesh.second.size();
        ielement++ )
  {
     element = gid_mesh.second[ielement];
     {
      	db_get( ELEMENT, element, el, length, VERSION_PRINT );
      name = el[0];
      element_group = igroup;
      // control_print_gid_element_group, _element_mpc and _spring2
      if ( print_gid_element_selected( element, name, element_group,
            length-1, &el[1] ))
      {
	    element_empty=-NO;
  	    db_get_if_exists( ELEMENT_EMPTY, element, &element_empty,
    	    ldum, VERSION_PRINT );
      	if ( element_empty==-NO || element_empty==-FRONT )
      	{
         	nnol = length - 1; array_move( &el[1], nodes, nnol );         	    	
         		nmesh++;
	      	if (nmesh==1)
	      	{
	      	  //If we still haven't writen any mesh, we have to write the nodal coordinates
	      	  //just now.
           	switch (eltype[itype])
           	{
           		case -TRIA3:
           				 outmesh <<"MESH Tria-3Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Triangle Nnode 3"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
           		case -TRIA6:
              				 outmesh <<"MESH Tria-6Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Triangle Nnode 6"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
     			case -QUAD4:
           				 outmesh <<"MESH Quad-4Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Quadrilateral Nnode 4"<<endl;
			      		 outmesh <<" Coordinates" << endl;break;       						
     			case -QUAD9:
           				 outmesh <<"MESH Quad-9Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Quadrilateral Nnode 9"<<endl;
			      		 outmesh <<" Coordinates" << endl;break;
                    case -TET4:
           				 outmesh <<"MESH Tetra-3Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Tetrahedra Nnode 4"<<endl;
			      		 outmesh <<" Coordinates" << endl;break;
                    case -TET10:
           				 outmesh <<"MESH Tetra-10Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Tetrahedra Nnode 10"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;       		
                    case -HEX8:
            				 outmesh <<"MESH Hexa-8Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Hexahedra Nnode 8"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
                    case -HEX27:
             				 outmesh <<"MESH Hexa-27Gr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Hexahedra Nnode 27"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
                    case -TRUSS:
            				 outmesh <<"MESH Truss-Gr"<<igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Linear Nnode 2"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
                    case -BEAM:
           				 outmesh <<"MESH BeamGr"<<igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Linear Nnode 2"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
                    case -TRUSSBEAM:
           				 outmesh <<"MESH TrussBeamGr"<< igroup<<" dimension "<<ini.ndim;
		           		 outmesh <<" ElemType Linear Nnode 2"<<endl;
			      		 outmesh <<" Coordinates" << endl; break;
                    case -SPRING2:
                         outmesh <<"MESH Spring2Gr"<< igroup<<" dimension "<<ini.ndim;
                         if ( print_gid_spring2_nodes()==2 )
                           outmesh <<" ElemType Linear Nnode 2"<<endl;
                         else
                           outmesh <<" ElemType Point Nnode 1"<<endl;
                         outmesh <<" Coordinates" << endl; break;
			      		
			     }		
	      		if (number_of_meshes==0)
	      		{	      		
	        		  number_of_meshes=1;
	      		  print_coordinates (outmesh);
	      		 }
				outmesh <<"end coordinates" <<endl << endl;
		      	outmesh<<"Elements" <<endl;
		      	outmesh<<"# element  node_1   node_2  node_3 ... material_number	"<<endl;
	      		} //end if number_of_meshes
      	outmesh << element << "\t";
      	switch (eltype[itype])
      	{
      		case -TRIA3:
      					          outmesh << nodes[0] << "\t" << nodes[1] << "\t" << nodes[2] << "\t";break;
      		case -TRIA6:
							      outmesh << nodes[0] << "\t" << nodes[2] << "\t" << nodes[5] << "\t " <<
						                     nodes[1] << "\t" << nodes[4] << "\t" << nodes[3] << "\t"; break;
			case -QUAD4:
						          outmesh << nodes[0] << "\t" << nodes[1] << "\t" << nodes[3] << "\t" << nodes[2] << "\t";break;
			case -QUAD9:
                                  outmesh << nodes[0] << "\t" << nodes[2] << "\t" << nodes[8] << "\t" <<
                                  nodes[6] << "\t" << nodes[1] << "\t" << nodes[5] << "\t" <<
                                  nodes[7] << "\t" << nodes[3] << "\t" << nodes[4] << "\t"; break;
            case -TET4:
                                  outmesh << nodes[0] << "\t" << nodes[1] << "\t" << nodes[2] << "\t" << nodes[3] << "\t"; break;
            case -TET10:
                                  outmesh << nodes[0] << "\t" << nodes[2] << "\t" << nodes[5] << "\t" << nodes[9] << "\t";
                                  outmesh << nodes[1] << "\t" << nodes[4] << "\t" << nodes[3] << "\t";
                                  outmesh << nodes[6] << "\t" << nodes[7] << "\t" << nodes[8] << "\t"; break;
 

/*                              outmesh << nodes[0] << "\t" << nodes[1] << "\t" << nodes[2] << "\t" << nodes[3] << "\t";
                                outmesh << nodes[4] << "\t" << nodes[5] << "\t" << nodes[6] << "\t";
                                outmesh << nodes[7] << "\t" << nodes[8] << "\t" << nodes[9] << "\t"; break;
 */
            case -HEX8:
						          outmesh << nodes[0] << "\t" << nodes[1] << "\t" << nodes[3] << "\t" << nodes[2] << "\t" <<
                                  nodes[4] << "\t" << nodes[5] << "\t" << nodes[7] << "\t" << nodes[6] << "\t"; break;

               case -HEX27:
    /*in g6 by jesus, wrong order
							  outmesh << nodes[0]  << "\t" << nodes[2]  << "\t" << nodes[8]  << "\t" << nodes[6]  << "\t";
							  outmesh << nodes[18] << "\t" << nodes[20] << "\t" << nodes[26] << "\t" << nodes[24] << "\t";
                              outmesh << nodes[1]  << "\t" << nodes[5]  << "\t" << nodes[7]  << "\t" << nodes[3]  << "\t";
                              outmesh << nodes[9]  << "\t" << nodes[11] << "\t" << nodes[17] << "\t" << nodes[15] << "\t";
                              outmesh << nodes[19] << "\t" << nodes[23] << "\t" << nodes[25] << "\t" << nodes[22] << "\t";
                              outmesh << nodes[4] ;
                              outmesh << nodes[10] << "\t" << nodes[14] << "\t" << nodes[16] << "\t" << nodes[12] << "\t";
                              outmesh << nodes[22] << "\t" << nodes[13] << "\t" ;break;
			*/
                    outmesh << nodes[20] << " " << nodes[26] << " " << nodes[24] << " " << nodes[18] << " " ;
                    outmesh << nodes[2]  << " " << nodes[8]  << " " << nodes[6]  << " " << nodes[0]  << " " ;
                    outmesh << nodes[23] << " " << nodes[25] << " " << nodes[21] << " " << nodes[19] << " " ;
                    outmesh << nodes[11] << " " << nodes[17] << " " << nodes[15] << " " << nodes[9]  << " " ;
                    outmesh << nodes[5]  << " " << nodes[7]  << " " << nodes[3]  << " " << nodes[1]  << " " ;
                    outmesh << nodes[22] << " " << nodes[14] << " " << nodes[16] << " " << nodes[12] << " " ;
                    outmesh << nodes[10] << " " << nodes[4]  << " " << nodes[13] << " "; break;

            case -TRUSS:
			                         outmesh << nodes[0] << "\t" << nodes[1] << "\t"; break;
            case -BEAM:
			                         outmesh << nodes[0] << "\t" << nodes[1] << "\t"; break;
			case -TRUSSBEAM:
			                         outmesh << nodes[0] << "\t" << nodes[1] << "\t"; break;
            case -SPRING2:
                                 outmesh << nodes[0] << "\t";
                                 if ( print_gid_spring2_nodes()==2 )
                                   outmesh << nodes[1] << "\t";
                                 break;
	
      	}
    	     outmesh << element_group << endl;
      	}
      }
	}
   }
 if (nmesh)  outmesh << "end elements" << endl;
}
}
  // slip surfaces of control_safety_slip (manual Professional 6.310)
  // the slip surfaces and the post points number their nodes and elements
  // after the mesh, in this order
  gid_node = max_node; gid_element = max_element;
  safety_slip_print_gid_mesh( outmesh, gid_node, gid_element );
  print_gid_post_point_mesh( outmesh, gid_node, gid_element );
  // Gauss points of the element results (control_print_gid_group, ...)
  print_gid_gauss_points( outres, max_element );
}//end first time gid

  if ( bound_elements )
    filename = "lines.bon";
  else
    filename = "tn.tmp";
  if ( first_time_gid ) {
    ofstream outbound( filename.c_str() );
    outbound.close();
  }
  ofstream outbound( filename.c_str(), ios::app );


    // tendon connectivity. We have to rewrite this.

    // Writing of the results. Stream outres.

  load_type = 1; //For timestep analysis in old postprocess format
  data_loc = 1;  //On Nodes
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
        // control_print_gid_dof: a field that is not selected is skipped;
        // the stream ignores the output while it is in the fail state
        // (cleared after End Values)
        if ( !print_deformation && !print_gid_dof_selected( dof_type[iuknwn] ) )
          outres.setstate( ios::failbit );
        if      ( print_deformation )
        {
        	outres <<"Result "<<"\"mesh deform\""<<"\t"<<"\"Load Analysis\"";
        	outres <<"\t"<<step_val<<"\t Vector  OnNodes"<<endl;
        	outres << "ComponentNames ";
            nval = ini.ndim;
            data_type = 2;
            desc_comp = 1;
        for ( idim=0; idim<ini.ndim; idim++ )
          {
            if      ( idim==0 )
              outres << "\"mesh_deform-x\"" << ", ";
            else if ( idim==1 )
              outres << "\"mesh_deform-y\"" << ", ";
            else
                {
              assert( idim==2 );
              outres << "\"mesh_deform-z\"" << ", ";
                }
          }
          outres << endl;
        }
        else if ( dof_scal_vec_mat[iuknwn]==-SCALAR )
        {
          nval = 1;
          data_type = 1;
          desc_comp = 1;
          descr_menu = db_name(dof_label[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres <<"Result  \""<<descr_menu<<"\"     \""<<"Load Analysis"<< "\" \t"<<step_val<<" Scalar OnNodes"<<endl;
        }
        else if ( dof_scal_vec_mat[iuknwn]==-VECTOR )
        {
          nval = dof_amount[iuknwn];
          data_type = 2;
          desc_comp = 1;
          if ( dof_type[iuknwn]==-MATERI_VELOCITY_INTEGRATED )
            descr_menu = "materi_velint";
          else
            descr_menu = db_name(dof_type[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres <<"Result  \""<<descr_menu<<"\" \t  \""<<"Load Analysis"<< "\" \t"<<step_val<<" Vector OnNodes"<<endl;
          outres <<"ComponentNames ";
          for ( idim=0; idim<nval; idim++ )
          {
            indx = iuknwn + idim*ini.nder;
            outres << "\""<<db_name(dof_label[indx]) <<"\" ";
            if (idim!=(nval-1)) outres <<",  "; else outres <<endl;
          }
        }
        else
        {
          assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
          nval = 6;
          data_type = 3;
          desc_comp = 1;
          descr_menu = db_name(dof_type[iuknwn]);
          tn::shorten( descr_menu, 15 );
          outres <<"Result  \""<<descr_menu<<"\"     \""<<"Load Analysis"<< "\" \t"<<step_val<<" Matrix OnNodes"<<endl;
          outres <<"ComponentNames " ;
          //First, main diagonal, and then the rest of diagonals going down
           for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ )
            {
              indx = iuknwn + stress_indx(jdim,jdim-idim)*ini.nder;
              outres << "\""<<db_name(dof_label[indx])<<"\", \t";
            }
          }
        }
        outres << endl;
        outres <<"Values"<<endl;
        for ( inod=1; inod<=max_node; inod++ ) {
          outres << inod << "\t";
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
              outres << tmp-coord_start_refined[idim] << "\t";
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
              outres << tmp << "\t";
            }
          }
          else {
            assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=idim; jdim<MDIM; jdim++ ) {
                indx = iuknwn + stress_indx(jdim,jdim-idim)*ini.nder;
                if ( eigen_analysis )
                  tmp = node_eigen[ieigen*ini.nuknwn+indx];
                else
                  tmp = node_dof[indx];
                outres << tmp << "\t";
              }
            }
          }
          outres << endl;
        }
        outres <<"End Values" <<endl;
        outres.clear();
        ipuknwn += nval;
        if ( ipuknwn>=ini.npuknwn ) {
          // control_print_gid_other -no: no mesh deform
          if      ( ini.materi_velocity && !print_deformation && print_gid_other() ) {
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
          // control_print_gid_dof_calcul: skip a post field not selected
          if ( !print_gid_post_selected( icalcul ) )
            outres.setstate( ios::failbit );
          if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
            nval = 1;
            data_type = 1;
            desc_comp = 0;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres <<"Result  \""<<descr_menu<<"\"     \""<<"Load Analysis"<< "\" \t"<<step_val<<" Scalar OnNodes"<<endl;
          }
          else if ( post_calcul_scal_vec_mat[icalcul]==-VECTOR ) {
            nval = MDIM;
            data_type = 2;
            desc_comp = 1;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres <<"Result  \""<<descr_menu<<"\"     \""<<"Load Analysis"<< "\"\t"<<step_val<<" Vector OnNodes"<<endl;
            outres <<"ComponentNames " ;
            for ( idim=0; idim<MDIM; idim++ ) {
              outres << "\""<<post_calcul_name(icalcul+idim)<<"\", \t";
            }
          }
          else {
            assert( post_calcul_scal_vec_mat[icalcul]==-MATRIX );
            nval = 6;
            data_type = 3;
            desc_comp = 1;
            (void)load_type; (void)data_type; (void)data_loc; (void)desc_comp;
            descr_menu = outname;
            tn::shorten( descr_menu, 15 );
            outres <<"Result  \""<<descr_menu<<"\"     \""<<"Load Analysis"<< "\"\t"<<step_val<<" Matrix OnNodes"<<endl;
            outres <<"ComponentNames " ;
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=idim; jdim<MDIM; jdim++ ) {
                indx = icalcul + stress_indx(jdim,jdim-idim)*ini.nder;
                outres << "\""<<post_calcul_name(icalcul+idim)<<"\", \t";
              }
            }
          }
          outres <<endl<<"Values "<<endl;
          for ( inod=1; inod<=max_node; inod++ ) {
            outres << inod << "\t";
            node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_PRINT );
            if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
              tmp = node_dof_calcul[icalcul];
              outres << tmp;
            }
            else if ( post_calcul_scal_vec_mat[icalcul]==-VECTOR ) {
              for ( idim=0; idim<MDIM; idim++ ) {
                indx = icalcul+idim;
                tmp = node_dof_calcul[indx];
                outres << tmp << "\t";
              }
            }
            else {
              assert( post_calcul_scal_vec_mat[icalcul]==-MATRIX );
              for ( idim=0; idim<MDIM; idim++ ) {
                for ( jdim=idim; jdim<MDIM; jdim++ ) {
                  indx = icalcul + stress_indx(jdim,jdim-idim)*ini.nder;
                  tmp = node_dof_calcul[indx];
                  outres << tmp << "\t";
                }
              }
            }
            outres  << endl;
          }
          outres <<"End Values "<<endl;
          outres.clear();
          icalcul += nval;
          ready = (icalcul>=length_post_calcul_scal_vec_mat);
        }

      }

    }

    // control_print_gid_coord, _group, _truss_vector, _beam_vectors
    print_gid_coord_result( outres, step_val, max_node );
    print_gid_element_results( outres, step_val, max_element );

  }

  if ( !eigen_analysis )
    safety_slip_print_gid_results( outres, time_current, max_node );

  delete[] dof_amount;
  delete[] dof_label;
  delete[] dof_type;
  delete[] dof_scal_vec_mat;
  delete[] nodes;
  delete[] el;
  delete[] old_node_numbers;
  delete[] old_element_numbers;
  print_gid_options_free();

  outmesh.close();
  outres.close();
  db_version_delete( VERSION_PRINT );

  if ( swit ) pri( "Out routine PRINT_GID_6" );

  return 1;
}





