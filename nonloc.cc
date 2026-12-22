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
#include <vector>
#include <algorithm>
// per-point stride of the ELEMENT_NONLOCAL* records (nonlocal_set).
// nonlocal_softvar_stride moved to tn::SerialState::nonloc (serial_state.h,
// P3.4).


void nonlocal_set( void )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.nonloc;
  long int i=0, jn=0, inod=0, jnod=0, kn=0, knod=0, ldum=0, 
    length=0, length_node_node=0, max_node=0, nnonlocal=0, 
    swit=0, *node_node=NULL,
    *element_nonlocal=NULL, max_element=0, ielem=0, kelem=0, ipoint_ielem=0, npoint_ielem=0,
    ipoint_kelem=0, npoint_kelem=0, *element_nonlocal_ipoint=NULL, kelem_nonloc=1, ielem_nonloc=1;
  double x=0., normal_distribution=0., distance=0., 
    options_nonlocal=0., total_weight=0., 
    icoord[MDIM], kcoord[MDIM], work[MDIM], 
    bell_function=0,
    *element_nonlocal_weight=NULL, 
    *nonlocal_ielem_info=NULL, *nonlocal_kelem_info=NULL, kelem_ipoint_volume=0;

  if ( ini.materi_plasti_f_nonlocal ) {
    swit = set_swit(-1,-1,"nonlocal_set");
    if ( swit ) pri( "In routine NONLOCAL_SET" );

    // C164 (2026-12-09): the neighbour lists are built in growing vectors
    // and the NODE_NONLOCAL / NODE_NONLOCAL_WEIGHT record length is set to
    // the largest list found (db_data_length_put, as NODE_NODE in
    // node.cc). Before, a fixed NONLOCAL_ITEM_SIZE (160) buffer stopped
    // dense meshes with "NONLOCAL_ITEM_SIZE in tochnog.h too small".
    length = db_data_length(NODE_NODE);
    std::vector<long int> node_node_own( std::max( length, 1L ) );
    node_node = node_node_own.data();
    db_delete( NODE_NONLOCAL, VERSION_NORMAL );
    db_delete( NODE_NONLOCAL_WEIGHT, VERSION_NORMAL );
    db_max_index( NODE, max_node, VERSION_NORMAL, GET );
    db_get_if_exists( OPTIONS_NONLOCAL, 0, &options_nonlocal, ldum );
    if(scalar_dabs(ini.options_nonlocal_softvar)>0) options_nonlocal=ini.options_nonlocal_softvar;

    std::vector< std::vector<long int> > nl_nodes( max_node+1 );
    std::vector< std::vector<double> > nl_weights( max_node+1 );
    std::vector<char> nl_member( max_node+1, 0 );
    long int nl_max = 1;
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
          // search for neighbours of node inod
        std::vector<long int> &nl = nl_nodes[inod];
        std::vector<double> &nw = nl_weights[inod];
        db_get( NODE, inod, icoord, ldum );
        nl.push_back( inod );
        nw.push_back( 1. );
        nl_member[inod] = 1;
          // breadth-first over the node connectivity: every node added is
          // expanded once (same set as the legacy repeated sweep)
        for ( jn=0; jn<(long int)nl.size(); jn++ ) {
          jnod = nl[jn];
          db_get( NODE_NODE, jnod, node_node, length_node_node );
          for ( kn=0; kn<length_node_node; kn++ ) {
            knod = labs(node_node[kn]);
            if ( nl_member[knod] ) continue;
              // add this node knod to inod list if its distance is small enough
            db_get( NODE, knod, kcoord, ldum );
            distance = array_distance( icoord, kcoord, work, ini.ndim );
            if ( distance<=options_nonlocal ) {
              nl.push_back( knod );
              nl_member[knod] = 1;
              x = 2.*distance/options_nonlocal;
              normal_distribution = (1./(sqrt(2.*PIRAD))) * exp(-x*x/(2.));
              nw.push_back( normal_distribution );
            }
          }
        }
        for ( jn=0; jn<(long int)nl.size(); jn++ ) nl_member[nl[jn]] = 0;
          // normalize the weight factors to 1
        total_weight = 0.;
        for ( i=0; i<(long int)nw.size(); i++ ) total_weight += nw[i];
        assert( total_weight!=0. );
        for ( i=0; i<(long int)nw.size(); i++ ) nw[i] /= total_weight;
        if ( (long int)nl.size()>nl_max ) nl_max = nl.size();
      }
    }
    db_data_length_put( NODE_NONLOCAL, nl_max );
    db_data_length_put( NODE_NONLOCAL_WEIGHT, nl_max );
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
        nnonlocal = nl_nodes[inod].size();
        db_put( NODE_NONLOCAL, inod, &nl_nodes[inod][0], 
          nnonlocal );
        db_put( NODE_NONLOCAL_WEIGHT, inod, &nl_weights[inod][0], 
          nnonlocal );
      }
    }
    if ( swit ) pri( "Out routine NONLOCAL_SET" );
  }

/****************Averages values directly in integration points************************/
/*                    Programmed by D.Masin@city.ac.uk                                */
	
  if ( ini.materi_plasti_softvar_nonlocal && scalar_dabs(ini.options_nonlocal_softvar)>TINY) {
    tn::out()<<"Set nonlocal weights"<<endl;
    swit = set_swit(-1,-1,"nonlocal_set");
    if ( swit ) pri( "In routine NONLOCAL_SET" );
    if(ini.options_element_dof != -YES) {
    	tn::out()<<"Please set 'options_element_dof -yes' for nonlocal calculation"<<endl;
	exit_tn( -YES ); 
    }

    long int length_nei=1+ini.npointmax*ini.ndim+ini.npointmax+2;
    std::vector<double> nonlocal_ielem_info_own( length_nei ),
      nonlocal_kelem_info_own( length_nei );
    nonlocal_ielem_info = nonlocal_ielem_info_own.data();
    nonlocal_kelem_info = nonlocal_kelem_info_own.data();
    db_delete( ELEMENT_NONLOCAL, VERSION_NORMAL );
    db_delete( ELEMENT_NONLOCAL_IPOINT, VERSION_NORMAL );
    db_delete( ELEMENT_NONLOCAL_WEIGHT, VERSION_NORMAL );
    db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );

    ini.find_nonlocal_weights=1;
    element_loop();	//fills nonlocal_element_info
    ini.find_nonlocal_weights=0;

    // C164 (2026-12-09): the neighbours of every integration point are
    // collected in growing vectors and the per-point stride of the
    // ELEMENT_NONLOCAL* records is the largest list found (before: a fixed
    // NONLOCAL_ITEM_SIZE 160 that stopped dense meshes)
    struct nl_entry { long int elem, ipoint; double weight; };
    std::vector< std::vector< std::vector<nl_entry> > > nl_list( max_element+1 );
    long int nl_stride = 1;
    for ( ielem=0; ielem<=max_element; ielem++ ) {
     if ( db_active_index( ELEMENT, ielem, VERSION_NORMAL )) {
      db_get( NONLOCAL_ELEMENT_INFO, ielem, nonlocal_ielem_info, 
 	length_nei );		
      npoint_ielem=(long int)nonlocal_ielem_info[0];
      ielem_nonloc=(long int)nonlocal_ielem_info[length_nei-1];
      if(ielem_nonloc) {
       nl_list[ielem].resize( npoint_ielem );
       for ( ipoint_ielem=0; ipoint_ielem<npoint_ielem; ipoint_ielem++ ) {
        // search for neighbours of integration point ipoint
        for(int idim=0; idim<ini.ndim; idim++) 
	    icoord[idim]=nonlocal_ielem_info[1+ipoint_ielem*ini.ndim+idim];
        std::vector<nl_entry> &nl = nl_list[ielem][ipoint_ielem];
           // loop over all elements
        for ( kelem=0; kelem<=max_element; kelem++ ) {
	  if ( db_active_index( ELEMENT, kelem, VERSION_NORMAL )) {
	    db_get( NONLOCAL_ELEMENT_INFO, kelem, nonlocal_kelem_info, 
	     length_nei );		
            npoint_kelem=(long int)nonlocal_kelem_info[0];
            kelem_nonloc=(long int)nonlocal_kelem_info[length_nei-1];
	    if(kelem_nonloc) {
              for ( ipoint_kelem=0; ipoint_kelem<npoint_kelem; ipoint_kelem++ ) {
	        for(int idim=0; idim<ini.ndim; idim++) 
		    kcoord[idim]=nonlocal_kelem_info[1+ipoint_kelem*ini.ndim+idim];
	        kelem_ipoint_volume=nonlocal_kelem_info[1+npoint_kelem*ini.ndim+ipoint_kelem];
                distance = array_distance( icoord, kcoord, work, ini.ndim );
                if ( distance<=ini.options_nonlocal_softvar ) {
		    // I use bell-shaped function with bounded support
       	          if(distance>=0 && distance<=ini.options_nonlocal_softvar)
		    bell_function=scalar_power((1-((distance*distance)/
		    	(ini.options_nonlocal_softvar*ini.options_nonlocal_softvar))) ,2);
 		  else bell_function=0;
		  if(distance==0) {	// If integration points same coordinate, take only the actual one
			if (ielem==kelem && ipoint_ielem==ipoint_kelem) bell_function=1;
			else bell_function=0;
		  }
                  nl_entry e = { kelem, ipoint_kelem,
                    bell_function*kelem_ipoint_volume };
                  nl.push_back( e );
		}
              }
	    }
          }
	}
        if ( (long int)nl.size()>nl_stride ) nl_stride = nl.size();
       }
      }
     }
    }
    long int length_nonloc=nl_stride*ini.npointmax;
    db_data_length_put( ELEMENT_NONLOCAL, length_nonloc );
    db_data_length_put( ELEMENT_NONLOCAL_IPOINT, length_nonloc );
    db_data_length_put( ELEMENT_NONLOCAL_WEIGHT, length_nonloc );
    st.nonlocal_softvar_stride = nl_stride;
    std::vector<long int> element_nonlocal_own( length_nonloc ),
      element_nonlocal_ipoint_own( length_nonloc );
    std::vector<double> element_nonlocal_weight_own( length_nonloc );
    element_nonlocal = element_nonlocal_own.data();
    element_nonlocal_ipoint = element_nonlocal_ipoint_own.data();
    element_nonlocal_weight = element_nonlocal_weight_own.data();
      // write the records, the weights normalized to 1 per point
    for ( ielem=0; ielem<=max_element; ielem++ ) {
     if ( db_active_index( ELEMENT, ielem, VERSION_NORMAL )) {
      array_set( element_nonlocal, -10, length_nonloc );
      array_set( element_nonlocal_ipoint, -10, length_nonloc );
      array_set( element_nonlocal_weight, -10, length_nonloc );
      for ( ipoint_ielem=0; ipoint_ielem<(long int)nl_list[ielem].size();
            ipoint_ielem++ ) {
        std::vector<nl_entry> &nl = nl_list[ielem][ipoint_ielem];
        total_weight = 0.;
        for ( i=0; i<(long int)nl.size(); i++ ) total_weight += nl[i].weight;
        assert( total_weight!=0. );
        for ( i=0; i<(long int)nl.size(); i++ ) {
          element_nonlocal[ipoint_ielem*nl_stride+i] = nl[i].elem;
          element_nonlocal_ipoint[ipoint_ielem*nl_stride+i] = nl[i].ipoint;
          element_nonlocal_weight[ipoint_ielem*nl_stride+i] =
            nl[i].weight/total_weight;
        }
      }
      db_put( ELEMENT_NONLOCAL, ielem, element_nonlocal, 
        length_nonloc );
      db_put( ELEMENT_NONLOCAL_IPOINT, ielem, element_nonlocal_ipoint, 
        length_nonloc );
      db_put( ELEMENT_NONLOCAL_WEIGHT, ielem, element_nonlocal_weight, 
        length_nonloc );
     }
    }
    if ( swit ) pri( "Out routine NONLOCAL_SET" );

    tn::out()<<"Nonlocal weights ready"<<endl<<endl;
  }
}

void calc_nonlocal_softvar() {
  auto &ini = tn::current_run().init;

  auto &st = tn::current_run().serial.nonloc;
/****************Averages values directly in integration points************************/
/*                    Programmed by D.Masin@city.ac.uk                                */

  long int jn=0, swit=0, idum[1],
    *element_nonlocal=NULL, max_element=0, ipoint_ielem=0, npoint_ielem=0,
    ielem_nonloc=0, jelem_nonloc=0,
    *element_nonlocal_ipoint=NULL, ielem=0, jelem=0, jelem_ipoint;
  double *ielem_dof=NULL, *jelem_dof=NULL,
    *element_nonlocal_weight=NULL, *nonlocal_jelem_info=NULL,
    *nonlocal_ielem_info=NULL;

  if ( ini.materi_plasti_softvar_nonlocal && scalar_dabs(ini.options_nonlocal_softvar)>TINY) {
    long int length_nei=1+ini.npointmax*ini.ndim+ini.npointmax+2;
    long int nl_stride = st.nonlocal_softvar_stride;
    long int length_nonloc=nl_stride*ini.npointmax;
    long int mnolnuknwn=ini.npointmax*ini.nuknwn, len_ielem_dof=mnolnuknwn,
      len_jelem_dof=mnolnuknwn;
    swit = set_swit(-1,-1,"calc_nonlocal_softvar");
    if ( swit ) pri( "In routine CALC_NONLOCAL_SOFTVAR" );

    // C209 T8: work arrays owned by vectors; the -10 fill marks "no
    // record", the others start at zero
    std::vector<long int> element_nonlocal_own( length_nonloc, -10 ),
      element_nonlocal_ipoint_own( length_nonloc, -10 );
    std::vector<double> element_nonlocal_weight_own( length_nonloc, -10. ),
      ielem_dof_own( std::max( ini.npointmax*ini.nuknwn, 1L ) ),
      jelem_dof_own( std::max( ini.npointmax*ini.nuknwn, 1L ) ),
      nonlocal_ielem_info_own( length_nei ),
      nonlocal_jelem_info_own( length_nei );
    element_nonlocal = element_nonlocal_own.data();
    element_nonlocal_ipoint = element_nonlocal_ipoint_own.data();
    element_nonlocal_weight = element_nonlocal_weight_own.data();
    ielem_dof = ielem_dof_own.data();
    jelem_dof = jelem_dof_own.data();
    nonlocal_ielem_info = nonlocal_ielem_info_own.data();
    nonlocal_jelem_info = nonlocal_jelem_info_own.data();
    db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );

    for ( ielem=0; ielem<=max_element; ielem++ ) {
     if ( db_active_index( ELEMENT, ielem, VERSION_NORMAL )) {
        db_get( NONLOCAL_ELEMENT_INFO, ielem, nonlocal_ielem_info, 
          length_nei );	
	ielem_nonloc=(long int)nonlocal_ielem_info[length_nei-1];

        if(ielem_nonloc) {
          db_get( ELEMENT_NONLOCAL, ielem, element_nonlocal, 
            length_nonloc );	
          db_get( ELEMENT_NONLOCAL_IPOINT, ielem, element_nonlocal_ipoint, 
            length_nonloc );
          db_get( ELEMENT_NONLOCAL_WEIGHT, ielem, element_nonlocal_weight, 
            length_nonloc );
          // F5 T2 V5: the record holds npoint*nuknwn values of its own
          // element; keep the ielem and jelem lengths apart
          len_ielem_dof = mnolnuknwn;
          db_get( ELEMENT_INTPNT_DOF, ielem, ielem_dof, len_ielem_dof, VERSION_NEW );		
          npoint_ielem=(long int)nonlocal_ielem_info[0];	
          for ( ipoint_ielem=0; ipoint_ielem<npoint_ielem; ipoint_ielem++ ) {
            ielem_dof[ini.nuknwn*ipoint_ielem+ini.svnonloc_indx] = 0.;
            for ( jn=ipoint_ielem*nl_stride; jn<(ipoint_ielem+1)*nl_stride; jn++ ) {
               jelem = element_nonlocal[jn];
	       if(jelem>-5) { //jelem==-10 -- no record
                 db_get( NONLOCAL_ELEMENT_INFO, jelem, nonlocal_jelem_info, 
                   length_nei );	

   	         jelem_nonloc=(long int)nonlocal_jelem_info[1+ini.npointmax*ini.ndim+ini.npointmax];

	         if(jelem_nonloc) {// not used if sv_loc not filled->elem. delete, non-nonlocal groups...
   	            jelem_ipoint = element_nonlocal_ipoint[jn];
        	    len_jelem_dof = mnolnuknwn;
        	    db_get( ELEMENT_INTPNT_DOF, jelem, jelem_dof, len_jelem_dof, VERSION_NEW );		
	            ielem_dof[ini.nuknwn*ipoint_ielem+ini.svnonloc_indx] += 
		        element_nonlocal_weight[jn] * jelem_dof[ini.nuknwn*jelem_ipoint+ini.svloc_indx];  
		 }
	       }
	    }	 
	  }
          // C25: only an averaged element is written back; before, an
          // element with ielem_nonloc 0 got the previous element's values
          db( ELEMENT_INTPNT_DOF, ielem, idum, ielem_dof, len_ielem_dof, VERSION_NEW, PUT );
	}
      }
    }
    if ( swit ) pri( "Out routine NONLOCAL_APPLY" );
  }
}

void nonlocal_apply( void )

{
  auto &ini = tn::current_run().init;
  long int jn=0, inod=0, jnod=0, nnonlocal=0, max_node=0,
    swit=0, *node_nonlocal=NULL;
  double *node_nonlocal_weight=NULL, 
    *inode_dof=NULL, *jnode_dof=NULL;

  if ( ini.materi_plasti_f_nonlocal ) {
    swit = set_swit(-1,-1,"nonlocal_apply");
    if ( swit ) pri( "In routine NONLOCAL_APPLY" );

    std::vector<long int> node_nonlocal_own(
      std::max( db_data_length(NODE_NONLOCAL), 1L ) );
    std::vector<double> node_nonlocal_weight_own(
      std::max( db_data_length(NODE_NONLOCAL_WEIGHT), 1L ) );
    node_nonlocal = node_nonlocal_own.data();
    node_nonlocal_weight = node_nonlocal_weight_own.data();
    db_max_index( NODE, max_node, VERSION_NORMAL, GET );
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
        db_get( NODE_NONLOCAL, inod, node_nonlocal, 
          nnonlocal );
        db_get( NODE_NONLOCAL_WEIGHT, inod, node_nonlocal_weight, 
          nnonlocal );
        inode_dof = db_dbl( NODE_DOF, inod, VERSION_NEW );
        inode_dof[ini.fn_indx] = 0.;
        for ( jn=0; jn<nnonlocal; jn++ ) {
          jnod = node_nonlocal[jn];
          jnode_dof = db_dbl( NODE_DOF, jnod, VERSION_NEW );
          inode_dof[ini.fn_indx] += node_nonlocal_weight[jn] * jnode_dof[ini.f_indx];  
        }
      }
    }
    if ( swit ) pri( "Out routine NONLOCAL_APPLY" );
  }
}
