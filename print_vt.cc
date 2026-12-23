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

#include <filesystem>
#include <system_error>

namespace {

[[noreturn]] void vtk_error_stop(const std::string &filename)
{
  std::error_code error;
  const std::uintmax_t size = std::filesystem::file_size(filename, error);
  if (error) tn::fatal(TN_EXIT_STATUS);
  tn::fatal_partial_file(TN_EXIT_STATUS, filename,
    static_cast<unsigned long long>(size));
}

} // namespace

// an element is "empty" when its ELEMENT_EMPTY record is -YES (computed by
// the solver for materi_diffusion / materi_density); the print_g5 pattern
// counts an element as present when the record is -NO or -FRONT.
static long int vtk_element_is_empty( long int element )

{
  long int element_empty = -NO, ldum=0;

  db_get_if_exists( ELEMENT_EMPTY, element, &element_empty, ldum,
    VERSION_PRINT );
  return ( element_empty==-YES );
}

// A continuum quad6, prism15, prism18 or prism12: VTK has them as native
// cells, type 30 VTK_QUADRATIC_LINEAR_QUAD, type 26 VTK_QUADRATIC_WEDGE,
// type 32 VTK_BIQUADRATIC_QUADRATIC_WEDGE and type 31
// VTK_QUADRATIC_LINEAR_WEDGE. An element of an interface group is not one
// of them and stays an illegal type.
static long int vtk_quadratic_cell( long int element, long int name )

{
  long int element_group=0, ldum=0;

  if ( name!=-QUAD6 && name!=-PRISM15 && name!=-PRISM18 &&
       name!=-PRISM12 ) return 0;
  db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum, VERSION_PRINT );
  return !db_active_index( GROUP_INTERFACE, element_group, VERSION_NORMAL );
}

void print_vtk( long int icontrol, long int task )

{
  auto &ini = tn::current_run().init;
  long int inod=0, element=0, max_node=0, max_element=0, nnol=0, 
    name=0, length=0, i=0, idim=0, jdim=0, ipuknwn=0, iuknwn=0, 
    icalcul=0, ready=0, indx=0, nval=0, length_cells=0,
    length_post_calcul_scal_vec_mat=0,
    calcul_unknown=0, calcul_operat=0, swit=0, ldum=0, 
    nvtk_dof=0, nvtk_dof_calcul=0, ifilter=0, print_field=1,
    vtk_coord=-YES, vtk_empty=-YES, vtk_node_method=-NODE_START_REFINED,
    vtk_other=-YES, vtk_group=-YES, ncell=0, element_group=0,
    idum[1], *dof_label=NULL, *dof_type=NULL, *dof_scal_vec_mat=NULL, 
    *nodes=NULL, *el=NULL, 
    *node_bounded=NULL, *print_post_field=NULL;
  double ddum[1], coord[MDIM], *node_dof=NULL, *node_dof_calcul=NULL;
  std::string outputname, filename;
  auto &st = tn::current_run().print;

  swit = set_swit(-1,-1,"print_vtk");
  if ( swit ) pri( "In routine PRINT_VTK" );

  // control_print_vtk_dof: only the listed solution fields are written
  // (e.g. -condif_temperature, -materi_velocity, ...); -none -> nothing.
  std::vector<long int> vtk_dof =
    db_get_vec_if_exists<long int>( CONTROL_PRINT_VTK_DOF, icontrol );
  nvtk_dof = vtk_dof.size();

  // control_print_vtk_coord (6.340): -yes (default) adds the point field
  // VECTORS coord (the stored node coordinates); -no drops only that field,
  // POINTS is always written (= Professional 02-08-2026, C98). The global
  // print_vtk_coord (6.1000) is the default of the control record.
  vtk_coord = print_option( PRINT_VTK_COORD, CONTROL_PRINT_VTK_COORD,
    icontrol, -YES );
  // control_print_vtk_empty (6.343): -yes (default) includes empty
  // elements; -no skips the elements whose ELEMENT_EMPTY record is -YES
  // (pattern print_g5.cc: element_empty==-NO || -FRONT -> not empty).
  db_get_if_exists( CONTROL_PRINT_VTK_EMPTY, icontrol, &vtk_empty, ldum );
  // control_print_vtk_node_method (6.345): which node coordinates are
  // written - -node (stored coordinates), -node_start_refined (default:
  // NODE_START_REFINED when available, stored coordinates otherwise) or
  // -node_deformed_mesh (stored coordinates + nodal displacement).
  // The global print_vtk_node_type (6.1002) is the default of the
  // control record (2026 name control_print_vtk_node_type).
  vtk_node_method = print_option( PRINT_VTK_NODE_TYPE,
    CONTROL_PRINT_VTK_NODE_METHOD, icontrol, -NODE_START_REFINED );
  // print_vtk_group (6.1001, default -yes): element group of every cell
  // as the CELL_DATA field element_group (= Professional 02-08-2026).
  vtk_group = print_option( PRINT_VTK_GROUP, -1, -1, -YES );
  // control_print_vtk_other (6.346): -yes (default) also writes the
  // "other" fields (boundary conditions, mesh deformation - see the
  // partial subset documented in manual-developer); -no omits them.
  db_get_if_exists( CONTROL_PRINT_VTK_OTHER, icontrol, &vtk_other, ldum );
  // control_print_vtk_dof_calcul (6.342): only the listed post fields are
  // written; -none -> no post field; without the record all post fields.
  std::vector<long int> vtk_dof_calcul =
    db_get_vec_if_exists<long int>( CONTROL_PRINT_VTK_DOF_CALCUL, icontrol );
  nvtk_dof_calcul = vtk_dof_calcul.size();

  dof_label = get_new<long int>(MUKNWN);
  dof_type = get_new<long int>(MUKNWN);
  dof_scal_vec_mat = get_new<long int>(MUKNWN);
  std::vector<long int> post_calcul_scal_vec_mat, post_calcul_unknown_operat;
  nodes = get_new<long int>(MAXIMUM_NODE);
  el = get_new<long int>(MAXIMUM_NODE+1);

  db_version_copy( VERSION_NORMAL, VERSION_PRINT );
  renumbering( VERSION_PRINT, NO, 0, 0, idum, idum );
  db_highest_index( NODE, max_node, VERSION_PRINT );
  db_highest_index( ELEMENT, max_element, VERSION_PRINT );
  if ( max_element<0 ) return;

  // file name (= Professional 02-08-2026, C99): -yes and the end of the
  // run (print_vtk_calculation, icontrol -1) overwrite <base>.vtk;
  // -separate_index writes <base>_<icontrol, 3 digits>.vtk and
  // -separate_sequential <base>_<print counter, 4 digits>.vtk. The manual
  // (6.339) names them <base><index>.vtk / <base><counter>.vtk: class A
  // row VTK-TECPLOT-NAMES.
  if      ( task==-SEPARATE_INDEX && icontrol>=0 )
    filename = tn::capped( tn::format( "%s_%03ld.vtk", ini.data_file_base, icontrol ), MCHAR );
  else if ( task==-SEPARATE_SEQUENTIAL && icontrol>=0 ) {
    filename = tn::capped( tn::format( "%s_%04ld.vtk", ini.data_file_base,
      st.vtk_sequential++ ), MCHAR );
  }
  else
    filename = tn::capped( tn::format( "%s.vtk", ini.data_file_base ), MCHAR );
  ofstream outvtk( filename.c_str() );
  outvtk.precision(TN_PRECISION);

  outvtk << "# vtk DataFile Version 2.0\n";
  outvtk << "Calculation " << ini.data_file_base << "\n";
  outvtk << "ASCII\n\n";

  outvtk << "DATASET UNSTRUCTURED_GRID\n\n";

  {
    outvtk << "POINTS " << max_node+1 << " double\n";
    for ( inod=0; inod<=max_node; inod++ ) {
      db_get( NODE, inod, coord, ldum, VERSION_PRINT );
      if ( vtk_node_method==-NODE_DEFORMED_MESH && ini.materi_displacement ) {
        node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
        for ( idim=0; idim<MDIM; idim++ ) {
          if      ( idim>ini.ndim-1 )
            outvtk << "0.0" << " ";
          else {
            ddum[0] = coord[idim]+node_dof[ini.dis_indx+idim*ini.nder];
            if ( ddum[0]==0.0 )
              outvtk << "0.0" << " ";
            else
              outvtk << ddum[0] << " ";
          }
        }
      }
      else if ( vtk_node_method==-NODE_START_REFINED &&
                db_active_index( NODE_START_REFINED, inod, VERSION_PRINT ) ) {
        db_get( NODE_START_REFINED, inod, coord, ldum, VERSION_PRINT );
        for ( idim=0; idim<MDIM; idim++ ) {
          // only ndim values are stored: the others are not read (they
          // printed stack garbage as z in 2D before F5 W2 V2)
          if ( idim>ini.ndim-1 || coord[idim]==0.0 )
            outvtk << "0.0" << " ";
          else
            outvtk << coord[idim] << " ";
        }
      }
      else {
        for ( idim=0; idim<MDIM; idim++ ) {
          // only ndim values are stored: the others are not read (they
          // printed stack garbage as z in 2D before F5 W2 V2)
          if ( idim>ini.ndim-1 || coord[idim]==0.0 )
            outvtk << "0.0" << " ";
          else
            outvtk << coord[idim] << " ";
        }
      }
      outvtk << "\n";
    } 
    outvtk << "\n";
  }

  // control_print_vtk_empty: -no excludes the empty elements
  // (ELEMENT_EMPTY == -YES) from CELLS and CELL_TYPES.
  length_cells = 0; ncell = 0;
  for ( element=0; element<=max_element; element++ ) {
    if ( vtk_empty==-NO && vtk_element_is_empty( element ) ) continue;
    ncell++;
    db_get( ELEMENT, element, el, length, VERSION_PRINT );
    name = el[0];
    if      ( name==-BAR2 )  length_cells += 3;
    else if ( name==-BAR3 )  length_cells += 3;
    else if ( name==-TRIA3 ) length_cells += 4;
    else if ( name==-QUAD4 ) length_cells += 5;
    else if ( name==-QUAD9 ) length_cells += 5;
    else if ( name==-TET10)  length_cells += 5;
    else if ( name==-HEX8 )  length_cells += 9;
    else if ( name==-HEX27 ) length_cells += 9;
    else if ( name==-QUAD6 && vtk_quadratic_cell( element, name ) )
      length_cells += 7;
    else if ( name==-PRISM15 && vtk_quadratic_cell( element, name ) )
      length_cells += 16;
    else if ( name==-PRISM18 && vtk_quadratic_cell( element, name ) )
      length_cells += 19;
    else if ( name==-PRISM12 && vtk_quadratic_cell( element, name ) )
      length_cells += 13;
    else {
      pri( "Error: illegal element type detected for CONTROL_PRINT_VTK.\n");
      vtk_error_stop(filename);
    }
  }

  outvtk << "CELLS " << ncell << " " << length_cells << " \n";
  for ( element=0; element<=max_element; element++ ) {
    if ( vtk_empty==-NO && vtk_element_is_empty( element ) ) continue;
    db_get( ELEMENT, element, el, length, VERSION_PRINT );
    name = el[0];
    nnol = length - 1; array_move( &el[1], nodes, nnol );
    if      ( name==-BAR2 ) {
      outvtk << "2 ";
      outvtk << nodes[0] << " " << nodes[1];
    }
    else if ( name==-BAR3 ) {
      outvtk << "2 ";
      outvtk << nodes[0] << " " << nodes[2];
    }
    else if ( name==-TRIA3 ) {
      outvtk << "3 ";
      outvtk << nodes[0] << " " << nodes[1] << " " << nodes[2];
    }
    else if ( name==-TRIA6 ) {
      outvtk << "3 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[5];
    }
    else if ( name==-QUAD4 ) {
      outvtk << "4 ";
      outvtk << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2];
    }
    else if ( name==-QUAD9 ) {
      outvtk << "4 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[8] << " " << nodes[6];
    }
    else if ( name==-TET4 ) {
      outvtk << "4 ";
      outvtk << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " << nodes[3];
    }
    else if ( name==-TET10 ) {
      outvtk << "4 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[5] << " " << nodes[9];
    }
    else if ( name==-HEX8 ) {
      outvtk << "8 ";
      outvtk << nodes[0] << " " << nodes[1] << " " << nodes[3] << " " << nodes[2] << " " <<
             nodes[4] << " " << nodes[5] << " " << nodes[7] << " " << nodes[6];
    }
    else if ( name==-QUAD6 ) {
      // VTK corners 0-3 counter-clockwise, then the mid-edge nodes of
      // the edges (0,1) and (2,3); GNU tensor order 3 x 2, xi fastest
      outvtk << "6 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[5] << " " << nodes[3] << " " <<
             nodes[1] << " " << nodes[4];
    }
    else if ( name==-PRISM15 ) {
      // VTK: corners 0-5, then the mid-edge nodes of the base (0,1) (1,2)
      // (2,0), of the top (3,4) (4,5) (5,3) and the vertical ones (0,3)
      // (1,4) (2,5). GNU (pol()): corners 0-5, vertical 6-8, base 9-11,
      // top 12-14.
      outvtk << "15 ";
      outvtk << nodes[0] << " " << nodes[1] << " " << nodes[2] << " " <<
             nodes[3] << " " << nodes[4] << " " << nodes[5] << " " <<
             nodes[9] << " " << nodes[10] << " " << nodes[11] << " " <<
             nodes[12] << " " << nodes[13] << " " << nodes[14] << " " <<
             nodes[6] << " " << nodes[7] << " " << nodes[8];
    }
    else if ( name==-PRISM18 ) {
      // VTK type 32: corners 0-5 (base 0 1 2, top 3 4 5), the mid-edge
      // nodes of the base (0,1) (1,2) (2,0), of the top (3,4) (4,5) (5,3),
      // the vertical ones (0,3) (1,4) (2,5), then the centres of the side
      // faces (0,1,4,3) (1,2,5,4) (2,0,3,5). GNU (prism18_shape): three
      // tria6 layers 0-5, 6-11, 12-17; tria6 corners 0 2 5, mids 1 (0-2),
      // 3 (0-5), 4 (2-5).
      outvtk << "18 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[5] << " " <<
             nodes[12] << " " << nodes[14] << " " << nodes[17] << " " <<
             nodes[1] << " " << nodes[4] << " " << nodes[3] << " " <<
             nodes[13] << " " << nodes[16] << " " << nodes[15] << " " <<
             nodes[6] << " " << nodes[8] << " " << nodes[11] << " " <<
             nodes[7] << " " << nodes[10] << " " << nodes[9];
    }
    else if ( name==-PRISM12 ) {
      // VTK type 31: corners 0-5 (base 0 1 2, top 3 4 5), the mid-edge
      // nodes of the base (0,1) (1,2) (2,0), then of the top (3,4) (4,5)
      // (5,3). GNU (prism12_shape): two tria6 layers 0-5, 6-11; tria6
      // corners 0 2 5, mids 1 (0-2), 3 (0-5), 4 (2-5).
      outvtk << "12 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[5] << " " <<
             nodes[6] << " " << nodes[8] << " " << nodes[11] << " " <<
             nodes[1] << " " << nodes[4] << " " << nodes[3] << " " <<
             nodes[7] << " " << nodes[10] << " " << nodes[9];
    }
    else {
      assert( name==-HEX27 );
      outvtk << "8 ";
      outvtk << nodes[0] << " " << nodes[2] << " " << nodes[8] << " " << nodes[6] << " " <<
             nodes[18] << " " << nodes[20] << " " << nodes[26] << " " << nodes[24];
    }
    outvtk << "\n";
  }
  outvtk << "\n";

  outvtk << "CELL_TYPES " << ncell << "\n";
  for ( element=0; element<=max_element; element++ ) {
    if ( vtk_empty==-NO && vtk_element_is_empty( element ) ) continue;
    db_get( ELEMENT, element, el, length, VERSION_PRINT );
    name = el[0];
    if      ( name==-BAR2 )  outvtk << "3 ";
    else if ( name==-BAR3 )  outvtk << "3 ";
    else if ( name==-TRIA3 ) outvtk << "5 ";
    else if ( name==-TRIA6 ) outvtk << "5 ";
    else if ( name==-QUAD4 ) outvtk << "9 ";
    else if ( name==-QUAD9 ) outvtk << "9 ";
    else if ( name==-TET4  ) outvtk << "10 ";
    else if ( name==-TET10 ) outvtk << "10 ";
    else if ( name==-HEX8 )  outvtk << "12 ";
    else if ( name==-HEX27 ) outvtk << "12 ";
    else if ( name==-QUAD6 && vtk_quadratic_cell( element, name ) )
      outvtk << "30 ";
    else if ( name==-PRISM15 && vtk_quadratic_cell( element, name ) )
      outvtk << "26 ";
    else if ( name==-PRISM18 && vtk_quadratic_cell( element, name ) )
      outvtk << "32 ";
    else if ( name==-PRISM12 && vtk_quadratic_cell( element, name ) )
      outvtk << "31 ";
    else {
      pri( "Error: illegal element type detected for CONTROL_PRINT_VTK.\n");
      vtk_error_stop(filename);
    }
    outvtk << "\n";
  }
  outvtk << "\n";

  if ( ini.npuknwn>0 || vtk_coord!=-NO )
    outvtk << "POINT_DATA " << max_node+1 << "\n\n";
  if ( vtk_coord!=-NO ) {
    // the stored coordinates, also when POINTS holds the deformed mesh
    outvtk << "VECTORS coord double\n";
    for ( inod=0; inod<=max_node; inod++ ) {
      db_get( NODE, inod, coord, ldum, VERSION_PRINT );
      for ( idim=0; idim<MDIM; idim++ ) {
        if ( idim>ini.ndim-1 || coord[idim]==0.0 )
          outvtk << "0.0" << " ";
        else
          outvtk << coord[idim] << " ";
      }
      outvtk << "\n";
    }
    outvtk << "\n";
  }

  if ( ini.npuknwn>0 ) {
    db_get( DOF_LABEL, 0, dof_label, ldum );
    db_get( DOF_TYPE, 0, dof_type, ldum );
    db_get( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ldum );

      // write scalars, vectors and tensors for primary unknowns
    ipuknwn = 0; ready = 0;
    while ( !ready ) {
      iuknwn = ipuknwn*ini.nder;
      // filter by control_print_vtk_dof (dof_type names, or -none)
      print_field = 1;
      if ( nvtk_dof>0 ) {
        if ( vtk_dof[0]==-NONE ) print_field = 0;
        else {
          print_field = 0;
          for ( ifilter=0; ifilter<nvtk_dof; ifilter++ )
            if ( dof_type[iuknwn]==vtk_dof[ifilter] ) { print_field = 1; break; }
        }
      }
      if      ( dof_scal_vec_mat[iuknwn]==-SCALAR )
        nval = 1;
      else if ( dof_scal_vec_mat[iuknwn]==-VECTOR )
        nval = ini.ndim;
      else {
        assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
        nval = 6;
      }
      if ( print_field ) {
        if      ( dof_scal_vec_mat[iuknwn]==-SCALAR ) {
          outvtk << "SCALARS " << db_name(dof_label[iuknwn]) << " double\n";
          outvtk << "LOOKUP_TABLE default\n";
        }
        else if ( dof_scal_vec_mat[iuknwn]==-VECTOR ) {
          outvtk << "VECTORS " << db_name(dof_type[iuknwn]) << " double\n";
        }
        else {
          outvtk << "TENSORS " << db_name(dof_type[iuknwn]) << " double\n";
        }
        for ( inod=0; inod<=max_node; inod++ ) {
          node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
          if      ( dof_scal_vec_mat[iuknwn]==-SCALAR ) {
            if ( node_dof[iuknwn]==0.0 )
              outvtk << "0.0";
            else
              outvtk << node_dof[iuknwn];
          }
          else if ( dof_scal_vec_mat[iuknwn]==-VECTOR ) {
            for ( idim=0; idim<MDIM; idim++ ) {
              if      ( idim>ini.ndim-1 )
                outvtk << "0.0" << " ";
              else {
                indx = iuknwn+idim*ini.nder;
                if ( node_dof[indx]==0.0 )
                  outvtk << "0.0" << " ";
                else
                  outvtk << node_dof[indx] << " ";
              }
            }
          }
          else {
            assert( dof_scal_vec_mat[iuknwn]==-MATRIX );
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=0; jdim<MDIM; jdim++ ) {
                indx = iuknwn + stress_indx(idim,jdim)*ini.nder;
                if ( node_dof[indx]==0.0 )
                  outvtk << "0.0" << " ";
                else
                  outvtk << node_dof[indx] << " ";
              }
              if ( idim!=MDIM-1 ) outvtk << "\n";
            }
          }
          outvtk << "\n";
        }
        outvtk << "\n";
      }
      ipuknwn += nval;
      ready = (ipuknwn>=ini.npuknwn);
    }

      // write vector components and tensors components for primary unknowns
    ipuknwn = 0; ready = 0;
    while ( !ready ) {
      iuknwn = ipuknwn*ini.nder;
      print_field = 1;
      if ( nvtk_dof>0 ) {
        if ( vtk_dof[0]==-NONE ) print_field = 0;
        else {
          print_field = 0;
          for ( ifilter=0; ifilter<nvtk_dof; ifilter++ )
            if ( dof_type[iuknwn]==vtk_dof[ifilter] ) { print_field = 1; break; }
        }
      }
      if ( print_field && dof_scal_vec_mat[iuknwn]!=-SCALAR ) {
        outvtk << "SCALARS " << db_name(dof_label[iuknwn]) << " double\n";
        outvtk << "LOOKUP_TABLE default\n";
        for ( inod=0; inod<=max_node; inod++ ) {
          node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
          if ( node_dof[iuknwn]==0.0 )
            outvtk << "0.0";
          else
          outvtk << node_dof[iuknwn];
          outvtk << "\n";
        }
        outvtk << "\n";
      }
      ipuknwn += 1;
      ready = (ipuknwn>=ini.npuknwn);
    }

    // derived magnitudes from the first stress tensor dof (von Mises,
    // Tresca, principal stresses), reusing calc_derived() from derived.cc
    {
      long int sig_indx = -1;
      for ( i=0; i<ini.nuknwn; i++ )
        if ( dof_scal_vec_mat[i]==-MATRIX ) { sig_indx = i; break; }
      // respect control_print_vtk_dof: only write derived magnitudes when
      // the filter (if any) includes a stress field
      long int print_derived = ( nvtk_dof<=0 );
      if ( !print_derived ) {
        for ( ifilter=0; ifilter<nvtk_dof; ifilter++ )
          if ( vtk_dof[ifilter]==-MATERI_STRESS ) { print_derived = 1; break; }
      }
      if ( sig_indx>=0 && print_derived ) {
        const char* derived_names[5] =
          { "vmises", "tresca", "sig1", "sig2", "sig3" };
        for ( idim=0; idim<5; idim++ ) {
          outvtk << "SCALARS " << derived_names[idim] << " double\n";
          outvtk << "LOOKUP_TABLE default\n";
          for ( inod=0; inod<=max_node; inod++ ) {
            node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
            double sig[6], dout[5];
            sig[0]=node_dof[sig_indx+stress_indx(0,0)*ini.nder];
            sig[1]=node_dof[sig_indx+stress_indx(1,1)*ini.nder];
            sig[2]=node_dof[sig_indx+stress_indx(2,2)*ini.nder];
            sig[3]=node_dof[sig_indx+stress_indx(0,1)*ini.nder];
            sig[4]=node_dof[sig_indx+stress_indx(0,2)*ini.nder];
            sig[5]=node_dof[sig_indx+stress_indx(1,2)*ini.nder];
            calc_derived( sig, dout );
            outvtk << dout[idim] << "\n";
          }
          outvtk << "\n";
        }
      }
    }

    if ( db_active_index( POST_CALCUL, 0,  VERSION_NORMAL ) ) {
      post_calcul_unknown_operat =
        db_get_vec<long int>( POST_CALCUL_UNKNOWN_OPERAT, 0 );
      post_calcul_scal_vec_mat =
        db_get_vec<long int>( POST_CALCUL_SCAL_VEC_MAT, 0 );
      length_post_calcul_scal_vec_mat = post_calcul_scal_vec_mat.size();

      // control_print_vtk_dof_calcul: one flag per post field. Without the
      // record every field is written (default). -none -> no post field.
      // Otherwise a field is written when any listed name matches its
      // underlying unknown exactly (db_name of the initia name, e.g.
      // -materi_stress matches every operator of the stress tensor) or is
      // a substring of its label (post_calcul_names[icalcul], e.g. -sigyy
      // matches sigyy and tosigyy). GNU adaptation: post_calcul_label does
      // not exist in the GNU, the labels are post_calcul_names.
      print_post_field = get_new<long int>( length_post_calcul_scal_vec_mat );
      for ( icalcul=0; icalcul<length_post_calcul_scal_vec_mat; icalcul++ )
        print_post_field[icalcul] = 1;
      if ( nvtk_dof_calcul>0 ) {
        if ( vtk_dof_calcul[0]==-NONE ) {
          for ( icalcul=0; icalcul<length_post_calcul_scal_vec_mat; icalcul++ )
            print_post_field[icalcul] = 0;
        }
        else {
          for ( icalcul=0; icalcul<length_post_calcul_scal_vec_mat; icalcul++ ) {
            print_post_field[icalcul] = 0;
            for ( ifilter=0; ifilter<nvtk_dof_calcul; ifilter++ ) {
              if ( post_calcul_unknown_operat[icalcul*2+0]==
                   vtk_dof_calcul[ifilter] ) {
                print_post_field[icalcul] = 1;
                break;
              }
              if ( strstr( post_calcul_name(icalcul),
                           db_name(vtk_dof_calcul[ifilter]) ) ) {
                print_post_field[icalcul] = 1;
                break;
              }
            }
          }
        }
      }

        // write scalars, vectors and tensors for calculated data
      icalcul = idim = ready = 0;
      while ( !ready ) {
        calcul_unknown = post_calcul_unknown_operat[icalcul*2+0];
        calcul_operat = post_calcul_unknown_operat[icalcul*2+1];
        outputname = db_name(calcul_unknown);
        outputname += "_";
        outputname += db_name(calcul_operat);
        if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
          nval = 1;
          if ( print_post_field[icalcul] ) {
            outvtk << "SCALARS " << outputname << " double\n";
            outvtk << "LOOKUP_TABLE default\n";
          }
        }
        else {
          assert( post_calcul_scal_vec_mat[icalcul]==-VECTOR );
          nval = MDIM;
          outputname += "_";
          outputname += tn::legacy_long_to_a( idim );
          idim++;
          if ( idim==MDIM ) {
            idim = 0;
          }
          if ( print_post_field[icalcul] ) {
            outvtk << "VECTORS " << outputname << " double\n";
          }
        }
        if ( print_post_field[icalcul] ) {
          for ( inod=0; inod<=max_node; inod++ ) {
            node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_PRINT );
            if      ( post_calcul_scal_vec_mat[icalcul]==-SCALAR ) {
              if ( node_dof_calcul[icalcul]==0.0 )
                outvtk << "0.0";
              else
                outvtk << node_dof_calcul[icalcul];
            }
            else {
              assert( post_calcul_scal_vec_mat[icalcul]==-VECTOR );
              for ( i=0; i<MDIM; i++ ) {
                indx = icalcul+i;
                if ( node_dof_calcul[indx]==0.0 )
                  outvtk << "0.0" << " ";
                else
                  outvtk << node_dof_calcul[indx] << " ";
              }
            }
            outvtk  << "\n";
          }
          outvtk << "\n";
        }
        icalcul += nval;
        ready = (icalcul>=length_post_calcul_scal_vec_mat);
      }

        // write vector components and tensor components for calculated data
      icalcul = 0; ready=0;
      while ( !ready ) {
        if ( post_calcul_scal_vec_mat[icalcul]!=-SCALAR &&
             print_post_field[icalcul] ) {
          outvtk << "SCALARS " << post_calcul_name(icalcul) << " double\n";
          outvtk << "LOOKUP_TABLE default\n";
          for ( inod=0; inod<=max_node; inod++ ) {
            node_dof_calcul = db_dbl( NODE_DOF_CALCUL, inod, VERSION_PRINT );
            if ( node_dof_calcul[icalcul]==0.0 )
              outvtk << "0.0";
            else
              outvtk << node_dof_calcul[icalcul];
            outvtk  << "\n";
          }
          outvtk << "\n";
        }
        icalcul++;
        ready = (icalcul>=length_post_calcul_scal_vec_mat);
      }

    }

    // control_print_vtk_other (6.346, default -yes): "other things" like
    // boundary conditions and mesh deformation. Partial subset (the
    // Professional manual does not detail the list): 1) boundary_condition
    // scalar = 1 when any primary dof of the node is bounded
    // (node_bounded), 0 otherwise; 2) mesh_deformation vector = the nodal
    // displacement, written only when materi_displacement is active.
    // node_bounded has no version_all -> read from VERSION_NORMAL, where
    // node indices are 1-based: the print index inod (0-based VERSION_PRINT
    // after renumbering with lowest_node=0) maps to inod+1 as long as no
    // node is deleted (limitation documented in manual-developer).
    if ( vtk_other!=-NO ) {
      long int node_bounded_max = -1;
      db_max_index( NODE_BOUNDED, node_bounded_max, VERSION_NORMAL, GET );
      if ( node_bounded_max>=0 ) {
        outvtk << "SCALARS boundary_condition double\n";
        outvtk << "LOOKUP_TABLE default\n";
        for ( inod=0; inod<=max_node; inod++ ) {
          long int bounded = 0;
          if ( db_active_index( NODE_BOUNDED, inod+1, VERSION_NORMAL ) ) {
            node_bounded = db_int( NODE_BOUNDED, inod+1, VERSION_NORMAL );
            for ( i=0; i<ini.npuknwn && !bounded; i++ )
              if ( node_bounded[i] ) bounded = 1;
          }
          if ( bounded )
            outvtk << "1.0" << "\n";
          else
            outvtk << "0.0" << "\n";
        }
        outvtk << "\n";
      }
      if ( ini.materi_displacement ) {
        outvtk << "VECTORS mesh_deformation double\n";
        for ( inod=0; inod<=max_node; inod++ ) {
          node_dof = db_dbl( NODE_DOF, inod, VERSION_PRINT );
          for ( idim=0; idim<MDIM; idim++ ) {
            if      ( idim>ini.ndim-1 )
              outvtk << "0.0" << " ";
            else {
              ddum[0] = node_dof[ini.dis_indx+idim*ini.nder];
              if ( ddum[0]==0.0 )
                outvtk << "0.0" << " ";
              else
                outvtk << ddum[0] << " ";
            }
          }
          outvtk << "\n";
        }
        outvtk << "\n";
      }
    }
    outvtk << "\n";

  }

  // print_vtk_group (6.1001): element group per cell (ELEMENT_GROUP,
  // 0 when absent), same cells as CELLS (control_print_vtk_empty).
  if ( vtk_group!=-NO ) {
    outvtk << "CELL_DATA " << ncell << "\n\n";
    outvtk << "SCALARS element_group int\n";
    outvtk << "LOOKUP_TABLE default\n";
    for ( element=0; element<=max_element; element++ ) {
      if ( vtk_empty==-NO && vtk_element_is_empty( element ) ) continue;
      element_group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum,
        VERSION_PRINT );
      outvtk << element_group << "\n";
    }
    outvtk << "\n";
  }

  outvtk.close();

  db_version_delete( VERSION_PRINT );

  delete[] dof_label;
  delete[] dof_type;
  delete[] dof_scal_vec_mat;
  delete[] nodes;
  delete[] el;
  if ( print_post_field ) delete[] print_post_field;

  if ( swit ) pri( "Out routine PRINT_VTK" );
}
