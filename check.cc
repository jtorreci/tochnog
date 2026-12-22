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

long int check( long int idat, long int task )

{
  auto &ini = tn::current_run().init;
  long int data_number=0, ok=1;

  data_number = labs( idat );

  if ( data_number==HEX8 )
    return 0;
  if ( data_number==HEX27 )
    return 0;
  if ( data_number==TET4 )
    return 0;
  if ( data_number==TET10 )
    return 0;
  if ( data_number==PRISM15 )
    return 0;
  if ( data_number==QUAD4 )
    return 0;
  if ( data_number==QUAD9 )
    return 0;
  if ( data_number==QUAD16 )
    return 0;
  if ( data_number==TRIA3 )
    return 0;
  if ( data_number==TRIA6 )
    return 0;
  if ( data_number==BAR2 )
    return 0;
  if ( data_number==BAR3 )
    return 0;

  if ( data_number==NODE ) 
    ok = 1;
  if ( data_number==ELEMENT ) 
    ok = 1;
  if ( data_number==TRUSS ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  }
  if ( data_number==TRUSSBEAM ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==BAR )
    ok = check_ndim( 1, 1, task );
  if ( data_number==BOUNDA_FORCE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==BOUNDA_SINE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==BOUNDA_TIME )
    ok = check_unknowns_are_specified( task );
  if ( data_number==BOUNDA_TIME_FILE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==BOUNDA_UNKNOWN )
    ok = check_unknowns_are_specified( task );
  if ( data_number==BRICK )
    ok = check_ndim( 3, 3, task );
  if ( data_number==CIRCLE )
    ok = check_ndim( 2, 2, task );
  if ( data_number==CIRCLE_HOLLOW )
    ok = check_ndim( 2, 2, task );
  if ( data_number==CONDIF ) {
    ok = check_unknown( "condif_temperature", YES, task );
    ok = ok && check_unknown( "wave_scalar", NO, task );
  }
  if ( data_number==CONDIF_CONVECTION ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY ||
       data_number==CONDIF_CONVECTION_EDGE_NORMAL_NODE ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONDIF_CONVECTION_GEOMETRY ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONDIF_RADIATION ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_ELEMENT ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY ||
       data_number==CONDIF_RADIATION_EDGE_NORMAL_NODE ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==NODE_FORCE || data_number==NODE_INERTIA )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==NODE_STATIC_PRESSURE || data_number==NODE_DYNAMIC_PRESSURE ||
       data_number==NODE_TOTAL_PRESSURE )
    ok = check_unknown( "groundflow_pressure", YES, task );

  if ( data_number==GROUP_INTERFACE_CONDIF_CONDUCTIVITY ||
       data_number==GROUP_INTERFACE_MATERI_EXPANSION_NORMAL )
    ok = check_unknown( "condif_temperature", YES, task );

  if ( data_number==CONDIF_HEAT_EDGE_NORMAL ||       data_number==CONDIF_HEAT_EDGE_NORMAL_ELEMENT ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_FACTOR ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_GEOMETRY ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_NODE ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_SINE ||
       data_number==CONDIF_HEAT_EDGE_NORMAL_TIME ||
       data_number==CONDIF_HEAT_VOLUME ||
       data_number==CONDIF_HEAT_VOLUME_ELEMENT ||
       data_number==CONDIF_HEAT_VOLUME_ELEMENT_GROUP ||
       data_number==CONDIF_HEAT_VOLUME_FACTOR ||
       data_number==CONDIF_HEAT_VOLUME_GEOMETRY ||
       data_number==CONDIF_HEAT_VOLUME_SINE ||
       data_number==CONDIF_HEAT_VOLUME_TIME ||
       data_number==CONDIF_HEAT_VOLUME_USER ||
       data_number==CONDIF_HEAT_VOLUME_USER_PARAMETERS ) {
    ok = check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONDIF_RADIATION_GEOMETRY ) {
    ok = check_ndim( 2, 3, task );
    ok = check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONTACT_FRICTION )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTACT_GEOMETRY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTACT_GEOMETRY_SWITCH )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTACT_HEATGENERATION ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONTACT_PENALTY_PRESSURE ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "groundflow_pressure", YES, task );
  }
  if ( data_number==CONTACT_PENALTY_TEMPERATURE ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==CONTACT_PENALTY_VELOCITY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTACT_RELAXATION )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTACTSPRING ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==CONTROL_CRACK ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CONTROL_EIGEN )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_EIGEN_SCALE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_MESH_GENERATE_BEAM ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==CONTROL_MESH_GENERATE_CONTACTSPRING )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_SPRING1 )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_SPRING2 )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_TRUSS )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_TRUSSBEAM ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==CONTROL_MESH_GENERATE_TRUSS_BEAM_LOOSE )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_TRUSS_BEAM_SEPARATE )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_MESH_MACRO_ELEMENT )
    ok = check_ndim( 2, 3, task );
  if ( data_number==CONTROL_MESH_SPLIT )
    ok = check_ndim( 2, 3, task );
  if ( data_number==CONTROL_OPTIONS_SOLVER )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_PRINT_GMV )
    ok = check_ndim( 2, 3, task );
  if ( data_number==CONTROL_PRINT_GID )
    ok = check_ndim( 2, 3, task );
  if ( data_number==CONTROL_PRINT_UNKNOWNS )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_PRINT_UNKNOWNSRHSIDE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_RELAXATION_CONDIF_TEMPERATURE )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==CONTROL_RELAXATION_MAXWELL_E ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==CONTROL_RELAXATION_GROUNDFLOW_PRESSURE )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==CONTROL_RELAXATION_WAVE_FSCALAR )
    ok = check_unknown( "wave_fscalar", YES, task );
  if ( data_number==CONTROL_RELAXATION_MATERI_VELOCITY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==CONTROL_UNKNOWN_FREEZE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_UNKNOWN_RESET_GEOMETRY )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_UNKNOWN_RESET_UNKNOWN )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_UNKNOWN_RESET_VALUE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC )
    ok = check_unknowns_are_specified( task );
  if ( data_number==CRACK_DIRECTION ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CRACK_ELEMENTGROUP ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CRACK_LENGTH ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CRACK_NODES ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CRACK_STRESSINTENSITYFACTOR ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CRACK_TIP ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==CYLINDER_HOLLOW )
    ok = check_ndim( 3, 3, task );
  if ( data_number==DEPENDENCY_DIAGRAM )
    ok = check_unknowns_are_specified( task );
  if ( data_number==DEPENDENCY_ITEM )
    ok = check_unknowns_are_specified( task );
  if ( data_number==DOF_LABEL )
    ok = check_unknowns_are_specified( task );
  if ( data_number==ELEMENT_BEAM_MOMENT ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==ELEMENT_TRUSS_FORCE )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==FORCE_ELEMENT_EDGE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_EDGE_NORMAL )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==FORCE_ELEMENT_EDGE_NORMAL_SINE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_EDGE_NORMAL_TIME )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_EDGE_GEOMETRY )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_EDGE_SINE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_EDGE_TIME )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_VOLUME )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_VOLUME_FACTOR )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_VOLUME_GEOMETRY )
    ok = check_unknowns_are_specified( task );
  if ( data_number==FORCE_ELEMENT_VOLUME_SINE ) {
    ok = check_unknowns_are_specified( task );
    ok = ok && check_ndim( 1, 2, task );
  }
  if ( data_number==FORCE_ELEMENT_VOLUME_TIME ) {
    ok = check_unknowns_are_specified( task );
    ok = ok && check_ndim( 1, 2, task );
  }
  if ( data_number==FORCE_GRAVITY ) {
    ok = check_unknown_atleastone( "materi_stress", 
      "groundflow_pressure", task );
  }
  if ( data_number==FORCE_GRAVITY_TIME ) {
    ok = check_unknown_atleastone( "materi_stress", 
      "groundflow_pressure", task );
  }
  if ( data_number==GEOMETRY_BOUNDA_FACTOR )
    ok = check_ndim( 2, 3, task );
  if ( data_number==GEOMETRY_BOUNDA_SINE_X )
    ok = check_ndim( 1, 3, task );
  if ( data_number==GEOMETRY_BOUNDA_SINE_Y )
    ok = check_ndim( 2, 3, task );
  if ( data_number==GEOMETRY_BOUNDA_SINE_Z )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_CIRCLE )
    ok = check_ndim( 2, 2, task );
  if ( data_number==GEOMETRY_ELLIPSE )
    ok = check_ndim( 2, 2, task );
  if ( data_number==GEOMETRY_CYLINDER )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_CYLINDER_SEGMENT )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_CIRCLE_PART )
    ok = check_ndim( 2, 2, task );
  if ( data_number==GEOMETRY_CYLINDER_PART ||
       data_number==GEOMETRY_CYLINDER_PART_START_VECTOR ||
       data_number==GEOMETRY_HEXAHEDRAL ||
       data_number==GEOMETRY_TETRAHEDRAL )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_POLYNOMIAL )
    ok = check_ndim( 2, 3, task );
  if ( data_number==GEOMETRY_QUADRILATERAL )
    ok = check_ndim( 2, 3, task );
  if ( data_number==GEOMETRY_SPHERE )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_SPHERE_SEGMENT )
    ok = check_ndim( 3, 3, task );
  if ( data_number==GEOMETRY_TRIANGLE )
    ok = check_ndim( 2, 3, task );
  if ( data_number==GROUNDFLOW ) {
    // -groundflow in group_type marks the flow elements of a
    // groundflow_pressure analysis, OR the elements that receive the
    // static groundflow pressure of a mechanics-only model
    // (groundflow_phreatic_level_static, manual Professional 6.573:
    // "In the group_type for elements which should get the static
    // groundflow pressure you need to add -groundflow"; corpus
    // excavate1/ground18 run without initialising groundflow_pressure).
    // Demanding the pressure unknown rejected those static models.
    ok = check_unknown_atleastone( "materi_stress",
      "groundflow_pressure", task );
    ok = check_unknown( "wave_scalar", NO, task );
  }
  // groundflow_density is also consumed by the mechanics-only
  // force_edge_water -yes hydrostatic edge load (manual Professional
  // 6.489: density of the water; models without a groundflow pressure
  // unknown, e.g. force5/excavate1, must parse) - the flow routines
  // that need the pressure unknown gate on it themselves.
  if ( data_number==GROUNDFLOW_DENSITY )
    ok = check_unknown_atleastone( "materi_stress",
      "groundflow_pressure", task );
  if ( data_number==GROUNDFLOW_CONSOLIDATION_APPLY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  // per-timestep gates (manual Professional 6.105/6.136/6.141 area):
  // they require a groundflow pressure analysis like their global
  // (no_index) counterparts. The former data_required=GROUNDFLOW
  // pairing was broken (group-type marker records are never stored at
  // the control index) and rejected every legitimate per-step usage.
  if ( data_number==CONTROL_GROUNDFLOW_CONSOLIDATION_APPLY ||
       data_number==CONTROL_GROUNDFLOW_NONSATURATED_APPLY ||
       data_number==CONTROL_GROUNDFLOW_SEEPAGE_APPLY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_FLUX_EDGE_NORMAL ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_NONSATURATED_APPLY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_PHREATICLEVEL )
    ok = check_unknown_atleastone( "materi_stress", 
      "groundflow_pressure", task );
  if ( data_number==GROUNDFLOW_PHREATICLEVEL_N ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_ndim( 3, 3, task );
  }
  if ( data_number==GROUNDFLOW_PHREATICLEVEL_BOUNDA )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_PHREATICLEVEL_MULTIPLE )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_ndim( 3, 3, task );
  }
  if ( data_number==GROUNDFLOW_PRESSURE ) {
    // the name appears as the source dof of post_calcul monitors
    // (post_calcul -groundflow_pressure -total_pressure) and in
    // bounda_dof -pres/-topres. In the mechanics-only static models
    // (ground18 of the corpus: groundflow_phreatic_level_static -yes
    // without a pressure unknown) the post monitor evaluates the
    // static total pressure of the level, so the unknown itself is
    // not required there.
    ok = check_unknown_atleastone( "materi_stress",
      "groundflow_pressure", task );
  }
  if ( data_number==GROUNDFLOW_SATURATION )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_SEEPAGE_GEOMETRY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_SEEPAGE_NODE )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_PRESSURE_ATMOSPHERIC )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUNDFLOW_TOTAL_PRESSURE_LIMIT )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUP_BEAM_INERTIA ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==GROUP_BEAM_MEMORY ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==GROUP_BEAM_DIRECTION_Z ||
       data_number==GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT ||
       data_number==ELEMENT_BEAM_DIRECTION_Z ||
       data_number==ELEMENT_BEAM_FORCE_MOMENT ) {
    // F5 T2 V4c: local beam axes and beam forces/moments (beam.cc)
    ok = check_unknown_atleastone( "materi_velocity_integrated",
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==GROUP_BEAM_PLANE ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 3, 3, task );
  }
  if ( data_number==GROUP_BEAM_YOUNG ) {
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
    ok = ok && check_unknown( "beam_rotation", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==GROUP_CONDIF_ABSORPTION )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==GROUP_CONDIF_CONDUCTIVITY )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==GROUP_CONDIF_DENSITY )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==GROUP_CONDIF_CAPACITY )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==GROUP_CONDIF_FLOW )
    ok = check_unknown( "condif_temperature", YES, task );
  if ( data_number==GROUP_CONTACTSPRING_COHESION ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_CONTACTSPRING_DIRECTION ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_CONTACTSPRING_FRICTION ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_CONTACTSPRING_FRICTION_AUTOMATIC ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_CONTACTSPRING_MEMORY ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_CONTACTSPRING_STIFFNESS ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_GROUNDFLOW_CAPACITY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUP_GROUNDFLOW_CONSOLIDATION_APPLY ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_GROUNDFLOW_MATERIDIVERGENCE ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_GROUNDFLOW_PERMEABILITY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY )
    ok = check_unknown( "groundflow_pressure", YES, task );
  if ( data_number==GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_unknown( "groundflow_saturation", YES, task );
  }
  if ( data_number==GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION ) {
    ok = check_unknown( "groundflow_pressure", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_INTEGRATION_POINTS )
    ok = check_unknowns_are_specified( task );
  if ( data_number==GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION ) {
    // selective reduced integration only makes sense in the mixed
    // stress formulation (it modifies the B^T*D*B stiffness block)
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_DAMAGE_MAZARS )
    ok = check_unknown( "materi_damage", YES, task );
  if ( data_number==GROUP_MATERI_DAMPING )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==GROUP_MATERI_DENSITY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==GROUP_MATERI_DENSITY_GROUNDFLOW ) {
    ok = check_unknown( "materi_velocity", YES, task );
    // the wet/dry density pair also feeds the mechanics-only static
    // groundflow models (ground18 of the corpus: group_type -groundflow
    // + groundflow_phreatic_level_static without a pressure unknown,
    // manual Professional 6.641) - the pressure unknown is not required
    // there
    ok = ok && check_unknown_atleastone( "materi_stress",
      "groundflow_pressure", task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_CAMCLAY_G ) {
    ok = check_unknown( "materi_stress", YES, task );
    // the camclay histories can be declared with the legacy
    // materi_history_variables or with materi_plasti_camclay_history
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_camclay_history", task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_CAMCLAY_POISSON ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_camclay_history", task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN ) {
    // manual Professional 6.647: modifier of the camclay bulk modulus
    // (needs the same state as the camclay elastic records)
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_camclay_history", task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_COMPRESSIBILITY ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_LADE ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_strain_total", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_POISSON ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_C ||
       data_number==GROUP_MATERI_ELASTI_C_DIRECTION ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_strain_total", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_YOUNG ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_strain_total", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_YOUNG_POWER ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_strain_total", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_POISSON_POWER ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_SHEAR_FACTOR ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_K0 ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_stress_pressure_history", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_HARDSOIL ) {
    // manual Professional 6.649 + theory HS: the elastic law needs the
    // maximum |p| history (materi_plasti_hardsoil_history, manual
    // 4.22) to switch between E50 (first loading) and Eur
    // (unloading/reloading); without it the law silently stays on E50.
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_plasti_hardsoil_history", YES, task );
  }
  if ( data_number==GROUP_MATERI_EXPANSION_LINEAR ) {
    ok = check_unknown( "condif_temperature", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_EXPANSION_VOLUME ) {
    ok = check_unknown( "condif_temperature", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_MATERI_FAILURE_DAMAGE ) {
    ok = check_unknown( "materi_damage", YES, task );
    ok = ok && check_unknown( "materi_strain_total", YES, task );
  } 
  if ( data_number==GROUP_MATERI_FAILURE_CRUCHING )
    ok = check_unknown( "materi_strain_total", YES, task );
  if ( data_number==GROUP_MATERI_FAILURE_PLASTI_KAPPA )
    ok = check_unknown( "materi_plasti_kappa", YES, task );
  if ( data_number==GROUP_MATERI_FAILURE_RUPTURE )
    ok = check_unknown( "materi_strain_total", YES, task );
  if ( data_number==GROUP_MATERI_FAILURE_VOIDFRACTION )
    ok = check_unknown( "materi_void_fraction", YES, task );
  if ( data_number==GROUP_MATERI_HYPER_BESSELING ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_HYPER_MOONEY_RIVLIN ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR ) {
    ok = ok && check_unknown( "materi_strain_total", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
    ok = ok && check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_MAXWELL_CHAIN )
    ok = check_unknown( "materi_maxwell_stress", YES, task );
  if ( data_number==GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR )
    ok = check_unknown( "materi_maxwell_stress", YES, task );
  if ( data_number==GROUP_MATERI_MEMBRANE ) {
    ok = check_ndim( 1, 2, task );
    ok = ok & check_unknown( "materi_stress", YES, task );
    ok = ok & check_unknown( "groundflow_pressure", NO, task );
  }
  if ( data_number==GROUP_MATERI_MEMORY )
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==GROUP_MATERI_PLASTI_CAMCLAY ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_camclay_history", task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_GENCAM_BONDED ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown(
      "materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_CAP ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_CAP1 ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_plasti_cap1_history", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HARDSOIL ) {
    // manual Professional 6.703 + theory HS: the yield function needs
    // the elastic group (E50/Eur), the maximum |p| history
    // (materi_plasti_hardsoil_history) and the hardsoil plastic strain
    // dof (materi_strain_plasti_hardsoil, manual 4.40 prescribes both
    // initializations; gamma_p is computed from it, C157). Not
    // materi_plasti_kappa (C157: the Professional does not need it).
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti_hardsoil", YES, task );
    ok = ok && check_unknown( "materi_plasti_hardsoil_history", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_COMPRESSION ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_DIPRISCO ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_diprisco_history", task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_DIPRISCO_DENSITY ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_diprisco_history", task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_DIPRISCO_RT ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_diprisco_history", task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_DRUCKPRAG ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_GURSON ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_void_fraction", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HLC ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_void_fraction", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HEATGENERATION ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_intergranular", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_STRESS_NULL ) {
    ok = check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==GROUP_MATERI_ELASTI_BORJA_TAMAGNINI ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_elasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
    ok = ok && check_unknown( "materi_strain_intergranular", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_MASIN ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown_atleastone( "materi_history_variables",
      "materi_plasti_hypo_history", task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_SANISAND ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_history_variables", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_KINEMATIC_HARDENING ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_plasti_rho", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_MATSUOKANAKAI ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_MOHRCOUL ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_plasti_kappa", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_STRESS ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_TENSION ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_USER ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_VISCO_POWER ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_VONMISES ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
  }
  if ( data_number==GROUP_MATERI_PLASTI_VONMISES_NADAI ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_strain_plasti", YES, task );
    ok = ok && check_unknown( "materi_plasti_kappa", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_EIGEN ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_EPSILON ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_PML_PLANES ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_J ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_MU ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_FREQUENCY_PENALTY ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_TIME_EPSILON ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_e", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_e", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_TIME_J ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_e", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_TIME_MU ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_e", YES, task );
  }
  if ( data_number==GROUP_MAXWELL_TIME_PENALTY ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_e", YES, task );
  }
  if ( data_number==GROUP_SPRING_DIRECTION ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_SPRING_PLASTI ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }           
  if ( data_number==GROUP_SPRING_STIFFNESS ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==NODE_RHSIDE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==GROUP_MATERI_STOKES )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==GROUP_MATERI_VISCOSITY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==GROUP_MATERI_VISCOSITY_USER )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==GROUP_MATERI_VISCOSITY_HEATGENERATION ) 
  {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==GROUP_TRUSS_AREA )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_DENSITY )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_MEMORY )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_PLASTI )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_ROPE )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_YOUNG )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_EXPANSION )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TRUSS_INITIAL_FORCE )
    ok = check_unknown_atleastone( "materi_velocity_integrated", 
      "materi_displacement", task );
  if ( data_number==GROUP_TYPE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==GROUP_USER_DATA )
    ok = check_unknown( "materi_strain_total", YES, task );
  if ( data_number==GROUP_USER_UMAT )
    ok = check_unknown( "materi_strain_total", YES, task );
  if ( data_number==GROUP_WAVE_SPEED_OF_SOUND ) {
    ok = check_unknown( "wave_scalar", YES, task );
    ok = ok && check_unknown( "wave_fscalar", YES, task );
  }
  if ( data_number==MATERI )
    ok = ok && check_unknown( "wave_scalar", NO, task );
  if ( data_number==MATERI_STRAINENERGY )
    ok = check_unknown( "materi_strainenergy", YES, task );
  if ( data_number==MATERI_PLASTI_PHIMOB )
    ok = check_unknown( "materi_plasti_phimob", YES, task );
  if ( data_number==MATERI_STRAIN_ELASTI )
    ok = check_unknown( "materi_strain_elasti", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI )
    ok = check_unknown( "materi_strain_plasti", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_CAP )
    ok = check_unknown( "materi_strain_plasti_cap", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_COMPRESSION )
    ok = check_unknown( "materi_strain_plasti_compression", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_DIPRISCO )
    ok = check_unknown( "materi_strain_plasti_diprisco", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_DRUCKPRAG )
    ok = check_unknown( "materi_strain_plasti_druckprag", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_HARDSOIL )
    ok = check_unknown( "materi_strain_plasti_hardsoil", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_CAMCLAY )
    ok = check_unknown( "materi_strain_plasti_camclay", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_GENCAM_BONDED )
    ok = check_unknown(
      "materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_MOHR_COUL )
    ok = check_unknown( "materi_strain_plasti_mohr_coul", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_TENSION )
    ok = check_unknown( "materi_strain_plasti_tension", YES, task );
  if ( data_number==MATERI_STRAIN_PLASTI_VONMISES )
    ok = check_unknown( "materi_strain_plasti_vonmises", YES, task );
  if ( data_number==MATERI_STRAIN_TOTAL_KAPPA )
    ok = check_unknown( "materi_strain_total_kappa", YES, task );
  if ( data_number==MATERI_STRAIN_TOTAL_COMPRESSION_KAPPA )
    ok = check_unknown( "materi_strain_total_compression_kappa", YES, task );
  if ( data_number==MATERI_STRAIN_TOTAL_SHEAR_KAPPA )
    ok = check_unknown( "materi_strain_total_shear_kappa", YES, task );
  if ( data_number==MATERI_STRAIN_TOTAL_TENSION_KAPPA )
    ok = check_unknown( "materi_strain_total_tension_kappa", YES, task );
  if ( data_number==MATERI_STRAIN_TOTAL )
    ok = check_unknown( "materi_strain_total", YES, task );
  if ( data_number==MATERI_STRESS )
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==MATERI_STRESS_PRESSURE_HISTORY )
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==MATERI_PLASTI_HARDSOIL_HISTORY )
    // the shared sph dof is updated from the stress dofs (dof.cc)
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==MATERI_PLASTI_DIPRISCO_HISTORY )
    // alias of materi_history_variables (manual Professional 4.18):
    // the history dof is updated inside the stress law (set_stress)
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==MATERI_VELOCITY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==MATERI_WORK ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==MAXWELL_ECOMPLEX ) {
    ok = check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_FREQUENCY_EXCITATION ) {
    ok = check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
    ok = ok && check_unknown( "residue", NO, task );
  }
  if ( data_number==MAXWELL_SCATTER_ENERGYCONSERVATION ) {
    ok = check_unknown( "residue", NO, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_MATRIX_AMPLITUDE ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_MATRIX_AMPLITUDEDB ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_MATRIX_IMAGINARY ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_MATRIX_PHASE ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_MATRIX_REAL ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_PARAMETERS ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_PORT_INPUT ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==MAXWELL_SCATTER_PORT_OUTPUT ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknown( "maxwell_er", YES, task );
    ok = ok && check_unknown( "maxwell_ei", YES, task );
  }
  if ( data_number==NODE_DAMPING )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==NODE_DOF )
    ok = check_unknowns_are_specified( task );
  if ( data_number==NODE_DOF_CALCUL )
    ok = check_unknowns_are_specified( task );
  if ( data_number==NODE_EIGEN )
    ok = check_unknowns_are_specified( task );
  if ( data_number==NODE_MASS )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==NODE_STIFFNESS ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==GROUP_AXISYMMETRIC ) 
    ok = check_ndim( 1, 2, task );
  if ( data_number==OPTIONS_INERTIA )
    ok = check_unknowns_are_specified( task );
  if ( data_number==OPTIONS_MESH )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==OPTIONS_NONLOCAL ) {
    ok = check_unknown( "materi_plasti_f", YES, task );
    ok = ok && check_unknown( "materi_plasti_f_nonlocal", YES, task );
  }
  if ( data_number==OPTIONS_NONLOCAL_SOFTVAR ) {
    ok = check_unknown( "materi_plasti_softvar_local", YES, task );
    ok = ok && check_unknown( "materi_plasti_softvar_nonlocal", YES, task );
  }
  if ( data_number==OPTIONS_RESIDUEFACTOR )
    ok = check_unknowns_are_specified( task );
  if ( data_number==OPTIONS_STABILIZATION )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_LINE )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_LINE_N )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_LINE_DOF )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_POINT )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_POINT_DOF )
    ok = check_unknowns_are_specified( task );
  if ( data_number==POST_QUADRILATERAL ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknowns_are_specified( task );
  }
  if ( data_number==POST_QUADRILATERAL_N ) {
    ok = check_ndim( 2, 3, task );
    ok = ok && check_unknowns_are_specified( task );
  }
  if ( data_number==POST_QUADRILATERAL_DOF ) {
    ok = check_ndim( 2, 3, task  );
    ok = ok && check_unknowns_are_specified( task );
  }
  if ( data_number==PRINT_FAILURE )
    ok = check_unknown( "materi_stress", YES, task );
  if ( data_number==RECTANGLE )
    ok = check_ndim( 2, 2, task );
  if ( data_number==ROTATION_X_AXIS ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_ndim( 3, 3, task );
  }
  if ( data_number==ROTATION_Y_AXIS ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_ndim( 3, 3, task );
  }
  if ( data_number==ROTATION_Z_AXIS ) {
    ok = check_unknown( "materi_velocity", YES, task );
    ok = ok && check_ndim( 2, 3, task );
  }
  if ( data_number==VELN ) {
    // bounda_dof ... -veln (manual Professional 6.22): the normal
    // velocity to a plane is prescribed 0 with generated mpc records.
    // The constraint lives on the velocity dofs, so materi_velocity
    // must be active.
    ok = check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==SLIDE_GEOMETRY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==SLIDE_PENALTY )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==SLIDE_FRICTION )
    ok = check_unknown( "materi_velocity", YES, task );
  if ( data_number==SPRING1 ||  data_number==SPRING2 ) {
    if      ( !ini.materi_displacement )
      ok = check_unknown( "materi_velocity_integrated", YES, task );
    else if ( !ini.materi_velocity_integrated )
      ok = check_unknown( "materi_displacement", YES, task );
  }
  if ( data_number==TENDON ) {
    ok = check_unknown( "materi_stress", YES, task );
  }
  if ( data_number==TENDON_ELASTI ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==TENDON_EXPANSION ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "condif_temperature", YES, task );
  }
  if ( data_number==TENDON_PLASTI ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==TENDON_STRESS ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==TENDON_STRESS_TIME ) {
    ok = check_unknown( "materi_stress", YES, task );
    ok = ok && check_unknown( "materi_velocity", YES, task );
  }
  if ( data_number==GROUP_VOLUME_FACTOR )
    ok = check_ndim( 1, 2, task );
  if ( data_number==VOLUME_FACTOR )
    ok = check_ndim( 1, 2, task );
  if ( data_number==WAVE ) {
    ok = check_unknown( "wave_scalar", YES, task );
    ok = ok && check_unknown( "wave_fscalar", YES, task );
    ok = ok && check_unknown( "materi_velocity", NO, task );
  }

  return ok;
}


long int check_ndim( long int lower, long int higher, long int task ) 

{
  auto &ini = tn::current_run().init;
  long int ok=1;

  if ( ini.ndim<lower || ini.ndim>higher ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      pri( "\n\n Error: inconsistent with number_of_space_dimensions." );
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }

  return ok;
}

long int check_unknown(const char* str, long int initialization_needs_to_exist,
  long int task ) 

{
  auto &ini = tn::current_run().init;
  long int iinitia=0, initialization_exists=0, ok=1, ninitia=0;

  ninitia = db_len( INITIALIZATION_VALUES, 0, VERSION_NORMAL );

  for ( iinitia=0; iinitia<ninitia; iinitia++ ) {
    if ( !strcmp(str,ini.initialization_names[iinitia]) ) 
      initialization_exists = 1;
  }

  if ( initialization_needs_to_exist==YES && !initialization_exists ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      tn::out() << "\n\nError: " << str << " should be initialized.\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }
  else if ( initialization_needs_to_exist==NO && initialization_exists ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      tn::out() << "\n\nError: " << str << " should not be initialized.\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }

  return ok;
}

long int check_unknown_atleastone( const char* str1, const char* str2, long int task )

{
  auto &ini = tn::current_run().init;
  long int iinitia=0, initialization1_exists=0, 
    initialization2_exists=0, ok=1, ninitia=0;

  ninitia = db_len( INITIALIZATION_VALUES, 0, VERSION_NORMAL );

  for ( iinitia=0; iinitia<ninitia; iinitia++ ) {
    if ( !strcmp(str1,ini.initialization_names[iinitia]) ) 
      initialization1_exists = 1;
    if ( !strcmp(str2,ini.initialization_names[iinitia]) ) 
      initialization2_exists = 1;
  }

  if ( !initialization1_exists && !initialization2_exists ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      tn::out() << "\n\nError:  at least one of " << str1 <<  " or " << 
        str2 << " should be initialized.\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }

  return ok;
}

long int check_unknown_minimum( char str[], long int min, long int task ) 

{
  auto &ini = tn::current_run().init;
  long int ok=1, iinitia=0, ninitia=0, initialization_value=0;

  std::vector<long int> initialization_values =
    db_get_vec<long int>( INITIALIZATION_VALUES, 0 );
  ninitia = initialization_values.size();

  for ( iinitia=0; iinitia<ninitia; iinitia++ ) {
    if ( !strcmp(str,ini.initialization_names[iinitia]) )
      initialization_value = initialization_values[iinitia];
  }

  if ( initialization_value<min ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      tn::out() << "\n\nError: " << str << " should be " << min << ".\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }

  return ok;
}


long int check_unknowns_are_specified( long int task )

{
  auto &ini = tn::current_run().init;
  long int ok=1;

  if ( ini.nuknwn==0 ) {
    if ( task==CHECK_USAGE_AND_ERROR ) {
      pri( "\n\nError: no unknowns (e.g. condif_temperature, ..) initialized");
      tn::fatal(TN_EXIT_STATUS);
    }
    else {
      assert( task==CHECK_USAGE );
      ok = 0;
    }
  }

  return ok;
}

// group_materi_memory -updated_linear with materi_displacement initialised
// (F3-ULDISP, class A, owner 2026-11-25): the Professional 02-08-2026 stops
// with "materi_displacement should not be initialised" (unless check_error
// -no); the GNU accepts it (same velocity, stress and strain as without the
// displacement dof, which only adds the accumulated displacement) and warns
// once so the input can be made Professional-compatible.
void check_updated_linear_displacement( void )

{
  auto &ini = tn::current_run().init;
  long int igroup=0, max_group=-1, memory=0, ldum=0;

  if ( !ini.materi_displacement ) return;
  db_max_index( GROUP_MATERI_MEMORY, max_group, VERSION_NORMAL, GET );
  for ( igroup=0; igroup<=max_group; igroup++ ) {
    if ( !db_active_index( GROUP_MATERI_MEMORY, igroup, VERSION_NORMAL ) )
      continue;
    db_get( GROUP_MATERI_MEMORY, igroup, &memory, ldum );
    if ( memory==-UPDATED_LINEAR ) {
      pri( "Warning: group_materi_memory -updated_linear with "
        "materi_displacement is accepted by Tochnog GNU (the Professional "
        "rejects it); remove materi_displacement for Professional-compatible "
        "input." );
      return;
    }
  }
}

// bounda_time_until_value: registered so that the old corpus input
// validation_14_mesh parses, but the Professional 02-08-2026 does not know
// the record (it stops on that very input: "I do not know :
// bounda_time_until_value") and its manual has no such record. Stop the
// same way (C163 follow-up, 2026-12-08; before: a warning).
void check_bounda_time_until_value( void )

{
  long int max_index=-1;

  db_max_index( BOUNDA_TIME_UNTIL_VALUE, max_index, VERSION_NORMAL, GET );
  if ( max_index>=0 ) {
    pri( "Error in data part." );
    pri( "I do not know : bounda_time_until_value "
      "(use bounda_time_until_value_minimum)" );
    exit_tn_on_error();
  }
}

// group_materi_elasti_poisson 0.5 or 1: the Professional 02-08-2026 stops on
// the input with "Error, illegal poisson ratio detected." (C194, 2026-12-15;
// before, the GNU ran on and gave nan stresses). Other values, also outside
// (-1, 0.5), are accepted as in the Professional, and so is a group that no
// element uses (C194 verifier). -1 stops too (2026-12-17): the shear modulus
// E/(2(1+nu)) divides by zero; the Professional runs on with zero stresses.
void check_elasti_poisson( void )

{
  long int igroup=0, max_group=-1, length=1, element=0,
    max_element=-1, element_group=0, used=0, ldum=0;
  double poisson=0.;

  db_max_index( GROUP_MATERI_ELASTI_POISSON, max_group, VERSION_NORMAL, GET );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( igroup=0; igroup<=max_group; igroup++ ) {
    if ( !db_active_index( GROUP_MATERI_ELASTI_POISSON, igroup,
        VERSION_NORMAL ) ) continue;
    db_get( GROUP_MATERI_ELASTI_POISSON, igroup, &poisson, length );
    if ( !( poisson==0.5 || poisson==1. || poisson==-1. ) ) continue;
    used = 0;
    for ( element=0; element<=max_element && !used; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      element_group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
      if ( element_group==igroup ) used = 1;
    }
    if ( used ) {
      pri( "Error, illegal poisson ratio detected." );
      pri( "group_materi_elasti_poisson index ", igroup );
      exit_tn_on_error();
    }
  }
}

void check_element_node( long int check_element_node_switch )

{
  // check that elements do not have duplicate nodes
  long int ielem=0, max_elem=0, inol=0, jnol=0, nnol=0, length=0,
    *el=NULL;

  if ( check_element_node_switch==-NO ) return;

  db_max_index( ELEMENT, max_elem, VERSION_NORMAL, GET );
  if ( max_elem<0 ) return;

  el = get_new<long int>(1+MNOL);
  for ( ielem=0; ielem<=max_elem; ielem++ ) {
    if ( db_active_index( ELEMENT, ielem, VERSION_NORMAL ) ) {
      db_get( ELEMENT, ielem, el, length );
      nnol = length - 1;
      for ( inol=0; inol<nnol; inol++ ) {
        for ( jnol=inol+1; jnol<nnol; jnol++ ) {
          if ( el[1+inol]==el[1+jnol] ) {
            tn::out() << "Error: element " << ielem << " has duplicate nodes.\n";
            tn::fatal(TN_EXIT_STATUS);
          }
        }
      }
    }
  }
  delete[] el;
}

void check_nan_results( long int check_nan_switch )

{
  auto &ini = tn::current_run().init;
  // check node_dof for NAN values
  long int inod=0, max_node=0, iuknwn=0;
  double *node_dof=NULL;

  if ( check_nan_switch==-NO ) return;

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  if ( max_node<0 ) return;

  for ( inod=0; inod<=max_node; inod++ ) {
    if ( db_active_index( NODE_DOF, inod, VERSION_NORMAL ) ) {
      node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
      for ( iuknwn=0; iuknwn<ini.nuknwn; iuknwn++ ) {
        if ( node_dof[iuknwn]!=node_dof[iuknwn] ) {
          tn::out() << "Error: NAN detected in node_dof of node " << inod
               << " dof " << iuknwn << ".\n";
          tn::out() << "The solution may have diverged.\n";
          tn::fatal(TN_EXIT_STATUS);
        }
      }
    }
  }
}
