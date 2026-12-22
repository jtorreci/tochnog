/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.
*/

#include "db_records.h"
#include "run_context.h"
#include <algorithm>
#include <cstring>

namespace {

struct RecordName {
  long int record;
  const char *value;
};

// Literal record names in their original assignment order. Repeated records
// are intentional: applying the table in order preserves later overrides.
constexpr RecordName kRecordNames[] = {
  { ABOVE, "above" },
  { ABSOL, "absol" },
  { ADD, "add" },
  { MULTIPLY, "multiply" },
  { DIVIDE, "divide" },
  { MINUS, "minus" },
  { PLUS, "plus" },
  { ADD_ALWAYS, "add_always" },
  { ALL, "all" },
  { ANY, "any" },
  { ANY_BUT_NOT_ALL, "any_but_not_all" },
  { AREA, "area" },
  { AREA_ELEMENT_GROUP, "area_element_group" },
  { AREA_ELEMENT_GROUP_ELEMENT, "area_element_group_element" },
  { AREA_ELEMENT_GROUP_INTERFACE, "area_element_group_interface" },
  { AREA_ELEMENT_GROUP_NODE, "area_element_group_node" },
  { AREA_ELEMENT_GROUP_TIME, "area_element_group_time" },
  { AREA_ELEMENT_GROUP_SEQUENCE, "area_element_group_sequence" },
  { AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT, "area_element_group_sequence_element" },
  { AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP, "area_element_group_sequence_elementgroup" },
  { AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY, "area_element_group_sequence_geometry" },
  { AREA_ELEMENT_GROUP_SEQUENCE_TIME, "area_element_group_sequence_time" },
  { AREA_ELEMENT_GROUP_METHOD, "area_element_group_method" },
  { AREA_ELEMENT_GROUP_SEQUENCE_METHOD, "area_element_group_sequence_method" },
  { AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT_GROUP, "area_element_group_sequence_element_group" },
  { AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY_METHOD, "area_element_group_sequence_geometry_method" },
  { AREA_ELEMENT_GROUP_SEQUENCE_INTERFACE, "area_element_group_sequence_interface" },
  { AREA_NODE_DATAITEM, "area_node_dataitem" },
  { AREA_NODE_DATAITEM_DOUBLE, "area_node_dataitem_double" },
  { AREA_NODE_DATAITEM_INTEGER, "area_node_dataitem_integer" },
  { ASM, "asm" },
  { AVERAGE, "average" },
  { BAR, "bar" },
  { BAR2, "bar2" },
  { BAR3, "bar3" },
  { BAR4, "bar4" },
  { BCGS, "bcgs" },
  { BEAM, "beam" },
  { BEAM_ROTATION, "beam_rotation" },
  { BELOW, "below" },
  { BICG, "bicg" },
  { BJACOBI, "bjacobi" },
  { BOUNDA, "bounda" },
  { BOUNDA_ALTERNATE, "bounda_alternate" },
  { BOUNDA_FORCE, "bounda_force" },
  { BOUNDA_FACTOR, "bounda_factor" },
  { BOUNDA_FACTOR_PARABOLIC_X, "bounda_factor_parabolic_x" },
  { BOUNDA_FOUND, "bounda_found" },
  { BOUNDA_GEOMETRY_METHOD, "bounda_geometry_method" },
  { BOUNDA_DOF, "bounda_dof" },
  { BOUNDA_DOF_CYLINDRICAL, "bounda_dof_cylindrical" },
  { BOUNDA_DOF_RADIAL, "bounda_dof_radial" },
  { BOUNDA_SINE, "bounda_sine" },
  { BOUNDA_CONSTANT, "bounda_constant" },
  { BOUNDA_NORMAL, "bounda_normal" },
  { BOUNDA_TIME, "bounda_time" },
  { BOUNDA_TIME_FILE, "bounda_time_file" },
  { BOUNDA_TIME_INCREMENT, "bounda_time_increment" },
  { BOUNDA_TIME_OFFSET, "bounda_time_offset" },
  { BOUNDA_TIME_FACTOR, "bounda_time_factor" },
  { BOUNDA_TIME_ON_OFF, "bounda_time_on_off" },
  { BOUNDA_TIME_UNTIL_FORCE, "bounda_time_until_force" },
  { BOUNDA_TIME_UNTIL_DATA, "bounda_time_until_data" },
  { BOUNDA_TIME_UNTIL_VALUE_MINIMUM, "bounda_time_until_value_minimum" },
  { BOUNDA_TIME_UNTIL_FIRST, "bounda_time_until_first" },
  { BOUNDA_TIME_UNTIL_USED, "bounda_time_until_used" },
  { BOUNDA_TIME_UNTIL_VALUE, "bounda_time_until_value" },
  { BOUNDA_TIME_UNITS, "bounda_time_units" },
  { BOUNDA_TIME_USER, "bounda_time_user" },
  { BOUNDA_TIME_SMC, "bounda_time_smc" },
  { BOUNDA_TIME_SMC_OFFSET, "bounda_time_smc_offset" },
  { BOUNDA_TIME_SMC_UNITS, "bounda_time_smc_units" },
  { BOUNDA_BASELINE_CORRECTION, "bounda_baseline_correction" },
  { BOUNDA_BASELINE_CORRECTION_PARAMETERS, "bounda_baseline_correction_parameters" },
  { BOUNDA_WATER, "bounda_water" },
  { BOUNDA_UNKNOWN, "bounda_unknown" },
  { BRICK, "brick" },
  { CALCULATE_STRESSINTENSITYFACTOR, "calculate_stressintensityfactor" },
  { CG, "cg" },
  { CGS, "cgs" },
  { CHANGE, "change" },
  { CHANGE_DATAITEM, "change_dataitem" },
  { CHANGE_DATAITEM_GEOMETRY, "change_dataitem_geometry" },
  { CHANGE_DATAITEM_TIME, "change_dataitem_time" },
  { CHANGE_DATAITEM_TIME_DISCRETE, "change_dataitem_time_discrete" },
  { CHANGE_DATAITEM_TIME_METHOD, "change_dataitem_time_method" },
  { CHANGE_DATAITEM_TIME_USER, "change_dataitem_time_user" },
  { CHANGE_GEOMETRY, "change_geometry" },
  { CHANGE_GEOMETRY_TIME_USER, "change_geometry_time_user" },
  { CHEBYCHEV, "chebychev" },
  { CHECK, "check" },
  { CHECK_COMBINATION, "check_combination" },
  { CHECK_INDEX, "check_index" },
  { CHECK_DATA, "check_data" },
  { CONTROL_CHECK_DATA, "control_check_data" },
  { CHECK_ELEMENT_NODE, "check_element_node" },
  { CHECK_ELEMENT_SHAPE, "check_element_shape" },
  { CHECK_ERROR, "check_error" },
  { CHECK_MEMORY, "check_memory" },
  { CHECK_MEMORY_USAGE, "check_memory_usage" },
  { CHECK_MEMORY_USAGE_RESULT, "check_memory_usage_result" },
  { CHECK_NAN, "check_nan" },
  { CHECK_NUMBER, "check_number" },
  { CHECK_SOLVER, "check_solver" },
  { CHECK_TARGET, "check_target" },
  { CHECK_WARNING, "check_warning" },
  { CHECK_USED, "check_used" },
  { CIRCLE, "circle" },
  { CIRCLE_HOLLOW, "circle_hollow" },
  { COMPOSITE, "composite" },
  { CONDIF, "condif" },
  { CONDIF_CONVECTION, "condif_convection" },
  { CONDIF_CONVECTION_EDGE_NORMAL, "condif_convection_edge_normal" },
  { CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT, "condif_convection_edge_normal_element" },
  { CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP, "condif_convection_edge_normal_element_group" },
  { CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE, "condif_convection_edge_normal_element_node" },
  { CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE, "condif_convection_edge_normal_element_side" },
  { CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY, "condif_convection_edge_normal_geometry" },
  { CONDIF_CONVECTION_EDGE_NORMAL_NODE, "condif_convection_edge_normal_node" },
  { CONDIF_CONVECTION_GEOMETRY, "condif_convection_geometry" },
  { CONDIF_RADIATION, "condif_radiation" },
  { CONDIF_RADIATION_EDGE_NORMAL, "condif_radiation_edge_normal" },
  { CONDIF_RADIATION_EDGE_NORMAL_ELEMENT, "condif_radiation_edge_normal_element" },
  { CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP, "condif_radiation_edge_normal_element_group" },
  { CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE, "condif_radiation_edge_normal_element_node" },
  { CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE, "condif_radiation_edge_normal_element_side" },
  { CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY, "condif_radiation_edge_normal_geometry" },
  { CONDIF_RADIATION_EDGE_NORMAL_NODE, "condif_radiation_edge_normal_node" },
  { CONDIF_RADIATION_GEOMETRY, "condif_radiation_geometry" },
  { CONDIF_HEAT_EDGE_NORMAL, "condif_heat_edge_normal" },
  { CONDIF_HEAT_EDGE_NORMAL_ELEMENT, "condif_heat_edge_normal_element" },
  { CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP, "condif_heat_edge_normal_element_group" },
  { CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE, "condif_heat_edge_normal_element_node" },
  { CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR, "condif_heat_edge_normal_element_node_factor" },
  { CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE, "condif_heat_edge_normal_element_side" },
  { CONDIF_HEAT_EDGE_NORMAL_FACTOR, "condif_heat_edge_normal_factor" },
  { CONDIF_HEAT_EDGE_NORMAL_GEOMETRY, "condif_heat_edge_normal_geometry" },
  { CONDIF_HEAT_EDGE_NORMAL_NODE, "condif_heat_edge_normal_node" },
  { CONDIF_HEAT_EDGE_NORMAL_SINE, "condif_heat_edge_normal_sine" },
  { CONDIF_HEAT_EDGE_NORMAL_TIME, "condif_heat_edge_normal_time" },
  { CONDIF_HEAT_VOLUME, "condif_heat_volume" },
  { CONDIF_HEAT_VOLUME_ELEMENT, "condif_heat_volume_element" },
  { CONDIF_HEAT_VOLUME_ELEMENT_GROUP, "condif_heat_volume_element_group" },
  { CONDIF_HEAT_VOLUME_FACTOR, "condif_heat_volume_factor" },
  { CONDIF_HEAT_VOLUME_GEOMETRY, "condif_heat_volume_geometry" },
  { CONDIF_HEAT_VOLUME_SINE, "condif_heat_volume_sine" },
  { CONDIF_HEAT_VOLUME_TIME, "condif_heat_volume_time" },
  { CONDIF_HEAT_VOLUME_USER, "condif_heat_volume_user" },
  { CONDIF_HEAT_VOLUME_USER_PARAMETERS, "condif_heat_volume_user_parameters" },
  { CONDIF_TEMPERATURE, "condif_temperature" },
  { COSINUS, "cosinus" },
  { CONTACT, "contact" },
  { CONTACTSPRING, "contactspring" },
  { CONTACT_APPLY, "contact_apply" },
  { CONTACT_FRICTION, "contact_friction" },
  { CONTACT_GEOMETRY, "contact_geometry" },
  { CONTACT_GEOMETRY_SWITCH, "contact_geometry_switch" },
  { CONTACT_HEATGENERATION, "contact_heatgeneration" },
  { CONTACT_HEAT_GENERATION, "contact_heat_generation" },
  { CONTACT_PENALTY_PRESSURE, "contact_penalty_pressure" },
  { CONTACT_PENALTY_TEMPERATURE, "contact_penalty_temperature" },
  { CONTACT_PENALTY_VELOCITY, "contact_penalty_velocity" },
  { CONTACT_PLASTI_FRICTION, "contact_plasti_friction" },
  { CONTACT_RELAXATION, "contact_relaxation" },
  { CONTACT_STICK, "contact_stick" },
  { CONTACT_TARGET_ELEMENT_GROUP, "contact_target_element_group" },
  { CONTACT_TARGET_GEOMETRY, "contact_target_geometry" },
  { CONTACT_TARGET_GEOMETRY_SWITCH, "contact_target_geometry_switch" },
  { CONTROL_CHANGE_DATAITEM_APPLY, "control_change_dataitem_apply" },
  { CONTROL_BOUNDA_RELAX, "control_bounda_relax" },
  { CONTROL_BOUNDA_RELAX_GEOMETRY, "control_bounda_relax_geometry" },
  { K0, "k0" },
  { K0_SIG, "k0_sig" },
  { ELEMENT_DOF_INITIAL, "element_dof_initial" },
  { ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER, "element_dof_initial_specific_number" },
  { ELEMENT_DOF_INITIAL_SPECIFIC_VALUE, "element_dof_initial_specific_value" },
  { ELEMENT_DOF_INITIAL_APPLIED, "element_dof_initial_applied" },
  { POST_APPLY, "post_apply" },
  { CONTROL_POST, "control_post" },
  { CONTROL_POST_APPLY, "control_post_apply" },
  { CONTROL_POST_ELEMENT_FORCE, "control_post_element_force" },
  { PRINT_DATABASE_CALCULATION, "print_database_calculation" },
  { PRINT_GID_CALCULATION, "print_gid_calculation" },
  { PRINT_GID_COORD, "print_gid_coord" },
  { PRINT_GID_DEFINE, "print_gid_define" },
  { PRINT_GID_GROUP, "print_gid_group" },
  { PRINT_GID_MESH_ACTIVATE_GRAVITY, "print_gid_mesh_activate_gravity" },
  { PRINT_GID_NODE_TYPE, "print_gid_node_type" },
  { PRINT_GID_SMOOTH_DOF, "print_gid_smooth_dof" },
  { PRINT_GID_SMOOTH_N, "print_gid_smooth_n" },
  { PRINT_GID_SPRING2, "print_gid_spring2" },
  { PRINT_GMSH_CALCULATION, "print_gmsh_calculation" },
  { PRINT_GMSH_DUMMY, "print_gmsh_dummy" },
  { PRINT_GMSH_NODE_TYPE, "print_gmsh_node_type" },
  { PRINT_TECPLOT_CALCULATION, "print_tecplot_calculation" },
  { PRINT_VTK_CALCULATION, "print_vtk_calculation" },
  { PRINT_VTK_COORD, "print_vtk_coord" },
  { PRINT_VTK_GROUP, "print_vtk_group" },
  { PRINT_VTK_NODE_TYPE, "print_vtk_node_type" },
  { PRINT_FRD_FREECAD, "print_frd_freecad" },
  { PRINT_FRD_PREPOMAX, "print_frd_prepomax" },
  { PRINT_GROUP_DATA, "print_group_data" },
  { GEOMETRY_NODE_TYPE, "geometry_node_type" },
  { GEOMETRY_PROJECTION_TYPE, "geometry_projection_type" },
  { PROJECT_INSIDE, "project_inside" },
  { PROJECT_EXACT, "project_exact" },
  { PRINT_NODE_GEOMETRY_PRESENT, "print_node_geometry_present" },
  { PRINT_NODE_GEOMETRY_PRESENT_NODE_TYPE, "print_node_geometry_present_node_type" },
  { NODE_GEOMETRY_PRESENT, "node_geometry_present" },
  { PRINT_ELEMENT_GEOMETRY_PRESENT, "print_element_geometry_present" },
  { PRINT_ELEMENT_GEOMETRY_PRESENT_NODE_TYPE, "print_element_geometry_present_node_type" },
  { ELEMENT_GEOMETRY_PRESENT, "element_geometry_present" },
  { MESH_BOUNDARY, "mesh_boundary" },
  { MESH_CORRECT, "mesh_correct" },
  { ELEMENT_BOUNDARY, "element_boundary" },
  { CONTROL_CONTACT_APPLY, "control_contact_apply" },
  { CONTROL_CRACK, "control_crack" },
  { CONTROL_DATA_ACTIVATE, "control_data_activate" },
  { CONTROL_DATA_ARITHMETIC, "control_data_arithmetic" },
  { CONTROL_DATA_ARITHMETIC_DOUBLE, "control_data_arithmetic_double" },
  { CONTROL_DATA_COPY, "control_data_copy" },
  { CONTROL_DATA_COPY_FACTOR, "control_data_copy_factor" },
  { CONTROL_DATA_COPY_INDEX, "control_data_copy_index" },
  { CONTROL_DATA_COPY_INDEX_FACTOR, "control_data_copy_index_factor" },
  { CONTROL_DATA_DELETE, "control_data_delete" },
  { CONTROL_DATA_INITELDOF_GEOMETRY, "control_data_initeldof_geometry" },
  { CONTROL_DATA_PUT, "control_data_put" },
  { CONTROL_DATA_PUT_DOUBLE, "control_data_put_double" },
  { CONTROL_DATA_PUT_DOUBLE_NODE, "control_data_put_double_node" },
  { CONTROL_DATA_PUT_INTEGER, "control_data_put_integer" },
  { CONTROL_DISTRIBUTE, "control_distribute" },
  { CONTROL_DISTRIBUTE_CORRELATION_DISTANCE, "control_distribute_correlation_distance" },
  { CONTROL_DISTRIBUTE_CORRELATION_LENGTH, "control_distribute_correlation_length" },
  { CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM, "control_distribute_minimum_maximum" },
  { CONTROL_DISTRIBUTE_PARAMETERS, "control_distribute_parameters" },
  { CONTROL_DISTRIBUTE_SEED, "control_distribute_seed" },
  { CONTROL_DISTRIBUTE_VALUES, "control_distribute_values" },
  { CONTROL_GROUNDFLOW_CONSOLIDATION_APPLY, "control_groundflow_consolidation_apply" },
  { CONTROL_GROUNDFLOW_NONSATURATED_APPLY, "control_groundflow_nonsaturated_apply" },
  { CONTROL_GROUNDFLOW_SEEPAGE_APPLY, "control_groundflow_seepage_apply" },
  { CONTROL_EIGEN, "control_eigen" },
  { CONTROL_EIGEN_SCALE, "control_eigen_scale" },
  { CONTROL_EIGEN_VALUES, "control_eigen_values" },
  { CONTROL_MATERI_DIFFUSION, "control_materi_diffusion" },
  { CONTROL_MESH_ACTIVATE_GRAVITY_APPLY, "control_mesh_activate_gravity_apply" },
  { CONTROL_MESH_ADJUST_GEOMETRY, "control_mesh_adjust_geometry" },
  { CONTROL_MESH_CHANGE_ELEMENT_GROUP, "control_mesh_change_element_group" },
  { CONTROL_MESH_DELETE_GEOMETRY, "control_mesh_delete_geometry" },
  { CONTROL_MESH_DELETE_GEOMETRY_ELEMENT, "control_mesh_delete_geometry_element" },
  { CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP, "control_mesh_delete_geometry_elementgroup" },
  { CONTROL_MESH_DELETE_GEOMETRY_FACTOR, "control_mesh_delete_geometry_factor" },
  { CONTROL_MESH_DELETE_GEOMETRY_MOVENODES, "control_mesh_delete_geometry_movenodes" },
  { CONTROL_MESH_DELETE_GEOMETRY_DIRECT, "control_mesh_delete_geometry_direct" },
  { CONTROL_MESH_DELETE_GEOMETRY_METHOD, "control_mesh_delete_geometry_method" },
  { CONTROL_MESH_DELETE_GEOMETRY_PROJECTION_TYPE, "control_mesh_delete_geometry_projection_type" },
  { CONTROL_MESH_DELETE_GEOMETRY_STOP, "control_mesh_delete_geometry_stop" },
  { CONTROL_MESH_DELETE_GEOMETRY_STOP_GEOMETRY, "control_mesh_delete_geometry_stop_geometry" },
  { CONTROL_MESH_DELETE_ELEMENT, "control_mesh_delete_element" },
  { CONTROL_MESH_DELETE_SMALL, "control_mesh_delete_small" },
  { CONTROL_MESH_COPY, "control_mesh_copy" },
  { CONTROL_MESH_CUT_GEOMETRY, "control_mesh_cut_geometry" },
  { CONTROL_MESH_CUT_NODE_FORCE, "control_mesh_cut_node_force" },
  { CONTROL_MESH_EXTRUDE, "control_mesh_extrude" },
  { CONTROL_MESH_EXTRUDE_N, "control_mesh_extrude_n" },
  { CONTROL_MESH_EXTRUDE_DIRECTION, "control_mesh_extrude_direction" },
  { CONTROL_MESH_EXTRUDE_ELEMENT, "control_mesh_extrude_element" },
  { CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW, "control_mesh_extrude_element_group_new" },
  { CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP, "control_mesh_extrude_contact_spring_element_group" },
  { CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW, "control_mesh_extrude_contact_spring_element_group_new" },
  { CONTROL_MESH_GENERATE_BEAM, "control_mesh_generate_beam" },
  { CONTROL_MESH_GENERATE_CONTACTSPRING, "control_mesh_generate_contactspring" },
  { CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT, "control_mesh_generate_contactspring_element" },
  { CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT_GROUP, "control_mesh_generate_contactspring_element_group" },
  { CONTROL_MESH_GENERATE_INTERFACE, "control_mesh_generate_interface" },
  { CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY, "control_mesh_generate_interface_geometry" },
  { CONTROL_MESH_GENERATE_INTERFACE_METHOD, "control_mesh_generate_interface_method" },
  { CONTROL_MESH_GENERATE_SPRING1, "control_mesh_generate_spring1" },
  { CONTROL_MESH_GENERATE_SPRING2, "control_mesh_generate_spring2" },
  { CONTROL_MESH_GENERATE_TRUSS, "control_mesh_generate_truss" },
  { CONTROL_MESH_GENERATE_TRUSSBEAM, "control_mesh_generate_trussbeam" },
  { CONTROL_MESH_GENERATE_TRUSS_BEAM_LOOSE, "control_mesh_generate_truss_beam_loose" },
  { CONTROL_MESH_GENERATE_TRUSS_BEAM_SEPARATE, "control_mesh_generate_truss_beam_separate" },
  { CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO, "control_mesh_generate_truss_beam_macro" },
  { CONTROL_MESH_CONVERT, "control_mesh_convert" },
  { CONTROL_MESH_CONVERT_ELEMENT_GROUP, "control_mesh_convert_element_group" },
  { CONTROL_MESH_KEEP_ELEMENT, "control_mesh_keep_element" },
  { CONTROL_MESH_KEEP_ELEMENT_GROUP, "control_mesh_keep_element_group" },
  { CONTROL_MESH_KEEP_GEOMETRY, "control_mesh_keep_geometry" },
  { CONTROL_MESH_KEEP_NODE, "control_mesh_keep_node" },
  { CONTROL_MESH_MACRO, "control_mesh_macro" },
  { CONTROL_MESH_MACRO_ELEMENT, "control_mesh_macro_element" },
  { CONTROL_MESH_MACRO_PARAMETERS, "control_mesh_macro_parameters" },
  { CONTROL_MESH_MACRO_SET_NODE_BOUNDARY, "control_mesh_macro_set_node_boundary" },
  { CONTROL_MESH_MERGE, "control_mesh_merge" },
  { CONTROL_MESH_MERGE_EPSCOORD, "control_mesh_merge_epscoord" },
  { CONTROL_MESH_MERGE_MACRO_GENERATE, "control_mesh_merge_macro_generate" },
  { CONTROL_MESH_MERGE_NOT, "control_mesh_merge_geometry_not" },
  { CONTROL_MESH_MERGE_GEOMETRY, "control_mesh_merge_geometry" },
  { CONTROL_MESH_MIRROR, "control_mesh_mirror" },
  { CONTROL_MESH_NEW_MESH, "control_mesh_new_mesh" },
  { CONTROL_MESH_NEW_MESH_ELEMENT, "control_mesh_new_mesh_element" },
  { CONTROL_MESH_NEW_MESH_REGION, "control_mesh_new_mesh_region" },
  { CONTROL_MESH_MOVE, "control_mesh_move" },
  { CONTROL_MESH_MULTIPLY, "control_mesh_multiply" },
  { CONTROL_MESH_REFINE_GLOBALLY, "control_mesh_refine_globally" },
  { CONTROL_MESH_REFINE_GLOBALLY_GEOMETRY, "control_mesh_refine_globally_geometry" },
  { CONTROL_MESH_REFINE_LOCALLY, "control_mesh_refine_locally" },
  { CONTROL_MESH_REFINE_LOCALLY_GEOMETRY, "control_mesh_refine_locally_geometry" },
  { CONTROL_MESH_REFINE_LOCALLY_NOT, "control_mesh_refine_locally_not" },
  { CONTROL_MESH_REFINE_LOCALLY_ONLY, "control_mesh_refine_locally_only" },
  { CONTROL_MESH_REFINE_LOCALLY_MINIMAL_SIZE, "control_mesh_refine_locally_minimal_size" },
  { CONTROL_MESH_REFINE_LOCALLY_NOT_METHOD, "control_mesh_refine_locally_not_method" },
  { CONTROL_MESH_REFINE_LOCALLY_ONLY_METHOD, "control_mesh_refine_locally_only_method" },
  { CONTROL_MESH_REFINE_LOCALLY_UNKNOWN, "control_mesh_refine_locally_unknown" },
  { CONTROL_MESH_REMESH, "control_mesh_remesh" },
  { CONTROL_MESH_REMESH_FACTOR, "control_mesh_remesh_factor" },
  { CONTROL_MESH_REMOVE, "control_mesh_remove" },
  { CONTROL_MESH_RENUMBER, "control_mesh_renumber" },
  { CONTROL_MESH_ROTATE, "control_mesh_rotate" },
  { CONTROL_MESH_ROTATE_ANGLE, "control_mesh_rotate_angle" },
  { CONTROL_MESH_SPLIT, "control_mesh_split" },
  { CONTROL_MESH_REMOVE_GEOMETRY, "control_mesh_remove_geometry" },
  { CONTROL_MESH_DUPLICATE_ELEMENT_GROUP, "control_mesh_duplicate_element_group" },
  { CONTROL_MESH_RENUMBER_ELEMENT_GEOMETRY_OFFSET, "control_mesh_renumber_element_geometry_offset" },
  { CONTROL_MESH_RENUMBER_ELEMENT_GROUP_OFFSET, "control_mesh_renumber_element_group_offset" },
  { CONTROL_MESH_SPLIT_ELEMENT_FROM, "control_mesh_split_element_from" },
  { CONTROL_MESH_SPLIT_ELEMENT_TO, "control_mesh_split_element_to" },
  { CONTROL_MESH_CONVERT_QUAD9_QUAD6, "control_mesh_convert_quad9_quad6" },
  { CONTROL_MESH_CONVERT_TRIA6_TRIA3, "control_mesh_convert_tria6_tria3" },
  { CONTROL_MESH_SPLIT_ONLY, "control_mesh_split_only" },
  { CONTROL_MESH_SWITCH, "control_mesh_switch" },
  { CONTROL_RESET_DOF, "control_reset_dof" },
  { CONTROL_RESET_ELEMENT_DOF, "control_reset_element_dof" },
  { CONTROL_RESET_ELEMENT_GROUP, "control_reset_element_group" },
  { CONTROL_RESET_GEOMETRY, "control_reset_geometry" },
  { CONTROL_RESET_INTERFACE, "control_reset_interface" },
  { CONTROL_RESET_INTERFACE_STRAIN, "control_reset_interface_strain" },
  { CONTROL_RESET_NODE, "control_reset_node" },
  { CONTROL_RESET_VALUE_CONSTANT, "control_reset_value_constant" },
  { CONTROL_RESET_VALUE_DOF, "control_reset_value_dof" },
  { CONTROL_RESET_VALUE_DOF_DIAGRAM, "control_reset_value_dof_diagram" },
  { CONTROL_RESET_VALUE_EXPONENT, "control_reset_value_exponent" },
  { CONTROL_RESET_VALUE_LINEAR, "control_reset_value_linear" },
  { CONTROL_RESET_VALUE_LOGARITHMIC, "control_reset_value_logarithmic" },
  { CONTROL_RESET_VALUE_LOGARITHMIC_SECOND, "control_reset_value_logarithmic_second" },
  { CONTROL_RESET_VALUE_METHOD, "control_reset_value_method" },
  { CONTROL_RESET_VALUE_MULTI_LINEAR, "control_reset_value_multi_linear" },
  { CONTROL_RESET_VALUE_POWER, "control_reset_value_power" },
  { CONTROL_RESET_VALUE_SQUARE_ROOT, "control_reset_value_square_root" },
  { CONTROL_OPTIONS_CONVECTION, "control_options_convection" },
  { CONTROL_OPTIONS_INERTIA, "control_options_inertia" },
  { CONTROL_OPTIONS_RELAXATION, "control_options_relaxation" },
  { CONTROL_OPTIONS_SKIP_GRAVITY, "control_options_skip_gravity" },
  { CONTROL_OPTIONS_SKIP_GROUNDFLOW_NONLINEAR, "control_options_skip_groundflow_nonlinear" },
  { CONTROL_OPTIONS_SKIP_PLASTICITY, "control_options_skip_plasticity" },
  { CONTROL_OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE, "control_options_skip_groundflow_materidivergence" },
  { CONTROL_OPTIONS_SOLVER, "control_options_solver" },
  { CONTROL_SOLVER_BICG_RESTART, "control_solver_bicg_restart" },
  { CONTROL_SOLVER_BICG_STOP, "control_solver_bicg_stop" },
  { CONTROL_SOLVER_MATRIX_SAVE, "control_solver_matrix_save" },
  { CONTROL_SOLVER_PARDISO_ORDERING, "control_solver_pardiso_ordering" },
  { CONTROL_SOLVER_PARDISO_OUT_OF_CORE, "control_solver_pardiso_out_of_core" },
  { CONTROL_OPTIONS_SOLVER_BICG_ERROR, "control_options_solver_bicg_error" },
  { CONTROL_OPTIONS_SOLVER_BICG_ERROR_MINIMUM, "control_options_solver_bicg_error_minimum" },
  { CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE, "control_options_solver_petsc_ksptype" },
  { CONTROL_OPTIONS_SOLVER_PETSC_MG, "control_options_solver_petsc_mg" },
  { CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE, "control_options_solver_petsc_pctype" },
  { CONTROL_PRINT, "control_print" },
  { CONTROL_PRINT_DATABASE, "control_print_database" },
  { CONTROL_DATA_SAVE, "control_data_save" },
  { CONTROL_PRINT_GID_SAVE_DIFFERENCE, "control_print_gid_save_difference" },
  { CONTROL_PRINT_DATABASE_METHOD, "control_print_database_method" },
  { CONTROL_PRINT_ELEMENT, "control_print_element" },
  { CONTROL_PRINT_ELEMENT_METHOD, "control_print_element_method" },
  { CONTROL_PRINT_DATA_VERSUS_DATA, "control_print_data_versus_data" },
  { CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR, "control_print_data_versus_data_factor" },
  { CONTROL_PRINT_DX, "control_print_dx" },
  { CONTROL_PRINT_DX_TIME, "control_print_dx_time" },
  { CONTROL_PRINT_FILTER, "control_print_filter" },
  { CONTROL_PRINT_GID, "control_print_gid" },
  { CONTROL_PRINT_GID_EMPTY, "control_print_gid_empty" },
  { CONTROL_PRINT_GID_MESH, "control_print_gid_mesh" },
  { CONTROL_PRINT_GID_TIME, "control_print_gid_time" },
  { CONTROL_PRINT_GID_BEAM_VECTORS, "control_print_gid_beam_vectors" },
  { CONTROL_PRINT_GID_COORD, "control_print_gid_coord" },
  { CONTROL_PRINT_GID_ELEMENT_MPC, "control_print_gid_element_mpc" },
  { CONTROL_PRINT_GID_GROUP, "control_print_gid_group" },
  { CONTROL_PRINT_GID_MESH_ACTIVATE_GRAVITY, "control_print_gid_mesh_activate_gravity" },
  { CONTROL_PRINT_GID_NODE_TYPE, "control_print_gid_node_type" },
  { CONTROL_PRINT_GID_OTHER, "control_print_gid_other" },
  { CONTROL_PRINT_GID_SMOOTH_N, "control_print_gid_smooth_n" },
  { CONTROL_PRINT_GID_SPRING2, "control_print_gid_spring2" },
  { CONTROL_PRINT_GID_TRUSS_VECTOR, "control_print_gid_truss_vector" },
  { CONTROL_PRINT_GID_DOF, "control_print_gid_dof" },
  { CONTROL_PRINT_GID_DOF_CALCUL, "control_print_gid_dof_calcul" },
  { CONTROL_PRINT_GID_ELEMENT_GROUP, "control_print_gid_element_group" },
  { CONTROL_PRINT_GID_SMOOTH_DOF, "control_print_gid_smooth_dof" },
  { CONTROL_PRINT_GID_BEAM_VECTORS_NORMAL, "control_print_gid_beam_vectors_normal" },
  { CONTROL_PRINT_GID_TRUSS_VECTOR_NORMAL, "control_print_gid_truss_vector_normal" },
  { CONTROL_PRINT_GMV, "control_print_gmv" },
  { CONTROL_PRINT_GMV_MESH, "control_print_gmv_mesh" },
  { CONTROL_PRINT_HISTORY, "control_print_history" },
  { CONTROL_PRINT_HISTORY_FACTOR, "control_print_history_factor" },
  { CONTROL_PRINT_HISTORY_SMOOTH, "control_print_history_smooth" },
  { CONTROL_PRINT_HISTORY_RELATIVE_TIME, "control_print_history_relative_time" },
  { CONTROL_PRINT_PLOTMTV, "control_print_plotmtv" },
  { CONTROL_PRINT_PLOTMTV_MESH, "control_print_plotmtv_mesh" },
  { CONTROL_PRINT_INTERFACE_STRESS, "control_print_interface_stress" },
  { CONTROL_PRINT_INTERFACE_STRESS_2D_COORDINATES, "control_print_interface_stress_2d_coordinates" },
  { CONTROL_PRINT_INTERFACE_STRESS_3D_GEOMETRY, "control_print_interface_stress_3d_geometry" },
  { CONTROL_PRINT_INTERFACE_STRESS_3D_ORDER, "control_print_interface_stress_3d_order" },
  { CONTROL_PRINT_MATLAB, "control_print_matlab" },
  { CONTROL_PRINT_NUMBER_ITERATIONS, "control_print_number_iterations" },
  { CONTROL_PRINT_PARTIALNAME, "control_print_partialname" },
  { CONTROL_PRINT_TECPLOT, "control_print_tecplot" },
  { CONTROL_PRINT_TECPLOT_MESH, "control_print_tecplot_mesh" },
  { CONTROL_PRINT_UNKNOWNS, "control_print_unknowns" },
  { CONTROL_PRINT_UNKNOWNSRHSIDE, "control_print_unknownsrhside" },
  { CONTROL_PRINT_VTK, "control_print_vtk" },
  { CONTROL_PRINT_VTK_DOF, "control_print_vtk_dof" },
  { CONTROL_PRINT_VTK_COORD, "control_print_vtk_coord" },
  { CONTROL_PRINT_VTK_DOF_CALCUL, "control_print_vtk_dof_calcul" },
  { CONTROL_PRINT_VTK_EMPTY, "control_print_vtk_empty" },
  { CONTROL_PRINT_VTK_NODE_METHOD, "control_print_vtk_node_method" },
  { CONTROL_PRINT_VTK_OTHER, "control_print_vtk_other" },
  { CONTROL_PRINT_TABULAR, "control_print_tabular" },
  { CONTROL_PRINT_GMSH, "control_print_gmsh" },
  { CONTROL_PRINT_GMSH_DUMMY, "control_print_gmsh_dummy" },
  { CONTROL_PRINT_GMSH_ELEMENT_DATA, "control_print_gmsh_element_data" },
  { CONTROL_PRINT_GMSH_NODE_METHOD, "control_print_gmsh_node_method" },
  { CONTROL_PRINT_FRD, "control_print_frd" },
  { CONTROL_PRINT_FRD_FREECAD, "control_print_frd_freecad" },
  { CONTROL_PRINT_FRD_PREPOMAX, "control_print_frd_prepomax" },
  { CONTROL_PRINT_DOF, "control_print_dof" },
  { CONTROL_PRINT_DOF_ID, "control_print_dof_id" },
  { CONTROL_PRINT_DOF_LINE, "control_print_dof_line" },
  { CONTROL_PRINT_DOF_LINE_COORDINATES, "control_print_dof_line_coordinates" },
  { CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP, "control_print_dof_line_element_group" },
  { CONTROL_PRINT_DOF_LINE_EPS_ISO, "control_print_dof_line_eps_iso" },
  { CONTROL_PRINT_DOF_LINE_METHOD, "control_print_dof_line_method" },
  { CONTROL_PRINT_DOF_LINE_MOVE, "control_print_dof_line_move" },
  { CONTROL_PRINT_DOF_LINE_N, "control_print_dof_line_n" },
  { CONTROL_PRINT_DOF_LINE_TIME, "control_print_dof_line_time" },
  { CONTROL_PRINT_DOF_POINT, "control_print_dof_point" },
  { CONTROL_PRINT_DOF_POINT_COORDINATES, "control_print_dof_point_coordinates" },
  { CONTROL_PRINT_DOF_POINT_TIME, "control_print_dof_point_time" },
  { CONTROL_PRINT_DOF_SMOOTH_DOF, "control_print_dof_smooth_dof" },
  { CONTROL_PRINT_DOF_SMOOTH_N, "control_print_dof_smooth_n" },
  { CONTROL_PRINT_NODE, "control_print_node" },
  { CONTROL_PRINT_NODE_ANGULAR, "control_print_node_angular" },
  { CONTROL_PRINT_NODE_ANGULAR_MIDDLE, "control_print_node_angular_middle" },
  { CONTROL_PRINT_NODE_GEOMETRY, "control_print_node_geometry" },
  { CONTROL_PRINT_NODE_SORT, "control_print_node_sort" },
  { CONTROL_PRINT_NODE_ZERO, "control_print_node_zero" },
  { CONTROL_PRINT_FREQUENCY_TIMEINTERVAL, "control_print_frequency_timeinterval" },
  { CONTROL_PRINT_FREQUENCY_TIMEINTERVAL_TIME, "control_print_frequency_timeinterval_time" },
  { CONTROL_PRINT_FREQUENCY_TIMESTEP, "control_print_frequency_timestep" },
  { CONTROL_PRINT_FREQUENCY_TIMESTEP_COUNT, "control_print_frequency_timestep_count" },
  { CONTROL_PRINT_BEAM_FORCE_MOMENT, "control_print_beam_force_moment" },
  { CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES, "control_print_beam_force_moment_coordinates" },
  { CONTROL_PRINT_BEAM_FORCE_MOMENT_SWITCH, "control_print_beam_force_moment_switch" },
  { CONTROL_PRINT_MATERI_STRESS_FORCE, "control_print_materi_stress_force" },
  { CONTROL_RELAXATION_CONDIF_TEMPERATURE, "control_relaxation_condif_temperature" },
  { CONTROL_RELAXATION_GROUNDFLOW_PRESSURE, "control_relaxation_groundflow_pressure" },
  { CONTROL_RELAXATION_MAXWELL_E, "control_relaxation_maxwell_e" },
  { CONTROL_RELAXATION_MATERI_VELOCITY, "control_relaxation_materi_velocity" },
  { CONTROL_RELAXATION_WAVE_FSCALAR, "control_relaxation_wave_fscalar" },
  { CONTROL_REPEAT, "control_repeat" },
  { CONTROL_REPEAT_UNTIL_ITEM, "control_repeat_until_item" },
  { CONTROL_REPEAT_UNTIL_TOLERANCE, "control_repeat_until_tolerance" },
  { CONTROL_REPEAT_UNTIL_VALUE, "control_repeat_until_value" },
  { CONTROL_REPEAT_SAVE, "control_repeat_save" },
  { CONTROL_REPEAT_SAVE_CALCULATE, "control_repeat_save_calculate" },
  { CONTROL_RESTART, "control_restart" },
  { CONTROL_UNKNOWN_FREEZE, "control_unknown_freeze" },
  { CONTROL_UNKNOWN_RESET_GEOMETRY, "control_unknown_reset_geometry" },
  { CONTROL_UNKNOWN_RESET_UNKNOWN, "control_unknown_reset_unknown" },
  { CONTROL_UNKNOWN_RESET_VALUE, "control_unknown_reset_value" },
  { CONTROL_TIMESTEP, "control_timestep" },
  { CONTROL_TIMESTEP_ITERATIONS, "control_timestep_iterations" },
  { CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC, "control_timestep_iterations_automatic" },
  { CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP, "control_timestep_iterations_automatic_stop" },
  { CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED, "control_timestep_iterations_automatic_minimum_maximum_wished" },
  { CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS, "control_timestep_adjust_minimum_iterations" },
  { CONTROL_TIMESTEP_UNTIL_DATA, "control_timestep_until_data" },
  { CONTROL_TIMESTEP_UNTIL_MINIMUM, "control_timestep_until_minimum" },
  { CONTROL_TIMESTEP_UNTIL_MAXIMUM, "control_timestep_until_maximum" },
  { CONTROL_TIMESTEP_SIZE_AUTOMATIC_DECREASE, "control_timestep_size_automatic_decrease" },
  { CONTROL_TIMESTEP_MULTIPLIER, "control_timestep_multiplier" },
  { CR, "cr" },
  { CRACK_DIRECTION, "crack_direction" },
  { CRACK_NODES, "crack_nodes" },
  { CRACK_ELEMENTGROUP, "crack_elementgroup" },
  { CRACK_LENGTH, "crack_length" },
  { CRACK_STRESSINTENSITYFACTOR, "crack_stressintensityfactor" },
  { CRACK_TIP, "crack_tip" },
  { CYLINDER_HOLLOW, "cylinder_hollow" },
  { DATABASE, "database" },
  { DEPENDENCY, "dependency" },
  { DEPENDENCY_DIAGRAM, "dependency_diagram" },
  { DEPENDENCY_ITEM, "dependency_item" },
  { DIAGONAL, "diagonal" },
  { EMPTY, "empty" },
  { MATERI_DISPLACEMENT, "materi_displacement" },
  { DOF, "dof" },
  { DOF_AMOUNT, "dof_amount" },
  { DOF_LABEL, "dof_label" },
  { DOF_PRINCIPAL, "dof_principal" },
  { DOF_SCAL_VEC_MAT, "dof_scal_vec_mat" },
  { DOF_TYPE, "dof_type" },
  { DOF_ELEMENT_DOF, "dof_element_dof" },
  { DOF_LIMIT, "dof_limit" },
  { DATA_ACTIVATE, "data_activate" },
  { DATA_ACTIVATE_TIME, "data_activate_time" },
  { DATA_DELETE, "data_delete" },
  { DATA_DELETE_TIME, "data_delete_time" },
  { DATA_IGNORE, "data_ignore" },
  { DTIME, "dtime" },
  { DYNAMIC, "dynamic" },
  { ELEMENT, "element" },
  { ELEMENT_ADJUST, "element_adjust" },
  { ELEMENT_BEAM_DIRECTION, "element_beam_direction" },
  { ELEMENT_BEAM_MOMENT, "element_beam_moment" },
  { ELEMENT_BEAM_DIRECTION_Z, "element_beam_direction_z" },
  { ELEMENT_BEAM_FORCE_MOMENT, "element_beam_force_moment" },
  { ELEMENT_CONTACTSPRING_DIRECTION, "element_contactspring_direction" },
  { ELEMENT_CONTACTSPRING_FORCE, "element_contactspring_force" },
  { ELEMENT_DELETE_FACTOR, "element_delete_factor" },
  { ELEMENT_DELETE_TIMES, "element_delete_times" },
  { ELEMENT_DISTRIBUTE, "element_distribute" },
  { ELEMENT_DISTRIBUTE_VALUES, "element_distribute_values" },
  { ELEMENT_DOF, "element_dof" },
  { ELEMENT_DOF_INITIALISED, "element_dof_initialised" },
  { ELEMENT_EMPTY, "element_empty" },
  { ELEMENT_GEOMETRY, "element_geometry" },
  { ELEMENT_GROUP, "element_group" },
  { ELEMENT_GROUP_APPLY, "element_group_apply" },
  { MESH_ELEMENT_GROUP_APPLY, "mesh_element_group_apply" },
  { CONTROL_MESH_ELEMENT_GROUP_APPLY, "control_mesh_element_group_apply" },
  { CONTROL_ELEMENT_GROUP_APPLY, "control_element_group_apply" },
  { CONTROL_ELEMENT_GROUP, "control_element_group" },
  { ELEMENT_GROUP_AREA_ELEMENT_GROUP, "element_group_area_element_group" },
  { ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP, "element_group_area_element_group_sequence_elementgroup" },
  { ELEMENT_MACRO_GENERATE, "element_macro_generate" },
  { ELEMENT_MASS, "element_mass" },
  { ELEMENT_MATRIX_DELETE, "element_matrix_delete" },
  { ELEMENT_MATRIX_UNKNOWNS, "element_matrix_unknowns" },
  { ELEMENT_MATRIX_VALUES, "element_matrix_values" },
  { ELEMENT_MATRIX_SECOND_VALUES, "element_matrix_second_values" },
  { ELEMENT_MIDDLE, "element_middle" },
  { ELEMENT_NORMAL, "element_normal" },
  { NODE_NORMAL, "node_normal" },
  { ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL, "element_intpnt_materi_plasti_hardsoil_gammap_initial" },
  { ELEMENT_NONLOCAL, "element_nonlocal" },
  { ELEMENT_NONLOCAL_IPOINT, "element_nonlocal_ipoint" },
  { ELEMENT_NONLOCAL_WEIGHT, "element_nonlocal_weight" },
  { ELEMENT_RADIUS, "element_radius" },
  { ELEMENT_RHSIDE_DELETE, "element_rhside_delete" },
  { ELEMENT_SPRING_DIRECTION, "element_spring_direction" },
  { ELEMENT_SPRING_FORCE, "element_spring_force" },
  { ELEMENT_INTERFACE_STRAIN_NORMAL, "element_interface_strain_normal" },
  { ELEMENT_INTERFACE_FORCE_TANG, "element_interface_force_tang" },
  { ELEMENT_INTERFACE_FORCE_TANG2, "element_interface_force_tang2" },
  { ELEMENT_INTERFACE_FORCE_NORM, "element_interface_force_norm" },
  { ELEMENT_STRAINENERGY, "element_strainenergy" },
  { ELEMENT_FLUX_TEMPERATURE, "element_flux_temperature" },
  { ELEMENT_TENDON_DIRECTION, "element_tendon_direction" },
  { ELEMENT_TENDON_INTERSECTIONS, "element_tendon_intersections" },
  { ELEMENT_TENDON_NUMBER, "element_tendon_number" },
  { ELEMENT_TENDON_STRAIN, "element_tendon_strain" },
  { ELEMENT_TENDON_STRESS, "element_tendon_stress" },
  { ELEMENT_TENDON_VOLUME, "element_tendon_volume" },
  { ELEMENT_TRUSS_DIRECTION, "element_truss_direction" },
  { ELEMENT_TRUSS_FORCE, "element_truss_force" },
  { ELEMENT_TRUSS_STRAIN, "element_truss_strain" },
  { ELEMENT_TRUSS_STRAIN_TEMPERATURE, "element_truss_strain_temperature" },
  { ELEMENT_VOLUME, "element_volume" },
  { ELEMENT_STRAIN_VOLUME, "element_strain_volume" },
  { EISENSTAT, "eisenstat" },
  { EVERYTHING, "everything" },
  { EXIT_TOCHNOG, "exit_tochnog" },
  { FIXED_IN_SPACE, "fixed_in_space" },
  { FOLLOW_MATERIAL, "follow_material" },
  { FORCE, "force" },
  { FORCE_ELEMENT_EDGE, "force_element_edge" },
  { FORCE_ELEMENT_EDGE_ELEMENT, "force_element_edge_element" },
  { FORCE_ELEMENT_EDGE_ELEMENT_GROUP, "force_element_edge_element_group" },
  { FORCE_ELEMENT_EDGE_ELEMENT_NODE, "force_element_edge_element_node" },
  { FORCE_ELEMENT_EDGE_ELEMENT_SIDE, "force_element_edge_element_side" },
  { FORCE_ELEMENT_EDGE_NODE, "force_element_edge_node" },
  { FORCE_ELEMENT_EDGE_NODE_FACTOR, "force_element_edge_node_factor" },
  { FORCE_ELEMENT_EDGE_DIAGRAM, "force_element_edge_diagram" },
  { FORCE_ELEMENT_EDGE_FACTOR, "force_element_edge_factor" },
  { FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X, "force_element_edge_multi_linear_factor_x" },
  { FORCE_ELEMENT_EDGE_GEOMETRY, "force_element_edge_geometry" },
  { FORCE_ELEMENT_EDGE_SINE, "force_element_edge_sine" },
  { FORCE_ELEMENT_EDGE_TIME, "force_element_edge_time" },
  { FORCE_ELEMENT_EDGE_TIME_FILE, "force_element_edge_time_file" },
  { FORCE_ELEMENT_EDGE_NORMAL, "force_element_edge_normal" },
  { FORCE_ELEMENT_EDGE_NORMAL_ELEMENT, "force_element_edge_normal_element" },
  { FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP, "force_element_edge_normal_element_group" },
  { FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE, "force_element_edge_normal_element_node" },
  { FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE, "force_element_edge_normal_element_side" },
  { FORCE_ELEMENT_EDGE_NORMAL_NODE, "force_element_edge_normal_node" },
  { FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR, "force_element_edge_normal_node_factor" },
  { FORCE_ELEMENT_EDGE_NORMAL_FACTOR, "force_element_edge_normal_factor" },
  { FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY, "force_element_edge_normal_geometry" },
  { FORCE_ELEMENT_EDGE_NORMAL_SINE, "force_element_edge_normal_sine" },
  { FORCE_ELEMENT_EDGE_NORMAL_TIME, "force_element_edge_normal_time" },
  { FORCE_ELEMENT_EDGE_PROJECTED, "force_element_edge_projected" },
  { FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT, "force_element_edge_projected_element" },
  { FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP, "force_element_edge_projected_element_group" },
  { FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE, "force_element_edge_projected_element_node" },
  { FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE, "force_element_edge_projected_element_side" },
  { FORCE_ELEMENT_EDGE_PROJECTED_FACTOR, "force_element_edge_projected_factor" },
  { FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY, "force_element_edge_projected_geometry" },
  { FORCE_ELEMENT_EDGE_PROJECTED_NODE, "force_element_edge_projected_node" },
  { FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR, "force_element_edge_projected_node_factor" },
  { FORCE_ELEMENT_EDGE_PROJECTED_SINE, "force_element_edge_projected_sine" },
  { FORCE_ELEMENT_EDGE_PROJECTED_TIME, "force_element_edge_projected_time" },
  { FORCE_ELEMENT_EDGE_WATER, "force_element_edge_water" },
  { FORCE_ELEMENT_EDGE_WATER_ELEMENT, "force_element_edge_water_element" },
  { FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP, "force_element_edge_water_element_group" },
  { FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE, "force_element_edge_water_element_node" },
  { FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE, "force_element_edge_water_element_side" },
  { FORCE_ELEMENT_EDGE_WATER_FACTOR, "force_element_edge_water_factor" },
  { FORCE_ELEMENT_EDGE_WATER_NODE, "force_element_edge_water_node" },
  { FORCE_ELEMENT_EDGE_WATER_GEOMETRY, "force_element_edge_water_geometry" },
  { FORCE_ELEMENT_EDGE_WATER_TIME, "force_element_edge_water_time" },
  { FORCE_ELEMENT_VOLUME, "force_element_volume" },
  { FORCE_ELEMENT_VOLUME_ELEMENT, "force_element_volume_element" },
  { FORCE_ELEMENT_VOLUME_ELEMENT_GROUP, "force_element_volume_element_group" },
  { FORCE_ELEMENT_VOLUME_FACTOR, "force_element_volume_factor" },
  { FORCE_ELEMENT_VOLUME_GEOMETRY, "force_element_volume_geometry" },
  { FORCE_ELEMENT_VOLUME_SINE, "force_element_volume_sine" },
  { FORCE_ELEMENT_VOLUME_TIME, "force_element_volume_time" },
  { FORCE_GRAVITY, "force_gravity" },
  { FORCE_GRAVITY_TIME, "force_gravity_time" },
  { FORCE_GRAVITY_GEOMETRY, "force_gravity_geometry" },
  { FORCE_POINT, "force_point" },
  { FROM, "from" },
  { FRONT, "front" },
  { GAUSS, "gauss" },
  { GEOMETRY, "geometry" },
  { GEOMETRY_BOUNDA_FACTOR, "geometry_bounda_factor" },
  { GEOMETRY_BOUNDA_SINE_X, "geometry_bounda_sine_x" },
  { GEOMETRY_BOUNDA_SINE_Y, "geometry_bounda_sine_y" },
  { GEOMETRY_BOUNDA_SINE_Z, "geometry_bounda_sine_z" },
  { GEOMETRY_BRICK, "geometry_brick" },
  { GEOMETRY_CIRCLE, "geometry_circle" },
  { GEOMETRY_CIRCLE_SEGMENT, "geometry_circle_segment" },
  { GEOMETRY_CIRCLE_SMALLSEGMENT, "geometry_circle_smallsegment" },
  { GEOMETRY_ELLIPSE, "geometry_ellipse" },
  { GEOMETRY_CYLINDER, "geometry_cylinder" },
  { GEOMETRY_CYLINDER_SEGMENT, "geometry_cylinder_segment" },
  { GEOMETRY_LINE, "geometry_line" },
  { GEOMETRY_LIST, "geometry_list" },
  { GEOMETRY_NUMBER, "geometry_number" },
  { GEOMETRY_POINT, "geometry_point" },
  { GEOMETRY_POLYNOMIAL, "geometry_polynomial" },
  { GEOMETRY_QUADRILATERAL, "geometry_quadrilateral" },
  { GEOMETRY_SET, "geometry_set" },
  { GEOMETRY_SPHERE, "geometry_sphere" },
  { GEOMETRY_SPHERE_SEGMENT, "geometry_sphere_segment" },
  { GEOMETRY_TRIANGLE, "geometry_triangle" },
  { GEOMETRY_TRIANGLE_EPSISO, "geometry_triangle_epsiso" },
  { GENERALIZED, "generalized" },
  { GET, "get" },
  { GLOBAL_ELEMENTS, "global_elements" },
  { GLOBAL_MASS, "global_mass" },
  { GLOBAL_NODES, "global_nodes" },
  { GLOBAL_POINT_MATERI_DIFFUSION_LOST, "global_point_materi_diffusion_lost" },
  { GLOBAL_POINT_MATERI_DIFFUSION_TOTAL, "global_point_materi_diffusion_total" },
  { GLOBAL_SOLVER_ITERATIONS, "global_solver_iterations" },
  { GLOBAL_SOLVER_ERROR, "global_solver_error" },
  { GLOBAL_STRAINENERGY, "global_strainenergy" },
  { GLOBAL_UNKNOWN_AVERAGE, "global_unknown_average" },
  { GLOBAL_UNKNOWN_MIN, "global_unknown_min" },
  { GLOBAL_UNKNOWN_MAX, "global_unknown_max" },
  { GLOBAL_UNKNOWN_NUMBER, "global_unknown_number" },
  { GLOBAL_UNKNOWN_SUM, "global_unknown_sum" },
  { GLOBAL_VOLUME, "global_volume" },
  { GMRES, "gmres" },
  { GROUND, "ground" },
  { GROUNDFLOW, "groundflow" },
  { GROUNDFLOW_ADDTOPRESSURE, "groundflow_addtopressure" },
  { GROUNDFLOW_CONSOLIDATION_APPLY, "groundflow_consolidation_apply" },
  { GROUNDFLOW_DENSITY, "groundflow_density" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL, "groundflow_flux_edge_normal" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT, "groundflow_flux_edge_normal_element" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP, "groundflow_flux_edge_normal_element_group" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE, "groundflow_flux_edge_normal_element_node" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR, "groundflow_flux_edge_normal_element_node_factor" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE, "groundflow_flux_edge_normal_element_side" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR, "groundflow_flux_edge_normal_factor" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY, "groundflow_flux_edge_normal_geometry" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_NODE, "groundflow_flux_edge_normal_node" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_SINE, "groundflow_flux_edge_normal_sine" },
  { GROUNDFLOW_FLUX_EDGE_NORMAL_TIME, "groundflow_flux_edge_normal_time" },
  { GROUNDFLOW_NONSATURATED_APPLY, "groundflow_nonsaturated_apply" },
  { GROUNDFLOW_PHREATICLEVEL, "groundflow_phreaticlevel" },
  { GROUNDFLOW_PHREATICLEVEL_N, "groundflow_phreaticlevel_n" },
  { GROUNDFLOW_PHREATICLEVEL_BOUNDA, "groundflow_phreaticlevel_bounda" },
  { GROUNDFLOW_PHREATIC_ONLY, "groundflow_phreatic_only" },
  { GROUNDFLOW_PHREATIC_PROJECT, "groundflow_phreatic_project" },
  { GROUNDFLOW_PHREATICLEVEL_MINIMUM, "groundflow_phreaticlevel_minimum" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE, "groundflow_phreatic_level_multiple" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT, "groundflow_phreatic_level_multiple_element" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY, "groundflow_phreatic_level_multiple_element_geometry" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP, "groundflow_phreatic_level_multiple_element_group" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N, "groundflow_phreatic_level_multiple_n" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE, "groundflow_phreatic_level_multiple_node" },
  { GROUNDFLOW_PHREATICLEVEL_MULTIPLE_STATIC, "groundflow_phreatic_level_multiple_static" },
  { GROUNDFLOW_PHREATICLEVEL_STATIC, "groundflow_phreatic_level_static" },
  { GROUNDFLOW_PRESSURE, "groundflow_pressure" },
  { GROUNDFLOW_PRESSURE_GRADIENT, "groundflow_pressure_gradient" },
  { GROUNDFLOW_PRESSURE_ATMOSPHERIC, "groundflow_pressure_atmospheric" },
  { GROUNDFLOW_PRESSURE_FACTOR, "groundflow_pressure_factor" },
  { GROUNDFLOW_SATURATION, "groundflow_saturation" },
  { GROUNDFLOW_SEEPAGE_EPS, "groundflow_seepage_eps" },
  { GROUNDFLOW_SEEPAGE_GEOMETRY, "groundflow_seepage_geometry" },
  { GROUNDFLOW_SEEPAGE_NODE, "groundflow_seepage_node" },
  { GROUNDFLOW_TOTAL_PRESSURE_LIMIT, "groundflow_total_pressure_limit" },
  { GROUNDFLOW_VELOCITY, "groundflow_velocity" },
  { GROUP_DOF_INITIAL, "group_dof_initial" },
  { GROUP_DOF_INITIAL_SPECIFIC_NUMBER, "group_dof_initial_specific_number" },
  { GROUP_DOF_INITIAL_SPECIFIC_VALUE, "group_dof_initial_specific_value" },
  { GROUP_AXISYMMETRIC, "group_axisymmetric" },
  { GROUP_BEAM_INERTIA, "group_beam_inertia" },
  { GROUP_BEAM_MEMORY, "group_beam_memory" },
  { GROUP_BEAM_PLANE, "group_beam_plane" },
  { GROUP_BEAM_DIRECTION_Z, "group_beam_direction_z" },
  { GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT, "group_beam_direction_z_reference_point" },
  { GROUP_BEAM_YOUNG, "group_beam_young" },
  { GROUP_CONDIF_ABSORPTION, "group_condif_absorption" },
  { GROUP_CONDIF_DENSITY, "group_condif_density" },
  { GROUP_CONDIF_CAPACITY, "group_condif_capacity" },
  { GROUP_CONDIF_FLOW, "group_condif_flow" },
  { GROUP_CONDIF_CONDUCTIVITY, "group_condif_conductivity" },
  { GROUP_CONTACTSPRING_COHESION, "group_contactspring_cohesion" },
  { GROUP_CONTACTSPRING_DIRECTION, "group_contactspring_direction" },
  { GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC, "group_contactspring_direction_automatic" },
  { GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES, "group_contactspring_direction_automatic_planes" },
  { GROUP_CONTACTSPRING_FRICTION, "group_contactspring_friction" },
  { GROUP_CONTACTSPRING_FRICTION_AUTOMATIC, "group_contactspring_friction_automatic" },
  { GROUP_CONTACTSPRING_MEMORY, "group_contactspring_memory" },
  { GROUP_CONTACTSPRING_STIFFNESS, "group_contactspring_stiffness" },
  { GROUP_GROUNDFLOW_CAPACITY, "group_groundflow_capacity" },
  { GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_METHOD, "group_groundflow_capacity_nonlinear_method" },
  { GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS, "group_groundflow_capacity_nonlinear_parameters" },
  { GROUP_GROUNDFLOW_CONSOLIDATION_APPLY, "group_groundflow_consolidation_apply" },
  { GROUP_GROUNDFLOW_MATERIDIVERGENCE, "group_groundflow_materidivergence" },
  { GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY, "group_groundflow_nonsaturated_eps_permeability" },
  { GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN, "group_groundflow_nonsaturated_vangenuchten" },
  { GROUP_GROUNDFLOW_PERMEABILITY, "group_groundflow_permeability" },
  { GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_METHOD, "group_groundflow_permeability_nonlinear_method" },
  { GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS, "group_groundflow_permeability_nonlinear_parameters" },
  { GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS, "group_groundflow_permeability_vertical_stress" },
  { GROUP_GROUNDFLOW_POROSITY, "group_groundflow_porosity" },
  { GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION, "group_groundflow_total_pressure_tension" },
  { GROUP_INTEGRATION_METHOD, "group_integration_method" },
  { GROUP_INTEGRATION_METHOD_REDUCED_FACTOR, "group_integration_method_reduced_factor" },
  { GROUP_INTEGRATION_POINTS, "group_integration_points" },
  { GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION, "group_element_selective_reduced_integration" },
  { GROUP_INTERFACE, "group_interface" },
  { GROUP_INTERFACE_CONDIF_CONDUCTIVITY, "group_interface_condif_conductivity" },
  { GROUP_INTERFACE_MATERI_EXPANSION_NORMAL, "group_interface_materi_expansion_normal" },
  { GROUP_INTERFACE_TANGENTIAL_REFERENCE_POINT, "group_interface_tangential_reference_point" },
  { ELEMENT_INTERFACE_STRESS_AVERAGE, "element_interface_stress_average" },
  { ELEMENT_INTERFACE_INTPNT_STRESS, "element_interface_intpnt_stress" },
  { ELEMENT_INTERFACE_STRAIN_AVERAGE, "element_interface_strain_average" },
  { ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS, "element_interface_intpnt_materi_tension_status" },
  { ELEMENT_INTERFACE_INTPNT_DIRECTION, "element_interface_intpnt_direction" },
  { ELEMENT_INTERFACE_INTPNT_GAP_STATUS, "element_interface_intpnt_gap_status" },
  { ELEMENT_INTPNT_DOF, "element_intpnt_dof" },
  { ELEMENT_INTERFACE_INTPNT_STRAIN, "element_interface_intpnt_strain" },
  { ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT, "element_interface_intpnt_strain_increment" },
  { GROUP_INTERFACE_DAMPING, "group_interface_damping" },
  { GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT, "group_interface_materi_plasti_mohr_coul_direct" },
  { GROUP_INTERFACE_GAP, "group_interface_gap" },
  { INTERFACE_GAP_APPLY, "interface_gap_apply" },
  { GROUP_INTERFACE_GROUNDFLOW_CAPACITY, "group_interface_groundflow_capacity" },
  { GROUP_INTERFACE_GROUNDFLOW_PERMEABILITY, "group_interface_groundflow_permeability" },
  { GROUP_INTERFACE_GROUNDFLOW_TOTAL_PRESSURE_TENSION, "group_interface_groundflow_total_pressure_tension" },
  { GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS, "group_interface_materi_elasti_stiffness" },
  { GROUP_INTERFACE_MATERI_MEMORY, "group_interface_materi_memory" },
  { GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT, "group_interface_materi_plasti_mohr_coul_direct" },
  { GROUP_INTERFACE_MATERI_PLASTI_TENSION_DIRECT, "group_interface_materi_plasti_tension_direct" },
  { GROUP_INTERFACE_MATERI_RESIDUAL_STIFFNESS, "group_interface_materi_residual_stiffness" },
  { GROUP_MATERI_ELASTI_CAMCLAY_G, "group_materi_elasti_camclay_g" },
  { GROUP_MATERI_ELASTI_CAMCLAY_POISSON, "group_materi_elasti_camclay_poisson" },
  { GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN, "group_materi_elasti_camclay_pressure_min" },
  { GROUP_MATERI_ELASTI_TSKH, "group_materi_elasti_tskh" },
  { GROUP_MATERI_DAMAGE_MAZARS, "group_materi_damage_mazars" },
  { GROUP_MATERI_DAMPING, "group_materi_damping" },
  { GROUP_MATERI_DENSITY, "group_materi_density" },
  { GROUP_MATERI_DENSITY_GROUNDFLOW, "group_materi_density_groundflow" },
  { GROUP_MATERI_DAMPING_METHOD, "group_materi_damping_method" },
  { GROUP_MATERI_FACTOR, "group_materi_factor" },
  { GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_LIMIT, "group_materi_plasti_visco_exponential_limit" },
  { GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME, "group_materi_plasti_visco_exponential_name" },
  { GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES, "group_materi_plasti_visco_exponential_values" },
  { GROUP_MATERI_ELASTI_COMPRESSIBILITY, "group_materi_elasti_compressibility" },
  { GROUP_MATERI_ELASTI_K0, "group_materi_elasti_k0" },
  { GROUP_MATERI_ELASTI_HARDSOIL, "group_materi_elasti_hardsoil" },
  { GROUP_MATERI_ELASTI_LADE, "group_materi_elasti_lade" },
  { GROUP_MATERI_ELASTI_POISSON, "group_materi_elasti_poisson" },
  { GROUP_MATERI_ELASTI_POISSON_POWER, "group_materi_elasti_poisson_power" },
  { GROUP_MATERI_ELASTI_SHEAR_FACTOR, "group_materi_elasti_shear_factor" },
  { GROUP_MATERI_ELASTI_SMALLSTRAIN, "group_materi_elasti_smallstrain" },
  { GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR, "group_materi_elasti_stress_pressure_history_factor" },
  { GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY, "group_materi_elasti_transverse_isotropy" },
  { GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY_GRAHOUL, "group_materi_elasti_transverse_isotropy_grahoul" },
  { GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_ORDER, "group_materi_elasti_volumetric_young_order" },
  { GROUP_MATERI_ELASTI_VOLUMETRIC_POISSON, "group_materi_elasti_volumetric_poisson" },
  { GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES, "group_materi_elasti_volumetric_young_values" },
  { GROUP_MATERI_ELASTI_YOUNG, "group_materi_elasti_young" },
  { GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL, "group_materi_elasti_young_polynomial" },
  { GROUP_MATERI_ELASTI_YOUNG_POWER, "group_materi_elasti_young_power" },
  { GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS, "group_materi_elasti_young_strainstress" },
  { GROUP_MATERI_EXPANSION_LINEAR, "group_materi_expansion_linear" },
  { GROUP_MATERI_EXPANSION_VOLUME, "group_materi_expansion_volume" },
  { GROUP_MATERI_FAILURE_CRUCHING, "group_materi_failure_crunching" },
  { GROUP_MATERI_FAILURE_DAMAGE, "group_materi_failure_damage" },
  { GROUP_MATERI_FAILURE_PLASTI_KAPPA, "group_materi_failure_plasti_kappa" },
  { GROUP_MATERI_FAILURE_RUPTURE, "group_materi_failure_rupture" },
  { GROUP_MATERI_FAILURE_VOIDFRACTION, "group_materi_failure_void_fraction" },
  { GROUP_MATERI_HYPER_BESSELING, "group_materi_hyper_besseling" },
  { GROUP_MATERI_HYPER_BLATZ_KO, "group_materi_hyper_blatz_ko" },
  { GROUP_MATERI_HYPER_MOONEY_RIVLIN, "group_materi_hyper_mooney_rivlin" },
  { GROUP_MATERI_HYPER_NEOHOOKEAN, "group_materi_hyper_neohookean" },
  { GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL, "group_materi_hyper_reducedpolynomial" },
  { GROUP_MATERI_HYPER_STIFFNESS, "group_materi_hyper_stiffness" },
  { GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR, "group_materi_hyper_volumetric_linear" },
  { GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN, "group_materi_hyper_volumetric_murnaghan" },
  { GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN, "group_materi_hyper_volumetric_ogden" },
  { GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL, "group_materi_hyper_volumetric_polynomial" },
  { GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR, "group_materi_hyper_volumetric_simotaylor" },
  { GROUP_MATERI_MAXWELL_CHAIN, "group_materi_maxwell_chain" },
  { GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR, "group_materi_maxwell_chain_nonlinear" },
  { GROUP_MATERI_MEMBRANE, "group_materi_membrane" },
  { GROUP_MATERI_MEMORY, "group_materi_memory" },
  { GROUP_MATERI_PLASTI_AITSKH, "group_materi_plasti_aitskh" },
  { GROUP_MATERI_PLASTI_BOUNDARY, "group_materi_plasti_boundary" },
  { GROUP_MATERI_PLASTI_BOUNDARY_FACTOR, "group_materi_plasti_boundary_factor" },
  { GROUP_MATERI_PLASTI_MPC, "group_materi_plasti_mpc" },
  { GROUP_MATERI_PLASTI_MPC_FACTOR, "group_materi_plasti_mpc_factor" },
  { GROUP_MATERI_PLASTI_RESIDUAL_STIFFNESS, "group_materi_plasti_residual_stiffness" },
  { GROUP_MATERI_ELASTI_C, "group_materi_elasti_c" },
  { GROUP_MATERI_ELASTI_C_DIRECTION, "group_materi_elasti_c_direction" },
  { GROUP_MATERI_PLASTI_VISCO_POWER_NAME, "group_materi_plasti_visco_power_name" },
  { GROUP_MATERI_PLASTI_VISCO_POWER_VALUE, "group_materi_plasti_visco_power_value" },
  { GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR, "group_materi_plasti_hypo_void_ratio_linear" },
  { GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS, "group_materi_plasti_hypo_wolffersdorff_niemunis" },
  { GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO, "group_materi_plasti_hypo_niemunis_visco" },
  { GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR, "group_materi_plasti_hypo_niemunis_visco_ocr" },
  { GROUP_MATERI_ELASTI_BORJA_TAMAGNINI, "group_materi_elasti_borja_tamagnini" },
  { GROUP_MATERI_STRESS_NULL, "group_materi_stress_null" },
  { GROUP_MATERI_STRESS_NULL_DIRECTION, "group_materi_stress_null_direction" },
  { GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC, "group_materi_stress_null_direction_automatic" },
  { GROUP_MATERI_ELASTI_YOUNG_USER, "group_materi_elasti_young_user" },
  { GROUP_MATERI_HISTORY_VARIABLE_USER, "group_materi_history_variable_user" },
  { GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS, "group_materi_history_variable_user_parameters" },
  { GROUP_MATERI_UMAT_PARDISO_DECOMPOSE, "group_materi_umat_pardiso_decompose" },
  { GEOMETRY_MOVING, "geometry_moving" },
  { GEOMETRY_MOVING_PARAMETER, "geometry_moving_parameter" },
  { GEOMETRY_MOVING_OPERAT, "geometry_moving_operat" },
  { GEOMETRY_MOVING_OPERAT_PARAMETER, "geometry_moving_operat_parameter" },
  { GEOMETRY_MOVING_OPERAT_TIME, "geometry_moving_operat_time" },
  { GEOMETRY_MOVING_N, "geometry_moving_n" },
  { CONTROL_GEOMETRY_MOVING, "control_geometry_moving" },
  { ELEMENT_GEOMETRY_MOVING, "element_geometry_moving" },
  { ELEMENT_GEOMETRY_MOVING_PART, "element_geometry_moving_part" },
  { ELEMENT_GEOMETRY_MOVING_IN_TIME, "element_geometry_moving_in_time" },
  { ELEMENT_GEOMETRY_MOVING_OUT_TIME, "element_geometry_moving_out_time" },
  { INITIALISE, "initialise" },
  { TRANSLATE, "translate" },
  { CONTROL_MESH_MAP, "control_mesh_map" },
  { ELEMENT_MAP, "element_map" },
  { ELEMENT_MAP_NODE, "element_map_node" },
  { CONTROL_MESH_REMOVE_KEEP_GEOMETRY, "control_mesh_remove_keep_geometry" },
  { CONTROL_MESH_REMOVE_REALLY, "control_mesh_remove_really" },
  { CONTROL_MESH_REMOVE_REALLY_ACTIVATE_ALL, "control_mesh_remove_really_activate_all" },
  { CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR, "control_mesh_remove_really_activate_factor" },
  { ELEMENT_REMOVE_INACTIVE, "element_remove_inactive" },
  { ELEMENT_REMOVE_INACTIVE_GROUP, "element_remove_inactive_group" },
  { ELEMENT_REMOVE_INACTIVE_NODE, "element_remove_inactive_node" },
  { XY, "xy" },
  { XZ, "xz" },
  { YZ, "yz" },
  { GROUP_MATERI_PLASTI_CAMCLAY, "group_materi_plasti_camclay" },
  { GROUP_MATERI_PLASTI_GENCAM_BONDED, "group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils" },
  { GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL, "group_materi_plasti_camclay_incremental" },
  { GROUP_MATERI_PLASTI_CAP, "group_materi_plasti_cap" },
  { GROUP_MATERI_PLASTI_CAP1, "group_materi_plasti_cap1" },
  { GROUP_MATERI_PLASTI_HARDSOIL, "group_materi_plasti_hardsoil" },
  { GROUP_MATERI_PLASTI_COMPRESSION, "group_materi_plasti_compression" },
  { GROUP_MATERI_PLASTI_DIPRISCO, "group_materi_plasti_diprisco" },
  { GROUP_MATERI_PLASTI_DIPRISCO_RT, "group_materi_plasti_diprisco_rt" },
  { GROUP_MATERI_PLASTI_DIPRISCO_DENSITY, "group_materi_plasti_diprisco_density" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING, "group_materi_plasti_mohr_coul_hardening_softening" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING, "group_materi_plasti_mohr_coul_direct_hardening_softening" },
  { GROUP_MATERI_PLASTI_MOHR_COUL, "group_materi_plasti_mohr_coul" },
  { GROUP_MATERI_PLASTI_DRUCKPRAG, "group_materi_plasti_druckprag" },
  { GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF, "group_materi_plasti_druckprag_tensioncutoff" },
  { GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT, "group_materi_plasti_druckprag_tensionlimit" },
  { GROUP_MATERI_PLASTI_GURSON, "group_materi_plasti_gurson" },
  { GROUP_MATERI_PLASTI_HLC, "group_materi_plasti_hlc" },
  { GROUP_MATERI_PLASTI_HEAT_GENERATION, "group_materi_plasti_heat_generation" },
  { GROUP_MATERI_PLASTI_COMPRESSION_DIRECT, "group_materi_plasti_compression_direct" },
  { GROUP_MATERI_PLASTI_COMPRESSION_DIRECT_VISCO, "group_materi_plasti_compression_direct_visco" },
  { GROUP_MATERI_PLASTI_PRESSURE_LIMIT, "group_materi_plasti_pressure_limit" },
  { GROUP_MATERI_PLASTI_COORD_LIMIT, "group_materi_plasti_coord_limit" },
  { GROUP_MATERI_PLASTI_HEATGENERATION, "group_materi_plasti_heatgeneration" },
  { GROUP_MATERI_PLASTI_HYPO_LOWANGLES, "group_materi_plasti_hypo_lowangles" },
  { GROUP_MATERI_PLASTI_HYPO_COHESION, "group_materi_plasti_hypo_cohesion" },
  { GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN, "group_materi_plasti_hypo_intergranularstrain" },
  { GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO, "group_materi_plasti_hypo_pressuredependentvoidratio" },
  { GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF, "group_materi_plasti_hypo_wolfersdorff" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN, "group_materi_plasti_hypo_masin" },
  { GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO, "group_materi_plasti_hypo_minimum_void_ratio" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE, "group_materi_plasti_hypo_masin_structure" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_OCR, "group_materi_plasti_hypo_masin_ocr" },
  { CONTROL_MATERI_DAMAGE_APPLY, "control_materi_damage_apply" },
  { MATERI_DAMAGE_APPLY, "materi_damage_apply" },
  { GROUNDFLOW_APPLY, "groundflow_apply" },
  { LINEAR_CALCULATION_APPLY, "linear_calculation_apply" },
  { CONTROL_INPUT, "control_input" },
  { CONTROL_MESH_GID_BATCH, "control_mesh_gid_batch" },
  { MESH_GID_ASSIGN_CONDITIONS_LINE, "mesh_gid_assign_conditions_line" },
  { MESH_GID_ASSIGN_CONDITIONS_POINT, "mesh_gid_assign_conditions_point" },
  { MESH_GID_ASSIGN_CONDITIONS_SURFACE, "mesh_gid_assign_conditions_surface" },
  { MESH_GID_ARC_COORD, "mesh_gid_arc_coord" },
  { MESH_GID_CIRCLE_COORD, "mesh_gid_circle_coord" },
  { MESH_GID_CIRCLE_ELEMENT_GROUP, "mesh_gid_circle_element_group" },
  { MESH_GID_CIRCLE_HOLLOW, "mesh_gid_circle_hollow" },
  { MESH_GID_CIRCLE_RADIUS, "mesh_gid_circle_radius" },
  { MESH_GID_CYLINDER_COORD, "mesh_gid_cylinder_coord" },
  { MESH_GID_CYLINDER_ELEMENT_GROUP, "mesh_gid_cylinder_element_group" },
  { MESH_GID_CYLINDER_HEIGHT, "mesh_gid_cylinder_height" },
  { MESH_GID_CYLINDER_HOLLOW, "mesh_gid_cylinder_hollow" },
  { MESH_GID_CYLINDER_NORMAL, "mesh_gid_cylinder_normal" },
  { MESH_GID_CYLINDER_RADIUS, "mesh_gid_cylinder_radius" },
  { MESH_GID_LINE_STRUCTURED_CONCENTRATE, "mesh_gid_line_structured_concentrate" },
  { MESH_GID_LINE_ELEMENT_GROUP, "mesh_gid_line_element_group" },
  { MESH_GID_LINE_POINT, "mesh_gid_line_point" },
  { MESH_GID_LINE_SIZE, "mesh_gid_line_size" },
  { MESH_GID_LINE_STRUCTURED_NEL, "mesh_gid_line_structured_nel" },
  { MESH_GID_LINE_STRUCTURED_SIZE, "mesh_gid_line_structured_size" },
  { MESH_GID_POINT_COORD, "mesh_gid_point_coord" },
  { MESH_GID_RECTANGLE_COORD, "mesh_gid_rectangle_coord" },
  { MESH_GID_RECTANGLE_ELEMENT_GROUP, "mesh_gid_rectangle_element_group" },
  { MESH_GID_RECTANGLE_HOLLOW, "mesh_gid_rectangle_hollow" },
  { MESH_GID_SIZE, "mesh_gid_size" },
  { MESH_GID_SPHERE_COORD, "mesh_gid_sphere_coord" },
  { MESH_GID_SPHERE_ELEMENT_GROUP, "mesh_gid_sphere_element_group" },
  { MESH_GID_SPHERE_HOLLOW, "mesh_gid_sphere_hollow" },
  { MESH_GID_SPHERE_RADIUS, "mesh_gid_sphere_radius" },
  { MESH_GID_SURFACE_ELEMENT, "mesh_gid_surface_element" },
  { MESH_GID_SURFACE_ELEMENT_GROUP, "mesh_gid_surface_element_group" },
  { MESH_GID_SURFACE_LINE, "mesh_gid_surface_line" },
  { MESH_GID_SURFACE_STRUCTURED_NEL, "mesh_gid_surface_structured_nel" },
  { MESH_GID_SURFACE_STRUCTURED_SIZE, "mesh_gid_surface_structured_size" },
  { MESH_GID_VOLUME_ELEMENT_GROUP, "mesh_gid_volume_element_group" },
  { MESH_GID_VOLUME_SURFACE, "mesh_gid_volume_surface" },
  { CONTROL_MATERI_DYNAMIC, "control_materi_dynamic" },
  { MATERI_DYNAMIC, "materi_dynamic" },
  { CONTROL_MATERI_ELASTI_K0, "control_materi_elasti_k0" },
  { CONTROL_MATERI_ELASTI_YOUNG_POWER_APPLY, "control_materi_elasti_young_power_apply" },
  { CONTROL_MATERI_FAILURE_APPLY, "control_materi_failure_apply" },
  { MATERI_FAILURE_APPLY, "materi_failure_apply" },
  { CONTROL_PLASTI_APPLY, "control_plasti_apply" },
  { PLASTI_APPLY, "plasti_apply" },
  { GROUP_PLASTI_APPLY, "group_plasti_apply" },
  { CONTROL_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL, "control_materi_plasti_hardsoil_gammap_initial" },
  { CONTROL_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR_APPLY, "control_materi_plasti_hypo_niemunis_visco_ocr_apply" },
  { CONTROL_MATERI_PLASTI_HYPO_PRESSURE_DEPENDENT_VOID_RATIO, "control_materi_plasti_hypo_pressure_dependent_void_ratio" },
  { CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING, "control_materi_plasti_hypo_substepping" },
  { MATERI_PLASTI_HYPO_SUBSTEPPING, "materi_plasti_hypo_substepping" },
  { MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER, "materi_plasti_hypo_substepping_order" },
  { CONTROL_MATERI_PLASTI_TENSION_APPLY, "control_materi_plasti_tension_apply" },
  { CONTROL_MATERI_PLASTI_VISCO_APPLY, "control_materi_plasti_visco_apply" },
  { MATERI_PLASTI_TENSION_APPLY, "materi_plasti_tension_apply" },
  { MATERI_PLASTI_VISCO_APPLY, "materi_plasti_visco_apply" },
  { CONTROL_MATERI_UNDRAINED_APPLY, "control_materi_undrained_apply" },
  { GROUP_MATERI_UNDRAINED_CAPACITY, "group_materi_undrained_capacity" },
  { ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, "element_intpnt_materi_undrained_pressure" },
  { ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, "element_intpnt_materi_stress_effective" },
  { ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE_AVERAGE, "element_intpnt_materi_undrained_pressure_average" },
  { YOUNG_APPARENT, "young_apparent" },
  { POISSON_APPARENT, "poisson_apparent" },
  { CONTROL_MATERI_UPDATED_APPLY, "control_materi_updated_apply" },
  { CONTROL_MATERI_VISCOSITY_APPLY, "control_materi_viscosity_apply" },
  { CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY, "control_materi_plasti_hypo_masin_ocr_apply" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY, "group_materi_plasti_hypo_masin_clay" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS, "group_materi_plasti_hypo_masin_clay_advanced_parameters" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION, "group_materi_plasti_hypo_masin_clay_avanced_direction" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR, "group_materi_plasti_hypo_masin_clay_ocr" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE, "group_materi_plasti_hypo_masin_clay_structure" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO, "group_materi_plasti_hypo_masin_clay_visco" },
  { GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM, "group_materi_plasti_hypo_masin_clay_visco_jm" },
  { CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY, "control_materi_plasti_hypo_masin_clay_ocr_apply" },
  { GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY, "group_materi_plasti_hypo_strain_intergranular_masin_clay" },
  { GROUP_MATERI_PLASTI_SANISAND, "group_materi_plasti_sanisand" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_ERASERECENTHISTORY, "group_materi_plasti_incremental_eraserecenthistory" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_FEERROR, "group_materi_plasti_incremental_feerror" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_FESUBSTEPS, "group_materi_plasti_incremental_fesubsteps" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_MAXSUBSTEPS, "group_materi_plasti_incremental_maxsubsteps" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_MINSUBSTEPS, "group_materi_plasti_incremental_minsubsteps" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_PRINTF, "group_materi_plasti_incremental_printf" },
  { GROUP_MATERI_PLASTI_INCREMENTAL_USEMATRIX, "group_materi_plasti_incremental_usematrix" },
  { GROUP_MATERI_PLASTI_KINEMATIC_HARDENING, "group_materi_plasti_kinematic_hardening" },
  { GROUP_MATERI_PLASTI_MATSUOKANAKAI, "group_materi_plasti_matsuokanakai" },
  { GROUP_MATERI_PLASTI_MATSUOKANAKAI_TENSIONCUTOFF, "group_materi_plasti_matsuokanakai_tensioncutoff" },
  { GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS, "group_materi_plasti_maximum_iterations" },
  { MATERI_PLASTI_MAXIMUM_ITERATIONS, "materi_plasti_maximum_iterations" },
  { GROUP_MATERI_PLASTI_MOHRCOUL, "group_materi_plasti_mohrcoul" },
  { GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING, "group_materi_plasti_mohrcoul_softening" },
  { GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF, "group_materi_plasti_mohrcoul_tensioncutoff" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT, "group_materi_plasti_mohr_coul_direct" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL, "group_materi_plasti_mohr_coul_direct_normal" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC, "group_materi_plasti_mohr_coul_direct_normal_automatic" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_VISCO, "group_materi_plasti_mohr_coul_direct_visco" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_WALL, "group_materi_plasti_mohr_coul_direct_wall" },
  { GROUP_MATERI_PLASTI_STRESS, "group_materi_plasti_stress" },
  { GROUP_MATERI_PLASTI_TENSION, "group_materi_plasti_tension" },
  { GROUP_MATERI_PLASTI_TENSION_DIRECT, "group_materi_plasti_tension_direct" },
  { GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL, "group_materi_plasti_tension_direct_normal" },
  { GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC, "group_materi_plasti_tension_direct_normal_automatic" },
  { GROUP_MATERI_PLASTI_TENSION_DIRECT_VISCO, "group_materi_plasti_tension_direct_visco" },
  { GROUP_MATERI_PLASTI_TENSION_DIRECT_WALL, "group_materi_plasti_tension_direct_wall" },
  { GROUP_MATERI_PLASTI_TENSION_NORM, "group_materi_plasti_tension_norm" },
  { GROUP_MATERI_PLASTI_TSKH, "group_materi_plasti_tskh" },
  { GROUP_MATERI_PLASTI_USER, "group_materi_plasti_user" },
  { GROUP_MATERI_PLASTI_VISCO_ALWAYS, "group_materi_plasti_visco_always" },
  { GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL, "group_materi_plasti_visco_exponential" },
  { GROUP_MATERI_PLASTI_VISCO_POWER, "group_materi_plasti_visco_power" },
  { GROUP_MATERI_PLASTI_VONMISES, "group_materi_plasti_vonmises" },
  { GROUP_MATERI_PLASTI_VONMISES_NADAI, "group_materi_plasti_vonmises_nadai" },
  { GROUP_MATERI_STOKES, "group_materi_stokes" },
  { GROUP_MATERI_VISCOSITY, "group_materi_viscosity" },
  { GROUP_MATERI_VISCOSITY_HEATGENERATION, "group_materi_viscosity_heatgeneration" },
  { GROUP_MATERI_VISCOSITY_USER, "group_materi_viscosity_user" },
  { GROUP_MATRIX_SECOND_VALUES, "group_matrix_second_values" },
  { GROUP_MATRIX_UNKNOWNS, "group_matrix_unknowns" },
  { GROUP_MATRIX_VALUES, "group_matrix_values" },
  { GROUP_MAXWELL_FREQUENCY_EIGEN, "group_maxwell_frequency_eigen" },
  { GROUP_MAXWELL_FREQUENCY_EPSILON, "group_maxwell_frequency_epsilon" },
  { GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC, "group_maxwell_frequency_epsilon_anisotropic" },
  { GROUP_MAXWELL_FREQUENCY_J, "group_maxwell_frequency_j" },
  { GROUP_MAXWELL_FREQUENCY_MU, "group_maxwell_frequency_mu" },
  { GROUP_MAXWELL_FREQUENCY_PENALTY, "group_maxwell_frequency_penalty" },
  { GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU, "group_maxwell_frequency_pml_epsilonandmu" },
  { GROUP_MAXWELL_FREQUENCY_PML_PLANES, "group_maxwell_frequency_pml_planes" },
  { GROUP_MAXWELL_TIME_EPSILON, "group_maxwell_time_epsilon" },
  { GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC, "group_maxwell_time_epsilon_anisotropic" },
  { GROUP_MAXWELL_TIME_J, "group_maxwell_time_j" },
  { GROUP_MAXWELL_TIME_MU, "group_maxwell_time_mu" },
  { GROUP_MAXWELL_TIME_PENALTY, "group_maxwell_time_penalty" },
  { GROUP_SPRING_DIRECTION, "group_spring_direction" },
  { GROUP_SPRING_STIFFNESS, "group_spring_stiffness" },
  { GROUP_SPRING_PLASTI, "group_spring_plasti" },
  { GROUP_TIME, "group_time" },
  { GROUP_TIME_FILL, "group_time_fill" },
  { GROUP_TRUSS_AREA, "group_truss_area" },
  { GROUP_TRUSS_DENSITY, "group_truss_density" },
  { GROUP_TRUSS_MEMORY, "group_truss_memory" },
  { GROUP_TRUSS_ROPE, "group_truss_rope" },
  { TRUSS_ROPE_APPLY, "truss_rope_apply" },
  { CONTROL_TRUSS_ROPE_APPLY, "control_truss_rope_apply" },
  { GROUP_TRUSS_PLASTI, "group_truss_plasti" },
  { GROUP_TRUSS_YOUNG, "group_truss_young" },
  { GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM, "group_truss_elasti_elongation_force_diagram" },
  { GROUP_TRUSS_EXPANSION, "group_truss_expansion" },
  { GROUP_TRUSS_INITIAL_FORCE, "group_truss_initial_force" },
  { GROUP_TYPE, "group_type" },
  { GROUP_USER_DATA, "group_user_data" },
  { GROUP_USER_UMAT, "group_user_umat" },
  { GROUP_VOLUME_FACTOR, "group_volume_factor" },
  { GROUP_WAVE_SPEED_OF_SOUND, "group_wave_speed_of_sound" },
  { GROWTH, "growth" },
  { HEX18, "hex18" },
  { HEX20, "hex20" },
  { HEX8, "hex8" },
  { HEX27, "hex27" },
  { HEX64, "hex64" },
  { H_REFINEMENT, "h_refinement" },
  { ICC, "icc" },
  { ILU, "ilu" },
  { ICONTROL, "icontrol" },
  { INITIALIZE, "initialize" },
  { INCLUDE, "include" },
  { INITIALIZATION_VALUES, "initialization_values" },
  { INPUT_ABAQUS, "input_abaqus" },
  { INPUT_ABAQUS_CONTINUE, "input_abaqus_continue" },
  { INPUT_ABAQUS_GROUP, "input_abaqus_group" },
  { INPUT_ABAQUS_MESH, "input_abaqus_mesh" },
  { INPUT_ABAQUS_NAME, "input_abaqus_name" },
  { INPUT_ABAQUS_SET, "input_abaqus_set" },
  { INPUT_FEFLOW_FEM, "input_feflow_fem" },
  { INPUT_FEFLOW_MESH, "input_feflow_mesh" },
  { INPUT_FEFLOW_MESH_HYDRAULIC_HEAD, "input_feflow_mesh_hydraulic_head" },
  { INPUT_GMSH, "input_gmsh" },
  { INVERSE, "inverse" },
  { INVERSE_HISTORY, "inverse_history" },
  { INVERSE_ITERATIONS, "inverse_iterations" },
  { INVERSE_ITERATION_NUMBER, "inverse_iteration_number" },
  { INVERSE_PARAMETER, "inverse_parameter" },
  { INVERSE_PARAMETER_LIMITS, "inverse_parameter_limits" },
  { INVERSE_PARAMETER_SENSITIVITY, "inverse_parameter_sensitivity" },
  { INVERSE_PARAMETER_STEP, "inverse_parameter_step" },
  { INVERSE_PARAMETER_VARIATION, "inverse_parameter_variation" },
  { INVERSE_TARGET, "inverse_target" },
  { INVERSE_TARGET_DATA, "inverse_target_data" },
  { INVERSE_TARGET_TIMESTEP, "inverse_target_timestep" },
  { JACOBI, "jacobi" },
  { LSQR, "lsqr" },
  { LOBATTO, "lobatto" },
  { REDUCED, "reduced" },
  { VOLUMETRIC, "volumetric" },
  { LAMBDA, "lambda" },
  { ONLY, "only" },
  { LU, "lu" },
  { MACRO, "macro" },
  { MATERI, "materi" },
  { MATERI_DAMAGE, "materi_damage" },
  { MATERI_DENSITY, "materi_density" },
  { MATERI_DENSITY_MINIMUM, "materi_density_minimum" },
  { MATERI_DIFFUSION, "materi_diffusion" },
  { MATERI_DIFFUSION_MINIMUM, "materi_diffusion_minimum" },
  { MATERI_DIFFUSION_ADJUST_GEOMETRY, "materi_diffusion_adjust_geometry" },
  { MATERI_DIFFUSION_CORRECT, "materi_diffusion_correct" },
  { MATERI_DIFFUSION_FILL_GEOMETRY, "materi_diffusion_fill_geometry" },
  { MATERI_DIFFUSION_FILL_EPSVELOCITY, "materi_diffusion_fill_epsvelocity" },
  { MATERI_DIFFUSION_SMOOTH, "materi_diffusion_smooth" },
  { MATERI_DIFFUSION_TEMPERATURE, "materi_diffusion_temperature" },
  { MATERI_DISPLACEMENT, "materi_displacement" },
  { MATERI_DISPLACEMENT_RELATIVE, "materi_displacement_relative" },
  { MATERI_DISPLACEMENT_RELATIVE_REF, "materi_displacement_relative_ref" },
  { MATERI_HISTORY_VARIABLES, "materi_history_variables" },
  { MATERI_MAXWELL_STRESS, "materi_maxwell_stress" },
  { MATERI_PLASTI_F, "materi_plasti_f" },
  { MATERI_PLASTI_F_NONLOCAL, "materi_plasti_f_nonlocal" },
  { MATERI_PLASTI_INCREMENTAL_SUBSTEPS, "materi_plasti_incremental_substeps" },
  { MATERI_PLASTI_KAPPA, "materi_plasti_kappa" },
  { MATERI_PLASTI_KAPPA_SHEAR, "materi_plasti_kappa_shear" },
  { MATERI_PLASTI_HYPO_HISTORY, "materi_plasti_hypo_history" },
  { MATERI_PLASTI_CAP1_HISTORY, "materi_plasti_cap1_history" },
  { MATERI_PLASTI_DIPRISCO_HISTORY, "materi_plasti_diprisco_history" },
  { MATERI_PLASTI_HARDSOIL_HISTORY, "materi_plasti_hardsoil_history" },
  { MATERI_PLASTI_CAMCLAY_HISTORY, "materi_plasti_camclay_history" },
  { MATERI_PLASTI_GENCAM_BONDED_HISTORY, "materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history" },
  { MATERI_PLASTI_RHO, "materi_plasti_rho" },
  { MATERI_PLASTI_SOFTVAR_LOCAL, "materi_plasti_softvar_local" },
  { MATERI_PLASTI_SOFTVAR_NONLOCAL, "materi_plasti_softvar_nonlocal" },
  { MATERI_ROTATION, "materi_rotation" },
  { MATERI_STRAINENERGY, "materi_strainenergy" },
  { MATERI_PLASTI_PHIMOB, "materi_plasti_phimob" },
  { MATERI_STRAIN_ELASTI, "materi_strain_elasti" },
  { MATERI_STRAIN_INTERGRANULAR, "materi_strain_intergranular" },
  { MATERI_STRAIN_PLASTI, "materi_strain_plasti" },
  { MATERI_STRAIN_PLASTI_CAP, "materi_strain_plasti_cap" },
  { MATERI_STRAIN_PLASTI_COMPRESSION, "materi_strain_plasti_compression" },
  { MATERI_STRAIN_PLASTI_DIPRISCO, "materi_strain_plasti_diprisco" },
  { MATERI_STRAIN_PLASTI_DRUCKPRAG, "materi_strain_plasti_druckprag" },
  { MATERI_STRAIN_PLASTI_HARDSOIL, "materi_strain_plasti_hardsoil" },
  { MATERI_STRAIN_PLASTI_CAMCLAY, "materi_strain_plasti_camclay" },
  { MATERI_STRAIN_PLASTI_GENCAM_BONDED, "materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils" },
  { MATERI_STRAIN_PLASTI_MOHR_COUL, "materi_strain_plasti_mohr_coul" },
  { MATERI_STRAIN_PLASTI_TENSION, "materi_strain_plasti_tension" },
  { MATERI_STRAIN_PLASTI_VONMISES, "materi_strain_plasti_vonmises" },
  { MATERI_STRAIN_TOTAL_KAPPA, "materi_strain_total_kappa" },
  { MATERI_STRAIN_TOTAL_COMPRESSION_KAPPA, "materi_strain_total_compression_kappa" },
  { MATERI_STRAIN_TOTAL_SHEAR_KAPPA, "materi_strain_total_shear_kappa" },
  { MATERI_STRAIN_TOTAL_TENSION_KAPPA, "materi_strain_total_tension_kappa" },
  { MATERI_STRAIN_TOTAL, "materi_strain_total" },
  { MATERI_STRESS, "materi_stress" },
  { MATERI_STRESS_PRESSURE_HISTORY, "materi_stress_pressure_history" },
  { MATERI_VELOCITY, "materi_velocity" },
  { MATERI_VELOCITY_INTEGRATED, "materi_velocity_integrated" },
  { MATERI_VOID_FRACTION, "materi_void_fraction" },
  { MATERI_WORK, "materi_work" },
  { MRANGE_MAXIMUM_RANGE_LENGTH, "mrange" },
  { MSTRING_MAXIMUM_NUMBER_OF_STRINGS, "mstring" },
  { MATRIX, "matrix" },
  { MATRIX_ITERATIVE_BICG, "matrix_iterative_bicg" },
  { MATRIX_ITERATIVE_PETSC, "matrix_iterative_petsc" },
  { MATRIX_SUPERLU, "matrix_superlu" },
  { MATRIX_SUPERLU_DIST, "matrix_superlu_dist" },
  { MATRIX_SUPERLU_MT, "matrix_superlu_mt" },
  { MATRIX_LAPACK, "matrix_lapack" },
  { MATRIX_PARDISO, "matrix_pardiso" },
  { MATRIX_CHOLMOD, "matrix_cholmod" },
  { MATRIX_UMFPACK, "matrix_umfpack" },
  { MATRIX_AMGCL, "matrix_amgcl" },
  { MAXFRE, "maxfre" },
  { FIRST, "first" },
  { SECOND, "second" },
  { MAXIMAL, "maximal" },
  { MAXTIM, "maxtim" },
  { MAXWELL, "maxwell" },
  { MAXWELL_ECOMPLEX, "maxwell_ecomplex" },
  { MAXWELL_E, "maxwell_e" },
  { MAXWELL_EI, "maxwell_ei" },
  { MAXWELL_ER, "maxwell_er" },
  { MAXWELL_FE, "maxwell_fe" },
  { MAXWELL_FREQUENCY, "maxwell_frequency" },
  { MAXWELL_FREQUENCY_EXCITATION, "maxwell_frequency_excitation" },
  { MAXWELL_SCATTER_ENERGYCONSERVATION, "maxwell_scatter_energyconservation" },
  { MAXWELL_SCATTER_MATRIX_AMPLITUDE, "maxwell_scatter_matrix_amplitude" },
  { MAXWELL_SCATTER_MATRIX_AMPLITUDEDB, "maxwell_scatter_matrix_amplitudedb" },
  { MAXWELL_SCATTER_MATRIX_IMAGINARY, "maxwell_scatter_matrix_imaginary" },
  { MAXWELL_SCATTER_MATRIX_PHASE, "maxwell_scatter_matrix_phase" },
  { MAXWELL_SCATTER_MATRIX_REAL, "maxwell_scatter_matrix_real" },
  { MAXWELL_SCATTER_PORT_INPUT, "maxwell_scatter_port_input" },
  { MAXWELL_SCATTER_PORT_OUTPUT, "maxwell_scatter_port_output" },
  { MAXWELL_SCATTER_PARAMETERS, "maxwell_scatter_parameters" },
  { MAXWELL_TIME, "maxwell_time" },
  { MESH, "mesh" },
  { MESH_ACTIVATE_GRAVITY_ELEMENT, "mesh_activate_gravity_element" },
  { MESH_ACTIVATE_GRAVITY_ELEMENT_GROUP, "mesh_activate_gravity_element_group" },
  { MESH_ACTIVATE_GRAVITY_GEOMETRY, "mesh_activate_gravity_geometry" },
  { MESH_ACTIVATE_GRAVITY_METHOD, "mesh_activate_gravity_method" },
  { MESH_ACTIVATE_GRAVITY_STIFFNESS_FACTOR, "mesh_activate_gravity_stiffness_factor" },
  { MESH_ACTIVATE_GRAVITY_TIME, "mesh_activate_gravity_time" },
  { MESH_ACTIVATE_GRAVITY_TIME_INITIAL, "mesh_activate_gravity_time_initial" },
  { MESH_ACTIVATE_GRAVITY_TIME_STRAIN_SETTLEMENT, "mesh_activate_gravity_time_strain_settlement" },
  { METHOD0, "method0" },
  { METHOD1, "method1" },
  { METHOD2, "method2" },
  { METHOD3, "method3" },
  { MIDDLE, "middle" },
  { MINIMAL, "minimal" },
  { MINUS_ONE, "minus_one" },
  { MOMENT, "moment" },
  { NEGATIVE, "negative" },
  { NO, "no" },
  { OPENED, "opened" },
  { CLOSED, "closed" },
  { NODE, "node" },
  { NODE_ADJUST, "node_adjust" },
  { NODE_BOUNDARY, "node_boundary" },
  { NODE_BOUNDED, "node_bounded" },
  { NODE_BOUNDED_INDEX, "node_bounded_index" },
  { ELEMENT_PRINT_GROUP_DATA_VALUES, "element_print_group_data_values" },
  { ELEMENT_INTPNT_H, "element_intpnt_h" },
  { ELEMENT_INTPNT_ISO_COORD, "element_intpnt_iso_coord" },
  { ELEMENT_INTPNT_METHOD, "element_intpnt_method" },
  { ELEMENT_INTPNT_NPOINT, "element_intpnt_npoint" },
  { ELEMENT_INTPNT_COORD, "element_intpnt_coord" },
  { ELEMENT_INTPNT_DETF, "element_intpnt_detf" },
  { ELEMENT_INTPNT_DOF_AVERAGE, "element_intpnt_dof_average" },
  { NODE_DAMPING, "node_damping" },
  { NODE_CONVECTION_APPLY, "node_convection_apply" },
  { NODE_DYNAMIC_PRESSURE, "node_dynamic_pressure" },
  { NODE_FORCE, "node_force" },
  { NODE_INERTIA, "node_inertia" },
  { NODE_DOF, "node_dof" },
  { NODE_DOF_CALCUL, "node_dof_calcul" },
  { NODE_DOF_START_REFINED, "node_dof_start_refined" },
  { NODE_DOF_PREVIOUS_STEP, "node_dof_previous_step" },
  { NODE_DOF_TMP, "node_dof_tmp" },
  { NODE_EIGEN, "node_eigen" },
  { NODE_ELEMENT, "node_element" },
  { NODE_LHSIDE, "node_lhside" },
  { NODE_MACRO_GENERATE, "node_macro_generate" },
  { NODE_MASS, "node_mass" },
  { NODE_REMESH_ALLOWED, "node_remesh_allowed" },
  { NODE_NEL, "node_nel" },
  { NODE_NODE, "node_node" },
  { NODE_NONLOCAL, "node_nonlocal" },
  { NODE_NONLOCAL_WEIGHT, "node_nonlocal_weight" },
  { NODE_PHREATICLEVEL, "node_phreaticlevel" },
  { NODE_PRINT, "node_node_print" },
  { NODE_REMESH_ALLOWED, "node_remesh_allowed" },
  { NODE_REMESH_VELOCITY, "node_remesh_velocity" },
  { NODE_RHSIDE, "node_rhside" },
  { NODE_RHSIDE_PREVIOUS, "node_rhside_previous" },
  { NODE_RHSIDE_PRINT, "node_rhside_print" },
  { NODE_START_REFINED, "node_start_refined" },
  { NODE_DEFORMED_MESH, "node_deformed_mesh" },
  { NODE_MESH, "node_mesh" },
  { NODE_SLIDE, "node_slide" },
  { NODE_SLIDE_DIRECTION, "node_slide_direction" },
  { NODE_SLIDE_F, "node_slide_f" },
  { NODE_SLIDE_FORCE, "node_slide_force" },
  { NODE_SLIDE_DISPLACEMENT, "node_slide_displacement" },
  { NODE_STATIC_PRESSURE, "node_static_pressure" },
  { NODE_TOTAL_PRESSURE, "node_total_pressure" },
  { NODE_SET, "node_set" },
  { NODE_STIFFNESS, "node_stiffness" },
  { NONE, "none" },
  { NONLOCAL_ELEMENT_INFO, "nonlocal_element_info" },
  { NORMAL, "normal" },
  { LOGNORMAL, "lognormal" },
  { NOTHING, "nothing" },
  { NUMBER_ITERATIONS, "number_iterations" },
  { NUMBER_STEPS, "number_steps" },
  { NUMBER_TIMESTEPS, "number_timesteps" },
  { NUMBER_TIMESTEPS_TOTAL, "number_timesteps_total" },
  { OPTIONS_CONVECTION, "options_convection" },
  { OPTIONS_ELEMENT_DOF, "options_element_dof" },
  { GLOBAL_ELEMENT_DOF_FROM_NODE_DOF, "global_element_dof_from_node_dof" },
  { CONVECTION_INTPNT_APPLY, "convection_intpnt_apply" },
  { GLOBAL_NODE_DOF_EMPTY, "global_node_dof_empty" },
  { OPTIONS_ELEMENTLOOP, "options_elementloop" },
  { OPTIONS_INERTIA, "options_inertia" },
  { OPTIONS_MATRIX_GROUP, "options_matrix_group" },
  { OPTIONS_MATRIX_LENGTH, "options_matrix_length" },
  { OPTIONS_MESH, "options_mesh" },
  { OPTIONS_NONLOCAL, "options_nonlocal" },
  { OPTIONS_NONLOCAL_SOFTVAR, "options_nonlocal_softvar" },
  { NONLOCAL_NAME, "nonlocal_name" },
  { OPTIONS_PROCESSORS, "options_processors" },
  { PROCESSORS_MAXIMUM, "processors_maximum" },
  { PROCESSORS_PARTITION, "processors_partition" },
  { OPTIONS_RELAXATION, "options_relaxation" },
  { OPTIONS_RESIDUEFACTOR, "options_residuefactor" },
  { OPTIONS_SKIP_GRAVITY, "options_skip_gravity" },
  { OPTIONS_SKIP_GROUNDFLOW_NONLINEAR, "options_skip_groundflow_nonlinear" },
  { OPTIONS_SKIP_PLASTICITY, "options_skip_plasticity" },
  { OPTIONS_SOLVER, "options_solver" },
  { OPTIONS_SOLVER_BICG_ERROR, "options_solver_bicg_error" },
  { OPTIONS_SOLVER_BICG_ERROR_MINIMUM, "options_solver_bicg_error_minimum" },
  { OPTIONS_STABILIZATION, "options_stabilization" },
  { PHIMOB, "phimob" },
  { POINT_MATERI_DIFFUSION, "point_materi_diffusion" },
  { POINT_MATERI_DIFFUSION_PREVIOUS, "point_materi_diffusion_previous" },
  { POSITIVE, "positive" },
  { POST, "post" },
  { POST_CALCUL, "post_calcul" },
  { POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE, "post_calcul_materi_stress_force_average" },
  { POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE, "post_calcul_materi_stress_force_direction_exclude" },
  { POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON, "post_calcul_materi_stress_force_direction_exclude_epsilon" },
  { POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE, "post_calcul_materi_stress_force_direction_include" },
  { POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON, "post_calcul_materi_stress_force_direction_include_epsilon" },
  { POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP, "post_calcul_materi_stress_force_element_group" },
  { POST_CALCUL_MATERI_STRESS_FORCE_OUTER, "post_calcul_materi_stress_force_outer" },
  { POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH, "post_calcul_materi_stress_force_plot_switch" },
  { POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT, "post_calcul_materi_stress_force_reference_point" },
  { POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH, "post_calcul_materi_stress_force_thickness_switch" },
  { POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE, "post_calcul_materi_stress_force_averaged_node" },
  { NORX_SIG, "norx_sig" },
  { NORY_SIG, "nory_sig" },
  { NORZ_SIG, "norz_sig" },
  { NORS_SIG, "nors_sig" },
  { SHEX_SIG, "shex_sig" },
  { SHEY_SIG, "shey_sig" },
  { SHEZ_SIG, "shez_sig" },
  { SHES_SIG, "shes_sig" },
  { MOMX_SIG, "momx_sig" },
  { MOMY_SIG, "momy_sig" },
  { MOMS_SIG, "moms_sig" },
  { MOM1X_SIG, "mom1x_sig" },
  { MOM1Y_SIG, "mom1y_sig" },
  { MOM1Z_SIG, "mom1z_sig" },
  { MOM1S_SIG, "mom1s_sig" },
  { MOM2X_SIG, "mom2x_sig" },
  { MOM2Y_SIG, "mom2y_sig" },
  { MOM2Z_SIG, "mom2z_sig" },
  { MOM2S_SIG, "mom2s_sig" },
  { TO_PRES, "to_pres" },
  { ST_PRES, "st_pres" },
  { DY_PRES, "dy_pres" },
  { POST_CALCUL_SCAL_VEC_MAT, "post_calcul_scal_vec_mat" },
  { POST_CALCUL_UNKNOWN_OPERAT, "post_calcul_unknown_operat" },
  { POST_ERROR_ITEM, "post_error_item" },
  { POST_ERROR_MESH1, "post_error_mesh1" },
  { POST_ERROR_MESH2, "post_error_mesh2" },
  { POST_ERROR_RESULT, "post_error_result" },
  { POST_FORCE_EDGE_SUMMED, "post_force_edge_summed" },
  { POST_GLOBAL, "post_global" },
  { POST_INTEGRATE, "post_integrate" },
  { POST_INTEGRATE_RESULT, "post_integrate_result" },
  { POST_LINE, "post_line" },
  { POST_LINE_DOF, "post_line_dof" },
  { POST_LINE_DOF_CALCUL, "post_line_dof_calcul" },
  { POST_LINE_MOMENT, "post_line_moment" },
  { POST_LINE_N, "post_line_n" },
  { POST_LINE_OPERAT, "post_line_operat" },
  { POST_NODE, "post_node" },
  { POST_NODE_RESULT, "post_node_result" },
  { POST_NODE_RHSIDE_FIXED, "post_node_rhside_fixed" },
  { POST_NODE_RHSIDE_FREE, "post_node_rhside_free" },
  { POST_NODE_RHSIDE_RATIO, "post_node_rhside_ratio" },
  { POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES, "post_node_rhside_ratio_unknowntypes" },
  { POST_POINT, "post_point" },
  { POST_POINT_DOF, "post_point_dof" },
  { POST_POINT_DOF_CALCUL, "post_point_dof_calcul" },
  { POST_POINT_MOVE, "post_point_move" },
  { POST_QUADRILATERAL, "post_quadrilateral" },
  { POST_QUADRILATERAL_DOF, "post_quadrilateral_dof" },
  { POST_QUADRILATERAL_DOF_CALCUL, "post_quadrilateral_dof_calcul" },
  { POST_QUADRILATERAL_N, "post_quadrilateral_n" },
  { PREONLY, "preonly" },
  { PRIMARY, "primary" },
  { PRINT, "print" },
  { PRINT_ARITHMETIC, "print_arithmetic" },
  { PRINT_CONTROL, "print_control" },
  { PRINT_DEFINE, "print_define" },
  { PRINT_DEBUG, "print_debug" },
  { PRINT_FAILURE, "print_failure" },
  { PRINT_MESH_DOF, "print_mesh_dof" },
  { PRINT_MESH_DOF_GEOMETRY, "print_mesh_dof_geometry" },
  { PRINT_MESH_DOF_VALUES, "print_mesh_dof_values" },
  { PRINT_FILTER, "print_filter" },
  { PRINT_LASTDATABASE, "print_lastdatabase" },
  { PRINT_SOLVER, "print_solver" },
  { PRINT_WHERE, "print_where" },
  { PRISM6, "prism6" },
  { PRIVAL, "prival" },
  { PRIVEC, "privec" },
  { P_COARSEN, "p_coarsen" },
  { P_REFINEMENT, "p_refinement" },
  { PUT, "put" },
  { QUAD4, "quad4" },
  { QUAD6, "quad6" },
  { QUAD8, "quad8" },
  { QUAD9, "quad9" },
  { QUAD16, "quad16" },
  { RA, "ra" },
  { RECTANGLE, "rectangle" },
  { REPEAT_CALCULATE_RESULT, "repeat_calculate_result" },
  { REPEAT_SAVE_RESULT, "repeat_save_result" },
  { RESIDUE, "residue" },
  { RESTART, "restart" },
  { RICHARDSON, "richardson" },
  { ROTATION_X_AXIS, "rotation_x_axis" },
  { ROTATION_Y_AXIS, "rotation_y_axis" },
  { ROTATION_Z_AXIS, "rotation_z_axis" },
  { SCALAR, "scalar" },
  { SEPARATE, "separate" },
  { SEPARATE_INDEX, "separate_index" },
  { SEPARATE_SEQUENTIAL, "separate_sequential" },
  { PLUS_DISPLACEMENT, "plus_displacement" },
  { SHELL, "shell" },
  { SIZEDEV, "sizedev" },
  { MISES, "mises" },
  { SIZETOT, "sizetot" },
  { SIZE_TOT_LARGE, "size_tot_large" },
  { SINUS, "sinus" },
  { SLES, "sles" },
  { SLIDE_AXISYMMETRIC, "slide_axisymmetric" },
  { SLIDE_FRICTION, "slide_friction" },
  { SLIDE_GEOMETRY, "slide_geometry" },
  { SLIDE_PENALTY, "slide_penalty" },
  { SLIDE_PLASTI_FRICTION, "slide_plasti_friction" },
  { SLIDE_PLASTI_TENSION, "slide_plasti_tension" },
  { SLIDE_STIFFNESS, "slide_stiffness" },
  { SLIDE_PLASTI_RESIDUAL_STIFFNESS, "slide_plasti_residual_stiffness" },
  { CONTROL_SLIDE_PLASTI_APPLY, "control_slide_plasti_apply" },
  { CONTROL_SLIDE_STIFFNESS_APPLY, "control_slide_stiffness_apply" },
  { SLIDE_DAMPING, "slide_damping" },
  { SLIDE_USER, "slide_user" },
  { CONTROL_SLIDE_DAMPING_APPLY, "control_slide_damping_apply" },
  { SOR, "sor" },
  { SPHERE, "sphere" },
  { SPRING, "spring" },
  { SPRING1, "spring1" },
  { SPRING2, "spring2" },
  { STATIC, "static" },
  { STEP, "step" },
  { STRAIN_SETTLEMENT_DIAGRAM, "strain_settlement_diagram" },
  { STRAIN_SETTLEMENT_DIAGRAM_DOF, "strain_settlement_diagram_dof" },
  { STRAIN_SETTLEMENT_DIAGRAM_NUMBER, "strain_settlement_diagram_number" },
  { STRAIN_SETTLEMENT_ELEMENT_GROUP, "strain_settlement_element_group" },
  { STRAIN_SETTLEMENT_PARAMETERS, "strain_settlement_parameters" },
  { STRESS, "stress" },
  { SUM, "sum" },
  { TARGET, "target" },
  { TARGET_ITEM, "target_item" },
  { TARGET_VALUE, "target_value" },
  { TANGENT, "tangent" },
  { TCQMR, "tcqmr" },
  { TENDON, "tendon" },
  { TENDON_ELASTI, "tendon_elasti" },
  { TENDON_EXPANSION, "tendon_expansion" },
  { TENDON_PLASTI, "tendon_plasti" },
  { TENDON_SPLIT, "tendon_split" },
  { TENDON_SPLIT_ELEMENT, "tendon_split_element" },
  { TENDON_STRESS, "tendon_stress" },
  { TENDON_STRESS_TIME, "tendon_stress_time" },
  { TET4, "tet4" },
  { TET10, "tet10" },
  { TFQMR, "tfqmr" },
  { THERMAL, "thermal" },
  { TIME, "time" },
  { TIME_AT_START, "time_at_start" },
  { TIME_CURRENT, "time_current" },
  { TIME_CALCULATION, "time_calculation" },
  { TIME_NEW, "time_new" },
  { TIME_OLD, "time_old" },
  { TO, "to" },
  { TOTAL, "total" },
  { TOTAL_LINEAR, "total_linear" },
  { TOTAL_PIOLA, "total_piola" },
  { TRIA3, "tria3" },
  { TRIA6, "tria6" },
  { TRUSS, "truss" },
  { TRUSSBEAM, "trussbeam" },
  { UNIFORM, "uniform" },
  { UPDATED, "updated" },
  { UPDATED_AREA, "updated_area" },
  { UPDATED_LINEAR, "updated_linear" },
  { UPDATED_JAUMANN, "updated_jaumann" },
  { UPDATED_WITHOUT_ROTATION, "updated_without_rotation" },
  { USE, "use" },
  { USER, "user" },
  { VALUE, "value" },
  { VECTOR, "vector" },
  { SUPPORT_EDGE_NORMAL, "support_edge_normal" },
  { SUPPORT_EDGE_NORMAL_GEOMETRY, "support_edge_normal_geometry" },
  { SUPPORT_EDGE_NORMAL_ELEMENT, "support_edge_normal_element" },
  { SUPPORT_EDGE_NORMAL_ELEMENT_GROUP, "support_edge_normal_element_group" },
  { SUPPORT_EDGE_NORMAL_ELEMENT_SIDE, "support_edge_normal_element_side" },
  { SUPPORT_EDGE_NORMAL_ELEMENT_NODE, "support_edge_normal_element_node" },
  { SUPPORT_EDGE_NORMAL_NODE, "support_edge_normal_node" },
  { SUPPORT_EDGE_NORMAL_DAMPING, "support_edge_normal_damping" },
  { SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC, "support_edge_normal_damping_automatic" },
  { SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT, "support_edge_normal_damping_automatic_apparent" },
  { SUPPORT_EDGE_NORMAL_DENSITY, "support_edge_normal_density" },
  { SUPPORT_EDGE_NORMAL_FACTOR, "support_edge_normal_factor" },
  { SUPPORT_EDGE_NORMAL_FORCE_INITIAL, "support_edge_normal_force_initial" },
  { SUPPORT_EDGE_NORMAL_TIME, "support_edge_normal_time" },
  { NODE_SUPPORT_EDGE_NORMAL_FORCE, "node_support_edge_normal_force" },
  { SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION, "support_edge_normal_plasti_compression" },
  { SUPPORT_EDGE_NORMAL_PLASTI_FRICTION, "support_edge_normal_plasti_friction" },
  { SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS, "support_edge_normal_plasti_residual_stiffness" },
  { SUPPORT_EDGE_NORMAL_PLASTI_TENSION, "support_edge_normal_plasti_tension" },
  { SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE, "support_edge_normal_plasti_tension_double" },
  { NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS, "node_support_edge_normal_plasti_tension_status" },
  { CONTROL_SUPPORT_EDGE_NORMAL_DAMPING_APPLY, "control_support_edge_normal_damping_apply" },
  { CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE, "control_support_edge_normal_stiffness_freeze" },
  { CONTROL_SYSTEM_CALL, "control_system_call" },
  { GROUP_BEAM_SHEAR, "group_beam_shear" },
  { GROUP_BEAM_FORCE_MOMENT_PLASTI, "group_beam_force_moment_plasti" },
  { CONTROL_SAFETY_SLIP, "control_safety_slip" },
  { CONTROL_PRINT_GID_SAFETY_SLIP_CRITICAL, "control_print_gid_safety_slip_critical" },
  { SAFETY_SLIP_CIRCLE_GRID_MIDDLE, "safety_slip_circle_grid_middle" },
  { SAFETY_SLIP_CIRCLE_GRID_MIDDLE_N, "safety_slip_circle_grid_middle_n" },
  { SAFETY_SLIP_CIRCLE_GRID_RADIUS, "safety_slip_circle_grid_radius" },
  { SAFETY_SLIP_CIRCLE_GRID_RADIUS_N, "safety_slip_circle_grid_radius_n" },
  { SAFETY_SLIP_CIRCLE_GRID_RESULT, "safety_slip_circle_grid_result" },
  { SAFETY_SLIP_CIRCLE_GRID_SEGMENT_N, "safety_slip_circle_grid_segment_n" },
  { SAFETY_SLIP_CIRCLE_LINE_MIDDLE, "safety_slip_circle_line_middle" },
  { SAFETY_SLIP_CIRCLE_LINE_MIDDLE_N, "safety_slip_circle_line_middle_n" },
  { SAFETY_SLIP_CIRCLE_LINE_RADIUS, "safety_slip_circle_line_radius" },
  { SAFETY_SLIP_CIRCLE_LINE_RADIUS_N, "safety_slip_circle_line_radius_n" },
  { SAFETY_SLIP_CIRCLE_LINE_RESULT, "safety_slip_circle_line_result" },
  { SAFETY_SLIP_CIRCLE_LINE_SEGMENT_N, "safety_slip_circle_line_segment_n" },
  { SAFETY_SLIP_COMBINED_LINEAR, "safety_slip_combined_linear" },
  { SAFETY_SLIP_COMBINED_LINEAR_N, "safety_slip_combined_linear_n" },
  { SAFETY_SLIP_COMBINED_LINEAR_RESULT, "safety_slip_combined_linear_result" },
  { SAFETY_SLIP_COMBINED_LINEAR_SEGMENT_N, "safety_slip_combined_linear_segment_n" },
  { SAFETY_SLIP_ELLIPSOIDE, "safety_slip_ellipsoide" },
  { SAFETY_SLIP_ELLIPSOIDE_METHOD, "safety_slip_ellipsoide_method" },
  { SAFETY_SLIP_ELLIPSOIDE_N, "safety_slip_ellipsoide_n" },
  { SAFETY_SLIP_ELLIPSOIDE_RESULT, "safety_slip_ellipsoide_result" },
  { SAFETY_SLIP_ELLIPSOIDE_SEGMENT_N, "safety_slip_ellipsoide_segment_n" },
  { SAFETY_SLIP_GRD, "safety_slip_grd" },
  { SAFETY_SLIP_GRD_DIRECTION, "safety_slip_grd_direction" },
  { SAFETY_SLIP_GRD_METHOD, "safety_slip_grd_method" },
  { SAFETY_SLIP_GRD_METHOD_DIRECTION, "safety_slip_grd_method_direction" },
  { SAFETY_SLIP_GRD_RESULT, "safety_slip_grd_result" },
  { SAFETY_SLIP_GRD_SEGMENT_N, "safety_slip_grd_segment_n" },
  { SAFETY_SLIP_MULTI_LINEAR, "safety_slip_multi_linear" },
  { SAFETY_SLIP_MULTI_LINEAR_N, "safety_slip_multi_linear_n" },
  { SAFETY_SLIP_MULTI_LINEAR_RESULT, "safety_slip_multi_linear_result" },
  { SAFETY_SLIP_MULTI_LINEAR_SEGMENT_N, "safety_slip_multi_linear_segment_n" },
  { SAFETY_SLIP_SET, "safety_slip_set" },
  { SAFETY_SLIP_SET_RESULT, "safety_slip_set_result" },
  { SAFETY_SLIP_SURFACE_AREAS, "safety_slip_surface_areas" },
  { SAFETY_SLIP_SURFACE_CRITICAL, "safety_slip_surface_critical" },
  { SAFETY_SLIP_SURFACE_DATA_INDEX, "safety_slip_surface_data_index" },
  { SAFETY_SLIP_SURFACE_DATA_NAME, "safety_slip_surface_data_name" },
  { SAFETY_SLIP_SURFACE_ELEMENTS, "safety_slip_surface_elements" },
  { SAFETY_SLIP_SURFACE_FACTOR, "safety_slip_surface_factor" },
  { SAFETY_SLIP_SURFACE_NODES, "safety_slip_surface_nodes" },
  { SAFETY_SLIP_SURFACE_STRESSES, "safety_slip_surface_stresses" },
  { SAFETY_SLIP_SURFACE_STRESS_LIMIT, "safety_slip_surface_stress_limit" },
  { POST_ELEMENT_FORCE, "post_element_force" },
  { POST_ELEMENT_FORCE_GEOMETRY, "post_element_force_geometry" },
  { POST_ELEMENT_FORCE_GROUP, "post_element_force_group" },
  { POST_ELEMENT_FORCE_NUMBER, "post_element_force_number" },
  { POST_ELEMENT_FORCE_NORMAL, "post_element_force_normal" },
  { POST_ELEMENT_FORCE_FORCE, "post_element_force_force" },
  { POST_ELEMENT_FORCE_INERTIA, "post_element_force_inertia" },
  { POST_ELEMENT_FORCE_MULTIPLY_FACTOR, "post_element_force_multiply_factor" },
  { POST_ELEMENT_FORCE_RESULT, "post_element_force_result" },
  { PRINT_APPLY, "print_apply" },
  { VOLUME_FACTOR, "volume_factor" },
  { SOLVER, "solver" },
  { SOLVER_BICG_ERROR, "solver_bicg_error" },
  { SOLVER_BICG_RESTART, "solver_bicg_restart" },
  { SOLVER_BICG_STOP, "solver_bicg_stop" },
  { SOLVER_MATRIX_SAVE, "solver_matrix_save" },
  { SOLVER_MATRIX_SYMMETRIC, "solver_matrix_symmetric" },
  { SOLVER_PARDISO_ORDERING, "solver_pardiso_ordering" },
  { SOLVER_PARDISO_OUT_OF_CORE, "solver_pardiso_out_of_core" },
  { SOLVER_PARDISO_PROCESSORS, "solver_pardiso_processors" },
  { SOLVER_PARDISO_PROCESSORS_MAXIMUM, "solver_pardiso_processors_maximum" },
  { TIMESTEP_ITERATIONS_AUTOMATIC_APPLY, "timestep_iterations_automatic_apply" },
  { TIMESTEP_PREDICT_VELOCITY, "timestep_predict_velocity" },
  { TOCHNOG_VERSION, "tochnog_version" },
  { VOLUME_FACTOR_X, "volume_factor_x" },
  { ZIP, "zip" },
  { CONTROL_ZIP, "control_zip" },
  { MESSAGE, "message" },
  { PRINT_DATA_NAME, "print_data_name" },
  { PRINT_PRECISION, "print_precision" },
  { WAVE, "wave" },
  { WAVE_SCALAR, "wave_scalar" },
  { WAVE_FSCALAR, "wave_fscalar" },
  { BOUNDA_USED, "bounda_used" },
  { POST_CALCUL_LENGTH, "post_calcul_length" },
  { MPC_ELEMENT_GROUP, "mpc_element_group" },
  { MPC_ELEMENT_GROUP_DOF, "mpc_element_group_dof" },
  { MPC_ELEMENT_GROUP_GEOMETRY, "mpc_element_group_geometry" },
  { MPC_ELEMENT_GROUP_ALWAYS, "mpc_element_group_always" },
  { MPC_ELEMENT_GROUP_CLOSEST, "mpc_element_group_closest" },
  { MPC_ELEMENT_GROUP_COORD_GEOMETRY, "mpc_element_group_coord_geometry" },
  { MPC_ELEMENT_GROUP_EPS_ISO, "mpc_element_group_eps_iso" },
  { MPC_ELEMENT_GROUP_KEEP, "mpc_element_group_keep" },
  { MPC_ELEMENT_GROUP_KEPT, "mpc_element_group_kept" },
  { CONTROL_MPC_ELEMENT_GROUP, "control_mpc_element_group" },
  { MPC_APPLY, "mpc_apply" },
  { CONTROL_MPC_APPLY, "control_mpc_apply" },
  { MPC_GEOMETRY, "mpc_geometry" },
  { MPC_GEOMETRY_DOF, "mpc_geometry_dof" },
  { MPC_GEOMETRY_SWITCH, "mpc_geometry_switch" },
  { MPC_GEOMETRY_METHOD, "mpc_geometry_method" },
  { MPC_GEOMETRY_TOLERANCE, "mpc_geometry_tolerance" },
  { MPC_FROM_GEOMETRY, "mpc_from_geometry" },
  { MPC_GEOMETRY_MESH_FINGERPRINT, "mpc_geometry_mesh_fingerprint" },
  { MPC_LINEAR_QUADRATIC, "mpc_linear_quadratic" },
  { MPC_NODE_FACTOR, "mpc_node_factor" },
  { MPC_NODE_NUMBER, "mpc_node_number" },
  { MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT, "mpc_linear_quadratic_mesh_fingerprint" },
  { MPC_ELEMENT_GROUP_MESH_FINGERPRINT, "mpc_element_group_mesh_fingerprint" },
  { VELN, "veln" },
  { MPC_FROM_BOUNDA, "mpc_from_bounda" },
  { BOUNDA_VELN_MESH_FINGERPRINT, "bounda_veln_mesh_fingerprint" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC, "control_mesh_truss_distribute_mpc" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT, "control_mesh_truss_distribute_mpc_exact" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS, "control_mesh_truss_distribute_mpc_element_group_truss" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC, "control_mesh_truss_distribute_mpc_element_group_isoparametric" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS, "control_mesh_truss_distribute_mpc_geometry_truss" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC, "control_mesh_truss_distribute_mpc_geometry_isoparametric" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF, "control_mesh_truss_distribute_mpc_dof" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR, "control_mesh_truss_distribute_mpc_air" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH, "control_mesh_truss_distribute_mpc_exact_minimal_length" },
  { CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT, "control_mesh_truss_distribute_mpc_exact_minimal_length_connect" },
  { MPC_FROM_TRUSS_DISTRIBUTE_MPC, "mpc_from_truss_distribute_mpc" },
  { STRAIN_VOLUME_ABSOLUTE_TIME, "strain_volume_absolute_time" },
  { STRAIN_VOLUME_RELATIVE_TIME, "strain_volume_relative_time" },
  { STRAIN_VOLUME_ELEMENT, "strain_volume_element" },
  { STRAIN_VOLUME_ELEMENT_GROUP, "strain_volume_element_group" },
  { STRAIN_VOLUME_GEOMETRY, "strain_volume_geometry" },
  { POST_STRAIN_VOLUME_ABSOLUTE, "post_strain_volume_absolute" },
  { POST_STRAIN_VOLUME_RELATIVE, "post_strain_volume_relative" },
  { YES, "yes" },
  { X, "x" },
  { Y, "y" },
  { Z, "z" },
  { ANGLE, "angle" },
  { PRISM15, "prism15" },
  { PRISM18, "prism18" },
  { PRISM12, "prism12" },
  { INCREMENTAL_NTIME, "incremental_ntime" },
  { INCREMENTAL_DRIVER, "incremental_driver" },
  { INCREMENTAL_DRIVER_COMBINED, "incremental_driver_combined" },
  { INCREMENTAL_DRIVER_ELEMENT_GROUP, "incremental_driver_element_group" },
  { INCREMENTAL_DRIVER_EXPERIMENT_FORCE_CONTROLLED, "incremental_driver_experiment_force_controlled" },
  { INCREMENTAL_DRIVER_EXPERIMENT_TIME, "incremental_driver_experiment_time" },
  { INCREMENTAL_DRIVER_INTERGRANULAR_STRAIN, "incremental_driver_intergranular_strain" },
  { INCREMENTAL_DRIVER_ISA_STRAIN, "incremental_driver_isa_strain" },
  { INCREMENTAL_DRIVER_LENGTH_X, "incremental_driver_length_x" },
  { INCREMENTAL_DRIVER_LENGTH_Y, "incremental_driver_length_y" },
  { INCREMENTAL_DRIVER_LENGTH_Z, "incremental_driver_length_z" },
  { INCREMENTAL_DRIVER_OEDOMETRIC, "incremental_driver_oedometric" },
  { INCREMENTAL_DRIVER_PRESSURE, "incremental_driver_pressure" },
  { INCREMENTAL_DRIVER_PURE_SHEAR, "incremental_driver_pure_shear" },
  { INCREMENTAL_DRIVER_STRESS, "incremental_driver_stress" },
  { INCREMENTAL_DRIVER_DIRECT_SHEAR, "incremental_driver_direct_shear" },
  { INCREMENTAL_DRIVER_TRIAX, "incremental_driver_triax" },
  { INCREMENTAL_DRIVER_VOID_RATIO, "incremental_driver_void_ratio" },
  { INCREMENTAL_DRIVER_VOLUME_CONSTANT, "incremental_driver_volume_constant" },
  { INCREMENTAL_DRIVER_HYDROSTATIC, "incremental_driver_hydrostatic" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C, "group_materi_plasti_mohr_coul_direct_incremental_driver_c" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI, "group_materi_plasti_mohr_coul_direct_incremental_driver_phi" },
  { GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI, "group_materi_plasti_mohr_coul_direct_incremental_driver_psi" },
  { MATERI_STRAIN_ISA_C, "materi_strain_isa_c" },
  { MATERI_STRAIN_ISA_EACC, "materi_strain_isa_eacc" },
  { GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA, "group_materi_plasti_hypo_strain_isa" },
  { GROUP_SPRING_MEMORY, "group_spring_memory" },
  { GROUP_SPRING_STIFFNESS_NONLINEAR, "group_spring_stiffness_nonlinear" },
  { ELEMENT_SPRING_STRAIN, "element_spring_strain" },
  { DEPENDENCY_APPLY, "dependency_apply" },
  { CONTROL_DEPENDENCY_APPLY, "control_dependency_apply" },
  { DEPENDENCY_GEOMETRY, "dependency_geometry" },
  { DEPENDENCY_METHOD, "dependency_method" },
  { DEPENDENCY_NUMBER, "dependency_number" },
  { DEPENDENCY_TYPE, "dependency_type" },
  { GEOMETRY_BOUNDARY, "geometry_boundary" },
  { GEOMETRY_CIRCLE_PART, "geometry_circle_part" },
  { GEOMETRY_CYLINDER_PART, "geometry_cylinder_part" },
  { GEOMETRY_CYLINDER_PART_START_VECTOR, "geometry_cylinder_part_start_vector" },
  { GEOMETRY_ELEMENT_GEOMETRY, "geometry_element_geometry" },
  { GEOMETRY_ELEMENT_GEOMETRY_METHOD, "geometry_element_geometry_method" },
  { GEOMETRY_EXCLUDE, "geometry_exclude" },
  { GEOMETRY_HEXAHEDRAL, "geometry_hexahedral" },
  { GEOMETRY_LINE_EPS_ISO, "geometry_line_eps_iso" },
  { GEOMETRY_MPC, "geometry_mpc" },
  { GEOMETRY_QUADRILATERAL_EPS_ISO, "geometry_quadrilateral_eps_iso" },
  { GEOMETRY_TETRAHEDRAL, "geometry_tetrahedral" },
  { GEOMETRY_METHOD, "geometry_method" },
  { GEOMETRY_ELEMENT_GROUP, "geometry_element_group" },
  { GEOMETRY_ELEMENT_GROUP_METHOD, "geometry_element_group_method" },
  { GROUP_MATERI_PLASTI_ELEMENT_GROUP, "group_materi_plasti_element_group" },
  { GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR, "group_materi_plasti_element_group_factor" },
  { POST_CALCUL_STATIC_PRESSURE_HEIGHT, "post_calcul_static_pressure_height" },
  { POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP, "post_calcul_static_pressure_height_element_group" },
  { POST_CALCUL_SAFETY_METHOD, "post_calcul_safety_method" },
  { POST_CALCUL_SAFETY_MAXIMUM, "post_calcul_safety_maximum" },
  { POST_CALCUL_ABSOLUTE, "post_calcul_absolute" },
  { POST_CALCUL_APPARENT_TOTAL, "post_calcul_apparent_total" },
  { POST_CALCUL_LABEL, "post_calcul_label" },
  { POST_CALCUL_LIMIT, "post_calcul_limit" },
  { POST_CALCUL_MULTIPLY, "post_calcul_multiply" },
  { POST_CALCUL_SAFETY_DEFAULT, "post_calcul_safety_default" },
  { POST_CALCUL_STATIC_PRESSURE, "post_calcul_static_pressure" },
  { POST_COUNT, "post_count" },
  { POST_COUNT_RESULT, "post_count_result" },
  { POST_DATA, "post_data" },
  { POST_DATA_FACTOR, "post_data_factor" },
  { POST_DATA_RESULT, "post_data_result" },
  { POST_GROUP_VOLUME_SUMMED, "post_group_volume_summed" },
  { POST_NODE_SUMMED, "post_node_summed" },
  { POST_ELEMENT_SUMMED, "post_element_summed" },
  { POST_GROUP_SUMMED, "post_group_summed" },
  { POST_ELEMENT_VOLUME_SUMMED, "post_element_volume_summed" },
  { POST_ELEMENT_MASS_SUMMED, "post_element_mass_summed" },
  { POST_FORCE_GRAVITY_SUMMED, "post_force_gravity_summed" },
  { POST_NODE_DOF_SUMMED, "post_node_dof_summed" },
  { POST_BOUNDA_FORCE_SUMMED, "post_bounda_force_summed" },
  { POST_MATERI_INERTIA_SUMMED, "post_materi_inertia_summed" },
  { POST_NODE_FACTOR, "post_node_factor" },
  { POST_NODE_RHSIDE_RATIO_METHOD, "post_node_rhside_ratio_method" },
  { POST_POINT_ELEMENT_GROUP, "post_point_element_group" },
  { POST_POINT_EPS_ISO, "post_point_eps_iso" },
  { POST_POINT_NODE_TYPE, "post_point_node_type" },
  { POST_QUADRILATERAL_ELEMENT_GROUP, "post_quadrilateral_element_group" },
  { POST_STRAIN_VOLUME_INITIAL, "post_strain_volume_initial" },
  { SAFETY_PIPING, "safety_piping" },
  { SAFETY_LIFTING, "safety_lifting" },
  { VERTICAL, "vertical" },
  { GLOBAL, "global" },
  { SAFETY_PIPING_PRIVAL_0, "safety_piping_prival_0" },
  { SAFETY_PIPING_PRIVAL_1, "safety_piping_prival_1" },
  { SAFETY_PIPING_PRIVAL_2, "safety_piping_prival_2" },
  { SAFETY_LIFTING_PRIVAL_0, "safety_lifting_prival_0" },
  { SAFETY_LIFTING_PRIVAL_1, "safety_lifting_prival_1" },
  { SAFETY_LIFTING_PRIVAL_2, "safety_lifting_prival_2" },
  { SAFETY_PIPING_GLOBAL_X, "safety_piping_global_x" },
  { SAFETY_PIPING_GLOBAL_Y, "safety_piping_global_y" },
  { SAFETY_PIPING_GLOBAL_Z, "safety_piping_global_z" },
  { SAFETY_LIFTING_GLOBAL_X, "safety_lifting_global_x" },
  { SAFETY_LIFTING_GLOBAL_Y, "safety_lifting_global_y" },
  { SAFETY_LIFTING_GLOBAL_Z, "safety_lifting_global_z" },
  { GROUP_GROUNDFLOW_EXPANSION, "group_groundflow_expansion" },
  { CONTROL_PRINT_GID_CONTACT_SPRING2, "control_print_gid_contact_spring2" },
  { CONTROL_MESH_MACRO_CONCENTRATE, "control_mesh_macro_concentrate" },
  { MESH_INTERFACE_TRIANGLE_COORDINATE, "mesh_interface_triangle_coordinate" },
  { MESH_INTERFACE_TRIANGLE_ELEMENT_GROUP, "mesh_interface_triangle_element_group" },
  { CONTROL_MESH_INTERFACE_TRIANGLE, "control_mesh_interface_triangle" },
  { CONTROL_PRINT_GID_METHOD, "control_print_gid_method" },
};

void copy_record_name( long int record, const char *source )
{
  std::copy_n( source, std::strlen(source)+1, name[record] );
}

} // namespace

void db_records_initialize( long int dof_type[], long int dof_label[] )

{
  auto &ini = tn::current_run().init;
  long int idim=0, ipuknwn=0, iuknwn=0, idat=0, n=0, m=0;
  char basename[MCHAR], str[MCHAR], tmpname[MCHAR];

  for ( const auto &entry : kRecordNames )
    copy_record_name( entry.record, entry.value );

  type[AREA_ELEMENT_GROUP] = INTEGER;
  data_length[AREA_ELEMENT_GROUP] = 3;
  data_class[AREA_ELEMENT_GROUP] = AREA;

  type[AREA_ELEMENT_GROUP_ELEMENT] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_ELEMENT] = 1;
  data_class[AREA_ELEMENT_GROUP_ELEMENT] = AREA;
  data_required[AREA_ELEMENT_GROUP_ELEMENT] = AREA_ELEMENT_GROUP;

  type[AREA_ELEMENT_GROUP_INTERFACE] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_INTERFACE] = 1;
  data_class[AREA_ELEMENT_GROUP_INTERFACE] = AREA;
  data_required[AREA_ELEMENT_GROUP_INTERFACE] = AREA_ELEMENT_GROUP;

  type[AREA_ELEMENT_GROUP_NODE] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_NODE] = DATA_ITEM_SIZE;
  fixed_length[AREA_ELEMENT_GROUP_NODE] = 0;
  data_class[AREA_ELEMENT_GROUP_NODE] = AREA;
  data_required[AREA_ELEMENT_GROUP_NODE] = AREA_ELEMENT_GROUP;

  type[AREA_ELEMENT_GROUP_TIME] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_TIME] = 1;
  data_class[AREA_ELEMENT_GROUP_TIME] = AREA;
  data_required[AREA_ELEMENT_GROUP_TIME] = AREA_ELEMENT_GROUP;

  type[AREA_ELEMENT_GROUP_SEQUENCE] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE] = 1000;
  fixed_length[AREA_ELEMENT_GROUP_SEQUENCE] = 0;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE] = AREA;
  data_required[AREA_ELEMENT_GROUP_SEQUENCE] = AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP;

  type[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT] = 1;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT] = AREA;
  data_required[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT] = AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP;

  type[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = DATA_ITEM_SIZE;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = AREA;
  fixed_length[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = 0;

  type[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY] = 2;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY] = AREA;
  // combination checked at runtime (area_element_group_sequence accepts
  // both the legacy elementgroup and the Professional element_group alias)

  type[AREA_ELEMENT_GROUP_SEQUENCE_TIME] = DOUBLE_PRECISION;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_TIME] = DATA_ITEM_SIZE;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_TIME] = AREA;
  fixed_length[AREA_ELEMENT_GROUP_SEQUENCE_TIME] = 0;
  // combination checked at runtime (area_element_group_sequence accepts
  // both the legacy elementgroup and the Professional element_group alias)

  type[AREA_ELEMENT_GROUP_METHOD] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_METHOD] = 1;
  data_class[AREA_ELEMENT_GROUP_METHOD] = AREA;
  data_required[AREA_ELEMENT_GROUP_METHOD] = AREA_ELEMENT_GROUP;

  type[AREA_ELEMENT_GROUP_SEQUENCE_METHOD] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_METHOD] = 1;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_METHOD] = AREA;
  data_required[AREA_ELEMENT_GROUP_SEQUENCE_METHOD] = AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP;

  type[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT_GROUP] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT_GROUP] = AREA;
  fixed_length[AREA_ELEMENT_GROUP_SEQUENCE_ELEMENT_GROUP] = 0;

  type[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY_METHOD] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY_METHOD] = 1;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY_METHOD] = AREA;
  data_required[AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY_METHOD] = AREA_ELEMENT_GROUP_SEQUENCE_GEOMETRY;

  type[AREA_ELEMENT_GROUP_SEQUENCE_INTERFACE] = INTEGER;
  data_length[AREA_ELEMENT_GROUP_SEQUENCE_INTERFACE] = 1;
  data_class[AREA_ELEMENT_GROUP_SEQUENCE_INTERFACE] = AREA;
  data_required[AREA_ELEMENT_GROUP_SEQUENCE_INTERFACE] = AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP;

  type[AREA_NODE_DATAITEM] = INTEGER;
  data_length[AREA_NODE_DATAITEM] = 3;
  data_class[AREA_NODE_DATAITEM] = AREA;

  type[AREA_NODE_DATAITEM_DOUBLE] = DOUBLE_PRECISION;
  data_length[AREA_NODE_DATAITEM_DOUBLE] = DATA_ITEM_SIZE;
  data_class[AREA_NODE_DATAITEM_DOUBLE] = AREA;
  fixed_length[AREA_NODE_DATAITEM_DOUBLE] = 0;
  data_required[AREA_NODE_DATAITEM_DOUBLE] = AREA_NODE_DATAITEM;

  type[AREA_NODE_DATAITEM_INTEGER] = INTEGER;
  data_length[AREA_NODE_DATAITEM_INTEGER] = DATA_ITEM_SIZE;
  data_class[AREA_NODE_DATAITEM_INTEGER] = AREA;
  fixed_length[AREA_NODE_DATAITEM_INTEGER] = 0;
  data_required[AREA_NODE_DATAITEM_INTEGER] = AREA_NODE_DATAITEM;

  type[BOUNDA_ALTERNATE] = INTEGER;
  data_length[BOUNDA_ALTERNATE] = DATA_ITEM_SIZE;
  fixed_length[BOUNDA_ALTERNATE] = 0;
  data_class[BOUNDA_ALTERNATE] = BOUNDA;

  type[BOUNDA_FORCE] = INTEGER;
  data_length[BOUNDA_FORCE] = MBOUNDA;
  fixed_length[BOUNDA_FORCE] = 0;
  data_class[BOUNDA_FORCE] = BOUNDA;

  type[BOUNDA_FACTOR] = DOUBLE_PRECISION;
  data_length[BOUNDA_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[BOUNDA_FACTOR] = 0;
  data_class[BOUNDA_FACTOR] = BOUNDA;

  type[BOUNDA_FACTOR_PARABOLIC_X] = DOUBLE_PRECISION;
  data_length[BOUNDA_FACTOR_PARABOLIC_X] = DATA_ITEM_SIZE;
  fixed_length[BOUNDA_FACTOR_PARABOLIC_X] = 0;
  data_class[BOUNDA_FACTOR_PARABOLIC_X] = BOUNDA;

  type[BOUNDA_FOUND] = INTEGER;
  data_length[BOUNDA_FOUND] = 1;
  data_class[BOUNDA_FOUND] = BOUNDA;

  type[BOUNDA_GEOMETRY_METHOD] = INTEGER;
  data_length[BOUNDA_GEOMETRY_METHOD] = 1;
  data_class[BOUNDA_GEOMETRY_METHOD] = BOUNDA;

  type[BOUNDA_DOF] = INTEGER;
  data_length[BOUNDA_DOF] = MBOUNDA;
  fixed_length[BOUNDA_DOF] = 0;
  data_class[BOUNDA_DOF] = BOUNDA;

  type[BOUNDA_DOF_CYLINDRICAL] = DOUBLE_PRECISION;
  data_length[BOUNDA_DOF_CYLINDRICAL] = 6;
  data_class[BOUNDA_DOF_CYLINDRICAL] = BOUNDA;
  data_required[BOUNDA_DOF_CYLINDRICAL] = BOUNDA_DOF;

  type[BOUNDA_DOF_RADIAL] = DOUBLE_PRECISION;
  data_length[BOUNDA_DOF_RADIAL] = 3;
  data_class[BOUNDA_DOF_RADIAL] = BOUNDA;
  data_required[BOUNDA_DOF_RADIAL] = BOUNDA_DOF;

  type[BOUNDA_SINE] = DOUBLE_PRECISION;
  data_length[BOUNDA_SINE] = DATA_ITEM_SIZE;
  fixed_length[BOUNDA_SINE] = 0;
  data_class[BOUNDA_SINE] = BOUNDA;

  type[BOUNDA_CONSTANT] = INTEGER;
  data_length[BOUNDA_CONSTANT] = 1;
  data_class[BOUNDA_CONSTANT] = BOUNDA;
  data_required[BOUNDA_CONSTANT] = BOUNDA_UNKNOWN;

  type[BOUNDA_NORMAL] = DOUBLE_PRECISION;
  data_length[BOUNDA_NORMAL] = 3;
  data_class[BOUNDA_NORMAL] = BOUNDA;
  data_required[BOUNDA_NORMAL] = BOUNDA_UNKNOWN;

  type[BOUNDA_TIME] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME] = DATA_ITEM_SIZE;
  fixed_length[BOUNDA_TIME] = 0;
  // C129: tables of any length (Professional earthquake examples: 2500
  // accelerations; the Professional 02-08-2026 runs 100000 values)
  variable_length[BOUNDA_TIME] = 1;
    // INTPNT-H-LENGTH: npoint x nnol values per element (729 for a hex27)
  variable_length[ELEMENT_INTPNT_H] = 1;
  data_class[BOUNDA_TIME] = BOUNDA;

  type[BOUNDA_TIME_FILE] = INTEGER;
  data_length[BOUNDA_TIME_FILE] = 1;
  data_class[BOUNDA_TIME_FILE] = BOUNDA;

  type[BOUNDA_TIME_INCREMENT] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_INCREMENT] = 1;
  data_class[BOUNDA_TIME_INCREMENT] = BOUNDA;
  data_required[BOUNDA_TIME_INCREMENT] = BOUNDA_TIME;

  type[BOUNDA_TIME_OFFSET] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_OFFSET] = 1;
  data_class[BOUNDA_TIME_OFFSET] = BOUNDA;
  data_required[BOUNDA_TIME_OFFSET] = BOUNDA_TIME;

  type[BOUNDA_TIME_FACTOR] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_FACTOR] = 1;
  data_class[BOUNDA_TIME_FACTOR] = BOUNDA;
  data_required[BOUNDA_TIME_FACTOR] = BOUNDA_TIME;

  type[BOUNDA_TIME_ON_OFF] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_ON_OFF] = 2;
  data_class[BOUNDA_TIME_ON_OFF] = BOUNDA;
  data_required[BOUNDA_TIME_ON_OFF] = BOUNDA_TIME;

  type[BOUNDA_TIME_UNTIL_FORCE] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNTIL_FORCE] = 2;
  data_class[BOUNDA_TIME_UNTIL_FORCE] = BOUNDA;
  data_required[BOUNDA_TIME_UNTIL_FORCE] = BOUNDA_TIME;

  // manual Professional 6.40: bounda_time_until_data index
  // data_item_name data_item_index data_item_number. Monitor the data
  // item; when it falls from start (6.41) the load of the bounda_time
  // record with the same index is reduced, reaching 0 when the monitor
  // reaches wanted. The reduction factor is quadratic:
  // ((monitor/first - wanted)/(start - wanted))^2, clamped [0,1],
  // where first is the initial value of the monitor (verified against
  // the Professional binary 25-10-2023: until1.dat E=1 and E=2 runs).

  type[BOUNDA_TIME_UNTIL_DATA] = INTEGER;
  data_length[BOUNDA_TIME_UNTIL_DATA] = 3;
  fixed_length[BOUNDA_TIME_UNTIL_DATA] = 1;
  data_class[BOUNDA_TIME_UNTIL_DATA] = BOUNDA;
  data_required[BOUNDA_TIME_UNTIL_DATA] = BOUNDA_TIME;

  type[BOUNDA_TIME_UNTIL_VALUE_MINIMUM] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNTIL_VALUE_MINIMUM] = 2;
  fixed_length[BOUNDA_TIME_UNTIL_VALUE_MINIMUM] = 1;
  data_class[BOUNDA_TIME_UNTIL_VALUE_MINIMUM] = BOUNDA;
  data_required[BOUNDA_TIME_UNTIL_VALUE_MINIMUM] = BOUNDA_TIME_UNTIL_DATA;

  // records written to the .dbs database (same output semantics as the
  // Professional): bounda_time_until_first = initial monitor value,
  // bounda_time_until_used = reduction factor applied in the step.

  type[BOUNDA_TIME_UNTIL_FIRST] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNTIL_FIRST] = 1;
  data_class[BOUNDA_TIME_UNTIL_FIRST] = BOUNDA;

  type[BOUNDA_TIME_UNTIL_USED] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNTIL_USED] = 1;
  data_class[BOUNDA_TIME_UNTIL_USED] = BOUNDA;

  // manual Professional 6.41 variant used by the 02-08-2026 corpus
  // (validation_14_mesh): bounda_time_until_value index min max start.
  // Registered as a known keyword so the parser accepts it; the
  // consumption semantics could not be verified (the 25-10-2023 binary
  // rejects the record) and is documented as PENDING.

  type[BOUNDA_TIME_UNTIL_VALUE] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNTIL_VALUE] = 3;
  fixed_length[BOUNDA_TIME_UNTIL_VALUE] = 1;
  data_class[BOUNDA_TIME_UNTIL_VALUE] = BOUNDA;
  data_required[BOUNDA_TIME_UNTIL_VALUE] = BOUNDA_TIME_UNTIL_DATA;

  type[BOUNDA_TIME_UNITS] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_UNITS] = 2;
  data_class[BOUNDA_TIME_UNITS] = BOUNDA;
  data_required[BOUNDA_TIME_UNITS] = BOUNDA_TIME;

  type[BOUNDA_TIME_USER] = INTEGER;
  data_length[BOUNDA_TIME_USER] = 1;
  data_class[BOUNDA_TIME_USER] = BOUNDA;

  // bounda_time_smc/_offset/_units (manual Professional 6.42/6.43/6.44):
  // base excitation read from the SMC (Strong Motion CD) file
  // <index>.smc; the reader is bounda_time_smc_read() in bounda.cc.

  type[BOUNDA_TIME_SMC] = INTEGER;
  data_length[BOUNDA_TIME_SMC] = 1;
  data_class[BOUNDA_TIME_SMC] = BOUNDA;

  type[BOUNDA_TIME_SMC_OFFSET] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_SMC_OFFSET] = 1;
  data_class[BOUNDA_TIME_SMC_OFFSET] = BOUNDA;

  type[BOUNDA_TIME_SMC_UNITS] = DOUBLE_PRECISION;
  data_length[BOUNDA_TIME_SMC_UNITS] = 2;
  data_class[BOUNDA_TIME_SMC_UNITS] = BOUNDA;

  // bounda_baseline_correction time_start time_end (manual Professional
  // 6.19): a parabola in tau = (t-time_start)/(time_end-time_start) is
  // added to every prescribed acceleration of a bounda_time table in
  // [time_start,time_end]; its coefficients minimize the sum of the
  // squared velocities of the time steps (bounda.cc).

  type[BOUNDA_BASELINE_CORRECTION] = DOUBLE_PRECISION;
  data_length[BOUNDA_BASELINE_CORRECTION] = 2;
  no_index[BOUNDA_BASELINE_CORRECTION] = 1;

  // bounda_baseline_correction_parameters index c0 c1 c2 (manual 6.20):
  // written by the fit for the bounda index; when given in the input the
  // fit is skipped and these values are used.

  type[BOUNDA_BASELINE_CORRECTION_PARAMETERS] = DOUBLE_PRECISION;
  data_length[BOUNDA_BASELINE_CORRECTION_PARAMETERS] = 3;
  data_class[BOUNDA_BASELINE_CORRECTION_PARAMETERS] = BOUNDA;

  type[BOUNDA_WATER] = INTEGER;
  data_length[BOUNDA_WATER] = 1;
  data_class[BOUNDA_WATER] = BOUNDA;
  data_required[BOUNDA_WATER] = BOUNDA_UNKNOWN;

  type[BOUNDA_UNKNOWN] = INTEGER;
  data_length[BOUNDA_UNKNOWN] = MBOUNDA;
  fixed_length[BOUNDA_UNKNOWN] = 0;
  data_class[BOUNDA_UNKNOWN] = BOUNDA;

  type[CHANGE_DATAITEM] = INTEGER;
  data_length[CHANGE_DATAITEM] = 4;
  // change_dataitem with several number positions (excavate1 of the
  // corpus, manual Professional 6.47: "Notice that you can change
  // multiple numbers at once"): the record is
  //   change_dataitem index data_item_name data_item_index
  //     number_0 number_1 ... -use/-add
  // (excavate1 changes the two y levels 5 and 7 of a 4-point
  // groundflow_phreatic_level at once). The fixed 4-slot layout
  // (name, index, one number, operat) rejected the extra numbers with
  // "I do not know : -use" once the record overflowed. The record
  // becomes variable length like change_dataitem_time: the last stored
  // value is the operat, the values in the middle are the number
  // positions; data.cc applies the time-table value to each of them.
  data_length[CHANGE_DATAITEM] = DATA_ITEM_SIZE;
  fixed_length[CHANGE_DATAITEM] = 0;

  type[CHANGE_DATAITEM_GEOMETRY] = INTEGER;
  data_length[CHANGE_DATAITEM_GEOMETRY] = 2;
  data_required[CHANGE_DATAITEM_GEOMETRY] = CHANGE_DATAITEM;

  type[CHANGE_DATAITEM_TIME] = DOUBLE_PRECISION;
  data_length[CHANGE_DATAITEM_TIME] = DATA_ITEM_SIZE;
  fixed_length[CHANGE_DATAITEM_TIME] = 0;
  data_required[CHANGE_DATAITEM_TIME] = CHANGE_DATAITEM;

  type[CHANGE_DATAITEM_TIME_DISCRETE] = INTEGER;
  data_length[CHANGE_DATAITEM_TIME_DISCRETE] = 1;
  data_required[CHANGE_DATAITEM_TIME_DISCRETE] = CHANGE_DATAITEM;

  type[CHANGE_DATAITEM_TIME_METHOD] = INTEGER;
  data_length[CHANGE_DATAITEM_TIME_METHOD] = 1;
  data_required[CHANGE_DATAITEM_TIME_METHOD] = CHANGE_DATAITEM;

  type[CHANGE_DATAITEM_TIME_USER] = INTEGER;
  data_length[CHANGE_DATAITEM_TIME_USER] = 1;

  type[CHANGE_GEOMETRY] = INTEGER;
  data_length[CHANGE_GEOMETRY] = 3;

  type[CHANGE_GEOMETRY_TIME_USER] = INTEGER;
  data_length[CHANGE_GEOMETRY_TIME_USER] = 1;

  type[CHECK_COMBINATION] = INTEGER;
  data_length[CHECK_COMBINATION] = 1;
  no_index[CHECK_COMBINATION] = 1;
  data_class[CHECK_COMBINATION] = CHECK_COMBINATION;

  type[CHECK_DATA] = INTEGER;
  data_length[CHECK_DATA] = 1;
  no_index[CHECK_DATA] = 1;

  type[CONTROL_CHECK_DATA] = INTEGER;
  data_length[CONTROL_CHECK_DATA] = 1;
  data_class[CONTROL_CHECK_DATA] = CONTROL;

  type[CHECK_ELEMENT_NODE] = INTEGER;
  data_length[CHECK_ELEMENT_NODE] = 1;
  no_index[CHECK_ELEMENT_NODE] = 1;

  type[CHECK_ELEMENT_SHAPE] = DOUBLE_PRECISION;
  data_length[CHECK_ELEMENT_SHAPE] = 1;
  no_index[CHECK_ELEMENT_SHAPE] = 1;

  type[CHECK_ERROR] = INTEGER;
  data_length[CHECK_ERROR] = 1;
  no_index[CHECK_ERROR] = 1;

  type[CHECK_MEMORY] = INTEGER;
  data_length[CHECK_MEMORY] = 1;
  no_index[CHECK_MEMORY] = 1;

  type[CHECK_MEMORY_USAGE] = INTEGER;
  data_length[CHECK_MEMORY_USAGE] = 1;
  no_index[CHECK_MEMORY_USAGE] = 1;

  type[CHECK_MEMORY_USAGE_RESULT] = DOUBLE_PRECISION;
  data_length[CHECK_MEMORY_USAGE_RESULT] = 1;
  no_index[CHECK_MEMORY_USAGE_RESULT] = 1;

  type[CHECK_NAN] = INTEGER;
  data_length[CHECK_NAN] = 1;
  no_index[CHECK_NAN] = 1;

  type[CHECK_SOLVER] = DOUBLE_PRECISION;
  data_length[CHECK_SOLVER] = 1;
  no_index[CHECK_SOLVER] = 1;

  type[CHECK_TARGET] = INTEGER;
  data_length[CHECK_TARGET] = 1;
  no_index[CHECK_TARGET] = 1;

  type[CHECK_WARNING] = INTEGER;
  data_length[CHECK_WARNING] = 1;
  no_index[CHECK_WARNING] = 1;

  type[CHECK_USED] = INTEGER;
  data_length[CHECK_USED] = 1;
  no_index[CHECK_USED] = 1;

  type[CONDIF_CONVECTION] = DOUBLE_PRECISION;
  data_length[CONDIF_CONVECTION] = 2;
  data_class[CONDIF_CONVECTION] = CONDIF;

  type[CONDIF_CONVECTION_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL] = 2;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL] = CONDIF;

  type[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_EDGE_NORMAL_NODE] = INTEGER;
  data_length[CONDIF_CONVECTION_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_EDGE_NORMAL_NODE] = 0;
  data_class[CONDIF_CONVECTION_EDGE_NORMAL_NODE] = CONDIF;
  data_required[CONDIF_CONVECTION_EDGE_NORMAL_NODE] = CONDIF_CONVECTION_EDGE_NORMAL;

  type[CONDIF_CONVECTION_GEOMETRY] = INTEGER;
  data_length[CONDIF_CONVECTION_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_CONVECTION_GEOMETRY] = 0;
  data_class[CONDIF_CONVECTION_GEOMETRY] = CONDIF;
  data_required[CONDIF_CONVECTION_GEOMETRY] = CONDIF_CONVECTION;

  type[CONDIF_RADIATION] = DOUBLE_PRECISION;
  data_length[CONDIF_RADIATION] = 2;
  data_class[CONDIF_RADIATION] = CONDIF;

  type[CONDIF_RADIATION_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[CONDIF_RADIATION_EDGE_NORMAL] = 2;
  data_class[CONDIF_RADIATION_EDGE_NORMAL] = CONDIF;

  type[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_EDGE_NORMAL_NODE] = INTEGER;
  data_length[CONDIF_RADIATION_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_EDGE_NORMAL_NODE] = 0;
  data_class[CONDIF_RADIATION_EDGE_NORMAL_NODE] = CONDIF;
  data_required[CONDIF_RADIATION_EDGE_NORMAL_NODE] = CONDIF_RADIATION_EDGE_NORMAL;

  type[CONDIF_RADIATION_GEOMETRY] = INTEGER;
  data_length[CONDIF_RADIATION_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_RADIATION_GEOMETRY] = 0;
  data_class[CONDIF_RADIATION_GEOMETRY] = CONDIF;
  data_required[CONDIF_RADIATION_GEOMETRY] = CONDIF_RADIATION;

  type[CONDIF_HEAT_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_EDGE_NORMAL] = 1;
  data_class[CONDIF_HEAT_EDGE_NORMAL] = CONDIF;

  type[CONDIF_HEAT_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_ELEMENT] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_ELEMENT] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_FACTOR] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_EDGE_NORMAL_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_FACTOR] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_FACTOR] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_FACTOR] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_GEOMETRY] = 2;
  data_class[CONDIF_HEAT_EDGE_NORMAL_GEOMETRY] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_GEOMETRY] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_NODE] = INTEGER;
  data_length[CONDIF_HEAT_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_NODE] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_NODE] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_NODE] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_SINE] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_EDGE_NORMAL_SINE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_SINE] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_SINE] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_SINE] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_EDGE_NORMAL_TIME] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_EDGE_NORMAL_TIME] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_EDGE_NORMAL_TIME] = 0;
  data_class[CONDIF_HEAT_EDGE_NORMAL_TIME] = CONDIF;
  data_required[CONDIF_HEAT_EDGE_NORMAL_TIME] = CONDIF_HEAT_EDGE_NORMAL;

  type[CONDIF_HEAT_VOLUME] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_VOLUME] = 1;
  data_class[CONDIF_HEAT_VOLUME] = CONDIF;

  type[CONDIF_HEAT_VOLUME_ELEMENT] = INTEGER;
  data_length[CONDIF_HEAT_VOLUME_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_ELEMENT] = 0;
  data_class[CONDIF_HEAT_VOLUME_ELEMENT] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_ELEMENT] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_ELEMENT_GROUP] = INTEGER;
  data_length[CONDIF_HEAT_VOLUME_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_ELEMENT_GROUP] = 0;
  data_class[CONDIF_HEAT_VOLUME_ELEMENT_GROUP] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_ELEMENT_GROUP] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_FACTOR] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_VOLUME_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_FACTOR] = 0;
  data_class[CONDIF_HEAT_VOLUME_FACTOR] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_FACTOR] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_GEOMETRY] = INTEGER;
  data_length[CONDIF_HEAT_VOLUME_GEOMETRY] = 2;
  data_class[CONDIF_HEAT_VOLUME_GEOMETRY] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_GEOMETRY] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_SINE] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_VOLUME_SINE] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_SINE] = 0;
  data_class[CONDIF_HEAT_VOLUME_SINE] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_SINE] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_TIME] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_VOLUME_TIME] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_TIME] = 0;
  data_class[CONDIF_HEAT_VOLUME_TIME] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_TIME] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_USER] = INTEGER;
  data_length[CONDIF_HEAT_VOLUME_USER] = 1;
  data_class[CONDIF_HEAT_VOLUME_USER] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_USER] = CONDIF_HEAT_VOLUME;

  type[CONDIF_HEAT_VOLUME_USER_PARAMETERS] = DOUBLE_PRECISION;
  data_length[CONDIF_HEAT_VOLUME_USER_PARAMETERS] = DATA_ITEM_SIZE;
  fixed_length[CONDIF_HEAT_VOLUME_USER_PARAMETERS] = 0;
  data_class[CONDIF_HEAT_VOLUME_USER_PARAMETERS] = CONDIF;
  data_required[CONDIF_HEAT_VOLUME_USER_PARAMETERS] = CONDIF_HEAT_VOLUME;

  type[CONTACT_APPLY] = INTEGER;
  data_length[CONTACT_APPLY] = 1;
  no_index[CONTACT_APPLY] = 1;
  data_class[CONTACT_APPLY] = CONTACT;

  type[CONTACT_FRICTION] = DOUBLE_PRECISION;
  data_length[CONTACT_FRICTION] = 1;
  no_index[CONTACT_FRICTION] = 1;
  data_class[CONTACT_FRICTION] = CONTACT;

  type[CONTACT_GEOMETRY] = INTEGER;
  data_length[CONTACT_GEOMETRY] = 2;
  data_class[CONTACT_GEOMETRY] = CONTACT;

  type[CONTACT_GEOMETRY_SWITCH] = INTEGER;
  data_length[CONTACT_GEOMETRY_SWITCH] = 1;
  data_class[CONTACT_GEOMETRY_SWITCH] = CONTACT;
  data_required[CONTACT_GEOMETRY_SWITCH] = CONTACT_GEOMETRY;

  type[CONTACT_HEATGENERATION] = DOUBLE_PRECISION;
  data_length[CONTACT_HEATGENERATION] = 1;
  no_index[CONTACT_HEATGENERATION] = 1;
  data_class[CONTACT_HEATGENERATION] = CONTACT;

  type[CONTACT_HEAT_GENERATION] = DOUBLE_PRECISION;
  data_length[CONTACT_HEAT_GENERATION] = 1;
  no_index[CONTACT_HEAT_GENERATION] = 1;
  data_class[CONTACT_HEAT_GENERATION] = CONTACT;

  type[CONTACT_PENALTY_PRESSURE] = DOUBLE_PRECISION;
  data_length[CONTACT_PENALTY_PRESSURE] = 1;
  no_index[CONTACT_PENALTY_PRESSURE] = 1;
  data_class[CONTACT_PENALTY_PRESSURE] = CONTACT;

  type[CONTACT_PENALTY_TEMPERATURE] = DOUBLE_PRECISION;
  data_length[CONTACT_PENALTY_TEMPERATURE] = 1;
  no_index[CONTACT_PENALTY_TEMPERATURE] = 1;
  data_class[CONTACT_PENALTY_TEMPERATURE] = CONTACT;

  type[CONTACT_PENALTY_VELOCITY] = DOUBLE_PRECISION;
  data_length[CONTACT_PENALTY_VELOCITY] = 1;
  no_index[CONTACT_PENALTY_VELOCITY] = 1;
  data_class[CONTACT_PENALTY_VELOCITY] = CONTACT;

  type[CONTACT_PLASTI_FRICTION] = DOUBLE_PRECISION;
  data_length[CONTACT_PLASTI_FRICTION] = 2;
  no_index[CONTACT_PLASTI_FRICTION] = 1;
  data_class[CONTACT_PLASTI_FRICTION] = CONTACT;

  type[CONTACT_RELAXATION] = DOUBLE_PRECISION;
  data_length[CONTACT_RELAXATION] = 1;
  no_index[CONTACT_RELAXATION] = 1;
  data_class[CONTACT_RELAXATION] = CONTACT;

  type[CONTACT_STICK] = INTEGER;
  data_length[CONTACT_STICK] = 1;
  no_index[CONTACT_STICK] = 1;
  data_class[CONTACT_STICK] = CONTACT;

  type[CONTACT_TARGET_ELEMENT_GROUP] = INTEGER;
  data_length[CONTACT_TARGET_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTACT_TARGET_ELEMENT_GROUP] = 0;
  no_index[CONTACT_TARGET_ELEMENT_GROUP] = 1;
  data_class[CONTACT_TARGET_ELEMENT_GROUP] = CONTACT;

  type[CONTACT_TARGET_GEOMETRY] = INTEGER;
  data_length[CONTACT_TARGET_GEOMETRY] = 2;
  data_class[CONTACT_TARGET_GEOMETRY] = CONTACT;

  type[CONTACT_TARGET_GEOMETRY_SWITCH] = INTEGER;
  data_length[CONTACT_TARGET_GEOMETRY_SWITCH] = 1;
  data_class[CONTACT_TARGET_GEOMETRY_SWITCH] = CONTACT;
  data_required[CONTACT_TARGET_GEOMETRY_SWITCH] = CONTACT_TARGET_GEOMETRY;

  type[CONTROL_CHANGE_DATAITEM_APPLY] = INTEGER;
  data_length[CONTROL_CHANGE_DATAITEM_APPLY] = 1;
  data_class[CONTROL_CHANGE_DATAITEM_APPLY] = CONTROL;

  type[CONTROL_BOUNDA_RELAX] = INTEGER;
  data_length[CONTROL_BOUNDA_RELAX] = 1;
  data_class[CONTROL_BOUNDA_RELAX] = CONTROL;

  type[CONTROL_BOUNDA_RELAX_GEOMETRY] = INTEGER;
  data_length[CONTROL_BOUNDA_RELAX_GEOMETRY] = 2;
  data_class[CONTROL_BOUNDA_RELAX_GEOMETRY] = CONTROL;
  data_required[CONTROL_BOUNDA_RELAX_GEOMETRY] = CONTROL_BOUNDA_RELAX;

  // SMALL-FAMILY BATCH (2026-09-05): see the enum comment block.
  // post_calcul operator -k0 (manual Professional 6.901: ratio of the
  // average horizontal stress over the vertical stress) and its output
  // item name -k0_sig (post_calcul_label of the .dbs). Pure name
  // entries (INTEGER, resolved by the input reader like -force).

  type[K0] = INTEGER;
  data_length[K0] = 1;

  type[K0_SIG] = INTEGER;
  data_length[K0_SIG] = 1;

  // element_dof_initial (manual Professional 6.422): the dofs the
  // element assumes it had in the past when it comes the first time to
  // live; consumed by the inertia terms of the transient integration
  // (general.cc). Per element index, one value per element dof.

  type[ELEMENT_DOF_INITIAL] = DOUBLE_PRECISION;
  data_length[ELEMENT_DOF_INITIAL] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_DOF_INITIAL] = 0;
  data_class[ELEMENT_DOF_INITIAL] = ELEMENT;

  // element_dof_initial_specific_number / _value (manual Professional
  // 6.423 / 6.424): initial past value of ONE dof (the number is a dof
  // label, e.g. -temp) as the linear field value_0 + grad . x, evaluated
  // at the element nodes (Professional 02-08-2026 probes, F5 T2 V6).
  // value_0 alone is a constant field; otherwise all ndim gradients.
  // Same birth-step semantics as element_dof_initial, which wins when
  // both are given (Professional).

  type[ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER] = INTEGER;
  data_length[ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER] = 1;
  fixed_length[ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER] = 1;
  data_class[ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER] = ELEMENT;

  type[ELEMENT_DOF_INITIAL_SPECIFIC_VALUE] = DOUBLE_PRECISION;
  data_length[ELEMENT_DOF_INITIAL_SPECIFIC_VALUE] = 1+MDIM;
  fixed_length[ELEMENT_DOF_INITIAL_SPECIFIC_VALUE] = 0;
  data_class[ELEMENT_DOF_INITIAL_SPECIFIC_VALUE] = ELEMENT;

  // internal marker: set at the element's birth step so the initial
  // field is only used once (versioned like the element state records).

  type[ELEMENT_DOF_INITIAL_APPLIED] = INTEGER;
  data_length[ELEMENT_DOF_INITIAL_APPLIED] = 1;
  fixed_length[ELEMENT_DOF_INITIAL_APPLIED] = 1;
  version_all[ELEMENT_DOF_INITIAL_APPLIED] = 1;
  external[ELEMENT_DOF_INITIAL_APPLIED] = 0;
  data_class[ELEMENT_DOF_INITIAL_APPLIED] = ELEMENT;

  // post_apply (manual Professional 6.900): global switch of the post
  // processing commands (post_* records evaluated per step). Default
  // -yes; only the post_node_rhside_ratio is exempt. Consumed in
  // step_close (top.cc) with control_post_apply (6.259), which overrules
  // it for its index; control_post_element_force (6.260) gates only
  // post_element_force; control_post (6.258) is accepted (the GNU, as the
  // Professional 02-08-2026, evaluates the post records in every
  // step_close, also of a control index without timesteps).

  type[POST_APPLY] = INTEGER;
  data_length[POST_APPLY] = 1;
  no_index[POST_APPLY] = 1;

  type[CONTROL_POST] = INTEGER;
  data_length[CONTROL_POST] = 1;
  data_class[CONTROL_POST] = CONTROL;

  type[CONTROL_POST_APPLY] = INTEGER;
  data_length[CONTROL_POST_APPLY] = 1;
  data_class[CONTROL_POST_APPLY] = CONTROL;

  type[CONTROL_POST_ELEMENT_FORCE] = INTEGER;
  data_length[CONTROL_POST_ELEMENT_FORCE] = 1;
  data_class[CONTROL_POST_ELEMENT_FORCE] = CONTROL;

  // print_database_calculation (6.972) / print_gid_calculation: global
  // switches of the final .dbs/.flavia output at the end of the run.
  // Consumed in exit_tn (miscel.cc): -no skips the final database/gid
  // dump (large1 uses it to keep the huge 3D run lean).

  type[PRINT_DATABASE_CALCULATION] = INTEGER;
  data_length[PRINT_DATABASE_CALCULATION] = 1;
  no_index[PRINT_DATABASE_CALCULATION] = 1;

  type[PRINT_GID_CALCULATION] = INTEGER;
  data_length[PRINT_GID_CALCULATION] = 1;
  no_index[PRINT_GID_CALCULATION] = 1;

  // global GiD output defaults (manual Professional 6.982-6.989): the
  // defaults of the control_print_gid_* records of the same meaning, which
  // overrule them for their own index (print_option, miscel.cc).
  // print_gid_define has no effect in the GNU (no geometry names in the
  // GiD files); print_gid_smooth_n has no index (manual erratum, L9).

  for ( long int iprint=PRINT_GID_COORD; iprint<=PRINT_GID_SPRING2;
        iprint++ ) {
    type[iprint] = INTEGER;
    data_length[iprint] = 1;
    no_index[iprint] = 1;
  }
  data_length[PRINT_GID_SMOOTH_DOF] = DATA_ITEM_SIZE;
  fixed_length[PRINT_GID_SMOOTH_DOF] = 0;

  // F5 W2 V2: global print records (manual Professional 6.979, 6.980,
  // 6.991-6.993, 6.998-6.1002). print_*_calculation: end-of-run output
  // (exit_tn, miscel.cc); the others are the defaults of the
  // control_print_* records of the same name, which overrule them for
  // their own index (print_option, miscel.cc).

  for ( long int iprint=PRINT_GMSH_CALCULATION; iprint<=PRINT_FRD_PREPOMAX;
        iprint++ ) {
    type[iprint] = INTEGER;
    data_length[iprint] = 1;
    no_index[iprint] = 1;
  }

  // print_group_data (manual Professional 6.990): plot group_* data
  // items in the GiD output for isoparametric elements (and fill the
  // element_print_group_data records). Registered parse-only in this
  // batch (the GiD group-data writing is pending; distri3 only lists
  // the young modulus distribution without a target on it).

  type[PRINT_GROUP_DATA] = INTEGER;
  // list of group record names (manual Professional 6.991; F5 T2 V4:
  // was length 1, so only one name was read)
  data_length[PRINT_GROUP_DATA] = DATA_ITEM_SIZE;
  fixed_length[PRINT_GROUP_DATA] = 0;
  no_index[PRINT_GROUP_DATA] = 1;

  // geometry_node_type (manual Professional 6.540) / geometry_
  // projection_type (6.543): per-geometry records (same index as the
  // geometry entity) overriding the coordinates used to check nodes on
  // the geometry (-node / -node_start_refined / -plus_displacement,
  // default -node_start_refined) and the projection semantics
  // (-project_inside / -project_exact, default -project_exact).
  // Consumed in geometry() (geometry.cc).

  type[GEOMETRY_NODE_TYPE] = INTEGER;
  data_length[GEOMETRY_NODE_TYPE] = 1;
  fixed_length[GEOMETRY_NODE_TYPE] = 1;
  data_class[GEOMETRY_NODE_TYPE] = GEOMETRY;

  type[GEOMETRY_PROJECTION_TYPE] = INTEGER;
  data_length[GEOMETRY_PROJECTION_TYPE] = 1;
  fixed_length[GEOMETRY_PROJECTION_TYPE] = 1;
  data_class[GEOMETRY_PROJECTION_TYPE] = GEOMETRY;

  // -project_inside keyword value (6.543): everything inside the
  // geometry is used (the "filled" semantics of the delete/cut family)

  type[PROJECT_INSIDE] = INTEGER;
  data_length[PROJECT_INSIDE] = 1;

  // -project_exact keyword value (6.173 / 6.543, the documented default)

  type[PROJECT_EXACT] = INTEGER;
  data_length[PROJECT_EXACT] = 1;

  // print_node_geometry_present (6.995) + _node_type (6.996): switch on
  // the filling of the per-node node_geometry_present record (6.886:
  // the list of geometries in which each node is present) and the
  // default node_type of that check. Filled in step_start (top.cc).

  type[PRINT_NODE_GEOMETRY_PRESENT] = INTEGER;
  data_length[PRINT_NODE_GEOMETRY_PRESENT] = 1;
  no_index[PRINT_NODE_GEOMETRY_PRESENT] = 1;

  type[PRINT_NODE_GEOMETRY_PRESENT_NODE_TYPE] = INTEGER;
  data_length[PRINT_NODE_GEOMETRY_PRESENT_NODE_TYPE] = 1;
  no_index[PRINT_NODE_GEOMETRY_PRESENT_NODE_TYPE] = 1;

  // node_geometry_present (6.886): per node index, the list of
  // geometries in which the node is present, stored as pairs
  // (geometry name value, geometry index). Fill on/off with
  // print_node_geometry_present.

  type[NODE_GEOMETRY_PRESENT] = INTEGER;
  data_length[NODE_GEOMETRY_PRESENT] = DATA_ITEM_SIZE;
  fixed_length[NODE_GEOMETRY_PRESENT] = 0;
  version_all[NODE_GEOMETRY_PRESENT] = 1;
  data_class[NODE_GEOMETRY_PRESENT] = NODE;

  // print_element_geometry_present (6.975) + _node_type (6.976) and the
  // per-element print record element_geometry_present (6.427): the
  // geometries in which ALL nodes of the element are present (measured
  // on the Professional 02-08-2026). Filled in step_start (top.cc).

  type[PRINT_ELEMENT_GEOMETRY_PRESENT] = INTEGER;
  data_length[PRINT_ELEMENT_GEOMETRY_PRESENT] = 1;
  no_index[PRINT_ELEMENT_GEOMETRY_PRESENT] = 1;

  type[PRINT_ELEMENT_GEOMETRY_PRESENT_NODE_TYPE] = INTEGER;
  data_length[PRINT_ELEMENT_GEOMETRY_PRESENT_NODE_TYPE] = 1;
  no_index[PRINT_ELEMENT_GEOMETRY_PRESENT_NODE_TYPE] = 1;

  type[ELEMENT_GEOMETRY_PRESENT] = INTEGER;
  data_length[ELEMENT_GEOMETRY_PRESENT] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_GEOMETRY_PRESENT] = 0;
  data_class[ELEMENT_GEOMETRY_PRESENT] = ELEMENT;

  // mesh_boundary (6.816, default -no): fill node_boundary (6.877) and
  // element_boundary (6.417) for the boundary of the mesh
  // (mesh_boundary_set, area.cc).

  type[MESH_BOUNDARY] = INTEGER;
  data_length[MESH_BOUNDARY] = 1;
  no_index[MESH_BOUNDARY] = 1;

  type[MESH_CORRECT] = INTEGER;
  data_length[MESH_CORRECT] = 1;
  no_index[MESH_CORRECT] = 1;

  type[ELEMENT_BOUNDARY] = INTEGER;
  data_length[ELEMENT_BOUNDARY] = 1;
  data_class[ELEMENT_BOUNDARY] = ELEMENT;
  data_required[ELEMENT_BOUNDARY] = ELEMENT;

  type[CONTROL_CONTACT_APPLY] = INTEGER;
  data_length[CONTROL_CONTACT_APPLY] = 1;
  data_class[CONTROL_CONTACT_APPLY] = CONTACT;

  type[CONTROL_CRACK] = INTEGER;
  data_length[CONTROL_CRACK] = 1;
  data_class[CONTROL_CRACK] = CONTROL;

  type[CONTROL_DATA_ACTIVATE] = INTEGER;
  data_length[CONTROL_DATA_ACTIVATE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_ACTIVATE] = 0;
  data_class[CONTROL_DATA_ACTIVATE] = CONTROL;

  type[CONTROL_DATA_ARITHMETIC] = INTEGER;
  data_length[CONTROL_DATA_ARITHMETIC] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_ARITHMETIC] = 0;
  data_class[CONTROL_DATA_ARITHMETIC] = CONTROL;

  type[CONTROL_DATA_ARITHMETIC_DOUBLE] = DOUBLE_PRECISION;
  data_length[CONTROL_DATA_ARITHMETIC_DOUBLE] = 1;
  data_class[CONTROL_DATA_ARITHMETIC_DOUBLE] = CONTROL;
  data_required[CONTROL_DATA_ARITHMETIC_DOUBLE] = CONTROL_DATA_ARITHMETIC;

  type[CONTROL_DATA_COPY] = INTEGER;
  data_length[CONTROL_DATA_COPY] = 2;
  data_class[CONTROL_DATA_COPY] = CONTROL;

  type[CONTROL_DATA_COPY_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_DATA_COPY_FACTOR] = 1;
  data_class[CONTROL_DATA_COPY_FACTOR] = CONTROL;
  data_required[CONTROL_DATA_COPY_FACTOR] = CONTROL_DATA_COPY;

  type[CONTROL_DATA_COPY_INDEX] = INTEGER;
  data_length[CONTROL_DATA_COPY_INDEX] = 4;
  data_class[CONTROL_DATA_COPY_INDEX] = CONTROL;

  type[CONTROL_DATA_COPY_INDEX_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_DATA_COPY_INDEX_FACTOR] = 1;
  data_class[CONTROL_DATA_COPY_INDEX_FACTOR] = CONTROL;
  data_required[CONTROL_DATA_COPY_INDEX_FACTOR] = CONTROL_DATA_COPY_INDEX;

  type[CONTROL_DATA_DELETE] = INTEGER;
  data_length[CONTROL_DATA_DELETE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_DELETE] = 0;
  data_class[CONTROL_DATA_DELETE] = CONTROL;

  type[CONTROL_DATA_INITELDOF_GEOMETRY] = INTEGER;
  data_length[CONTROL_DATA_INITELDOF_GEOMETRY] = 2;
  data_class[CONTROL_DATA_INITELDOF_GEOMETRY] = CONTROL;

  type[CONTROL_DATA_PUT] = INTEGER;
  data_length[CONTROL_DATA_PUT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_PUT] = 0;
  data_class[CONTROL_DATA_PUT] = CONTROL;

  type[CONTROL_DATA_PUT_DOUBLE] = DOUBLE_PRECISION;
  data_length[CONTROL_DATA_PUT_DOUBLE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_PUT_DOUBLE] = 0;
  data_class[CONTROL_DATA_PUT_DOUBLE] = CONTROL;
  data_required[CONTROL_DATA_PUT_DOUBLE] = CONTROL_DATA_PUT;

  type[CONTROL_DATA_PUT_DOUBLE_NODE] = DOUBLE_PRECISION;
  data_length[CONTROL_DATA_PUT_DOUBLE_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_PUT_DOUBLE_NODE] = 0;
  data_class[CONTROL_DATA_PUT_DOUBLE_NODE] = CONTROL;
  data_required[CONTROL_DATA_PUT_DOUBLE_NODE] = CONTROL_DATA_PUT;

  type[CONTROL_DATA_PUT_INTEGER] = INTEGER;
  data_length[CONTROL_DATA_PUT_INTEGER] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_DATA_PUT_INTEGER] = 0;
  data_class[CONTROL_DATA_PUT_INTEGER] = CONTROL;
  data_required[CONTROL_DATA_PUT_INTEGER] = CONTROL_DATA_PUT;

  type[CONTROL_DISTRIBUTE] = INTEGER;
  data_length[CONTROL_DISTRIBUTE] = DATA_ITEM_SIZE;
  data_class[CONTROL_DISTRIBUTE] = CONTROL;
  fixed_length[CONTROL_DISTRIBUTE] = 0;

  type[CONTROL_DISTRIBUTE_CORRELATION_DISTANCE] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_CORRELATION_DISTANCE] = 1;
  data_class[CONTROL_DISTRIBUTE_CORRELATION_DISTANCE] = CONTROL;
  data_required[CONTROL_DISTRIBUTE_CORRELATION_DISTANCE] = CONTROL_DISTRIBUTE;

  type[CONTROL_DISTRIBUTE_CORRELATION_LENGTH] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_CORRELATION_LENGTH] = MDIM;
  fixed_length[CONTROL_DISTRIBUTE_CORRELATION_LENGTH] = 0;
  data_class[CONTROL_DISTRIBUTE_CORRELATION_LENGTH] = CONTROL;
  data_required[CONTROL_DISTRIBUTE_CORRELATION_LENGTH] = CONTROL_DISTRIBUTE;

  type[CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM] = 2;
  data_class[CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM] = CONTROL;
  data_required[CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM] = CONTROL_DISTRIBUTE;

  type[CONTROL_DISTRIBUTE_PARAMETERS] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_PARAMETERS] = 2;
  data_class[CONTROL_DISTRIBUTE_PARAMETERS] = CONTROL;
  data_required[CONTROL_DISTRIBUTE_PARAMETERS] = CONTROL_DISTRIBUTE;

  type[CONTROL_DISTRIBUTE_SEED] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_SEED] = 1;
  data_class[CONTROL_DISTRIBUTE_SEED] = CONTROL;
  data_required[CONTROL_DISTRIBUTE_SEED] = CONTROL_DISTRIBUTE;

  type[CONTROL_DISTRIBUTE_VALUES] = DOUBLE_PRECISION;
  data_length[CONTROL_DISTRIBUTE_VALUES] = DATA_ITEM_SIZE;
  data_class[CONTROL_DISTRIBUTE_VALUES] = CONTROL;
  fixed_length[CONTROL_DISTRIBUTE_VALUES] = 0;
  data_required[CONTROL_DISTRIBUTE_VALUES] = CONTROL_DISTRIBUTE;

  type[CONTROL_GROUNDFLOW_CONSOLIDATION_APPLY] = INTEGER;
  data_length[CONTROL_GROUNDFLOW_CONSOLIDATION_APPLY] = 1;
  data_class[CONTROL_GROUNDFLOW_CONSOLIDATION_APPLY] = CONTROL;

  type[CONTROL_GROUNDFLOW_NONSATURATED_APPLY] = INTEGER;
  data_length[CONTROL_GROUNDFLOW_NONSATURATED_APPLY] = 1;
  data_class[CONTROL_GROUNDFLOW_NONSATURATED_APPLY] = CONTROL;

  // control_groundflow_seepage_apply (manual Professional 6.105): per
  // control step switch of the seepage faces (groundflow_seepage_*).
  // The seepage machinery lives in bounda.cc; the control record gates
  // it per timestep (consumption in bounda.cc seepage branch).

  type[CONTROL_GROUNDFLOW_SEEPAGE_APPLY] = INTEGER;
  data_length[CONTROL_GROUNDFLOW_SEEPAGE_APPLY] = 1;
  data_class[CONTROL_GROUNDFLOW_SEEPAGE_APPLY] = CONTROL;

  type[CONTROL_EIGEN] = INTEGER;
  data_length[CONTROL_EIGEN] = 2;
  data_class[CONTROL_EIGEN] = CONTROL;

  type[CONTROL_EIGEN_SCALE] = DOUBLE_PRECISION;
  data_length[CONTROL_EIGEN_SCALE] = 1;
  data_class[CONTROL_EIGEN_SCALE] = CONTROL;
  data_required[CONTROL_EIGEN_SCALE] = CONTROL_EIGEN;

  type[CONTROL_EIGEN_VALUES] = DOUBLE_PRECISION;
  data_length[CONTROL_EIGEN_VALUES] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_EIGEN_VALUES] = 0;
  data_class[CONTROL_EIGEN_VALUES] = CONTROL;
  no_index[CONTROL_EIGEN_VALUES] = 1;

  type[CONTROL_MATERI_DIFFUSION] = INTEGER;
  data_length[CONTROL_MATERI_DIFFUSION] = 1;
  data_class[CONTROL_MATERI_DIFFUSION] = CONTROL;

  type[CONTROL_MESH_ACTIVATE_GRAVITY_APPLY] = INTEGER;
  data_length[CONTROL_MESH_ACTIVATE_GRAVITY_APPLY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_ACTIVATE_GRAVITY_APPLY] = 0;
  data_class[CONTROL_MESH_ACTIVATE_GRAVITY_APPLY] = CONTROL;

  type[CONTROL_MESH_ADJUST_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_ADJUST_GEOMETRY] = 4;
  data_class[CONTROL_MESH_ADJUST_GEOMETRY] = CONTROL;

  type[CONTROL_MESH_CHANGE_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_CHANGE_ELEMENT_GROUP] = 2;
  data_class[CONTROL_MESH_CHANGE_ELEMENT_GROUP] = CONTROL;

  type[CONTROL_MESH_DELETE_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY] = 2;
  data_class[CONTROL_MESH_DELETE_GEOMETRY] = CONTROL;

  type[CONTROL_MESH_DELETE_GEOMETRY_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_ELEMENT] = DATA_ITEM_SIZE;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_ELEMENT] = CONTROL;
  fixed_length[CONTROL_MESH_DELETE_GEOMETRY_ELEMENT] = 0;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_ELEMENT] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP] = DATA_ITEM_SIZE;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP] = CONTROL;
  fixed_length[CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP] = 0;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_ELEMENTGROUP] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_FACTOR] = 2;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_FACTOR] = CONTROL;
  fixed_length[CONTROL_MESH_DELETE_GEOMETRY_FACTOR] = 0;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_FACTOR] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_MOVENODES] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_MOVENODES] = 1;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_MOVENODES] = CONTROL;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_MOVENODES] = CONTROL_MESH_DELETE_GEOMETRY;

  // control_mesh_delete_geometry_direct / _method / _projection_type
  // (manual Professional 6.167 / 6.171 / 6.173), consumed in delete_geom
  // (delete.cc): -yes deletes at once instead of slowly over the
  // timesteps; -all/-any/-average element membership (default -all);
  // -project_inside/-project_exact geometry test (GNU default
  // -project_inside, see the developer manual page).

  type[CONTROL_MESH_DELETE_GEOMETRY_DIRECT] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_DIRECT] = 1;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_DIRECT] = CONTROL;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_DIRECT] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_METHOD] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_METHOD] = 1;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_METHOD] = CONTROL;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_METHOD] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_PROJECTION_TYPE] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_PROJECTION_TYPE] = 1;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_PROJECTION_TYPE] = CONTROL;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_PROJECTION_TYPE] = CONTROL_MESH_DELETE_GEOMETRY;

  type[CONTROL_MESH_DELETE_GEOMETRY_STOP] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_STOP] = 1;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_STOP] = CONTROL;

  type[CONTROL_MESH_DELETE_GEOMETRY_STOP_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_DELETE_GEOMETRY_STOP_GEOMETRY] = 2;
  data_class[CONTROL_MESH_DELETE_GEOMETRY_STOP_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_DELETE_GEOMETRY_STOP_GEOMETRY] = CONTROL_MESH_DELETE_GEOMETRY_STOP;

  type[CONTROL_MESH_DELETE_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_DELETE_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_DELETE_ELEMENT] = 0;
  data_class[CONTROL_MESH_DELETE_ELEMENT] = CONTROL;

  type[CONTROL_MESH_DELETE_SMALL] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_DELETE_SMALL] = 1;
  data_class[CONTROL_MESH_DELETE_SMALL] = CONTROL;

  type[CONTROL_MESH_COPY] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_COPY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_COPY] = 0;
  data_class[CONTROL_MESH_COPY] = CONTROL;

  type[CONTROL_MESH_CUT_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_CUT_GEOMETRY] = 2;
  data_class[CONTROL_MESH_CUT_GEOMETRY] = CONTROL;

  type[CONTROL_MESH_CUT_NODE_FORCE] = INTEGER;
  data_length[CONTROL_MESH_CUT_NODE_FORCE] = MDIM;
  fixed_length[CONTROL_MESH_CUT_NODE_FORCE] = 0;
  data_class[CONTROL_MESH_CUT_NODE_FORCE] = CONTROL;
  data_required[CONTROL_MESH_CUT_NODE_FORCE] = CONTROL_MESH_CUT_GEOMETRY;

  type[CONTROL_MESH_EXTRUDE] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_EXTRUDE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_EXTRUDE] = 0;
  data_class[CONTROL_MESH_EXTRUDE] = CONTROL;

  type[CONTROL_MESH_EXTRUDE_N] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_N] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_EXTRUDE_N] = 0;
  data_class[CONTROL_MESH_EXTRUDE_N] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_N] = CONTROL_MESH_EXTRUDE;

  type[CONTROL_MESH_EXTRUDE_DIRECTION] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_DIRECTION] = 1;
  data_class[CONTROL_MESH_EXTRUDE_DIRECTION] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_DIRECTION] = CONTROL_MESH_EXTRUDE;

  // control_mesh_extrude_element (manual 6.181, F5 T4 U9b, U9c): the
  // element a -tria6 becomes, -prism18 (default) or -prism12

  type[CONTROL_MESH_EXTRUDE_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_ELEMENT] = 1;
  data_class[CONTROL_MESH_EXTRUDE_ELEMENT] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_ELEMENT] = CONTROL_MESH_EXTRUDE;

  type[CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW] = 0;
  data_class[CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW] = CONTROL_MESH_EXTRUDE;

  type[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP] = 0;
  data_class[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP] = CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW;

  type[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW] = INTEGER;
  data_length[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW] = 0;
  data_class[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW] = CONTROL;
  data_required[CONTROL_MESH_EXTRUDE_CONTACTSPRING_ELEMENT_GROUP_NEW] = CONTROL_MESH_EXTRUDE;

  type[CONTROL_MESH_GENERATE_BEAM] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_BEAM] = 3;
  data_class[CONTROL_MESH_GENERATE_BEAM] = CONTROL;

  type[CONTROL_MESH_GENERATE_CONTACTSPRING] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_CONTACTSPRING] = 3;
  data_class[CONTROL_MESH_GENERATE_CONTACTSPRING] = CONTROL;

  type[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT_GROUP] = 2;
  data_class[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT_GROUP] = CONTROL;
  type[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT] = 2;
  data_class[CONTROL_MESH_GENERATE_CONTACTSPRING_ELEMENT] = CONTROL;

  type[CONTROL_MESH_GENERATE_INTERFACE] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_INTERFACE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_GENERATE_INTERFACE] = 0;
  data_class[CONTROL_MESH_GENERATE_INTERFACE] = CONTROL;

  type[CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY] = 2;
  data_class[CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY] = CONTROL_MESH_GENERATE_INTERFACE;

  type[CONTROL_MESH_GENERATE_INTERFACE_METHOD] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_INTERFACE_METHOD] = 2;
  data_class[CONTROL_MESH_GENERATE_INTERFACE_METHOD] = CONTROL;
  data_required[CONTROL_MESH_GENERATE_INTERFACE_METHOD] = CONTROL_MESH_GENERATE_INTERFACE;

  type[CONTROL_MESH_GENERATE_SPRING1] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_SPRING1] = 3;
  data_class[CONTROL_MESH_GENERATE_SPRING1] = CONTROL;

  type[CONTROL_MESH_GENERATE_SPRING2] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_SPRING2] = 3;
  data_class[CONTROL_MESH_GENERATE_SPRING2] = CONTROL;

  type[CONTROL_MESH_GENERATE_TRUSS] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_TRUSS] = 3;
  data_class[CONTROL_MESH_GENERATE_TRUSS] = CONTROL;

  type[CONTROL_MESH_GENERATE_TRUSSBEAM] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_TRUSSBEAM] = 3;
  data_class[CONTROL_MESH_GENERATE_TRUSSBEAM] = CONTROL;

  type[CONTROL_MESH_GENERATE_TRUSS_BEAM_LOOSE] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_TRUSS_BEAM_LOOSE] = 1;
  data_class[CONTROL_MESH_GENERATE_TRUSS_BEAM_LOOSE] = CONTROL;

  type[CONTROL_MESH_GENERATE_TRUSS_BEAM_SEPARATE] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_TRUSS_BEAM_SEPARATE] = 1;
  data_class[CONTROL_MESH_GENERATE_TRUSS_BEAM_SEPARATE] = CONTROL;

  type[CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO] = INTEGER;
  data_length[CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO] = 0;
  data_class[CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO] = CONTROL;

  type[CONTROL_MESH_CONVERT] = INTEGER;
  data_length[CONTROL_MESH_CONVERT] = 1;
  data_class[CONTROL_MESH_CONVERT] = CONTROL;

  type[CONTROL_MESH_CONVERT_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_CONVERT_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_CONVERT_ELEMENT_GROUP] = 0;
  data_class[CONTROL_MESH_CONVERT_ELEMENT_GROUP] = CONTROL;
  data_required[CONTROL_MESH_CONVERT_ELEMENT_GROUP] = CONTROL_MESH_CONVERT;

  type[CONTROL_MESH_KEEP_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_KEEP_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_KEEP_ELEMENT] = 0;
  data_class[CONTROL_MESH_KEEP_ELEMENT] = CONTROL;

  type[CONTROL_MESH_KEEP_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_KEEP_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_KEEP_ELEMENT_GROUP] = 0;
  data_class[CONTROL_MESH_KEEP_ELEMENT_GROUP] = CONTROL;

  type[CONTROL_MESH_KEEP_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_KEEP_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_KEEP_GEOMETRY] = 0;
  data_class[CONTROL_MESH_KEEP_GEOMETRY] = CONTROL;

  type[CONTROL_MESH_KEEP_NODE] = INTEGER;
  data_length[CONTROL_MESH_KEEP_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_KEEP_NODE] = 0;
  data_class[CONTROL_MESH_KEEP_NODE] = CONTROL;

  type[CONTROL_MESH_MACRO] = INTEGER;
  data_length[CONTROL_MESH_MACRO] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MACRO] = 0;
  data_class[CONTROL_MESH_MACRO] = CONTROL;

  type[CONTROL_MESH_MACRO_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_MACRO_ELEMENT] = 1;
  data_class[CONTROL_MESH_MACRO_ELEMENT] = CONTROL;

  type[CONTROL_MESH_MACRO_PARAMETERS] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_MACRO_PARAMETERS] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MACRO_PARAMETERS] = 0;
  data_class[CONTROL_MESH_MACRO_PARAMETERS] = CONTROL;
  data_required[CONTROL_MESH_MACRO_PARAMETERS] = CONTROL_MESH_MACRO;

  type[CONTROL_MESH_MACRO_SET_NODE_BOUNDARY] = INTEGER;
  data_length[CONTROL_MESH_MACRO_SET_NODE_BOUNDARY] = 1;
  data_class[CONTROL_MESH_MACRO_SET_NODE_BOUNDARY] = CONTROL;
  data_required[CONTROL_MESH_MACRO_SET_NODE_BOUNDARY] = CONTROL_MESH_MACRO;

  type[CONTROL_MESH_MERGE] = INTEGER;
  data_length[CONTROL_MESH_MERGE] = 1;
  data_class[CONTROL_MESH_MERGE] = CONTROL;

  type[CONTROL_MESH_MERGE_EPSCOORD] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_MERGE_EPSCOORD] = 1;
  data_class[CONTROL_MESH_MERGE_EPSCOORD] = CONTROL;

  type[CONTROL_MESH_MERGE_MACRO_GENERATE] = INTEGER;
  data_length[CONTROL_MESH_MERGE_MACRO_GENERATE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MERGE_MACRO_GENERATE] = 0;
  data_class[CONTROL_MESH_MERGE_MACRO_GENERATE] = CONTROL;

  type[CONTROL_MESH_MERGE_NOT] = INTEGER;
  data_length[CONTROL_MESH_MERGE_NOT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MERGE_NOT] = 0;
  data_class[CONTROL_MESH_MERGE_NOT] = CONTROL;

  type[CONTROL_MESH_MERGE_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_MERGE_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MERGE_GEOMETRY] = 0;
  data_class[CONTROL_MESH_MERGE_GEOMETRY] = CONTROL;

  type[CONTROL_MESH_MIRROR] = INTEGER;
  data_length[CONTROL_MESH_MIRROR] = 1;
  data_class[CONTROL_MESH_MIRROR] = CONTROL;

  type[CONTROL_MESH_NEW_MESH] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_NEW_MESH] = 1;
  data_class[CONTROL_MESH_NEW_MESH] = CONTROL;

  type[CONTROL_MESH_NEW_MESH_ELEMENT] = INTEGER;
  data_length[CONTROL_MESH_NEW_MESH_ELEMENT] = 1;
  data_class[CONTROL_MESH_NEW_MESH_ELEMENT] = CONTROL;
  data_required[CONTROL_MESH_NEW_MESH_ELEMENT] = CONTROL_MESH_NEW_MESH;

  type[CONTROL_MESH_NEW_MESH_REGION] = INTEGER;
  data_length[CONTROL_MESH_NEW_MESH_REGION] = 6+ini.nuknwn;
  fixed_length[CONTROL_MESH_NEW_MESH_REGION] = 0;
  data_class[CONTROL_MESH_NEW_MESH_REGION] = CONTROL;
  data_required[CONTROL_MESH_NEW_MESH_REGION] = CONTROL_MESH_NEW_MESH;

  type[CONTROL_MESH_MOVE] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_MOVE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_MOVE] = 0;
  data_class[CONTROL_MESH_MOVE] = CONTROL;

  type[CONTROL_MESH_MULTIPLY] = INTEGER;
  data_length[CONTROL_MESH_MULTIPLY] = 1;
  data_class[CONTROL_MESH_MULTIPLY] = CONTROL;

  type[CONTROL_MESH_REFINE_GLOBALLY] = INTEGER;
  data_length[CONTROL_MESH_REFINE_GLOBALLY] = 4;
  fixed_length[CONTROL_MESH_REFINE_GLOBALLY] = 0;
  data_class[CONTROL_MESH_REFINE_GLOBALLY] = CONTROL;

  type[CONTROL_MESH_REFINE_GLOBALLY_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_REFINE_GLOBALLY_GEOMETRY] = 2;
  data_class[CONTROL_MESH_REFINE_GLOBALLY_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_REFINE_GLOBALLY_GEOMETRY] = CONTROL_MESH_REFINE_GLOBALLY;

  type[CONTROL_MESH_REFINE_LOCALLY] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_REFINE_LOCALLY] = 1;
  data_class[CONTROL_MESH_REFINE_LOCALLY] = CONTROL;

  type[CONTROL_MESH_REFINE_LOCALLY_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_GEOMETRY] = 2;
  data_class[CONTROL_MESH_REFINE_LOCALLY_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_GEOMETRY] = CONTROL_MESH_REFINE_LOCALLY;

  type[CONTROL_MESH_REFINE_LOCALLY_NOT] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_NOT] = 2;
  data_class[CONTROL_MESH_REFINE_LOCALLY_NOT] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_NOT] = CONTROL_MESH_REFINE_LOCALLY;

  type[CONTROL_MESH_REFINE_LOCALLY_ONLY] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_ONLY] = 2;
  data_class[CONTROL_MESH_REFINE_LOCALLY_ONLY] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_ONLY] = CONTROL_MESH_REFINE_LOCALLY;

  // control_mesh_refine_locally_minimal_size / _not_method / _only_method
  // (manual Professional 6.224 / 6.226 / 6.228), consumed in
  // refine_locally (refine_l.cc).

  type[CONTROL_MESH_REFINE_LOCALLY_MINIMAL_SIZE] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_REFINE_LOCALLY_MINIMAL_SIZE] = 1;
  data_class[CONTROL_MESH_REFINE_LOCALLY_MINIMAL_SIZE] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_MINIMAL_SIZE] = CONTROL_MESH_REFINE_LOCALLY;

  type[CONTROL_MESH_REFINE_LOCALLY_NOT_METHOD] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_NOT_METHOD] = 1;
  data_class[CONTROL_MESH_REFINE_LOCALLY_NOT_METHOD] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_NOT_METHOD] = CONTROL_MESH_REFINE_LOCALLY_NOT;

  type[CONTROL_MESH_REFINE_LOCALLY_ONLY_METHOD] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_ONLY_METHOD] = 1;
  data_class[CONTROL_MESH_REFINE_LOCALLY_ONLY_METHOD] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_ONLY_METHOD] = CONTROL_MESH_REFINE_LOCALLY_ONLY;

  type[CONTROL_MESH_REFINE_LOCALLY_UNKNOWN] = INTEGER;
  data_length[CONTROL_MESH_REFINE_LOCALLY_UNKNOWN] = 1;
  data_class[CONTROL_MESH_REFINE_LOCALLY_UNKNOWN] = CONTROL;
  data_required[CONTROL_MESH_REFINE_LOCALLY_UNKNOWN] = CONTROL_MESH_REFINE_LOCALLY;

  type[CONTROL_MESH_REMESH] = INTEGER;
  data_length[CONTROL_MESH_REMESH] = 1;
  data_class[CONTROL_MESH_REMESH] = CONTROL;

  type[CONTROL_MESH_REMESH_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_REMESH_FACTOR] = 2;
  data_class[CONTROL_MESH_REMESH_FACTOR] = CONTROL;
  data_required[CONTROL_MESH_REMESH_FACTOR] = CONTROL_MESH_REMESH;

  type[CONTROL_MESH_REMOVE] = INTEGER;
  data_length[CONTROL_MESH_REMOVE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_REMOVE] = 0;
  data_class[CONTROL_MESH_REMOVE] = CONTROL;

  type[CONTROL_MESH_RENUMBER] = INTEGER;
  data_length[CONTROL_MESH_RENUMBER] = 2;
  data_class[CONTROL_MESH_RENUMBER] = CONTROL;

  type[CONTROL_MESH_ROTATE] = INTEGER;
  data_length[CONTROL_MESH_ROTATE] = 1;
  data_class[CONTROL_MESH_ROTATE] = CONTROL;
  data_required[CONTROL_MESH_ROTATE] = CONTROL_MESH_ROTATE;

  type[CONTROL_MESH_ROTATE_ANGLE] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_ROTATE_ANGLE] = 1;
  data_class[CONTROL_MESH_ROTATE_ANGLE] = CONTROL;

  type[CONTROL_MESH_SPLIT] = INTEGER;
  data_length[CONTROL_MESH_SPLIT] = 1;
  data_class[CONTROL_MESH_SPLIT] = CONTROL;

  type[CONTROL_MESH_REMOVE_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_REMOVE_GEOMETRY] = 2;
  data_class[CONTROL_MESH_REMOVE_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_REMOVE_GEOMETRY] = CONTROL_MESH_REMOVE;

  type[CONTROL_MESH_DUPLICATE_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MESH_DUPLICATE_ELEMENT_GROUP] = 2;
  data_class[CONTROL_MESH_DUPLICATE_ELEMENT_GROUP] = CONTROL;

  type[CONTROL_MESH_RENUMBER_ELEMENT_GEOMETRY_OFFSET] = INTEGER;
  data_length[CONTROL_MESH_RENUMBER_ELEMENT_GEOMETRY_OFFSET] = 1;
  data_class[CONTROL_MESH_RENUMBER_ELEMENT_GEOMETRY_OFFSET] = CONTROL;
  data_required[CONTROL_MESH_RENUMBER_ELEMENT_GEOMETRY_OFFSET] = CONTROL_MESH_RENUMBER;

  type[CONTROL_MESH_RENUMBER_ELEMENT_GROUP_OFFSET] = INTEGER;
  data_length[CONTROL_MESH_RENUMBER_ELEMENT_GROUP_OFFSET] = 1;
  data_class[CONTROL_MESH_RENUMBER_ELEMENT_GROUP_OFFSET] = CONTROL;
  data_required[CONTROL_MESH_RENUMBER_ELEMENT_GROUP_OFFSET] = CONTROL_MESH_RENUMBER;

  type[CONTROL_MESH_SPLIT_ELEMENT_FROM] = INTEGER;
  data_length[CONTROL_MESH_SPLIT_ELEMENT_FROM] = 1;
  data_class[CONTROL_MESH_SPLIT_ELEMENT_FROM] = CONTROL;
  data_required[CONTROL_MESH_SPLIT_ELEMENT_FROM] = CONTROL_MESH_SPLIT;

  type[CONTROL_MESH_SPLIT_ELEMENT_TO] = INTEGER;
  data_length[CONTROL_MESH_SPLIT_ELEMENT_TO] = 1;
  data_class[CONTROL_MESH_SPLIT_ELEMENT_TO] = CONTROL;
  data_required[CONTROL_MESH_SPLIT_ELEMENT_TO] = CONTROL_MESH_SPLIT;

  type[CONTROL_MESH_CONVERT_QUAD9_QUAD6] = INTEGER;
  data_length[CONTROL_MESH_CONVERT_QUAD9_QUAD6] = 1;
  data_class[CONTROL_MESH_CONVERT_QUAD9_QUAD6] = CONTROL;

  type[CONTROL_MESH_CONVERT_TRIA6_TRIA3] = INTEGER;
  data_length[CONTROL_MESH_CONVERT_TRIA6_TRIA3] = 1;
  data_class[CONTROL_MESH_CONVERT_TRIA6_TRIA3] = CONTROL;

  type[CONTROL_MESH_SPLIT_ONLY] = INTEGER;
  data_length[CONTROL_MESH_SPLIT_ONLY] = 2;
  data_class[CONTROL_MESH_SPLIT_ONLY] = CONTROL;

  type[CONTROL_MESH_SWITCH] = INTEGER;
  data_length[CONTROL_MESH_SWITCH] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_SWITCH] = 0;
  data_class[CONTROL_MESH_SWITCH] = CONTROL;

  type[CONTROL_RESET_DOF] = INTEGER;
  data_length[CONTROL_RESET_DOF] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_DOF] = 0;
  data_class[CONTROL_RESET_DOF] = CONTROL;

  type[CONTROL_RESET_ELEMENT_DOF] = INTEGER;
  data_length[CONTROL_RESET_ELEMENT_DOF] = 1;
  data_class[CONTROL_RESET_ELEMENT_DOF] = CONTROL;
  data_required[CONTROL_RESET_ELEMENT_DOF] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_RESET_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_ELEMENT_GROUP] = 0;
  data_class[CONTROL_RESET_ELEMENT_GROUP] = CONTROL;
  data_required[CONTROL_RESET_ELEMENT_GROUP] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_GEOMETRY] = INTEGER;
  data_length[CONTROL_RESET_GEOMETRY] = 2;
  data_class[CONTROL_RESET_GEOMETRY] = CONTROL;
  data_required[CONTROL_RESET_GEOMETRY] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_INTERFACE] = INTEGER;
  data_length[CONTROL_RESET_INTERFACE] = 2;
  data_class[CONTROL_RESET_INTERFACE] = CONTROL;

  type[CONTROL_RESET_INTERFACE_STRAIN] = INTEGER;
  data_length[CONTROL_RESET_INTERFACE_STRAIN] = 2;
  data_class[CONTROL_RESET_INTERFACE_STRAIN] = CONTROL;

  type[CONTROL_RESET_NODE] = INTEGER;
  data_length[CONTROL_RESET_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_NODE] = 0;
  data_class[CONTROL_RESET_NODE] = CONTROL;
  data_required[CONTROL_RESET_NODE] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_CONSTANT] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_CONSTANT] = 1;
  data_class[CONTROL_RESET_VALUE_CONSTANT] = CONTROL;
  data_required[CONTROL_RESET_VALUE_CONSTANT] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_DOF] = INTEGER;
  data_length[CONTROL_RESET_VALUE_DOF] = 1;
  data_class[CONTROL_RESET_VALUE_DOF] = CONTROL;
  data_required[CONTROL_RESET_VALUE_DOF] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_DOF_DIAGRAM] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_DOF_DIAGRAM] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_DOF_DIAGRAM] = 0;
  data_class[CONTROL_RESET_VALUE_DOF_DIAGRAM] = CONTROL;
  data_required[CONTROL_RESET_VALUE_DOF_DIAGRAM] = CONTROL_RESET_VALUE_DOF;

  type[CONTROL_RESET_VALUE_EXPONENT] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_EXPONENT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_EXPONENT] = 0;
  data_class[CONTROL_RESET_VALUE_EXPONENT] = CONTROL;
  data_required[CONTROL_RESET_VALUE_EXPONENT] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_LINEAR] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_LINEAR] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_LINEAR] = 0;
  data_class[CONTROL_RESET_VALUE_LINEAR] = CONTROL;
  data_required[CONTROL_RESET_VALUE_LINEAR] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_LOGARITHMIC] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_LOGARITHMIC] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_LOGARITHMIC] = 0;
  data_class[CONTROL_RESET_VALUE_LOGARITHMIC] = CONTROL;
  data_required[CONTROL_RESET_VALUE_LOGARITHMIC] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_LOGARITHMIC_SECOND] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_LOGARITHMIC_SECOND] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_LOGARITHMIC_SECOND] = 0;
  data_class[CONTROL_RESET_VALUE_LOGARITHMIC_SECOND] = CONTROL;
  data_required[CONTROL_RESET_VALUE_LOGARITHMIC_SECOND] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_METHOD] = INTEGER;
  data_length[CONTROL_RESET_VALUE_METHOD] = 1;
  data_class[CONTROL_RESET_VALUE_METHOD] = CONTROL;
  data_required[CONTROL_RESET_VALUE_METHOD] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_MULTI_LINEAR] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_MULTI_LINEAR] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_MULTI_LINEAR] = 0;
  data_class[CONTROL_RESET_VALUE_MULTI_LINEAR] = CONTROL;
  data_required[CONTROL_RESET_VALUE_MULTI_LINEAR] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_POWER] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_POWER] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_POWER] = 0;
  data_class[CONTROL_RESET_VALUE_POWER] = CONTROL;
  data_required[CONTROL_RESET_VALUE_POWER] = CONTROL_RESET_DOF;

  type[CONTROL_RESET_VALUE_SQUARE_ROOT] = DOUBLE_PRECISION;
  data_length[CONTROL_RESET_VALUE_SQUARE_ROOT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_RESET_VALUE_SQUARE_ROOT] = 0;
  data_class[CONTROL_RESET_VALUE_SQUARE_ROOT] = CONTROL;
  data_required[CONTROL_RESET_VALUE_SQUARE_ROOT] = CONTROL_RESET_DOF;

  type[CONTROL_OPTIONS_CONVECTION] = INTEGER;
  data_length[CONTROL_OPTIONS_CONVECTION] = 1;
  data_class[CONTROL_OPTIONS_CONVECTION] = CONTROL;

  type[CONTROL_OPTIONS_INERTIA] = INTEGER;
  data_length[CONTROL_OPTIONS_INERTIA] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_OPTIONS_INERTIA] = 0;
  data_class[CONTROL_OPTIONS_INERTIA] = CONTROL;

  type[CONTROL_OPTIONS_RELAXATION] = DOUBLE_PRECISION;
  data_length[CONTROL_OPTIONS_RELAXATION] = 1;
  data_class[CONTROL_OPTIONS_RELAXATION] = CONTROL;

  type[CONTROL_OPTIONS_SKIP_GRAVITY] = INTEGER;
  data_length[CONTROL_OPTIONS_SKIP_GRAVITY] = 1;
  data_class[CONTROL_OPTIONS_SKIP_GRAVITY] = CONTROL;

  type[CONTROL_OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = INTEGER;
  data_length[CONTROL_OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = 1;
  data_class[CONTROL_OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = CONTROL;

  type[CONTROL_OPTIONS_SKIP_PLASTICITY] = INTEGER;
  data_length[CONTROL_OPTIONS_SKIP_PLASTICITY] = 1;
  data_class[CONTROL_OPTIONS_SKIP_PLASTICITY] = CONTROL;

  type[CONTROL_OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE] = INTEGER;
  data_length[CONTROL_OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE] = 1;
  data_class[CONTROL_OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE] = CONTROL;

  type[CONTROL_OPTIONS_SOLVER] = INTEGER;
  data_length[CONTROL_OPTIONS_SOLVER] = 1;
  data_class[CONTROL_OPTIONS_SOLVER] = CONTROL;

  type[CONTROL_SOLVER_BICG_RESTART] = INTEGER;
  data_length[CONTROL_SOLVER_BICG_RESTART] = 1;
  data_class[CONTROL_SOLVER_BICG_RESTART] = CONTROL;

  type[CONTROL_SOLVER_BICG_STOP] = INTEGER;
  data_length[CONTROL_SOLVER_BICG_STOP] = 1;
  data_class[CONTROL_SOLVER_BICG_STOP] = CONTROL;

  type[CONTROL_SOLVER_MATRIX_SAVE] = INTEGER;
  data_length[CONTROL_SOLVER_MATRIX_SAVE] = 1;
  data_class[CONTROL_SOLVER_MATRIX_SAVE] = CONTROL;

  type[CONTROL_SOLVER_PARDISO_ORDERING] = INTEGER;
  data_length[CONTROL_SOLVER_PARDISO_ORDERING] = 1;
  data_class[CONTROL_SOLVER_PARDISO_ORDERING] = CONTROL;

  type[CONTROL_SOLVER_PARDISO_OUT_OF_CORE] = INTEGER;
  data_length[CONTROL_SOLVER_PARDISO_OUT_OF_CORE] = 1;
  data_class[CONTROL_SOLVER_PARDISO_OUT_OF_CORE] = CONTROL;

  type[CONTROL_OPTIONS_SOLVER_BICG_ERROR] = DOUBLE_PRECISION;
  data_length[CONTROL_OPTIONS_SOLVER_BICG_ERROR] = 1;
  data_class[CONTROL_OPTIONS_SOLVER_BICG_ERROR] = CONTROL;

  type[CONTROL_OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = DOUBLE_PRECISION;
  data_length[CONTROL_OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = 1;
  data_class[CONTROL_OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = CONTROL;

  type[CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE] = INTEGER;
  data_length[CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE] = 1;
  data_class[CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE] = CONTROL;
  data_required[CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE] = CONTROL_OPTIONS_SOLVER;

  type[CONTROL_OPTIONS_SOLVER_PETSC_MG] = INTEGER;
  data_length[CONTROL_OPTIONS_SOLVER_PETSC_MG] = 1;
  data_class[CONTROL_OPTIONS_SOLVER_PETSC_MG] = CONTROL;
  data_required[CONTROL_OPTIONS_SOLVER_PETSC_MG] = CONTROL_OPTIONS_SOLVER;

  type[CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE] = INTEGER;
  data_length[CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE] = 1;
  data_class[CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE] = CONTROL;
  data_required[CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE] = CONTROL_OPTIONS_SOLVER;

  type[CONTROL_PRINT] = INTEGER;
  data_length[CONTROL_PRINT] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT] = 0;
  data_class[CONTROL_PRINT] = CONTROL;

  type[CONTROL_PRINT_DATABASE] = INTEGER;
  data_length[CONTROL_PRINT_DATABASE] = 1;
  data_class[CONTROL_PRINT_DATABASE] = CONTROL;

  type[CONTROL_DATA_SAVE] = INTEGER;
  data_length[CONTROL_DATA_SAVE] = 1;
  data_class[CONTROL_DATA_SAVE] = CONTROL;

  type[CONTROL_PRINT_GID_SAVE_DIFFERENCE] = INTEGER;
  data_length[CONTROL_PRINT_GID_SAVE_DIFFERENCE] = 1;
  data_class[CONTROL_PRINT_GID_SAVE_DIFFERENCE] = CONTROL;

  type[CONTROL_PRINT_DATABASE_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_DATABASE_METHOD] = 1;
  data_class[CONTROL_PRINT_DATABASE_METHOD] = CONTROL;

  type[CONTROL_PRINT_ELEMENT] = INTEGER;
  data_length[CONTROL_PRINT_ELEMENT] = 1;
  data_class[CONTROL_PRINT_ELEMENT] = CONTROL;

  type[CONTROL_PRINT_ELEMENT_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_ELEMENT_METHOD] = 1;
  data_class[CONTROL_PRINT_ELEMENT_METHOD] = CONTROL;
  data_required[CONTROL_PRINT_ELEMENT_METHOD] = CONTROL_PRINT_ELEMENT;

  type[CONTROL_PRINT_DATA_VERSUS_DATA] = INTEGER;
  data_length[CONTROL_PRINT_DATA_VERSUS_DATA] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DATA_VERSUS_DATA] = 0;
  data_class[CONTROL_PRINT_DATA_VERSUS_DATA] = CONTROL;

  type[CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR] = 0;
  data_class[CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR] = CONTROL;
  data_required[CONTROL_PRINT_DATA_VERSUS_DATA_FACTOR] = CONTROL_PRINT_DATA_VERSUS_DATA;

  type[CONTROL_PRINT_DX] = INTEGER;
  data_length[CONTROL_PRINT_DX] = 1;
  data_class[CONTROL_PRINT_DX] = CONTROL;

  type[CONTROL_PRINT_DX_TIME] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_DX_TIME] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DX_TIME] = 0;
  data_class[CONTROL_PRINT_DX_TIME] = CONTROL;
  no_index[CONTROL_PRINT_DX_TIME] = 1;

  type[CONTROL_PRINT_FILTER] = INTEGER;
  data_length[CONTROL_PRINT_FILTER] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_FILTER] = 0;
  data_class[CONTROL_PRINT_FILTER] = CONTROL;

  type[CONTROL_PRINT_GID] = INTEGER;
  data_length[CONTROL_PRINT_GID] = 1;
  data_class[CONTROL_PRINT_GID] = CONTROL;

  type[CONTROL_PRINT_GID_EMPTY] = INTEGER;
  data_length[CONTROL_PRINT_GID_EMPTY] = 1;
  data_class[CONTROL_PRINT_GID_EMPTY] = CONTROL;

  type[CONTROL_PRINT_GID_MESH] = INTEGER;
  data_length[CONTROL_PRINT_GID_MESH] = 1;
  no_index[CONTROL_PRINT_GID_MESH] = 1;
  external[CONTROL_PRINT_GID_MESH] = 0;
  data_class[CONTROL_PRINT_GID_MESH] = CONTROL;

  type[CONTROL_PRINT_GID_TIME] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_GID_TIME] = 1;
  no_index[CONTROL_PRINT_GID_TIME] = 1;
  external[CONTROL_PRINT_GID_TIME] = 0;
  data_class[CONTROL_PRINT_GID_TIME] = CONTROL;

  // GiD output options (manual Professional 6.295-6.315), read in
  // print_gid_options_get (print_gi.cc) for the control_print_gid of the
  // same index. Switches, numbers and name lists; the normals are 3 values.
  {
    long int gid_switch[] = { CONTROL_PRINT_GID_BEAM_VECTORS,
      CONTROL_PRINT_GID_COORD, CONTROL_PRINT_GID_ELEMENT_MPC,
      CONTROL_PRINT_GID_GROUP, CONTROL_PRINT_GID_MESH_ACTIVATE_GRAVITY,
      CONTROL_PRINT_GID_NODE_TYPE, CONTROL_PRINT_GID_OTHER,
      CONTROL_PRINT_GID_SMOOTH_N, CONTROL_PRINT_GID_SPRING2,
      CONTROL_PRINT_GID_TRUSS_VECTOR };
    long int gid_list[] = { CONTROL_PRINT_GID_DOF,
      CONTROL_PRINT_GID_DOF_CALCUL, CONTROL_PRINT_GID_ELEMENT_GROUP,
      CONTROL_PRINT_GID_SMOOTH_DOF };
    long int gid_normal[] = { CONTROL_PRINT_GID_BEAM_VECTORS_NORMAL,
      CONTROL_PRINT_GID_TRUSS_VECTOR_NORMAL };

    for ( long int i=0; i<10; i++ ) {
      type[gid_switch[i]] = INTEGER;
      data_length[gid_switch[i]] = 1;
      data_class[gid_switch[i]] = CONTROL;
      data_required[gid_switch[i]] = CONTROL_PRINT_GID;
    }
    for ( long int i=0; i<4; i++ ) {
      type[gid_list[i]] = INTEGER;
      data_length[gid_list[i]] = DATA_ITEM_SIZE;
      fixed_length[gid_list[i]] = 0;
      data_class[gid_list[i]] = CONTROL;
      data_required[gid_list[i]] = CONTROL_PRINT_GID;
    }
    for ( long int i=0; i<2; i++ ) {
      type[gid_normal[i]] = DOUBLE_PRECISION;
      data_length[gid_normal[i]] = 3;
      data_class[gid_normal[i]] = CONTROL;
      data_required[gid_normal[i]] = CONTROL_PRINT_GID;
    }
  }

  type[CONTROL_PRINT_GMV] = INTEGER;
  data_length[CONTROL_PRINT_GMV] = 1;
  data_class[CONTROL_PRINT_GMV] = CONTROL;

  type[CONTROL_PRINT_GMV_MESH] = INTEGER;
  data_length[CONTROL_PRINT_GMV_MESH] = 1;
  no_index[CONTROL_PRINT_GMV_MESH] = 1;
  external[CONTROL_PRINT_GMV_MESH] = 0;
  data_class[CONTROL_PRINT_GMV_MESH] = CONTROL;

  type[CONTROL_PRINT_HISTORY] = INTEGER;
  data_length[CONTROL_PRINT_HISTORY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_HISTORY] = 0;
  data_class[CONTROL_PRINT_HISTORY] = CONTROL;

  type[CONTROL_PRINT_HISTORY_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_HISTORY_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_HISTORY_FACTOR] = 0;
  data_class[CONTROL_PRINT_HISTORY_FACTOR] = CONTROL;
  data_required[CONTROL_PRINT_HISTORY_FACTOR] = CONTROL_PRINT_HISTORY;

  type[CONTROL_PRINT_HISTORY_SMOOTH] = INTEGER;
  data_length[CONTROL_PRINT_HISTORY_SMOOTH] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_HISTORY_SMOOTH] = 0;
  data_class[CONTROL_PRINT_HISTORY_SMOOTH] = CONTROL;
  data_required[CONTROL_PRINT_HISTORY_SMOOTH] = CONTROL_PRINT_HISTORY;

  type[CONTROL_PRINT_HISTORY_RELATIVE_TIME] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_HISTORY_RELATIVE_TIME] = 1;
  data_class[CONTROL_PRINT_HISTORY_RELATIVE_TIME] = CONTROL;
  data_required[CONTROL_PRINT_HISTORY_RELATIVE_TIME] = CONTROL_PRINT_HISTORY;

  type[CONTROL_PRINT_PLOTMTV] = INTEGER;
  data_length[CONTROL_PRINT_PLOTMTV] = 1;
  data_class[CONTROL_PRINT_PLOTMTV] = CONTROL;

  type[CONTROL_PRINT_PLOTMTV_MESH] = INTEGER;
  data_length[CONTROL_PRINT_PLOTMTV_MESH] = 1;
  no_index[CONTROL_PRINT_PLOTMTV_MESH] = 1;
  external[CONTROL_PRINT_PLOTMTV_MESH] = 0;
  data_class[CONTROL_PRINT_PLOTMTV_MESH] = CONTROL;

  type[CONTROL_PRINT_INTERFACE_STRESS] = INTEGER;
  data_length[CONTROL_PRINT_INTERFACE_STRESS] = 1;
  data_class[CONTROL_PRINT_INTERFACE_STRESS] = CONTROL;

  type[CONTROL_PRINT_INTERFACE_STRESS_2D_COORDINATES] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_INTERFACE_STRESS_2D_COORDINATES] = 4;
  data_class[CONTROL_PRINT_INTERFACE_STRESS_2D_COORDINATES] = CONTROL;
  data_required[CONTROL_PRINT_INTERFACE_STRESS_2D_COORDINATES] = CONTROL_PRINT_INTERFACE_STRESS;

  type[CONTROL_PRINT_INTERFACE_STRESS_3D_GEOMETRY] = INTEGER;
  data_length[CONTROL_PRINT_INTERFACE_STRESS_3D_GEOMETRY] = 2;
  data_class[CONTROL_PRINT_INTERFACE_STRESS_3D_GEOMETRY] = CONTROL;
  data_required[CONTROL_PRINT_INTERFACE_STRESS_3D_GEOMETRY] = CONTROL_PRINT_INTERFACE_STRESS;

  type[CONTROL_PRINT_INTERFACE_STRESS_3D_ORDER] = INTEGER;
  data_length[CONTROL_PRINT_INTERFACE_STRESS_3D_ORDER] = 1;
  data_class[CONTROL_PRINT_INTERFACE_STRESS_3D_ORDER] = CONTROL;
  data_required[CONTROL_PRINT_INTERFACE_STRESS_3D_ORDER] = CONTROL_PRINT_INTERFACE_STRESS;

  type[CONTROL_PRINT_MATLAB] = INTEGER;
  data_length[CONTROL_PRINT_MATLAB] = 1;
  data_class[CONTROL_PRINT_MATLAB] = CONTROL;

  type[CONTROL_PRINT_NUMBER_ITERATIONS] = INTEGER;
  data_length[CONTROL_PRINT_NUMBER_ITERATIONS] = 1;
  data_class[CONTROL_PRINT_NUMBER_ITERATIONS] = CONTROL;

  type[CONTROL_PRINT_PARTIALNAME] = INTEGER;
  data_length[CONTROL_PRINT_PARTIALNAME] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_PARTIALNAME] = 0;
  data_class[CONTROL_PRINT_PARTIALNAME] = CONTROL;

  type[CONTROL_PRINT_TECPLOT] = INTEGER;
  data_length[CONTROL_PRINT_TECPLOT] = 1;
  data_class[CONTROL_PRINT_TECPLOT] = CONTROL;

  type[CONTROL_PRINT_TECPLOT_MESH] = INTEGER;
  data_length[CONTROL_PRINT_TECPLOT_MESH] = 1;
  no_index[CONTROL_PRINT_TECPLOT_MESH] = 1;
  external[CONTROL_PRINT_TECPLOT_MESH] = 0;
  data_class[CONTROL_PRINT_TECPLOT_MESH] = CONTROL;

  type[CONTROL_PRINT_UNKNOWNS] = INTEGER;
  data_length[CONTROL_PRINT_UNKNOWNS] = 1;
  data_class[CONTROL_PRINT_UNKNOWNS] = CONTROL;

  type[CONTROL_PRINT_UNKNOWNSRHSIDE] = INTEGER;
  data_length[CONTROL_PRINT_UNKNOWNSRHSIDE] = 1;
  data_class[CONTROL_PRINT_UNKNOWNSRHSIDE] = CONTROL;

  type[CONTROL_PRINT_VTK] = INTEGER;
  data_length[CONTROL_PRINT_VTK] = 1;
  data_class[CONTROL_PRINT_VTK] = CONTROL;

  type[CONTROL_PRINT_VTK_DOF] = INTEGER;
  data_length[CONTROL_PRINT_VTK_DOF] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_VTK_DOF] = 0;
  data_class[CONTROL_PRINT_VTK_DOF] = CONTROL;
  data_required[CONTROL_PRINT_VTK_DOF] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_VTK_COORD] = INTEGER;
  data_length[CONTROL_PRINT_VTK_COORD] = 1;
  data_class[CONTROL_PRINT_VTK_COORD] = CONTROL;
  data_required[CONTROL_PRINT_VTK_COORD] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_VTK_DOF_CALCUL] = INTEGER;
  data_length[CONTROL_PRINT_VTK_DOF_CALCUL] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_VTK_DOF_CALCUL] = 0;
  data_class[CONTROL_PRINT_VTK_DOF_CALCUL] = CONTROL;
  data_required[CONTROL_PRINT_VTK_DOF_CALCUL] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_VTK_EMPTY] = INTEGER;
  data_length[CONTROL_PRINT_VTK_EMPTY] = 1;
  data_class[CONTROL_PRINT_VTK_EMPTY] = CONTROL;
  data_required[CONTROL_PRINT_VTK_EMPTY] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_VTK_NODE_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_VTK_NODE_METHOD] = 1;
  data_class[CONTROL_PRINT_VTK_NODE_METHOD] = CONTROL;
  data_required[CONTROL_PRINT_VTK_NODE_METHOD] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_VTK_OTHER] = INTEGER;
  data_length[CONTROL_PRINT_VTK_OTHER] = 1;
  data_class[CONTROL_PRINT_VTK_OTHER] = CONTROL;
  data_required[CONTROL_PRINT_VTK_OTHER] = CONTROL_PRINT_VTK;

  type[CONTROL_PRINT_TABULAR] = INTEGER;
  data_length[CONTROL_PRINT_TABULAR] = 1;
  fixed_length[CONTROL_PRINT_TABULAR] = 0;
  data_class[CONTROL_PRINT_TABULAR] = CONTROL;

  type[CONTROL_PRINT_GMSH] = INTEGER;
  data_length[CONTROL_PRINT_GMSH] = 1;
  fixed_length[CONTROL_PRINT_GMSH] = 0;
  data_class[CONTROL_PRINT_GMSH] = CONTROL;

  type[CONTROL_PRINT_GMSH_DUMMY] = INTEGER;
  data_length[CONTROL_PRINT_GMSH_DUMMY] = 1;
  fixed_length[CONTROL_PRINT_GMSH_DUMMY] = 0;
  data_class[CONTROL_PRINT_GMSH_DUMMY] = CONTROL;

  type[CONTROL_PRINT_GMSH_ELEMENT_DATA] = INTEGER;
  data_length[CONTROL_PRINT_GMSH_ELEMENT_DATA] = 1;
  fixed_length[CONTROL_PRINT_GMSH_ELEMENT_DATA] = 0;
  data_class[CONTROL_PRINT_GMSH_ELEMENT_DATA] = CONTROL;

  type[CONTROL_PRINT_GMSH_NODE_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_GMSH_NODE_METHOD] = 1;
  fixed_length[CONTROL_PRINT_GMSH_NODE_METHOD] = 0;
  data_class[CONTROL_PRINT_GMSH_NODE_METHOD] = CONTROL;

  type[CONTROL_PRINT_FRD] = INTEGER;
  data_length[CONTROL_PRINT_FRD] = 1;
  fixed_length[CONTROL_PRINT_FRD] = 0;
  data_class[CONTROL_PRINT_FRD] = CONTROL;

  type[CONTROL_PRINT_FRD_FREECAD] = INTEGER;
  data_length[CONTROL_PRINT_FRD_FREECAD] = 1;
  fixed_length[CONTROL_PRINT_FRD_FREECAD] = 0;
  data_class[CONTROL_PRINT_FRD_FREECAD] = CONTROL;

  type[CONTROL_PRINT_FRD_PREPOMAX] = INTEGER;
  data_length[CONTROL_PRINT_FRD_PREPOMAX] = 1;
  fixed_length[CONTROL_PRINT_FRD_PREPOMAX] = 0;
  data_class[CONTROL_PRINT_FRD_PREPOMAX] = CONTROL;

  type[CONTROL_PRINT_DOF] = INTEGER;
  data_length[CONTROL_PRINT_DOF] = 1;
  fixed_length[CONTROL_PRINT_DOF] = 0;
  data_class[CONTROL_PRINT_DOF] = CONTROL;

  type[CONTROL_PRINT_DOF_ID] = INTEGER;
  data_length[CONTROL_PRINT_DOF_ID] = 1;
  data_class[CONTROL_PRINT_DOF_ID] = CONTROL;
  data_required[CONTROL_PRINT_DOF_ID] = CONTROL_PRINT_DOF;

  type[CONTROL_PRINT_DOF_LINE] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE] = 1;
  fixed_length[CONTROL_PRINT_DOF_LINE] = 0;
  data_class[CONTROL_PRINT_DOF_LINE] = CONTROL;

  type[CONTROL_PRINT_DOF_LINE_COORDINATES] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_DOF_LINE_COORDINATES] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DOF_LINE_COORDINATES] = 0;
  data_class[CONTROL_PRINT_DOF_LINE_COORDINATES] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_COORDINATES] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP] = 0;
  data_class[CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_ELEMENT_GROUP] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_EPS_ISO] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_DOF_LINE_EPS_ISO] = 1;
  data_class[CONTROL_PRINT_DOF_LINE_EPS_ISO] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_EPS_ISO] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE_METHOD] = 1;
  data_class[CONTROL_PRINT_DOF_LINE_METHOD] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_METHOD] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_MOVE] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE_MOVE] = 1;
  data_class[CONTROL_PRINT_DOF_LINE_MOVE] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_MOVE] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_N] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE_N] = 1;
  data_class[CONTROL_PRINT_DOF_LINE_N] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_N] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_LINE_TIME] = INTEGER;
  data_length[CONTROL_PRINT_DOF_LINE_TIME] = 1;
  data_class[CONTROL_PRINT_DOF_LINE_TIME] = CONTROL;
  data_required[CONTROL_PRINT_DOF_LINE_TIME] = CONTROL_PRINT_DOF_LINE;

  type[CONTROL_PRINT_DOF_POINT] = INTEGER;
  data_length[CONTROL_PRINT_DOF_POINT] = 1;
  fixed_length[CONTROL_PRINT_DOF_POINT] = 0;
  data_class[CONTROL_PRINT_DOF_POINT] = CONTROL;

  type[CONTROL_PRINT_DOF_POINT_COORDINATES] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_DOF_POINT_COORDINATES] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DOF_POINT_COORDINATES] = 0;
  data_class[CONTROL_PRINT_DOF_POINT_COORDINATES] = CONTROL;
  data_required[CONTROL_PRINT_DOF_POINT_COORDINATES] = CONTROL_PRINT_DOF_POINT;

  type[CONTROL_PRINT_DOF_POINT_TIME] = INTEGER;
  data_length[CONTROL_PRINT_DOF_POINT_TIME] = 1;
  data_class[CONTROL_PRINT_DOF_POINT_TIME] = CONTROL;
  data_required[CONTROL_PRINT_DOF_POINT_TIME] = CONTROL_PRINT_DOF_POINT;

  type[CONTROL_PRINT_DOF_SMOOTH_DOF] = INTEGER;
  data_length[CONTROL_PRINT_DOF_SMOOTH_DOF] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_DOF_SMOOTH_DOF] = 0;
  data_class[CONTROL_PRINT_DOF_SMOOTH_DOF] = CONTROL;
  data_required[CONTROL_PRINT_DOF_SMOOTH_DOF] = CONTROL_PRINT_DOF;

  type[CONTROL_PRINT_DOF_SMOOTH_N] = INTEGER;
  data_length[CONTROL_PRINT_DOF_SMOOTH_N] = 1;
  data_class[CONTROL_PRINT_DOF_SMOOTH_N] = CONTROL;
  data_required[CONTROL_PRINT_DOF_SMOOTH_N] = CONTROL_PRINT_DOF_SMOOTH_DOF;

  type[CONTROL_PRINT_NODE] = INTEGER;
  data_length[CONTROL_PRINT_NODE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_NODE] = 0;
  data_class[CONTROL_PRINT_NODE] = CONTROL;

  type[CONTROL_PRINT_NODE_ANGULAR] = INTEGER;
  data_length[CONTROL_PRINT_NODE_ANGULAR] = 3;
  fixed_length[CONTROL_PRINT_NODE_ANGULAR] = 0;
  data_class[CONTROL_PRINT_NODE_ANGULAR] = CONTROL;
  data_required[CONTROL_PRINT_NODE_ANGULAR] = CONTROL_PRINT_NODE;

  type[CONTROL_PRINT_NODE_ANGULAR_MIDDLE] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_NODE_ANGULAR_MIDDLE] = 3;
  fixed_length[CONTROL_PRINT_NODE_ANGULAR_MIDDLE] = 0;
  data_class[CONTROL_PRINT_NODE_ANGULAR_MIDDLE] = CONTROL;
  data_required[CONTROL_PRINT_NODE_ANGULAR_MIDDLE] = CONTROL_PRINT_NODE_ANGULAR;

  type[CONTROL_PRINT_NODE_GEOMETRY] = INTEGER;
  data_length[CONTROL_PRINT_NODE_GEOMETRY] = 2;
  data_class[CONTROL_PRINT_NODE_GEOMETRY] = CONTROL;
  data_required[CONTROL_PRINT_NODE_GEOMETRY] = CONTROL_PRINT_NODE;

  type[CONTROL_PRINT_NODE_SORT] = INTEGER;
  data_length[CONTROL_PRINT_NODE_SORT] = 1;
  data_class[CONTROL_PRINT_NODE_SORT] = CONTROL;
  data_required[CONTROL_PRINT_NODE_SORT] = CONTROL_PRINT_NODE;

  type[CONTROL_PRINT_NODE_ZERO] = INTEGER;
  data_length[CONTROL_PRINT_NODE_ZERO] = 1;
  data_class[CONTROL_PRINT_NODE_ZERO] = CONTROL;
  data_required[CONTROL_PRINT_NODE_ZERO] = CONTROL_PRINT_NODE;

  type[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL] = 1;
  data_class[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL] = CONTROL;
  data_required[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL] = CONTROL_TIMESTEP;

  type[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL_TIME] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL_TIME] = 1;
  external[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL_TIME] = 0;
  data_class[CONTROL_PRINT_FREQUENCY_TIMEINTERVAL_TIME] = CONTROL;

  type[CONTROL_PRINT_FREQUENCY_TIMESTEP] = INTEGER;
  data_length[CONTROL_PRINT_FREQUENCY_TIMESTEP] = 1;
  data_class[CONTROL_PRINT_FREQUENCY_TIMESTEP] = CONTROL;
  data_required[CONTROL_PRINT_FREQUENCY_TIMESTEP] = CONTROL_TIMESTEP;

  type[CONTROL_PRINT_FREQUENCY_TIMESTEP_COUNT] = INTEGER;
  data_length[CONTROL_PRINT_FREQUENCY_TIMESTEP_COUNT] = 1;
  external[CONTROL_PRINT_FREQUENCY_TIMESTEP_COUNT] = 0;
  data_class[CONTROL_PRINT_FREQUENCY_TIMESTEP_COUNT] = CONTROL;

  type[CONTROL_PRINT_BEAM_FORCE_MOMENT] = INTEGER;
  data_length[CONTROL_PRINT_BEAM_FORCE_MOMENT] = 1;
  data_class[CONTROL_PRINT_BEAM_FORCE_MOMENT] = CONTROL;

  type[CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES] = DOUBLE_PRECISION;
  data_length[CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES] = 0;
  data_class[CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES] = CONTROL;
  data_required[CONTROL_PRINT_BEAM_FORCE_MOMENT_COORDINATES] = CONTROL_PRINT_BEAM_FORCE_MOMENT;

  type[CONTROL_PRINT_BEAM_FORCE_MOMENT_SWITCH] = INTEGER;
  data_length[CONTROL_PRINT_BEAM_FORCE_MOMENT_SWITCH] = 1;
  data_class[CONTROL_PRINT_BEAM_FORCE_MOMENT_SWITCH] = CONTROL;
  data_required[CONTROL_PRINT_BEAM_FORCE_MOMENT_SWITCH] = CONTROL_PRINT_BEAM_FORCE_MOMENT;

  type[CONTROL_PRINT_MATERI_STRESS_FORCE] = INTEGER;
  data_length[CONTROL_PRINT_MATERI_STRESS_FORCE] = 1;
  data_class[CONTROL_PRINT_MATERI_STRESS_FORCE] = CONTROL;

  type[CONTROL_RELAXATION_CONDIF_TEMPERATURE] = DOUBLE_PRECISION;
  data_length[CONTROL_RELAXATION_CONDIF_TEMPERATURE] = 1;
  data_class[CONTROL_RELAXATION_CONDIF_TEMPERATURE] = CONTROL;

  type[CONTROL_RELAXATION_GROUNDFLOW_PRESSURE] = DOUBLE_PRECISION;
  data_length[CONTROL_RELAXATION_GROUNDFLOW_PRESSURE] = 1;
  data_class[CONTROL_RELAXATION_GROUNDFLOW_PRESSURE] = CONTROL;

  type[CONTROL_RELAXATION_MAXWELL_E] = DOUBLE_PRECISION;
  data_length[CONTROL_RELAXATION_MAXWELL_E] = 1;
  data_class[CONTROL_RELAXATION_MAXWELL_E] = CONTROL;

  type[CONTROL_RELAXATION_MATERI_VELOCITY] = DOUBLE_PRECISION;
  data_length[CONTROL_RELAXATION_MATERI_VELOCITY] = 1;
  data_class[CONTROL_RELAXATION_MATERI_VELOCITY] = CONTROL;

  type[CONTROL_RELAXATION_WAVE_FSCALAR] = DOUBLE_PRECISION;
  data_length[CONTROL_RELAXATION_WAVE_FSCALAR] = 1;
  data_class[CONTROL_RELAXATION_WAVE_FSCALAR] = CONTROL;

  type[CONTROL_REPEAT] = INTEGER;
  data_length[CONTROL_REPEAT] = 2;
  data_class[CONTROL_REPEAT] = CONTROL;

  type[CONTROL_REPEAT_UNTIL_ITEM] = INTEGER;
  data_length[CONTROL_REPEAT_UNTIL_ITEM] = 5;
  data_class[CONTROL_REPEAT_UNTIL_ITEM] = CONTROL;

  type[CONTROL_REPEAT_UNTIL_TOLERANCE] = DOUBLE_PRECISION;
  data_length[CONTROL_REPEAT_UNTIL_TOLERANCE] = 1;
  data_class[CONTROL_REPEAT_UNTIL_TOLERANCE] = CONTROL;

  type[CONTROL_REPEAT_UNTIL_VALUE] = DOUBLE_PRECISION;
  data_length[CONTROL_REPEAT_UNTIL_VALUE] = 1;
  external[CONTROL_REPEAT_UNTIL_VALUE] = 0;
  data_class[CONTROL_REPEAT_UNTIL_VALUE] = CONTROL;

  type[CONTROL_REPEAT_SAVE] = INTEGER;
  data_length[CONTROL_REPEAT_SAVE] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_REPEAT_SAVE] = 0;
  data_class[CONTROL_REPEAT_SAVE] = CONTROL;
  data_required[CONTROL_REPEAT_SAVE] = CONTROL_REPEAT;

  type[CONTROL_REPEAT_SAVE_CALCULATE] = INTEGER;
  data_length[CONTROL_REPEAT_SAVE_CALCULATE] = 1;
  data_class[CONTROL_REPEAT_SAVE_CALCULATE] = CONTROL;
  data_required[CONTROL_REPEAT_SAVE_CALCULATE] = CONTROL_REPEAT;

  type[CONTROL_RESTART] = INTEGER;
  data_length[CONTROL_RESTART] = 1;
  data_class[CONTROL_RESTART] = CONTROL;

  type[CONTROL_UNKNOWN_FREEZE] = INTEGER;
  data_length[CONTROL_UNKNOWN_FREEZE] = ini.nuknwn;
  data_class[CONTROL_UNKNOWN_FREEZE] = CONTROL;
  fixed_length[CONTROL_UNKNOWN_FREEZE] = 0;

  type[CONTROL_UNKNOWN_RESET_GEOMETRY] = INTEGER;
  data_length[CONTROL_UNKNOWN_RESET_GEOMETRY] =2;
  data_class[CONTROL_UNKNOWN_RESET_GEOMETRY] = CONTROL;

  type[CONTROL_UNKNOWN_RESET_UNKNOWN] = INTEGER;
  data_length[CONTROL_UNKNOWN_RESET_UNKNOWN] = ini.nuknwn;
  data_class[CONTROL_UNKNOWN_RESET_UNKNOWN] = CONTROL;
  fixed_length[CONTROL_UNKNOWN_RESET_UNKNOWN] = 0;

  type[CONTROL_UNKNOWN_RESET_VALUE] = DOUBLE_PRECISION;
  data_length[CONTROL_UNKNOWN_RESET_VALUE] = 1;
  data_class[CONTROL_UNKNOWN_RESET_VALUE] = CONTROL;

  type[CONTROL_TIMESTEP] = DOUBLE_PRECISION;
  data_length[CONTROL_TIMESTEP] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_TIMESTEP] = 0;
  data_class[CONTROL_TIMESTEP] = CONTROL;

  type[CONTROL_TIMESTEP_ITERATIONS] = INTEGER;
  data_length[CONTROL_TIMESTEP_ITERATIONS] = 1;
  data_class[CONTROL_TIMESTEP_ITERATIONS] = CONTROL;
  data_required[CONTROL_TIMESTEP_ITERATIONS] = CONTROL_TIMESTEP;

  type[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC] = DOUBLE_PRECISION;
  // manual Professional 6.386: ratio_criterium minimal_timestep
  // maximum_timestep (3 values). The Professional parser accepts a
  // variable list (its corpus files give 2 values), so the record is
  // registered variable-length with 3 as the maximum: a short 2-value
  // list stops at the next keyword instead of swallowing it. The
  // consumer (top.cc) maps [2] as maximum for the 3-value form and [1]
  // as maximum for the legacy GNU 2-value form.
  data_length[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC] = 3;
  fixed_length[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC] = 0;
  data_class[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC] = CONTROL;
  data_required[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC] = CONTROL_TIMESTEP;

  type[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP] = INTEGER;
  data_length[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP] = 1;
  data_class[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP] = CONTROL;
  data_required[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP] = CONTROL_TIMESTEP;

  type[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED] = INTEGER;
  data_length[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED] = 3;
  fixed_length[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED] = 1;
  data_class[CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED] = CONTROL;

  type[CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS] = INTEGER;
  data_length[CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS] = 1;
  data_class[CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS] = CONTROL;

  // control_timestep_until_data: up to 10 (name index number) triples,
  // one control_timestep_until_minimum / _maximum value per triple

  type[CONTROL_TIMESTEP_UNTIL_DATA] = INTEGER;
  data_length[CONTROL_TIMESTEP_UNTIL_DATA] = 30;
  fixed_length[CONTROL_TIMESTEP_UNTIL_DATA] = 0;
  data_class[CONTROL_TIMESTEP_UNTIL_DATA] = CONTROL;

  type[CONTROL_TIMESTEP_UNTIL_MINIMUM] = DOUBLE_PRECISION;
  data_length[CONTROL_TIMESTEP_UNTIL_MINIMUM] = 10;
  fixed_length[CONTROL_TIMESTEP_UNTIL_MINIMUM] = 0;
  data_class[CONTROL_TIMESTEP_UNTIL_MINIMUM] = CONTROL;

  type[CONTROL_TIMESTEP_UNTIL_MAXIMUM] = DOUBLE_PRECISION;
  data_length[CONTROL_TIMESTEP_UNTIL_MAXIMUM] = 10;
  fixed_length[CONTROL_TIMESTEP_UNTIL_MAXIMUM] = 0;
  data_class[CONTROL_TIMESTEP_UNTIL_MAXIMUM] = CONTROL;

  type[CONTROL_TIMESTEP_SIZE_AUTOMATIC_DECREASE] = DOUBLE_PRECISION;
  data_length[CONTROL_TIMESTEP_SIZE_AUTOMATIC_DECREASE] = 3;
  data_class[CONTROL_TIMESTEP_SIZE_AUTOMATIC_DECREASE] = CONTROL;
  data_required[CONTROL_TIMESTEP_SIZE_AUTOMATIC_DECREASE] = CONTROL_TIMESTEP;

  type[CONTROL_TIMESTEP_MULTIPLIER] = DOUBLE_PRECISION;
  data_length[CONTROL_TIMESTEP_MULTIPLIER] = 1;
  fixed_length[CONTROL_TIMESTEP_MULTIPLIER] = 0;
  data_class[CONTROL_TIMESTEP_MULTIPLIER] = CONTROL;

  type[CRACK_DIRECTION] = DOUBLE_PRECISION;
  data_length[CRACK_DIRECTION] = ini.ndim;
  data_class[CRACK_DIRECTION] = CRACK;
  no_index[CRACK_DIRECTION] = 1;

  type[CRACK_NODES] = INTEGER;
  data_length[CRACK_NODES] = 5;
  data_class[CRACK_NODES] = CRACK;
  no_index[CRACK_NODES] = 1;

  type[CRACK_ELEMENTGROUP] = INTEGER;
  data_length[CRACK_ELEMENTGROUP] = 1;
  data_class[CRACK_ELEMENTGROUP] = CRACK;
  no_index[CRACK_ELEMENTGROUP] = 1;

  type[CRACK_LENGTH] = DOUBLE_PRECISION;
  data_length[CRACK_LENGTH] = ini.ndim;
  data_class[CRACK_LENGTH] = CRACK;
  no_index[CRACK_LENGTH] = 1;

  type[CRACK_STRESSINTENSITYFACTOR] = DOUBLE_PRECISION;
  data_length[CRACK_STRESSINTENSITYFACTOR] = 2;
  data_class[CRACK_STRESSINTENSITYFACTOR] = CRACK;
  no_index[CRACK_STRESSINTENSITYFACTOR] = 1;

  type[CRACK_TIP] = DOUBLE_PRECISION;
  data_length[CRACK_TIP] = ini.ndim;
  data_class[CRACK_TIP] = CRACK;
  no_index[CRACK_TIP] = 1;

  type[DEPENDENCY_DIAGRAM] = DOUBLE_PRECISION;
  data_length[DEPENDENCY_DIAGRAM] = DATA_ITEM_SIZE;
  fixed_length[DEPENDENCY_DIAGRAM] = 0;
  data_class[DEPENDENCY_DIAGRAM] = DEPENDENCY;
  data_required[DEPENDENCY_DIAGRAM] = DEPENDENCY_ITEM;

  type[DEPENDENCY_ITEM] = INTEGER;
  data_length[DEPENDENCY_ITEM] = 4;
  data_class[DEPENDENCY_ITEM] = DEPENDENCY;
  data_required[DEPENDENCY_ITEM] = DEPENDENCY_DIAGRAM;

  type[DOF_AMOUNT] = INTEGER;
  data_length[DOF_AMOUNT] = ini.nuknwn;
  no_index[DOF_AMOUNT] = 1;
  external[DOF_AMOUNT] = 0;
  data_class[DOF_AMOUNT] = DOF;

  type[DOF_LABEL] = INTEGER;
  data_length[DOF_LABEL] = ini.nuknwn;
  print_only[DOF_LABEL] = 1;
  no_index[DOF_LABEL] = 1;
  data_class[DOF_LABEL] = DOF;

  type[DOF_PRINCIPAL] = INTEGER;
  data_length[DOF_PRINCIPAL] = ini.nuknwn;
  no_index[DOF_PRINCIPAL] = 1;
  external[DOF_PRINCIPAL] = 0;
  data_class[DOF_PRINCIPAL] = DOF;

  type[DOF_SCAL_VEC_MAT] = INTEGER;
  data_length[DOF_SCAL_VEC_MAT] = ini.nuknwn;
  no_index[DOF_SCAL_VEC_MAT] = 1;
  external[DOF_SCAL_VEC_MAT] = 0;
  data_class[DOF_SCAL_VEC_MAT] = DOF;

  type[DOF_TYPE] = INTEGER;
  data_length[DOF_TYPE] = ini.nuknwn;
  no_index[DOF_TYPE] = 1;
  external[DOF_TYPE] = 0;
  data_class[DOF_TYPE] = DOF;

  // dof_element_dof (manual Professional 6.409): print-only, -yes for the
  // dofs an element remembers in its integration points (element_intpnt_dof,
  // non-continuous field), -no for the continuous (nodal) dofs. Filled in
  // input.cc next to dof_label.

  type[DOF_ELEMENT_DOF] = INTEGER;
  data_length[DOF_ELEMENT_DOF] = ini.nuknwn;
  print_only[DOF_ELEMENT_DOF] = 1;
  no_index[DOF_ELEMENT_DOF] = 1;
  data_class[DOF_ELEMENT_DOF] = DOF;

  // dof_limit (manual Professional 6.411): lower and upper allowed value of
  // every primary dof, in dof_label order (two values per dof; the
  // Professional 02-08-2026 rejects any other length). Applied in dof.cc.

  type[DOF_LIMIT] = DOUBLE_PRECISION;
  data_length[DOF_LIMIT] = 2*ini.npuknwn;
  no_index[DOF_LIMIT] = 1;
  data_class[DOF_LIMIT] = DOF;

  type[DATA_ACTIVATE] = INTEGER;
  data_length[DATA_ACTIVATE] = DATA_ITEM_SIZE;
  fixed_length[DATA_ACTIVATE] = 0;
  data_class[DATA_ACTIVATE] = CONTROL;

  type[DATA_ACTIVATE_TIME] = DOUBLE_PRECISION;
  data_length[DATA_ACTIVATE_TIME] = 1;
  data_class[DATA_ACTIVATE_TIME] = CONTROL;
  data_required[DATA_ACTIVATE_TIME] = DATA_ACTIVATE;

  type[DATA_DELETE] = INTEGER;
  data_length[DATA_DELETE] = DATA_ITEM_SIZE;
  fixed_length[DATA_DELETE] = 0;
  data_class[DATA_DELETE] = CONTROL;

  type[DATA_DELETE_TIME] = DOUBLE_PRECISION;
  data_length[DATA_DELETE_TIME] = 1;
  data_class[DATA_DELETE_TIME] = CONTROL;
  data_required[DATA_DELETE_TIME] = DATA_DELETE;

  type[DATA_IGNORE] = INTEGER;
  data_length[DATA_IGNORE] = 1;
  no_index[DATA_IGNORE] = 1;
  data_class[DATA_IGNORE] = CONTROL;

  type[DTIME] = DOUBLE_PRECISION;
  data_length[DTIME] = 1;
  no_index[DTIME] = 1;
  version_all[DTIME] = 1;
  external[DTIME] = 0;

  type[ELEMENT] = INTEGER;
  if      ( ini.ndim==1 ) data_length[ELEMENT] = 1+4;
  else if ( ini.ndim==2 ) data_length[ELEMENT] = 1+16;
  else if ( ini.ndim==3 ) data_length[ELEMENT] = 1+MNOL;
  fixed_length[ELEMENT] = 0;
  version_all[ELEMENT] = 1;
  data_class[ELEMENT] = ELEMENT;

  type[ELEMENT_ADJUST] = INTEGER;
  data_length[ELEMENT_ADJUST] = 1;
  version_all[ELEMENT_ADJUST] = 1;
  data_class[ELEMENT_ADJUST] = ELEMENT;
  external[ELEMENT_ADJUST] = 0;
  data_required[ELEMENT_ADJUST] = ELEMENT;

  type[ELEMENT_BEAM_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_BEAM_DIRECTION] = 3*3;
  version_all[ELEMENT_BEAM_DIRECTION] = 1;
  print_only[ELEMENT_BEAM_DIRECTION] = 1;
  data_class[ELEMENT_BEAM_DIRECTION] = ELEMENT;
  data_required[ELEMENT_BEAM_DIRECTION] = ELEMENT;

  type[ELEMENT_BEAM_MOMENT] = DOUBLE_PRECISION;
  data_length[ELEMENT_BEAM_MOMENT] = 6;
  version_all[ELEMENT_BEAM_MOMENT] = 1;
  data_class[ELEMENT_BEAM_MOMENT] = ELEMENT;
  data_required[ELEMENT_BEAM_MOMENT] = ELEMENT;

  // element_beam_direction_z (manual Professional 6.415): per-element
  // local beam z direction, overrides group_beam_direction_z(_reference_
  // point). element_beam_force_moment (6.416): forces and moments of the
  // beam in the local beam axes x, y, z (12 values: first node, second
  // node; first node with the minus of the element end-force definition).
  // Also the state of beam_local (beam.cc) (F5 T2 V4c).

  type[ELEMENT_BEAM_DIRECTION_Z] = DOUBLE_PRECISION;
  data_length[ELEMENT_BEAM_DIRECTION_Z] = 3;
  data_class[ELEMENT_BEAM_DIRECTION_Z] = ELEMENT;
  data_required[ELEMENT_BEAM_DIRECTION_Z] = ELEMENT;

  type[ELEMENT_BEAM_FORCE_MOMENT] = DOUBLE_PRECISION;
  data_length[ELEMENT_BEAM_FORCE_MOMENT] = 12;
  version_all[ELEMENT_BEAM_FORCE_MOMENT] = 1;
  data_class[ELEMENT_BEAM_FORCE_MOMENT] = ELEMENT;
  data_required[ELEMENT_BEAM_FORCE_MOMENT] = ELEMENT;

  type[ELEMENT_CONTACTSPRING_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_CONTACTSPRING_DIRECTION] = MDIM*MDIM;
  version_all[ELEMENT_CONTACTSPRING_DIRECTION] = 1;
  print_only[ELEMENT_CONTACTSPRING_DIRECTION] = 1;
  data_class[ELEMENT_CONTACTSPRING_DIRECTION] = ELEMENT;
  data_required[ELEMENT_CONTACTSPRING_DIRECTION] = ELEMENT;

  type[ELEMENT_CONTACTSPRING_FORCE] = DOUBLE_PRECISION;
  data_length[ELEMENT_CONTACTSPRING_FORCE] = MDIM;
  version_all[ELEMENT_CONTACTSPRING_FORCE] = 1;
  print_only[ELEMENT_CONTACTSPRING_FORCE] = 1;
  data_class[ELEMENT_CONTACTSPRING_FORCE] = ELEMENT;
  data_required[ELEMENT_CONTACTSPRING_FORCE] = ELEMENT;

  type[ELEMENT_DELETE_FACTOR] = DOUBLE_PRECISION;
  data_length[ELEMENT_DELETE_FACTOR] = 1;
  external[ELEMENT_DELETE_FACTOR] = 1;
  version_all[ELEMENT_DELETE_FACTOR] = 1;
  data_class[ELEMENT_DELETE_FACTOR] = ELEMENT;
  data_required[ELEMENT_DELETE_FACTOR] = ELEMENT;

  type[ELEMENT_DELETE_TIMES] = DOUBLE_PRECISION;
  data_length[ELEMENT_DELETE_TIMES] = 2;
  external[ELEMENT_DELETE_TIMES] = 0;
  version_all[ELEMENT_DELETE_TIMES] = 1;
  data_class[ELEMENT_DELETE_TIMES] = ELEMENT;
  data_required[ELEMENT_DELETE_TIMES] = ELEMENT;

  type[ELEMENT_DISTRIBUTE] = INTEGER;
  data_length[ELEMENT_DISTRIBUTE] = 2;
  external[ELEMENT_DISTRIBUTE] = 0;
  version_all[ELEMENT_DISTRIBUTE] = 1;
  data_class[ELEMENT_DISTRIBUTE] = ELEMENT;
  data_required[ELEMENT_DISTRIBUTE] = ELEMENT;
    // C216: one (item, number) pair per distribution, any number of
    // distributions per element (several control_distribute records);
    // the dense slot keeps one pair, more go to the long-record store
  fixed_length[ELEMENT_DISTRIBUTE] = 0;
  variable_length[ELEMENT_DISTRIBUTE] = 1;

  type[ELEMENT_DISTRIBUTE_VALUES] = DOUBLE_PRECISION;
  data_length[ELEMENT_DISTRIBUTE_VALUES] = 1;
  external[ELEMENT_DISTRIBUTE_VALUES] = 0;
  version_all[ELEMENT_DISTRIBUTE_VALUES] = 1;
  data_class[ELEMENT_DISTRIBUTE_VALUES] = ELEMENT;
  data_required[ELEMENT_DISTRIBUTE_VALUES] = ELEMENT;
  fixed_length[ELEMENT_DISTRIBUTE_VALUES] = 0;
  variable_length[ELEMENT_DISTRIBUTE_VALUES] = 1;

  // element_dof (manual Professional 6.421, F5 T2 V5): the unknowns per
  // element in the element NODES (first the dofs of the first node, then
  // the second node, ...), nnol*nuknwn values. Output only: filled at the
  // step end by element_dof_nodal_set() (miscel.cc) from the
  // integration-point record element_intpnt_dof; no computation reads it.
  // (Until V5 this name held the integration-point storage.)

  type[ELEMENT_DOF] = DOUBLE_PRECISION;
  data_length[ELEMENT_DOF] = MNOL*ini.nuknwn;
  version_all[ELEMENT_DOF] = 1;
  print_only[ELEMENT_DOF] = 1;
  fixed_length[ELEMENT_DOF] = 0;
  data_class[ELEMENT_DOF] = ELEMENT;
  data_required[ELEMENT_DOF] = ELEMENT;

  type[ELEMENT_DOF_INITIALISED] = INTEGER;
  data_length[ELEMENT_DOF_INITIALISED] = 1;
  version_all[ELEMENT_DOF_INITIALISED] = 1;
  data_class[ELEMENT_DOF_INITIALISED] = ELEMENT;
  data_required[ELEMENT_DOF_INITIALISED] = ELEMENT;

  type[ELEMENT_EMPTY] = INTEGER;
  data_length[ELEMENT_EMPTY] = 1;
  version_all[ELEMENT_EMPTY] = 1;
  data_class[ELEMENT_EMPTY] = ELEMENT;
  data_required[ELEMENT_EMPTY] = ELEMENT;

  type[ELEMENT_GEOMETRY] = INTEGER;
  data_length[ELEMENT_GEOMETRY] = 1;
  version_all[ELEMENT_GEOMETRY] = 1;
  data_class[ELEMENT_GEOMETRY] = ELEMENT;
  data_required[ELEMENT_GEOMETRY] = ELEMENT;

  type[ELEMENT_GROUP] = INTEGER;
  data_length[ELEMENT_GROUP] = 1;
  version_all[ELEMENT_GROUP] = 1;
  data_class[ELEMENT_GROUP] = ELEMENT;
  data_required[ELEMENT_GROUP] = ELEMENT;

  type[ELEMENT_GROUP_APPLY] = INTEGER;
  data_length[ELEMENT_GROUP_APPLY] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_GROUP_APPLY] = 0;
  data_class[ELEMENT_GROUP_APPLY] = ELEMENT;
  data_required[ELEMENT_GROUP_APPLY] = ELEMENT;

  type[MESH_ELEMENT_GROUP_APPLY] = INTEGER;
  data_length[MESH_ELEMENT_GROUP_APPLY] = DATA_ITEM_SIZE;
  fixed_length[MESH_ELEMENT_GROUP_APPLY] = 0;

  type[CONTROL_MESH_ELEMENT_GROUP_APPLY] = INTEGER;
  data_length[CONTROL_MESH_ELEMENT_GROUP_APPLY] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_ELEMENT_GROUP_APPLY] = 0;
  data_class[CONTROL_MESH_ELEMENT_GROUP_APPLY] = CONTROL;

  type[CONTROL_ELEMENT_GROUP_APPLY] = INTEGER;
  data_length[CONTROL_ELEMENT_GROUP_APPLY] = 1;
  data_class[CONTROL_ELEMENT_GROUP_APPLY] = CONTROL;

  type[CONTROL_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_ELEMENT_GROUP] = 1;
  data_class[CONTROL_ELEMENT_GROUP] = CONTROL;

  type[ELEMENT_GROUP_AREA_ELEMENT_GROUP] = INTEGER;
  data_length[ELEMENT_GROUP_AREA_ELEMENT_GROUP] = 1;
  version_all[ELEMENT_GROUP_AREA_ELEMENT_GROUP] = 1;
  data_class[ELEMENT_GROUP_AREA_ELEMENT_GROUP] = ELEMENT;
  data_required[ELEMENT_GROUP_AREA_ELEMENT_GROUP] = ELEMENT;

  type[ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = INTEGER;
  data_length[ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = 1;
  version_all[ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = 1;
  data_class[ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = ELEMENT;
  data_required[ELEMENT_GROUP_AREA_ELEMENT_GROUP_SEQUENCE_ELEMENTGROUP] = ELEMENT;

  type[ELEMENT_MACRO_GENERATE] = INTEGER;
  data_length[ELEMENT_MACRO_GENERATE] = 1;
  version_all[ELEMENT_MACRO_GENERATE] = 1;
  data_class[ELEMENT_MACRO_GENERATE] = ELEMENT;
  data_required[ELEMENT_MACRO_GENERATE] = ELEMENT;
  external[ELEMENT_MACRO_GENERATE] = 0;

  type[ELEMENT_MASS] = DOUBLE_PRECISION;
  data_length[ELEMENT_MASS] = 1;
  external[ELEMENT_MASS] = 0;
  data_class[ELEMENT_MASS] = ELEMENT;
  data_required[ELEMENT_MASS] = ELEMENT;

  type[ELEMENT_MATRIX_DELETE] = DOUBLE_PRECISION;
  data_length[ELEMENT_MATRIX_DELETE] = MNOL*ini.npuknwn;
  fixed_length[ELEMENT_MATRIX_DELETE] = 0;
  external[ELEMENT_MATRIX_DELETE] = 0;
  data_class[ELEMENT_MATRIX_DELETE] = ELEMENT;
  data_required[ELEMENT_MATRIX_DELETE] = ELEMENT;

  type[ELEMENT_MATRIX_UNKNOWNS] = INTEGER;
  data_length[ELEMENT_MATRIX_UNKNOWNS] = 0; // set run-time
  fixed_length[ELEMENT_MATRIX_UNKNOWNS] = 0;
  external[ELEMENT_MATRIX_UNKNOWNS] = 0;
  data_class[ELEMENT_MATRIX_UNKNOWNS] = ELEMENT;
  data_required[ELEMENT_MATRIX_UNKNOWNS] = ELEMENT;

  type[ELEMENT_MATRIX_VALUES] = DOUBLE_PRECISION;
  data_length[ELEMENT_MATRIX_VALUES] = 0; // set run-time
  fixed_length[ELEMENT_MATRIX_VALUES] = 0;
  external[ELEMENT_MATRIX_VALUES] = 0;
  data_class[ELEMENT_MATRIX_VALUES] = ELEMENT;
  data_required[ELEMENT_MATRIX_VALUES] = ELEMENT;

  type[ELEMENT_MATRIX_SECOND_VALUES] = DOUBLE_PRECISION;
  data_length[ELEMENT_MATRIX_SECOND_VALUES] = 0; // set run-time
  fixed_length[ELEMENT_MATRIX_SECOND_VALUES] = 0;
  external[ELEMENT_MATRIX_SECOND_VALUES] = 0;
  data_class[ELEMENT_MATRIX_SECOND_VALUES] = ELEMENT;
  data_required[ELEMENT_MATRIX_SECOND_VALUES] = ELEMENT;

  type[ELEMENT_MIDDLE] = DOUBLE_PRECISION;
  data_length[ELEMENT_MIDDLE] = ini.ndim;
  external[ELEMENT_MIDDLE] = 0;
  version_all[ELEMENT_MIDDLE] = 1;
  data_class[ELEMENT_MIDDLE] = ELEMENT;
  data_required[ELEMENT_MIDDLE] = ELEMENT;

  // element_normal (manual Professional 6.445): generated record, the
  // inward normal of the element with respect to the mesh boundary
  // (element_normal_set, area.cc). Printed in the database like the
  // Professional (ndim values); accepted in an input file (a restart
  // .dbs) but always regenerated: mesh_has_changed() deletes it.
  // VERSION_NORMAL only (materi() reads it there).

  type[ELEMENT_NORMAL] = DOUBLE_PRECISION;
  data_length[ELEMENT_NORMAL] = ini.ndim;
  external[ELEMENT_NORMAL] = 1;
  version_all[ELEMENT_NORMAL] = 0;
  data_class[ELEMENT_NORMAL] = ELEMENT;
  data_required[ELEMENT_NORMAL] = ELEMENT;

  // node_normal (C14, 2026-11-29): the inward node normals of the mesh
  // boundary that element_normal is built from (zero for a node without
  // boundary side), written by element_normal_set together with
  // element_normal and printed in the database like the Professional.
  // NODE class: deleted by mesh_has_changed with the other node records.

  type[NODE_NORMAL] = DOUBLE_PRECISION;
  data_length[NODE_NORMAL] = ini.ndim;
  external[NODE_NORMAL] = 1;
  version_all[NODE_NORMAL] = 0;
  data_class[NODE_NORMAL] = NODE;
  data_required[NODE_NORMAL] = NODE;

  type[ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = 1;
  data_class[ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = ELEMENT;
  data_required[ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = ELEMENT;

  type[ELEMENT_NONLOCAL] = INTEGER;
  data_length[ELEMENT_NONLOCAL] = NONLOCAL_ITEM_SIZE*ini.npointmax;
  external[ELEMENT_NONLOCAL] = 0;
  version_all[ELEMENT_NONLOCAL] = 0;
  fixed_length[ELEMENT_NONLOCAL] = 0;
  data_class[ELEMENT_NONLOCAL] = ELEMENT;
  data_required[ELEMENT_NONLOCAL] = ELEMENT;

  type[ELEMENT_NONLOCAL_IPOINT] = INTEGER;
  data_length[ELEMENT_NONLOCAL_IPOINT] = NONLOCAL_ITEM_SIZE*ini.npointmax;
  external[ELEMENT_NONLOCAL_IPOINT] = 0;
  version_all[ELEMENT_NONLOCAL_IPOINT] = 0;
  fixed_length[ELEMENT_NONLOCAL_IPOINT] = 0;
  data_class[ELEMENT_NONLOCAL_IPOINT] = ELEMENT;
  data_required[ELEMENT_NONLOCAL_IPOINT] = ELEMENT;

  type[ELEMENT_NONLOCAL_WEIGHT] = DOUBLE_PRECISION;
  data_length[ELEMENT_NONLOCAL_WEIGHT] = NONLOCAL_ITEM_SIZE*ini.npointmax;
  external[ELEMENT_NONLOCAL_WEIGHT] = 0;
  version_all[ELEMENT_NONLOCAL_WEIGHT] = 0;
  fixed_length[ELEMENT_NONLOCAL_WEIGHT] = 0;
  data_class[ELEMENT_NONLOCAL_WEIGHT] = ELEMENT;
  data_required[ELEMENT_NONLOCAL_WEIGHT] = ELEMENT;

  type[ELEMENT_RADIUS] = DOUBLE_PRECISION;
  data_length[ELEMENT_RADIUS] = 1;
  external[ELEMENT_RADIUS] = 0;
  version_all[ELEMENT_RADIUS] = 1;
  data_class[ELEMENT_RADIUS] = ELEMENT;
  data_required[ELEMENT_RADIUS] = ELEMENT;

  type[ELEMENT_RHSIDE_DELETE] = DOUBLE_PRECISION;
  data_length[ELEMENT_RHSIDE_DELETE] = MNOL*ini.npuknwn;
  fixed_length[ELEMENT_RHSIDE_DELETE] = 0;
  external[ELEMENT_RHSIDE_DELETE] = 1;
  data_class[ELEMENT_RHSIDE_DELETE] = ELEMENT;
  data_required[ELEMENT_RHSIDE_DELETE] = ELEMENT;

  type[ELEMENT_SPRING_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_SPRING_DIRECTION] = ini.ndim;
  version_all[ELEMENT_SPRING_DIRECTION] = 1;
  print_only[ELEMENT_SPRING_DIRECTION] = 1;
  data_class[ELEMENT_SPRING_DIRECTION] = ELEMENT;
  data_required[ELEMENT_SPRING_DIRECTION] = ELEMENT;

  type[ELEMENT_SPRING_FORCE] = DOUBLE_PRECISION;
  data_length[ELEMENT_SPRING_FORCE] = 1;
  version_all[ELEMENT_SPRING_FORCE] = 1;
  print_only[ELEMENT_SPRING_FORCE] = 1;
  data_class[ELEMENT_SPRING_FORCE] = ELEMENT;
  data_required[ELEMENT_SPRING_FORCE] = ELEMENT;

  type[ELEMENT_INTERFACE_STRAIN_NORMAL] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_STRAIN_NORMAL] = 4;
  fixed_length[ELEMENT_INTERFACE_STRAIN_NORMAL] = 0;
  version_all[ELEMENT_INTERFACE_STRAIN_NORMAL] = 1;
  print_only[ELEMENT_INTERFACE_STRAIN_NORMAL] = 1;
  data_class[ELEMENT_INTERFACE_STRAIN_NORMAL] = ELEMENT;
  data_required[ELEMENT_INTERFACE_STRAIN_NORMAL] = ELEMENT;

  type[ELEMENT_INTERFACE_FORCE_TANG] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_FORCE_TANG] = 4;
  fixed_length[ELEMENT_INTERFACE_FORCE_TANG] = 0;
  version_all[ELEMENT_INTERFACE_FORCE_TANG] = 1;
  print_only[ELEMENT_INTERFACE_FORCE_TANG] = 1;
  data_class[ELEMENT_INTERFACE_FORCE_TANG] = ELEMENT;
  data_required[ELEMENT_INTERFACE_FORCE_TANG] = ELEMENT;

  type[ELEMENT_INTERFACE_FORCE_TANG2] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_FORCE_TANG2] = 4;
  fixed_length[ELEMENT_INTERFACE_FORCE_TANG2] = 0;
  version_all[ELEMENT_INTERFACE_FORCE_TANG2] = 1;
  print_only[ELEMENT_INTERFACE_FORCE_TANG2] = 1;
  data_class[ELEMENT_INTERFACE_FORCE_TANG2] = ELEMENT;
  data_required[ELEMENT_INTERFACE_FORCE_TANG2] = ELEMENT;

  type[ELEMENT_INTERFACE_FORCE_NORM] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_FORCE_NORM] = 4;
  fixed_length[ELEMENT_INTERFACE_FORCE_NORM] = 0;
  version_all[ELEMENT_INTERFACE_FORCE_NORM] = 1;
  print_only[ELEMENT_INTERFACE_FORCE_NORM] = 1;
  data_class[ELEMENT_INTERFACE_FORCE_NORM] = ELEMENT;
  data_required[ELEMENT_INTERFACE_FORCE_NORM] = ELEMENT;

  type[ELEMENT_STRAINENERGY] = DOUBLE_PRECISION;
  data_length[ELEMENT_STRAINENERGY] = 1;
  external[ELEMENT_STRAINENERGY] = 0;
  data_class[ELEMENT_STRAINENERGY] = ELEMENT;
  data_required[ELEMENT_STRAINENERGY] = ELEMENT;

  // element_flux_temperature (C27, = Professional 02-08-2026 record name):
  // conductive heat flux -conductivity * grad(temp) per integration point
  // (ndim values per point), written by elem() for the -condif elements;
  // output only (control_print_gmsh element_flux_temperature block).

  type[ELEMENT_FLUX_TEMPERATURE] = DOUBLE_PRECISION;
  data_length[ELEMENT_FLUX_TEMPERATURE] = MPOINT*MDIM;
  fixed_length[ELEMENT_FLUX_TEMPERATURE] = 0;
  external[ELEMENT_FLUX_TEMPERATURE] = 0;
  data_class[ELEMENT_FLUX_TEMPERATURE] = ELEMENT;
  data_required[ELEMENT_FLUX_TEMPERATURE] = ELEMENT;

  type[ELEMENT_TENDON_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_TENDON_DIRECTION] = MTENDON * MDIM;
  fixed_length[ELEMENT_TENDON_DIRECTION] = 0;
  version_all[ELEMENT_TENDON_DIRECTION] = 1;
  print_only[ELEMENT_TENDON_DIRECTION] = 1;
  data_class[ELEMENT_TENDON_DIRECTION] = ELEMENT;
  data_required[ELEMENT_TENDON_DIRECTION] = ELEMENT;

  type[ELEMENT_TENDON_INTERSECTIONS] = DOUBLE_PRECISION;
  data_length[ELEMENT_TENDON_INTERSECTIONS] = MTENDON * 2 * ini.ndim;
  fixed_length[ELEMENT_TENDON_INTERSECTIONS] = 0;
  version_all[ELEMENT_TENDON_INTERSECTIONS] = 1;
  external[ELEMENT_TENDON_INTERSECTIONS] = 0;
  data_class[ELEMENT_TENDON_INTERSECTIONS] = ELEMENT;
  data_required[ELEMENT_TENDON_INTERSECTIONS] = ELEMENT;

  type[ELEMENT_TENDON_NUMBER] = INTEGER;
  data_length[ELEMENT_TENDON_NUMBER] = MTENDON;
  fixed_length[ELEMENT_TENDON_NUMBER] = 0;
  version_all[ELEMENT_TENDON_NUMBER] = 1;
  print_only[ELEMENT_TENDON_NUMBER] = 1;
  data_class[ELEMENT_TENDON_NUMBER] = ELEMENT;
  data_required[ELEMENT_TENDON_NUMBER] = ELEMENT;

  type[ELEMENT_TENDON_STRAIN] = DOUBLE_PRECISION;
  data_length[ELEMENT_TENDON_STRAIN] = MTENDON;
  fixed_length[ELEMENT_TENDON_STRAIN] = 0;
  version_all[ELEMENT_TENDON_STRAIN] = 1;
  print_only[ELEMENT_TENDON_STRAIN] = 1;
  data_class[ELEMENT_TENDON_STRAIN] = ELEMENT;
  data_required[ELEMENT_TENDON_STRAIN] = ELEMENT;

  type[ELEMENT_TENDON_STRESS] = DOUBLE_PRECISION;
  data_length[ELEMENT_TENDON_STRESS] = MTENDON;
  fixed_length[ELEMENT_TENDON_STRESS] = 0;
  version_all[ELEMENT_TENDON_STRESS] = 1;
  print_only[ELEMENT_TENDON_STRESS] = 1;
  data_class[ELEMENT_TENDON_STRESS] = ELEMENT;
  data_required[ELEMENT_TENDON_STRESS] = ELEMENT;

  type[ELEMENT_TENDON_VOLUME] = DOUBLE_PRECISION;
  data_length[ELEMENT_TENDON_VOLUME] = MTENDON;
  fixed_length[ELEMENT_TENDON_VOLUME] = 0;
  version_all[ELEMENT_TENDON_VOLUME] = 1;
  print_only[ELEMENT_TENDON_VOLUME] = 1;
  data_class[ELEMENT_TENDON_VOLUME] = ELEMENT;
  data_required[ELEMENT_TENDON_VOLUME] = ELEMENT;

  type[ELEMENT_TRUSS_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_TRUSS_DIRECTION] = ini.ndim;
  version_all[ELEMENT_TRUSS_DIRECTION] = 1;
  print_only[ELEMENT_TRUSS_DIRECTION] = 1;
  data_class[ELEMENT_TRUSS_DIRECTION] = ELEMENT;
  data_required[ELEMENT_TRUSS_DIRECTION] = ELEMENT;

  type[ELEMENT_TRUSS_FORCE] = DOUBLE_PRECISION;
  data_length[ELEMENT_TRUSS_FORCE] = 1;
  version_all[ELEMENT_TRUSS_FORCE] = 1;
  data_class[ELEMENT_TRUSS_FORCE] = ELEMENT;
  data_required[ELEMENT_TRUSS_FORCE] = ELEMENT;

  // element_truss_strain / _temperature (manual Professional 6.451 /
  // 6.452): total strain and accumulated thermal strain of a truss
  // (truss.cc, F5 T2 V4).

  type[ELEMENT_TRUSS_STRAIN] = DOUBLE_PRECISION;
  data_length[ELEMENT_TRUSS_STRAIN] = 1;
  version_all[ELEMENT_TRUSS_STRAIN] = 1;
  data_class[ELEMENT_TRUSS_STRAIN] = ELEMENT;
  data_required[ELEMENT_TRUSS_STRAIN] = ELEMENT;

  type[ELEMENT_TRUSS_STRAIN_TEMPERATURE] = DOUBLE_PRECISION;
  data_length[ELEMENT_TRUSS_STRAIN_TEMPERATURE] = 1;
  version_all[ELEMENT_TRUSS_STRAIN_TEMPERATURE] = 1;
  data_class[ELEMENT_TRUSS_STRAIN_TEMPERATURE] = ELEMENT;
  data_required[ELEMENT_TRUSS_STRAIN_TEMPERATURE] = ELEMENT;

  type[ELEMENT_VOLUME] = DOUBLE_PRECISION;
  data_length[ELEMENT_VOLUME] = 1;
  external[ELEMENT_VOLUME] = 0;
  data_class[ELEMENT_VOLUME] = ELEMENT;
  data_required[ELEMENT_VOLUME] = ELEMENT;

  // volume increase tr(F)-1 integrated over the element, kept only for
  // the elements of a strain_volume_* run (post_strain_volume_absolute).

  type[ELEMENT_STRAIN_VOLUME] = DOUBLE_PRECISION;
  data_length[ELEMENT_STRAIN_VOLUME] = 1;
  external[ELEMENT_STRAIN_VOLUME] = 0;
  data_class[ELEMENT_STRAIN_VOLUME] = ELEMENT;
  data_required[ELEMENT_STRAIN_VOLUME] = ELEMENT;

  type[EXIT_TOCHNOG] = INTEGER;
  data_length[EXIT_TOCHNOG] = 1;
  data_class[EXIT_TOCHNOG] = EXIT_TOCHNOG;
  no_index[EXIT_TOCHNOG] = 1;

  type[FORCE_ELEMENT_EDGE] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE] = ini.nprinc;
  data_class[FORCE_ELEMENT_EDGE] = FORCE;
  // variable length: one value per space direction (Professional
  // force_edge, manual 6.454) or one value per principal dof (legacy)
  fixed_length[FORCE_ELEMENT_EDGE] = 0;

  type[FORCE_ELEMENT_EDGE_ELEMENT] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_ELEMENT] = 0;
  data_class[FORCE_ELEMENT_EDGE_ELEMENT] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_ELEMENT] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_ELEMENT_GROUP] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_ELEMENT_GROUP] = 0;
  data_class[FORCE_ELEMENT_EDGE_ELEMENT_GROUP] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_ELEMENT_GROUP] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_ELEMENT_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_ELEMENT_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_ELEMENT_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_ELEMENT_NODE] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_ELEMENT_SIDE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_ELEMENT_SIDE] = 0;
  data_class[FORCE_ELEMENT_EDGE_ELEMENT_SIDE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_ELEMENT_SIDE] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NODE] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NODE_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_NODE_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NODE_FACTOR] = FORCE_ELEMENT_EDGE;

  // force_edge_diagram (manual 6.455): pairs vertical displacement /
  // factor; the force_edge values of the same index are multiplied per
  // edge node by the factor at the node's vertical displacement (F5 T5 U5)

  type[FORCE_ELEMENT_EDGE_DIAGRAM] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_DIAGRAM] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_DIAGRAM] = 0;
  data_class[FORCE_ELEMENT_EDGE_DIAGRAM] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_DIAGRAM] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_FACTOR] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X] = 0;
  data_class[FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_GEOMETRY] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_GEOMETRY] = 0;
  data_class[FORCE_ELEMENT_EDGE_GEOMETRY] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_GEOMETRY] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_SINE] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_SINE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_SINE] = 0;
  data_class[FORCE_ELEMENT_EDGE_SINE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_SINE] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_TIME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_TIME] = 0;
  data_class[FORCE_ELEMENT_EDGE_TIME] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_TIME] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_TIME_FILE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_TIME_FILE] = 1;
  data_class[FORCE_ELEMENT_EDGE_TIME_FILE] = FORCE_ELEMENT_EDGE;

  type[FORCE_ELEMENT_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NORMAL] = 1;
  data_class[FORCE_ELEMENT_EDGE_NORMAL] = FORCE;

  type[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_NODE] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_FACTOR] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY] = 2;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_SINE] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_SINE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_SINE] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_SINE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_SINE] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_NORMAL_TIME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_NORMAL_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_NORMAL_TIME] = 0;
  data_class[FORCE_ELEMENT_EDGE_NORMAL_TIME] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_NORMAL_TIME] = FORCE_ELEMENT_EDGE_NORMAL;

  type[FORCE_ELEMENT_EDGE_PROJECTED] = DOUBLE_PRECISION;
  if      ( ini.ndim==2 )
    data_length[FORCE_ELEMENT_EDGE_PROJECTED] = 10;
  else
    data_length[FORCE_ELEMENT_EDGE_PROJECTED] = 16;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED] = FORCE;

  type[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_FACTOR] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY] = 2;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_NODE] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_SINE] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_SINE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_SINE] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_SINE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_SINE] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_PROJECTED_TIME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_PROJECTED_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_PROJECTED_TIME] = 0;
  data_class[FORCE_ELEMENT_EDGE_PROJECTED_TIME] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_PROJECTED_TIME] = FORCE_ELEMENT_EDGE_PROJECTED;

  type[FORCE_ELEMENT_EDGE_WATER] = DOUBLE_PRECISION;
  if      ( ini.ndim==2 )
    data_length[FORCE_ELEMENT_EDGE_WATER] = 4;
  else if ( ini.ndim==3 )
    data_length[FORCE_ELEMENT_EDGE_WATER] = 5;
  else
    data_length[FORCE_ELEMENT_EDGE_WATER] = 3;
  // variable length: legacy GNU layout (rho g dirx [diry dirz]) or the
  // single Professional switch force_edge_water index -yes (auto
  // hydrostatic; manual 6.489). The parser stores -yes as the negative
  // YES enum value (see input.cc).
  fixed_length[FORCE_ELEMENT_EDGE_WATER] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER] = FORCE;

  type[FORCE_ELEMENT_EDGE_WATER_ELEMENT] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_ELEMENT] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_ELEMENT] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_WATER_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_FACTOR] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_FACTOR] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_NODE] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_NODE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_NODE] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_NODE] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_NODE] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_GEOMETRY] = INTEGER;
  data_length[FORCE_ELEMENT_EDGE_WATER_GEOMETRY] = 2;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_GEOMETRY] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_GEOMETRY] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_GEOMETRY] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_EDGE_WATER_TIME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_EDGE_WATER_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_EDGE_WATER_TIME] = 0;
  data_class[FORCE_ELEMENT_EDGE_WATER_TIME] = FORCE;
  data_required[FORCE_ELEMENT_EDGE_WATER_TIME] = FORCE_ELEMENT_EDGE_WATER;

  type[FORCE_ELEMENT_VOLUME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_VOLUME] = ini.nprinc;
  version_all[FORCE_ELEMENT_VOLUME] = 1;
  data_class[FORCE_ELEMENT_VOLUME] = FORCE;

  type[FORCE_ELEMENT_VOLUME_ELEMENT] = INTEGER;
  data_length[FORCE_ELEMENT_VOLUME_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_ELEMENT] = 0;
  data_class[FORCE_ELEMENT_VOLUME_ELEMENT] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_ELEMENT] = FORCE_ELEMENT_VOLUME;

  type[FORCE_ELEMENT_VOLUME_ELEMENT_GROUP] = INTEGER;
  data_length[FORCE_ELEMENT_VOLUME_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_ELEMENT_GROUP] = 0;
  data_class[FORCE_ELEMENT_VOLUME_ELEMENT_GROUP] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_ELEMENT_GROUP] = FORCE_ELEMENT_VOLUME;

  type[FORCE_ELEMENT_VOLUME_FACTOR] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_VOLUME_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_FACTOR] = 0;
  data_class[FORCE_ELEMENT_VOLUME_FACTOR] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_FACTOR] = FORCE_ELEMENT_VOLUME;

  type[FORCE_ELEMENT_VOLUME_GEOMETRY] = INTEGER;
  data_length[FORCE_ELEMENT_VOLUME_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_GEOMETRY] = 0;
  data_class[FORCE_ELEMENT_VOLUME_GEOMETRY] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_GEOMETRY] = FORCE_ELEMENT_VOLUME;

  type[FORCE_ELEMENT_VOLUME_SINE] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_VOLUME_SINE] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_SINE] = 0;
  data_class[FORCE_ELEMENT_VOLUME_SINE] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_SINE] = FORCE_ELEMENT_VOLUME;

  type[FORCE_ELEMENT_VOLUME_TIME] = DOUBLE_PRECISION;
  data_length[FORCE_ELEMENT_VOLUME_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_ELEMENT_VOLUME_TIME] = 0;
  data_class[FORCE_ELEMENT_VOLUME_TIME] = FORCE;
  data_required[FORCE_ELEMENT_VOLUME_TIME] = FORCE_ELEMENT_VOLUME;

  type[FORCE_GRAVITY] = DOUBLE_PRECISION;
  data_length[FORCE_GRAVITY] = ini.ndim;
  no_index[FORCE_GRAVITY] = 1;
  data_class[FORCE_GRAVITY] = FORCE_GRAVITY;

  type[FORCE_GRAVITY_TIME] = DOUBLE_PRECISION;
  no_index[FORCE_GRAVITY_TIME] = 1;
  data_length[FORCE_GRAVITY_TIME] = DATA_ITEM_SIZE;
  fixed_length[FORCE_GRAVITY_TIME] = 0;
  data_class[FORCE_GRAVITY_TIME] = FORCE_GRAVITY;

  // force_gravity_geometry geometry_item_name geometry_item_index (manual
  // 6.499): only elements with all nodes inside get the gravity (F5 T5 U5)

  type[FORCE_GRAVITY_GEOMETRY] = INTEGER;
  no_index[FORCE_GRAVITY_GEOMETRY] = 1;
  data_length[FORCE_GRAVITY_GEOMETRY] = 2;
  data_class[FORCE_GRAVITY_GEOMETRY] = FORCE_GRAVITY;

  type[FORCE_POINT] = DOUBLE_PRECISION;
  data_length[FORCE_POINT] = ini.ndim + MUKNWN;
  fixed_length[FORCE_POINT] = 0;
  data_class[FORCE_POINT] = FORCE_POINT;
  data_required[FORCE_GRAVITY_TIME] = FORCE_GRAVITY;
  data_required[FORCE_GRAVITY_GEOMETRY] = FORCE_GRAVITY;

  type[GEOMETRY_BOUNDA_FACTOR] = DOUBLE_PRECISION;
  data_length[GEOMETRY_BOUNDA_FACTOR] = 3;
  fixed_length[GEOMETRY_BOUNDA_FACTOR] = 0;
  data_class[GEOMETRY_BOUNDA_FACTOR] = GEOMETRY;

  type[GEOMETRY_BOUNDA_SINE_X] = DOUBLE_PRECISION;
  data_length[GEOMETRY_BOUNDA_SINE_X] = 2;
  data_class[GEOMETRY_BOUNDA_SINE_X] = GEOMETRY;

  type[GEOMETRY_BOUNDA_SINE_Y] = DOUBLE_PRECISION;
  data_length[GEOMETRY_BOUNDA_SINE_Y] = 2;
  data_class[GEOMETRY_BOUNDA_SINE_Y] = GEOMETRY;

  type[GEOMETRY_BOUNDA_SINE_Z] = DOUBLE_PRECISION;
  data_length[GEOMETRY_BOUNDA_SINE_Z] = 2;
  data_class[GEOMETRY_BOUNDA_SINE_Z] = GEOMETRY;

  type[GEOMETRY_BRICK] = DOUBLE_PRECISION;
  data_length[GEOMETRY_BRICK] = 2*MDIM+1;
  data_class[GEOMETRY_BRICK] = GEOMETRY;

  type[GEOMETRY_CIRCLE] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CIRCLE] = ini.ndim+2;
  data_class[GEOMETRY_CIRCLE] = GEOMETRY;

  type[GEOMETRY_CIRCLE_SEGMENT] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CIRCLE_SEGMENT] = ini.ndim+1+ini.ndim+1;
  data_class[GEOMETRY_CIRCLE_SEGMENT] = GEOMETRY;

  type[GEOMETRY_CIRCLE_SMALLSEGMENT] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CIRCLE_SMALLSEGMENT] = ini.ndim+1+2*ini.ndim+1;
  data_class[GEOMETRY_CIRCLE_SMALLSEGMENT] = GEOMETRY;

  type[GEOMETRY_ELLIPSE] = DOUBLE_PRECISION;
  data_length[GEOMETRY_ELLIPSE] = ini.ndim+3;
  data_class[GEOMETRY_ELLIPSE] = GEOMETRY;

  type[GEOMETRY_CYLINDER] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CYLINDER] = 8;
  data_class[GEOMETRY_CYLINDER] = GEOMETRY;

  type[GEOMETRY_CYLINDER_SEGMENT] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CYLINDER_SEGMENT] = ini.ndim+ini.ndim+1+ini.ndim+1;
  data_class[GEOMETRY_CYLINDER_SEGMENT] = GEOMETRY;

  type[GEOMETRY_LINE] = DOUBLE_PRECISION;
  data_length[GEOMETRY_LINE] = 2*ini.ndim+1;
  data_class[GEOMETRY_LINE] = GEOMETRY;

  // geometry_list (manual Professional 6.531 / 9.5): a list of node
  // numbers usable as geometry entity (-geometry_list index)

  type[GEOMETRY_LIST] = INTEGER;
  data_length[GEOMETRY_LIST] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_LIST] = 0;
  data_class[GEOMETRY_LIST] = GEOMETRY;

  type[GEOMETRY_NUMBER] = INTEGER;
  data_length[GEOMETRY_NUMBER] = 1;
  data_class[GEOMETRY_NUMBER] = GEOMETRY;

  type[GEOMETRY_POINT] = DOUBLE_PRECISION;
  data_length[GEOMETRY_POINT] = ini.ndim+1;
  data_class[GEOMETRY_POINT] = GEOMETRY;

  type[GEOMETRY_POLYNOMIAL] = DOUBLE_PRECISION;
  data_length[GEOMETRY_POLYNOMIAL] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_POLYNOMIAL] = 0;
  data_class[GEOMETRY_POLYNOMIAL] = GEOMETRY;

  type[GEOMETRY_QUADRILATERAL] = DOUBLE_PRECISION;
  data_length[GEOMETRY_QUADRILATERAL] = 4*ini.ndim+1;
  data_class[GEOMETRY_QUADRILATERAL] = GEOMETRY;

  type[GEOMETRY_SET] = INTEGER;
  data_length[GEOMETRY_SET] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_SET] = 0;
  data_class[GEOMETRY_SET] = GEOMETRY;

  type[GEOMETRY_SPHERE] = DOUBLE_PRECISION;
  data_length[GEOMETRY_SPHERE] = ini.ndim+2;
  data_class[GEOMETRY_SPHERE] = GEOMETRY;

  type[GEOMETRY_SPHERE_SEGMENT] = DOUBLE_PRECISION;
  data_length[GEOMETRY_SPHERE_SEGMENT] = ini.ndim+1+ini.ndim+1;
  data_class[GEOMETRY_SPHERE_SEGMENT] = GEOMETRY;

  type[GEOMETRY_TRIANGLE] = DOUBLE_PRECISION;
  data_length[GEOMETRY_TRIANGLE] = 3*ini.ndim+1;
  data_class[GEOMETRY_TRIANGLE] = GEOMETRY;

  type[GEOMETRY_TRIANGLE_EPSISO] = DOUBLE_PRECISION;
  data_length[GEOMETRY_TRIANGLE_EPSISO] = 1;
  data_class[GEOMETRY_TRIANGLE_EPSISO] = GEOMETRY;

  type[GLOBAL_ELEMENTS] = INTEGER;
  data_length[GLOBAL_ELEMENTS] = 1;
  data_class[GLOBAL_ELEMENTS] = GLOBAL_ELEMENTS;
  no_index[GLOBAL_ELEMENTS] = 1;
  print_only[GLOBAL_ELEMENTS] = 1;

  type[GLOBAL_MASS] = DOUBLE_PRECISION;
  data_length[GLOBAL_MASS] = 1;
  data_class[GLOBAL_MASS] = GLOBAL_MASS;
  no_index[GLOBAL_MASS] = 1;
  print_only[GLOBAL_MASS] = 1;

  type[GLOBAL_NODES] = INTEGER;
  data_length[GLOBAL_NODES] = 1;
  data_class[GLOBAL_NODES] = GLOBAL_NODES;
  no_index[GLOBAL_NODES] = 1;
  print_only[GLOBAL_NODES] = 1;

  type[GLOBAL_POINT_MATERI_DIFFUSION_LOST] = INTEGER;
  data_length[GLOBAL_POINT_MATERI_DIFFUSION_LOST] = 1;
  no_index[GLOBAL_POINT_MATERI_DIFFUSION_LOST] = 1;

  type[GLOBAL_POINT_MATERI_DIFFUSION_TOTAL] = INTEGER;
  data_length[GLOBAL_POINT_MATERI_DIFFUSION_TOTAL] = 1;
  no_index[GLOBAL_POINT_MATERI_DIFFUSION_TOTAL] = 1;

  type[GLOBAL_SOLVER_ITERATIONS] = INTEGER;
  data_length[GLOBAL_SOLVER_ITERATIONS] = 1;
  data_class[GLOBAL_SOLVER_ITERATIONS] = GLOBAL_SOLVER_ITERATIONS;
  no_index[GLOBAL_SOLVER_ITERATIONS] = 1;
  print_only[GLOBAL_SOLVER_ITERATIONS] = 1;

  type[GLOBAL_SOLVER_ERROR] = DOUBLE_PRECISION;
  data_length[GLOBAL_SOLVER_ERROR] = 1;
  data_class[GLOBAL_SOLVER_ERROR] = GLOBAL_SOLVER_ERROR;
  no_index[GLOBAL_SOLVER_ERROR] = 1;
  print_only[GLOBAL_SOLVER_ERROR] = 1;

  type[GLOBAL_STRAINENERGY] = DOUBLE_PRECISION;
  data_length[GLOBAL_STRAINENERGY] = 1;
  data_class[GLOBAL_STRAINENERGY] = GLOBAL_STRAINENERGY;
  no_index[GLOBAL_STRAINENERGY] = 1;
  print_only[GLOBAL_STRAINENERGY] = 1;

  type[GLOBAL_UNKNOWN_AVERAGE] = DOUBLE_PRECISION;
  data_length[GLOBAL_UNKNOWN_AVERAGE] = ini.nuknwn;
  data_class[GLOBAL_UNKNOWN_AVERAGE] = GLOBAL_UNKNOWN_AVERAGE;
  no_index[GLOBAL_UNKNOWN_AVERAGE] = 1;
  print_only[GLOBAL_UNKNOWN_AVERAGE] = 1;

  type[GLOBAL_UNKNOWN_MIN] = DOUBLE_PRECISION;
  data_length[GLOBAL_UNKNOWN_MIN] = ini.nuknwn;
  data_class[GLOBAL_UNKNOWN_MIN] = GLOBAL_UNKNOWN_MIN;
  no_index[GLOBAL_UNKNOWN_MIN] = 1;
  print_only[GLOBAL_UNKNOWN_MIN] = 1;

  type[GLOBAL_UNKNOWN_MAX] = DOUBLE_PRECISION;
  data_length[GLOBAL_UNKNOWN_MAX] = ini.nuknwn;
  data_class[GLOBAL_UNKNOWN_MAX] = GLOBAL_UNKNOWN_MAX;
  no_index[GLOBAL_UNKNOWN_MAX] = 1;
  print_only[GLOBAL_UNKNOWN_MAX] = 1;

  type[GLOBAL_UNKNOWN_NUMBER] = INTEGER;
  data_length[GLOBAL_UNKNOWN_NUMBER] = 1;
  data_class[GLOBAL_UNKNOWN_NUMBER] = GLOBAL_UNKNOWN_NUMBER;
  no_index[GLOBAL_UNKNOWN_NUMBER] = 1;
  print_only[GLOBAL_UNKNOWN_NUMBER] = 1;

  type[GLOBAL_UNKNOWN_SUM] = DOUBLE_PRECISION;
  data_length[GLOBAL_UNKNOWN_SUM] = ini.nuknwn;
  data_class[GLOBAL_UNKNOWN_SUM] = GLOBAL_UNKNOWN_SUM;
  no_index[GLOBAL_UNKNOWN_SUM] = 1;
  print_only[GLOBAL_UNKNOWN_SUM] = 1;

  type[GLOBAL_VOLUME] = DOUBLE_PRECISION;
  data_length[GLOBAL_VOLUME] = 1;
  data_class[GLOBAL_VOLUME] = GLOBAL_VOLUME;
  no_index[GLOBAL_VOLUME] = 1;
  print_only[GLOBAL_VOLUME] = 1;

  type[GROUNDFLOW_ADDTOPRESSURE] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_ADDTOPRESSURE] = 1;
  no_index[GROUNDFLOW_ADDTOPRESSURE] = 1;
  data_class[GROUNDFLOW_ADDTOPRESSURE] = GROUNDFLOW;

  type[GROUNDFLOW_CONSOLIDATION_APPLY] = INTEGER;
  data_length[GROUNDFLOW_CONSOLIDATION_APPLY] = 1;
  no_index[GROUNDFLOW_CONSOLIDATION_APPLY] = 1;
  data_class[GROUNDFLOW_CONSOLIDATION_APPLY] = GROUNDFLOW;

  type[GROUNDFLOW_DENSITY] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_DENSITY] = 1;
  no_index[GROUNDFLOW_DENSITY] = 1;
  data_class[GROUNDFLOW_DENSITY] = GROUNDFLOW;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL] = 1;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL] = GROUNDFLOW;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR] = GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY] = 2;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_NODE] = INTEGER;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_NODE] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_NODE] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_NODE] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_SINE] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_SINE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_SINE] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_SINE] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_SINE] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_FLUX_EDGE_NORMAL_TIME] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_FLUX_EDGE_NORMAL_TIME] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_FLUX_EDGE_NORMAL_TIME] = 0;
  data_class[GROUNDFLOW_FLUX_EDGE_NORMAL_TIME] = GROUNDFLOW;
  data_required[GROUNDFLOW_FLUX_EDGE_NORMAL_TIME] = GROUNDFLOW_FLUX_EDGE_NORMAL;

  type[GROUNDFLOW_NONSATURATED_APPLY] = INTEGER;
  data_length[GROUNDFLOW_NONSATURATED_APPLY] = 1;
  no_index[GROUNDFLOW_NONSATURATED_APPLY] = 1;
  data_class[GROUNDFLOW_NONSATURATED_APPLY] = GROUNDFLOW;

  type[GROUNDFLOW_PHREATICLEVEL] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_PHREATICLEVEL] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL] = 0;
  no_index[GROUNDFLOW_PHREATICLEVEL] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL] = GROUNDFLOW;

  type[GROUNDFLOW_PHREATICLEVEL_N] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_N] = 2;
  no_index[GROUNDFLOW_PHREATICLEVEL_N] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL_N] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_N] = GROUNDFLOW_PHREATICLEVEL;

  type[GROUNDFLOW_PHREATICLEVEL_BOUNDA] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_BOUNDA] = 1;
  no_index[GROUNDFLOW_PHREATICLEVEL_BOUNDA] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL_BOUNDA] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_BOUNDA] = GROUNDFLOW_PHREATICLEVEL;

  // groundflow_phreatic_only (manual 6.581), F5 T5 U3a.

  type[GROUNDFLOW_PHREATIC_ONLY] = INTEGER;
  data_length[GROUNDFLOW_PHREATIC_ONLY] = 1;
  no_index[GROUNDFLOW_PHREATIC_ONLY] = 1;
  data_class[GROUNDFLOW_PHREATIC_ONLY] = GROUNDFLOW;

  // groundflow_phreatic_project (manual 6.582), F5 T5 U3b.

  type[GROUNDFLOW_PHREATIC_PROJECT] = INTEGER;
  data_length[GROUNDFLOW_PHREATIC_PROJECT] = 1;
  no_index[GROUNDFLOW_PHREATIC_PROJECT] = 1;
  data_class[GROUNDFLOW_PHREATIC_PROJECT] = GROUNDFLOW;

  type[GROUNDFLOW_PHREATICLEVEL_MINIMUM] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_PHREATICLEVEL_MINIMUM] = 1;
  no_index[GROUNDFLOW_PHREATICLEVEL_MINIMUM] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL_MINIMUM] = GROUNDFLOW;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE] = 0;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE] = GROUNDFLOW;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT] = 0;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY] = 0;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GEOMETRY] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP] = 0;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_ELEMENT_GROUP] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N] = 2;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_N] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE] = 0;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_NODE] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  type[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_STATIC] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_STATIC] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_STATIC] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_MULTIPLE_STATIC] = GROUNDFLOW_PHREATICLEVEL_MULTIPLE;

  // Professional groundflow_phreatic_level_static (manual 6.57x, single
  // level): total pressures at the phreatic-level nodes are set to the
  // static pressure (record of the corpus excavate1; consumed by the
  // groundflow family).

  type[GROUNDFLOW_PHREATICLEVEL_STATIC] = INTEGER;
  data_length[GROUNDFLOW_PHREATICLEVEL_STATIC] = 1;
  no_index[GROUNDFLOW_PHREATICLEVEL_STATIC] = 1;
  data_class[GROUNDFLOW_PHREATICLEVEL_STATIC] = GROUNDFLOW;
  data_required[GROUNDFLOW_PHREATICLEVEL_STATIC] = GROUNDFLOW_PHREATICLEVEL;

  type[GROUNDFLOW_PRESSURE_ATMOSPHERIC] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_PRESSURE_ATMOSPHERIC] = 1;
  no_index[GROUNDFLOW_PRESSURE_ATMOSPHERIC] = 1;
  data_class[GROUNDFLOW_PRESSURE_ATMOSPHERIC] = GROUNDFLOW;

  type[GROUNDFLOW_PRESSURE_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_PRESSURE_FACTOR] = 1;
  no_index[GROUNDFLOW_PRESSURE_FACTOR] = 1;
  data_class[GROUNDFLOW_PRESSURE_FACTOR] = GROUNDFLOW;

  type[GROUNDFLOW_SATURATION] = INTEGER;
  data_length[GROUNDFLOW_SATURATION] = 1;
  no_index[GROUNDFLOW_SATURATION] = 1;
  data_class[GROUNDFLOW_SATURATION] = GROUNDFLOW;

  type[GROUNDFLOW_SEEPAGE_EPS] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_SEEPAGE_EPS] = 1;
  no_index[GROUNDFLOW_SEEPAGE_EPS] = 1;
  data_class[GROUNDFLOW_SEEPAGE_EPS] = GROUNDFLOW;

  type[GROUNDFLOW_SEEPAGE_GEOMETRY] = INTEGER;
  data_length[GROUNDFLOW_SEEPAGE_GEOMETRY] = 2;
  data_class[GROUNDFLOW_SEEPAGE_GEOMETRY] = GROUNDFLOW;

  type[GROUNDFLOW_SEEPAGE_NODE] = INTEGER;
  data_length[GROUNDFLOW_SEEPAGE_NODE] = DATA_ITEM_SIZE;
  fixed_length[GROUNDFLOW_SEEPAGE_NODE] = 0;
  data_class[GROUNDFLOW_SEEPAGE_NODE] = GROUNDFLOW;

  type[GROUNDFLOW_TOTAL_PRESSURE_LIMIT] = DOUBLE_PRECISION;
  data_length[GROUNDFLOW_TOTAL_PRESSURE_LIMIT] = 1;
  no_index[GROUNDFLOW_TOTAL_PRESSURE_LIMIT] = 1;
  data_class[GROUNDFLOW_TOTAL_PRESSURE_LIMIT] = GROUNDFLOW;

  // group_dof_initial, _specific_number, _specific_value (manual 6.609 -
  // 6.611, F5 T5 U4): the element_dof_initial records for every element
  // of the group (index = element group); the element records win.

  type[GROUP_DOF_INITIAL] = DOUBLE_PRECISION;
  data_length[GROUP_DOF_INITIAL] = DATA_ITEM_SIZE;
  fixed_length[GROUP_DOF_INITIAL] = 0;
  data_class[GROUP_DOF_INITIAL] = GROUP_DOF_INITIAL;
  data_required[GROUP_DOF_INITIAL] = GROUP_TYPE;

  type[GROUP_DOF_INITIAL_SPECIFIC_NUMBER] = INTEGER;
  data_length[GROUP_DOF_INITIAL_SPECIFIC_NUMBER] = 1;
  fixed_length[GROUP_DOF_INITIAL_SPECIFIC_NUMBER] = 1;
  data_class[GROUP_DOF_INITIAL_SPECIFIC_NUMBER] = GROUP_DOF_INITIAL;
  data_required[GROUP_DOF_INITIAL_SPECIFIC_NUMBER] = GROUP_TYPE;

  type[GROUP_DOF_INITIAL_SPECIFIC_VALUE] = DOUBLE_PRECISION;
  data_length[GROUP_DOF_INITIAL_SPECIFIC_VALUE] = 1+MDIM;
  fixed_length[GROUP_DOF_INITIAL_SPECIFIC_VALUE] = 0;
  data_class[GROUP_DOF_INITIAL_SPECIFIC_VALUE] = GROUP_DOF_INITIAL;
  data_required[GROUP_DOF_INITIAL_SPECIFIC_VALUE] = GROUP_TYPE;

  type[GROUP_AXISYMMETRIC] = INTEGER;
  data_length[GROUP_AXISYMMETRIC] = 1;
  data_class[GROUP_AXISYMMETRIC] = GROUP_AXISYMMETRIC;
  data_required[GROUP_AXISYMMETRIC] = GROUP_TYPE;

  type[GROUP_BEAM_INERTIA] = DOUBLE_PRECISION;
  // manual Professional 6.590: index Iyy Izz J (3 values). The GNU beam
  // (2D x-y bending about the local z axis) consumes Izz = value 2; the
  // legacy GNU single-value form (1 value, used as Izz) is still read.
  data_length[GROUP_BEAM_INERTIA] = 3;
  fixed_length[GROUP_BEAM_INERTIA] = 0;
  data_class[GROUP_BEAM_INERTIA] = BEAM;
  data_required[GROUP_BEAM_INERTIA] = GROUP_TYPE;

  type[GROUP_BEAM_MEMORY] = INTEGER;
  data_length[GROUP_BEAM_MEMORY] = 1;
  data_class[GROUP_BEAM_MEMORY] = BEAM;
  data_required[GROUP_BEAM_MEMORY] = GROUP_TYPE;

  type[GROUP_BEAM_PLANE] = INTEGER;
  data_length[GROUP_BEAM_PLANE] = 2;
  data_class[GROUP_BEAM_PLANE] = BEAM;
  data_required[GROUP_BEAM_PLANE] = GROUP_TYPE;

  // group_beam_direction_z (manual Professional 6.593) and group_beam_
  // direction_z_reference_point (6.594): local beam z direction of the
  // group, or the point the local z axis points to (F5 T2 V4c, beam.cc).

  type[GROUP_BEAM_DIRECTION_Z] = DOUBLE_PRECISION;
  data_length[GROUP_BEAM_DIRECTION_Z] = 3;
  data_class[GROUP_BEAM_DIRECTION_Z] = BEAM;
  data_required[GROUP_BEAM_DIRECTION_Z] = GROUP_TYPE;

  type[GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT] = DOUBLE_PRECISION;
  data_length[GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT] = 3;
  data_class[GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT] = BEAM;
  data_required[GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT] = GROUP_TYPE;

  type[GROUP_BEAM_YOUNG] = DOUBLE_PRECISION;
  data_length[GROUP_BEAM_YOUNG] = 1;
  data_class[GROUP_BEAM_YOUNG] = BEAM;
  data_required[GROUP_BEAM_YOUNG] = GROUP_TYPE;

  type[GROUP_CONDIF_ABSORPTION] = DOUBLE_PRECISION;
  data_length[GROUP_CONDIF_ABSORPTION] = 1;
  data_class[GROUP_CONDIF_ABSORPTION] = CONDIF;
  data_required[GROUP_CONDIF_ABSORPTION] = GROUP_TYPE;

  type[GROUP_CONDIF_DENSITY] = DOUBLE_PRECISION;
  data_length[GROUP_CONDIF_DENSITY] = 1;
  data_class[GROUP_CONDIF_DENSITY] = CONDIF;
  data_required[GROUP_CONDIF_DENSITY] = GROUP_TYPE;

  type[GROUP_CONDIF_CAPACITY] = DOUBLE_PRECISION;
  data_length[GROUP_CONDIF_CAPACITY] = 1;
  data_class[GROUP_CONDIF_CAPACITY] = CONDIF;
  data_required[GROUP_CONDIF_CAPACITY] = GROUP_TYPE;

  type[GROUP_CONDIF_FLOW] = DOUBLE_PRECISION;
  data_length[GROUP_CONDIF_FLOW] = ini.ndim;
  data_class[GROUP_CONDIF_FLOW] = CONDIF;
  data_required[GROUP_CONDIF_FLOW] = GROUP_TYPE;

  type[GROUP_CONDIF_CONDUCTIVITY] = DOUBLE_PRECISION;
  data_length[GROUP_CONDIF_CONDUCTIVITY] = ini.ndim;
  data_class[GROUP_CONDIF_CONDUCTIVITY] = CONDIF;
  data_required[GROUP_CONDIF_CONDUCTIVITY] = GROUP_TYPE;
  // C29: variable length 1..ndim (manual Professional 6.599 kx ky kz):
  // one value is isotropic, otherwise one value per global direction
  // (diagonal conductivity; see condif_conductivity_get())
  fixed_length[GROUP_CONDIF_CONDUCTIVITY] = 0;

  type[GROUP_CONTACTSPRING_COHESION] = DOUBLE_PRECISION;
  data_length[GROUP_CONTACTSPRING_COHESION] = 1;
  data_class[GROUP_CONTACTSPRING_COHESION] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_COHESION] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_DIRECTION] = DOUBLE_PRECISION;
  data_length[GROUP_CONTACTSPRING_DIRECTION] = MDIM;
  data_class[GROUP_CONTACTSPRING_DIRECTION] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_DIRECTION] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC] = INTEGER;
  data_length[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC] = 1;
  data_class[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC] = GROUP_TYPE;

  // manual 6.606: which coordinate components the automatic direction
  // may have (switch_x switch_y switch_z, default all -yes)

  type[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES] = INTEGER;
  data_length[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES] = MDIM;
  data_class[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_DIRECTION_AUTOMATIC_PLANES] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_FRICTION] = DOUBLE_PRECISION;
  data_length[GROUP_CONTACTSPRING_FRICTION] = 1;
  data_class[GROUP_CONTACTSPRING_FRICTION] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_FRICTION] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_FRICTION_AUTOMATIC] = INTEGER;
  data_length[GROUP_CONTACTSPRING_FRICTION_AUTOMATIC] = 1;
  data_class[GROUP_CONTACTSPRING_FRICTION_AUTOMATIC] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_FRICTION_AUTOMATIC] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_MEMORY] = INTEGER;
  data_length[GROUP_CONTACTSPRING_MEMORY] = 1;
  data_class[GROUP_CONTACTSPRING_MEMORY] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_MEMORY] = GROUP_TYPE;

  type[GROUP_CONTACTSPRING_STIFFNESS] = DOUBLE_PRECISION;
  data_length[GROUP_CONTACTSPRING_STIFFNESS] = 2;
  data_class[GROUP_CONTACTSPRING_STIFFNESS] = CONTACTSPRING;
  data_required[GROUP_CONTACTSPRING_STIFFNESS] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_CAPACITY] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_CAPACITY] = 1;
  data_class[GROUP_GROUNDFLOW_CAPACITY] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_CAPACITY] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_METHOD] = INTEGER;
  data_length[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_METHOD] = 1;
  data_class[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_METHOD] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_METHOD] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS] = DATA_ITEM_SIZE;
  data_class[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS] = GROUP_TYPE;
  fixed_length[GROUP_GROUNDFLOW_CAPACITY_NONLINEAR_PARAMETERS] = 0;

  type[GROUP_GROUNDFLOW_CONSOLIDATION_APPLY] = INTEGER;
  data_length[GROUP_GROUNDFLOW_CONSOLIDATION_APPLY] = 1;
  data_class[GROUP_GROUNDFLOW_CONSOLIDATION_APPLY] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_CONSOLIDATION_APPLY] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_MATERIDIVERGENCE] = INTEGER;
  data_length[GROUP_GROUNDFLOW_MATERIDIVERGENCE] = 1;
  data_class[GROUP_GROUNDFLOW_MATERIDIVERGENCE] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_MATERIDIVERGENCE] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY] = 1;
  data_class[GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_NONSATURATED_EPS_PERMEABILITY] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN] = 5;
  data_class[GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_PERMEABILITY] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_PERMEABILITY] = ini.ndim;
  data_class[GROUP_GROUNDFLOW_PERMEABILITY] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_PERMEABILITY] = GROUP_TYPE;
  // variable length 1..ndim: a single value is used in each space
  // direction (manual Professional 6.618)
  fixed_length[GROUP_GROUNDFLOW_PERMEABILITY] = 0;

  type[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_METHOD] = INTEGER;
  data_length[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_METHOD] = 1;
  data_class[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_METHOD] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_METHOD] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS] = 1;
  data_class[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS] = 5;
  data_class[GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS] = GROUP_TYPE;
  fixed_length[GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS] = 0;

  type[GROUP_GROUNDFLOW_POROSITY] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_POROSITY] = 1;
  data_class[GROUP_GROUNDFLOW_POROSITY] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_POROSITY] = GROUP_TYPE;

  type[GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = 2;
  data_class[GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = GROUP_TYPE;

  type[GROUP_INTEGRATION_METHOD] = INTEGER;
  data_length[GROUP_INTEGRATION_METHOD] = 1;
  version_all[GROUP_INTEGRATION_METHOD] = 1;
  data_class[GROUP_INTEGRATION_METHOD] = GROUP_INTEGRATION_METHOD;
  data_required[GROUP_INTEGRATION_METHOD] = GROUP_TYPE;

  // C80 (F4 T6f, 2026-10-16): weighting factor f of the -reduced rule
  // (manual Professional 6.621: 1 = Lobatto, infinite = 1-point; default
  // 10 when absent, integration_reduced_factor() in polynom.cc).

  type[GROUP_INTEGRATION_METHOD_REDUCED_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_INTEGRATION_METHOD_REDUCED_FACTOR] = 1;
  version_all[GROUP_INTEGRATION_METHOD_REDUCED_FACTOR] = 1;
  data_class[GROUP_INTEGRATION_METHOD_REDUCED_FACTOR] =
    GROUP_INTEGRATION_METHOD;
  data_required[GROUP_INTEGRATION_METHOD_REDUCED_FACTOR] = GROUP_TYPE;

  type[GROUP_INTEGRATION_POINTS] = INTEGER;
  data_length[GROUP_INTEGRATION_POINTS] = 1;
  version_all[GROUP_INTEGRATION_POINTS] = 1;
  data_class[GROUP_INTEGRATION_POINTS] = GROUP_INTEGRATION_POINTS;
  data_required[GROUP_INTEGRATION_POINTS] = GROUP_TYPE;

  type[GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION] = INTEGER;
  data_length[GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION] = 1;
  version_all[GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION] = 1;
  data_class[GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION] = GROUP_TYPE;
  data_required[GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION] = GROUP_TYPE;

  type[GROUP_INTERFACE] = INTEGER;
  data_length[GROUP_INTERFACE] = 1;
  data_class[GROUP_INTERFACE] = GROUP_TYPE;
  data_required[GROUP_INTERFACE] = GROUP_TYPE;

  type[GROUP_INTERFACE_CONDIF_CONDUCTIVITY] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_CONDIF_CONDUCTIVITY] = 1;
  data_class[GROUP_INTERFACE_CONDIF_CONDUCTIVITY] = GROUP_INTERFACE;
  data_required[GROUP_INTERFACE_CONDIF_CONDUCTIVITY] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_EXPANSION_NORMAL] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_MATERI_EXPANSION_NORMAL] = 1;
  data_class[GROUP_INTERFACE_MATERI_EXPANSION_NORMAL] = GROUP_INTERFACE;
  data_required[GROUP_INTERFACE_MATERI_EXPANSION_NORMAL] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_TANGENTIAL_REFERENCE_POINT] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_TANGENTIAL_REFERENCE_POINT] = MDIM;
  data_class[GROUP_INTERFACE_TANGENTIAL_REFERENCE_POINT] = GROUP_INTERFACE;
  data_required[GROUP_INTERFACE_TANGENTIAL_REFERENCE_POINT] = GROUP_INTERFACE;

  // Sprint 13: the interface element print items + damping (the
  // Professional's interface tests)

  type[ELEMENT_INTERFACE_STRESS_AVERAGE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_STRESS_AVERAGE] = 3;
  version_all[ELEMENT_INTERFACE_STRESS_AVERAGE] = 1;
  print_only[ELEMENT_INTERFACE_STRESS_AVERAGE] = 1;
  data_class[ELEMENT_INTERFACE_STRESS_AVERAGE] = ELEMENT;
  data_required[ELEMENT_INTERFACE_STRESS_AVERAGE] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_STRESS_AVERAGE] = 0;

  type[ELEMENT_INTERFACE_INTPNT_STRESS] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_INTPNT_STRESS] = 12;
  version_all[ELEMENT_INTERFACE_INTPNT_STRESS] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_STRESS] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_STRESS] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_STRESS] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_STRESS] = 0;

  type[ELEMENT_INTERFACE_STRAIN_AVERAGE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_STRAIN_AVERAGE] = 3;
  version_all[ELEMENT_INTERFACE_STRAIN_AVERAGE] = 1;
  print_only[ELEMENT_INTERFACE_STRAIN_AVERAGE] = 1;
  data_class[ELEMENT_INTERFACE_STRAIN_AVERAGE] = ELEMENT;
  data_required[ELEMENT_INTERFACE_STRAIN_AVERAGE] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_STRAIN_AVERAGE] = 0;

  type[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = INTEGER;
  data_length[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = 4;
  version_all[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_MATERI_TENSION_STATUS] = 0;

  // manual Professional 6.430 / 6.431 (F5 T2 V4): per interface
  // integration point the normal, first and second tangential directions
  // (9 values) and the gap status (-opened / -closed)

  type[ELEMENT_INTERFACE_INTPNT_DIRECTION] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_INTPNT_DIRECTION] = 4*9;
  version_all[ELEMENT_INTERFACE_INTPNT_DIRECTION] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_DIRECTION] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_DIRECTION] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_DIRECTION] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_DIRECTION] = 0;

  type[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = INTEGER;
  data_length[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = 4;
  version_all[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_GAP_STATUS] = 0;

  // element_intpnt_dof (manual Professional 6.437, F5 T2 V5): the unknowns
  // per element in the element integration points (point-major, nuknwn
  // values per point, npoint*nuknwn written by elem()). This is the GNU
  // remembered integration-point state of options_element_dof /
  // global_element_dof_apply (the record named element_dof before V5).

  type[ELEMENT_INTPNT_DOF] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_DOF] = ini.npointmax*ini.nuknwn;
  fixed_length[ELEMENT_INTPNT_DOF] = 0;
  version_all[ELEMENT_INTPNT_DOF] = 1;
  data_class[ELEMENT_INTPNT_DOF] = ELEMENT;
  data_required[ELEMENT_INTPNT_DOF] = ELEMENT;

  type[ELEMENT_INTERFACE_INTPNT_STRAIN] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_INTPNT_STRAIN] = 12;
  version_all[ELEMENT_INTERFACE_INTPNT_STRAIN] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_STRAIN] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_STRAIN] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_STRAIN] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_STRAIN] = 0;

  // C152 (2026-12-03): GNU-only record, the relative displacement of the
  // LAST time step per integration point (normal, tangential / 2), which
  // element_interface_intpnt_strain held before it became accumulated as
  // in the Professional.

  type[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = 12;
  version_all[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = 1;
  print_only[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = 1;
  data_class[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = ELEMENT;
  data_required[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = ELEMENT;
  fixed_length[ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT] = 0;

  type[GROUP_INTERFACE_DAMPING] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_DAMPING] = 1;
  data_class[GROUP_INTERFACE_DAMPING] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_GAP] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_GAP] = 1;
  data_class[GROUP_INTERFACE_GAP] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_GAP] = GROUP_INTERFACE;

  type[INTERFACE_GAP_APPLY] = INTEGER;
  data_length[INTERFACE_GAP_APPLY] = 1;
  data_class[INTERFACE_GAP_APPLY] = CONTROL;
  no_index[INTERFACE_GAP_APPLY] = 1;

  type[GROUP_INTERFACE_GROUNDFLOW_CAPACITY] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_GROUNDFLOW_CAPACITY] = 1;
  data_class[GROUP_INTERFACE_GROUNDFLOW_CAPACITY] = GROUNDFLOW;
  data_required[GROUP_INTERFACE_GROUNDFLOW_CAPACITY] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_GROUNDFLOW_PERMEABILITY] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_GROUNDFLOW_PERMEABILITY] = 1;
  data_class[GROUP_INTERFACE_GROUNDFLOW_PERMEABILITY] = GROUNDFLOW;
  data_required[GROUP_INTERFACE_GROUNDFLOW_PERMEABILITY] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = 2;
  data_class[GROUP_INTERFACE_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = GROUNDFLOW;
  data_required[GROUP_INTERFACE_GROUNDFLOW_TOTAL_PRESSURE_TENSION] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = 3;
  // variable-length: 2 values in 2D (kn, kt), 3 in 3D (kn, kt1, kt2)
  data_length[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = DATA_ITEM_SIZE;
  fixed_length[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = 0;
  data_class[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_MEMORY] = INTEGER;
  data_length[GROUP_INTERFACE_MATERI_MEMORY] = 1;
  data_class[GROUP_INTERFACE_MATERI_MEMORY] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_MATERI_MEMORY] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT] = 3;
  data_class[GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_PLASTI_TENSION_DIRECT] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_MATERI_PLASTI_TENSION_DIRECT] = 1;
  data_class[GROUP_INTERFACE_MATERI_PLASTI_TENSION_DIRECT] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_MATERI_PLASTI_TENSION_DIRECT] = GROUP_INTERFACE;

  type[GROUP_INTERFACE_MATERI_RESIDUAL_STIFFNESS] = DOUBLE_PRECISION;
  data_length[GROUP_INTERFACE_MATERI_RESIDUAL_STIFFNESS] = 1;
  data_class[GROUP_INTERFACE_MATERI_RESIDUAL_STIFFNESS] = GROUP_TYPE;
  data_required[GROUP_INTERFACE_MATERI_RESIDUAL_STIFFNESS] = GROUP_INTERFACE;

  type[GROUP_MATERI_ELASTI_CAMCLAY_G] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_CAMCLAY_G] = 1;
  data_class[GROUP_MATERI_ELASTI_CAMCLAY_G] = MATERI;
  data_required[GROUP_MATERI_ELASTI_CAMCLAY_G] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_CAMCLAY_POISSON] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_CAMCLAY_POISSON] = 1;
  data_class[GROUP_MATERI_ELASTI_CAMCLAY_POISSON] = MATERI;
  data_required[GROUP_MATERI_ELASTI_CAMCLAY_POISSON] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN] = 1;
  data_class[GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN] = MATERI;
  data_required[GROUP_MATERI_ELASTI_CAMCLAY_PRESSURE_MIN] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_TSKH] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_TSKH] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_ELASTI_TSKH] = MATERI;
  fixed_length[GROUP_MATERI_ELASTI_TSKH] = 0;
  data_required[GROUP_MATERI_ELASTI_TSKH] = GROUP_TYPE;

  type[GROUP_MATERI_DAMAGE_MAZARS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_DAMAGE_MAZARS] = 6;
  data_required[GROUP_MATERI_DAMAGE_MAZARS] = GROUP_TYPE;

  type[GROUP_MATERI_DAMPING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_DAMPING] = 1;
  data_required[GROUP_MATERI_DAMPING] = GROUP_TYPE;

  type[GROUP_MATERI_DENSITY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_DENSITY] = 1;
  data_required[GROUP_MATERI_DENSITY] = GROUP_TYPE;

  type[GROUP_MATERI_DENSITY_GROUNDFLOW] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_DENSITY_GROUNDFLOW] = 2;
  data_required[GROUP_MATERI_DENSITY_GROUNDFLOW] = GROUP_TYPE;

  type[GROUP_MATERI_DAMPING_METHOD] = INTEGER;
  data_length[GROUP_MATERI_DAMPING_METHOD] = 1;
  data_required[GROUP_MATERI_DAMPING_METHOD] = GROUP_TYPE;

  type[GROUP_MATERI_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FACTOR] = 1;
  data_required[GROUP_MATERI_FACTOR] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_LIMIT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_LIMIT] = 1;
  data_class[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_LIMIT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_LIMIT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME] = 0;
  data_class[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_NAME] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES] = 0;
  data_class[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL_VALUES] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_COMPRESSIBILITY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_COMPRESSIBILITY] = 1;
  data_class[GROUP_MATERI_ELASTI_COMPRESSIBILITY] = MATERI;
  data_required[GROUP_MATERI_ELASTI_COMPRESSIBILITY] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_K0] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_K0] = 1;
  data_class[GROUP_MATERI_ELASTI_K0] = MATERI;
  data_required[GROUP_MATERI_ELASTI_K0] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_HARDSOIL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_HARDSOIL] = 7;
  data_class[GROUP_MATERI_ELASTI_HARDSOIL] = MATERI;
  data_required[GROUP_MATERI_ELASTI_HARDSOIL] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_LADE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_LADE] = 3;
  data_class[GROUP_MATERI_ELASTI_LADE] = MATERI;
  data_required[GROUP_MATERI_ELASTI_LADE] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_POISSON] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_POISSON] = 1;
  data_class[GROUP_MATERI_ELASTI_POISSON] = MATERI;
  data_required[GROUP_MATERI_ELASTI_POISSON] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_POISSON_POWER] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_POISSON_POWER] = 5;
  data_class[GROUP_MATERI_ELASTI_POISSON_POWER] = MATERI;
  data_required[GROUP_MATERI_ELASTI_POISSON_POWER] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_SHEAR_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_SHEAR_FACTOR] = 1;
  data_class[GROUP_MATERI_ELASTI_SHEAR_FACTOR] = MATERI;
  data_required[GROUP_MATERI_ELASTI_SHEAR_FACTOR] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_SMALLSTRAIN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_SMALLSTRAIN] = 6;
  data_class[GROUP_MATERI_ELASTI_SMALLSTRAIN] = MATERI;
  data_required[GROUP_MATERI_ELASTI_SMALLSTRAIN] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR] = 1;
  data_class[GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR] = MATERI;
  data_required[GROUP_MATERI_ELASTI_STRESS_PRESSURE_HISTORY_FACTOR] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY] = 8;
  data_class[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY] = MATERI;
  data_required[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY_GRAHOUL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY_GRAHOUL] = 1;
  data_class[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY_GRAHOUL] = MATERI;
  data_required[GROUP_MATERI_ELASTI_TRANSVERSE_ISOTROPY_GRAHOUL] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_ORDER] = INTEGER;
  data_length[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_ORDER] = 1;
  data_class[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_ORDER] = MATERI;
  data_required[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_ORDER] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_VOLUMETRIC_POISSON] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_VOLUMETRIC_POISSON] = 1;
  data_class[GROUP_MATERI_ELASTI_VOLUMETRIC_POISSON] = MATERI;
  data_required[GROUP_MATERI_ELASTI_VOLUMETRIC_POISSON] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES] = MATERI;
  fixed_length[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES] = 0;
  data_required[GROUP_MATERI_ELASTI_VOLUMETRIC_YOUNG_VALUES] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_YOUNG] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_YOUNG] = 1;
  data_class[GROUP_MATERI_ELASTI_YOUNG] = MATERI;
  data_required[GROUP_MATERI_ELASTI_YOUNG] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL] = MATERI;
  fixed_length[GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL] = 0;
  data_required[GROUP_MATERI_ELASTI_YOUNG_POLYNOMIAL] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_YOUNG_POWER] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_YOUNG_POWER] = 6;
  data_class[GROUP_MATERI_ELASTI_YOUNG_POWER] = MATERI;
  data_required[GROUP_MATERI_ELASTI_YOUNG_POWER] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS] = MATERI;
  fixed_length[GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS] = 0;
  data_required[GROUP_MATERI_ELASTI_YOUNG_STRAINSTRESS] = GROUP_TYPE;

  type[GROUP_MATERI_EXPANSION_LINEAR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_EXPANSION_LINEAR] = 1;
  data_class[GROUP_MATERI_EXPANSION_LINEAR] = MATERI;
  data_required[GROUP_MATERI_EXPANSION_LINEAR] = GROUP_TYPE;

  type[GROUP_MATERI_EXPANSION_VOLUME] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_EXPANSION_VOLUME] = 1;
  data_class[GROUP_MATERI_EXPANSION_VOLUME] = MATERI;
  data_required[GROUP_MATERI_EXPANSION_VOLUME] = GROUP_TYPE;

  type[GROUP_MATERI_FAILURE_CRUCHING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FAILURE_CRUCHING] = 2;
  data_class[GROUP_MATERI_FAILURE_CRUCHING] = MATERI;
  data_required[GROUP_MATERI_FAILURE_CRUCHING] = GROUP_TYPE;

  type[GROUP_MATERI_FAILURE_DAMAGE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FAILURE_DAMAGE] = 2;
  data_class[GROUP_MATERI_FAILURE_DAMAGE] = MATERI;
  data_required[GROUP_MATERI_FAILURE_DAMAGE] = GROUP_TYPE;

  type[GROUP_MATERI_FAILURE_PLASTI_KAPPA] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FAILURE_PLASTI_KAPPA] = 2;
  data_class[GROUP_MATERI_FAILURE_PLASTI_KAPPA] = MATERI;
  data_required[GROUP_MATERI_FAILURE_PLASTI_KAPPA] = GROUP_TYPE;

  type[GROUP_MATERI_FAILURE_RUPTURE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FAILURE_RUPTURE] = 2;
  data_class[GROUP_MATERI_FAILURE_RUPTURE] = MATERI;
  data_required[GROUP_MATERI_FAILURE_RUPTURE] = GROUP_TYPE;

  type[GROUP_MATERI_FAILURE_VOIDFRACTION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_FAILURE_VOIDFRACTION] = 2;
  data_class[GROUP_MATERI_FAILURE_VOIDFRACTION] = MATERI;
  data_required[GROUP_MATERI_FAILURE_VOIDFRACTION] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_BESSELING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_BESSELING] = 3;
  data_class[GROUP_MATERI_HYPER_BESSELING] = MATERI;
  data_required[GROUP_MATERI_HYPER_BESSELING] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_BLATZ_KO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_BLATZ_KO] = 2;
  data_class[GROUP_MATERI_HYPER_BLATZ_KO] = MATERI;
  data_required[GROUP_MATERI_HYPER_BLATZ_KO] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_MOONEY_RIVLIN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_MOONEY_RIVLIN] = 2;
  data_class[GROUP_MATERI_HYPER_MOONEY_RIVLIN] = MATERI;
  data_required[GROUP_MATERI_HYPER_MOONEY_RIVLIN] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_NEOHOOKEAN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_NEOHOOKEAN] = 1;
  data_class[GROUP_MATERI_HYPER_NEOHOOKEAN] = MATERI;
  data_required[GROUP_MATERI_HYPER_NEOHOOKEAN] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL] = MATERI;
  fixed_length[GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL] = 0;
  data_required[GROUP_MATERI_HYPER_REDUCEDPOLYNOMIAL] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_STIFFNESS] = INTEGER;
  data_length[GROUP_MATERI_HYPER_STIFFNESS] = 1;
  data_class[GROUP_MATERI_HYPER_STIFFNESS] = MATERI;
  data_required[GROUP_MATERI_HYPER_STIFFNESS] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR] = 1;
  data_class[GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR] = MATERI;
  data_required[GROUP_MATERI_HYPER_VOLUMETRIC_LINEAR] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN] = 2;
  data_class[GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN] = MATERI;
  data_required[GROUP_MATERI_HYPER_VOLUMETRIC_MURNAGHAN] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN] = 2;
  data_class[GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN] = MATERI;
  data_required[GROUP_MATERI_HYPER_VOLUMETRIC_OGDEN] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL] = MATERI;
  fixed_length[GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL] = 0;
  data_required[GROUP_MATERI_HYPER_VOLUMETRIC_POLYNOMIAL] = GROUP_TYPE;

  type[GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR] = 1;
  data_class[GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR] = MATERI;
  data_required[GROUP_MATERI_HYPER_VOLUMETRIC_SIMOTAYLOR] = GROUP_TYPE;

  type[GROUP_MATERI_MAXWELL_CHAIN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_MAXWELL_CHAIN] = ini.materi_maxwell_stress*2;
  data_class[GROUP_MATERI_MAXWELL_CHAIN] = MATERI;
  data_required[GROUP_MATERI_MAXWELL_CHAIN] = GROUP_TYPE;

  type[GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR] = ini.materi_maxwell_stress;
  data_class[GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR] = MATERI;
  data_required[GROUP_MATERI_MAXWELL_CHAIN_NONLINEAR] = GROUP_TYPE;

  type[GROUP_MATERI_MEMBRANE] = INTEGER;
  data_length[GROUP_MATERI_MEMBRANE] = 1;
  data_class[GROUP_MATERI_MEMBRANE] = MATERI;
  data_required[GROUP_MATERI_MEMBRANE] = GROUP_TYPE;

  type[GROUP_MATERI_MEMORY] = INTEGER;
  data_length[GROUP_MATERI_MEMORY] = 1;
  data_class[GROUP_MATERI_MEMORY] = MATERI;
  data_required[GROUP_MATERI_MEMORY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_AITSKH] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_AITSKH] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_PLASTI_AITSKH] = MATERI;
  fixed_length[GROUP_MATERI_PLASTI_AITSKH] = 0;
  data_required[GROUP_MATERI_PLASTI_AITSKH] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_BOUNDARY] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_BOUNDARY] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_PLASTI_BOUNDARY] = MATERI;
  fixed_length[GROUP_MATERI_PLASTI_BOUNDARY] = 0;
  data_required[GROUP_MATERI_PLASTI_BOUNDARY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_BOUNDARY_FACTOR] = DOUBLE_PRECISION;
  // C115 (2026-12-09): one factor per listed bounda index (manual 6.232;
  // Professional 02-08-2026), group.cc plasti_wall_factor()
  data_length[GROUP_MATERI_PLASTI_BOUNDARY_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_BOUNDARY_FACTOR] = 0;
  data_class[GROUP_MATERI_PLASTI_BOUNDARY_FACTOR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_BOUNDARY_FACTOR] = GROUP_TYPE;

  // F5 T3 C2: wall detection through mpc records (manual 6.733) and its
  // reduction factor (6.734); group.cc, plasti.cc, stress.cc

  type[GROUP_MATERI_PLASTI_MPC] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_MPC] = 1;
  data_class[GROUP_MATERI_PLASTI_MPC] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MPC] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MPC_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MPC_FACTOR] = 1;
  data_class[GROUP_MATERI_PLASTI_MPC_FACTOR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MPC_FACTOR] = GROUP_TYPE;

  // F5 T3 C3: shear stiffness fraction of plastic integration points in
  // the material matrix (manual 6.735); stress.cc set_stress

  type[GROUP_MATERI_PLASTI_RESIDUAL_STIFFNESS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_RESIDUAL_STIFFNESS] = 1;
  data_class[GROUP_MATERI_PLASTI_RESIDUAL_STIFFNESS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_RESIDUAL_STIFFNESS] = GROUP_TYPE;

  // F5 T3 D1: full linear stiffness C_ijkl (manual 6.642) and its local
  // axes (6.643); stress.cc set_stress

  type[GROUP_MATERI_ELASTI_C] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_C] = MDIM*MDIM*MDIM*MDIM;
  data_class[GROUP_MATERI_ELASTI_C] = MATERI;
  data_required[GROUP_MATERI_ELASTI_C] = GROUP_TYPE;

  type[GROUP_MATERI_ELASTI_C_DIRECTION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_C_DIRECTION] = MDIM*MDIM;
  data_class[GROUP_MATERI_ELASTI_C_DIRECTION] = MATERI;
  data_required[GROUP_MATERI_ELASTI_C_DIRECTION] = GROUP_TYPE;

  // F5 T3 D2: visco power data per plasticity model (manual 6.748,
  // 6.749); stress.cc set_stress

  type[GROUP_MATERI_PLASTI_VISCO_POWER_NAME] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_VISCO_POWER_NAME] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_VISCO_POWER_NAME] = 0;
  data_class[GROUP_MATERI_PLASTI_VISCO_POWER_NAME] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_POWER_NAME] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_POWER_VALUE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VISCO_POWER_VALUE] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_VISCO_POWER_VALUE] = 0;
  data_class[GROUP_MATERI_PLASTI_VISCO_POWER_VALUE] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_POWER_VALUE] = GROUP_TYPE;

  // manual Professional 6.722: -yes (default) linear void ratio change
  // from the trace of the deformation, -no exact from its determinant

  type[GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR] = GROUP_TYPE;

  // manual Professional 6.719: nu z of the Niemunis extension of the
  // von Wolffersdorff law (Niemunis 2003, eq. 4.183 and 4.221-4.223)

  type[GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS] = 2;
  data_class[GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS] = GROUP_TYPE;

  // manual Professional 6.720: phi nu Dr Iv ee0 pe0 lambda betaR kappa of
  // the Niemunis visco-hypoplastic law

  type[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO] = 9;
  data_class[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO] = GROUP_TYPE;

  // manual Professional 6.721: initial OCR of the Niemunis visco law

  type[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR] = GROUP_TYPE;

  // manual Professional 6.641: G0 alpha khat pr of the Borja Tamagnini
  // hyperelastic law (Borja, Tamagnini 1998, eq. 3.4-3.12)

  type[GROUP_MATERI_ELASTI_BORJA_TAMAGNINI] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_ELASTI_BORJA_TAMAGNINI] = 4;
  data_class[GROUP_MATERI_ELASTI_BORJA_TAMAGNINI] = MATERI;
  data_required[GROUP_MATERI_ELASTI_BORJA_TAMAGNINI] = GROUP_TYPE;

  // manual Professional 6.753-6.755: local stress components set to zero

  type[GROUP_MATERI_STRESS_NULL] = INTEGER;
  data_length[GROUP_MATERI_STRESS_NULL] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_STRESS_NULL] = 0;
  data_class[GROUP_MATERI_STRESS_NULL] = MATERI;
  data_required[GROUP_MATERI_STRESS_NULL] = GROUP_TYPE;

  type[GROUP_MATERI_STRESS_NULL_DIRECTION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_STRESS_NULL_DIRECTION] = MDIM*MDIM;
  data_class[GROUP_MATERI_STRESS_NULL_DIRECTION] = MATERI;
  data_required[GROUP_MATERI_STRESS_NULL_DIRECTION] = GROUP_TYPE;

  type[GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC] = INTEGER;
  data_length[GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC] = 1;
  data_class[GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC] = MATERI;
  data_required[GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC] = GROUP_TYPE;

  // manual Professional 6.662: user_young routine (user.cc)

  type[GROUP_MATERI_ELASTI_YOUNG_USER] = INTEGER;
  data_length[GROUP_MATERI_ELASTI_YOUNG_USER] = 1;
  data_class[GROUP_MATERI_ELASTI_YOUNG_USER] = MATERI;
  data_required[GROUP_MATERI_ELASTI_YOUNG_USER] = GROUP_TYPE;

  // manual Professional 6.671, 6.672: user_materi_history_variable

  type[GROUP_MATERI_HISTORY_VARIABLE_USER] = INTEGER;
  data_length[GROUP_MATERI_HISTORY_VARIABLE_USER] = 1;
  data_class[GROUP_MATERI_HISTORY_VARIABLE_USER] = MATERI;
  data_required[GROUP_MATERI_HISTORY_VARIABLE_USER] = GROUP_TYPE;

  type[GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS] = 0;
  data_class[GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS] = MATERI;
  data_required[GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS] = GROUP_TYPE;

  // manual Professional 6.758: PARDISO decomposition of umat systems;
  // accepted without effect (the GNU has no PARDISO solver)

  type[GROUP_MATERI_UMAT_PARDISO_DECOMPOSE] = INTEGER;
  data_length[GROUP_MATERI_UMAT_PARDISO_DECOMPOSE] = 1;
  data_class[GROUP_MATERI_UMAT_PARDISO_DECOMPOSE] = MATERI;
  data_required[GROUP_MATERI_UMAT_PARDISO_DECOMPOSE] = GROUP_TYPE;

  // F5 T4 U8: geometry_moving family (manual Professional 6.533-6.538)
  // and control_geometry_moving (6.135). A geometrical entity translates
  // through the mesh between start_time and end_time and excavates the
  // elements it passes (geometry_moving.cc). The entity record holds
  // one of -geometry_point / _triangle / _quadrilateral / _hexahedral /
  // _tetrahedral; _parameter the vertices (plus the radius of a point:
  // at most 8 vertices in 3D); _operat -translate; _operat_parameter the
  // velocity (ndim values); _operat_time start and end time; _n ntime and
  // nspace (default 100 5).

  type[GEOMETRY_MOVING] = INTEGER;
  data_length[GEOMETRY_MOVING] = 1;
  data_class[GEOMETRY_MOVING] = CONTROL;

  type[GEOMETRY_MOVING_PARAMETER] = DOUBLE_PRECISION;
  data_length[GEOMETRY_MOVING_PARAMETER] = 8*MDIM+1;
  fixed_length[GEOMETRY_MOVING_PARAMETER] = 0;
  data_class[GEOMETRY_MOVING_PARAMETER] = CONTROL;
  data_required[GEOMETRY_MOVING_PARAMETER] = GEOMETRY_MOVING;

  type[GEOMETRY_MOVING_OPERAT] = INTEGER;
  data_length[GEOMETRY_MOVING_OPERAT] = 1;
  data_class[GEOMETRY_MOVING_OPERAT] = CONTROL;
  data_required[GEOMETRY_MOVING_OPERAT] = GEOMETRY_MOVING;

  type[GEOMETRY_MOVING_OPERAT_PARAMETER] = DOUBLE_PRECISION;
  data_length[GEOMETRY_MOVING_OPERAT_PARAMETER] = MDIM;
  fixed_length[GEOMETRY_MOVING_OPERAT_PARAMETER] = 0;
  data_class[GEOMETRY_MOVING_OPERAT_PARAMETER] = CONTROL;
  data_required[GEOMETRY_MOVING_OPERAT_PARAMETER] = GEOMETRY_MOVING;

  type[GEOMETRY_MOVING_OPERAT_TIME] = DOUBLE_PRECISION;
  data_length[GEOMETRY_MOVING_OPERAT_TIME] = 2;
  data_class[GEOMETRY_MOVING_OPERAT_TIME] = CONTROL;
  data_required[GEOMETRY_MOVING_OPERAT_TIME] = GEOMETRY_MOVING;

  type[GEOMETRY_MOVING_N] = INTEGER;
  data_length[GEOMETRY_MOVING_N] = 2;
  data_class[GEOMETRY_MOVING_N] = CONTROL;
  data_required[GEOMETRY_MOVING_N] = GEOMETRY_MOVING;

  type[CONTROL_GEOMETRY_MOVING] = INTEGER;
  data_length[CONTROL_GEOMETRY_MOVING] = 1;
  data_class[CONTROL_GEOMETRY_MOVING] = CONTROL;

  // per-element result of control_geometry_moving -initialise (the
  // Professional 02-08-2026 prints the same four records): the
  // geometry_moving index, the excavated part, the first and last time
  // a sample point enters and the first and last time one leaves.

  type[ELEMENT_GEOMETRY_MOVING] = INTEGER;
  data_length[ELEMENT_GEOMETRY_MOVING] = 1;
  data_class[ELEMENT_GEOMETRY_MOVING] = ELEMENT;
  data_required[ELEMENT_GEOMETRY_MOVING] = ELEMENT;

  type[ELEMENT_GEOMETRY_MOVING_PART] = DOUBLE_PRECISION;
  data_length[ELEMENT_GEOMETRY_MOVING_PART] = 1;
  data_class[ELEMENT_GEOMETRY_MOVING_PART] = ELEMENT;
  data_required[ELEMENT_GEOMETRY_MOVING_PART] = ELEMENT;

  type[ELEMENT_GEOMETRY_MOVING_IN_TIME] = DOUBLE_PRECISION;
  data_length[ELEMENT_GEOMETRY_MOVING_IN_TIME] = 2;
  data_class[ELEMENT_GEOMETRY_MOVING_IN_TIME] = ELEMENT;
  data_required[ELEMENT_GEOMETRY_MOVING_IN_TIME] = ELEMENT;

  type[ELEMENT_GEOMETRY_MOVING_OUT_TIME] = DOUBLE_PRECISION;
  data_length[ELEMENT_GEOMETRY_MOVING_OUT_TIME] = 2;
  data_class[ELEMENT_GEOMETRY_MOVING_OUT_TIME] = ELEMENT;
  data_required[ELEMENT_GEOMETRY_MOVING_OUT_TIME] = ELEMENT;

  // F5 T4 U9d (manual Professional 6.210, mesh_map.cc): control_mesh_map
  // index -yes toggles the quadratic volume elements between quadratic
  // and linear; element_map keeps the quadratic element (name and nodes)
  // of a mapped element (Professional 02-08-2026 .dbs record).

  type[CONTROL_MESH_MAP] = INTEGER;
  data_length[CONTROL_MESH_MAP] = 1;
  data_class[CONTROL_MESH_MAP] = CONTROL;

  type[ELEMENT_MAP] = INTEGER;
  data_length[ELEMENT_MAP] = 1+MNOL;
  fixed_length[ELEMENT_MAP] = 0;
  data_class[ELEMENT_MAP] = ELEMENT;
  data_required[ELEMENT_MAP] = ELEMENT;

  // GNU: the coordinates (node, then node_start_refined) of the nodes of
  // the quadratic element in element_map; the mid nodes are deleted while
  // the element is linear (nod_nod) and created again on the map back

  type[ELEMENT_MAP_NODE] = DOUBLE_PRECISION;
  data_length[ELEMENT_MAP_NODE] = 2*MNOL*MDIM;
  fixed_length[ELEMENT_MAP_NODE] = 0;
  data_class[ELEMENT_MAP_NODE] = ELEMENT;
  data_required[ELEMENT_MAP_NODE] = ELEMENT;

  // F5 T4 U9e (manual Professional 6.231-6.234, mesh_remove.cc):
  // control_mesh_remove_really -no makes the removed elements inactive
  // instead of deleting them; they become active again when the
  // control_mesh_remove of a later step no longer removes them.

  type[CONTROL_MESH_REMOVE_KEEP_GEOMETRY] = INTEGER;
  data_length[CONTROL_MESH_REMOVE_KEEP_GEOMETRY] = 2;
  data_class[CONTROL_MESH_REMOVE_KEEP_GEOMETRY] = CONTROL;
  data_required[CONTROL_MESH_REMOVE_KEEP_GEOMETRY] = CONTROL_MESH_REMOVE;

  type[CONTROL_MESH_REMOVE_REALLY] = INTEGER;
  data_length[CONTROL_MESH_REMOVE_REALLY] = 1;
  data_class[CONTROL_MESH_REMOVE_REALLY] = CONTROL;
  data_required[CONTROL_MESH_REMOVE_REALLY] = CONTROL_MESH_REMOVE;

  type[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_ALL] = INTEGER;
  data_length[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_ALL] = 1;
  data_class[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_ALL] = CONTROL;
  data_required[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_ALL] = CONTROL_MESH_REMOVE;

  type[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR] = 1;
  data_class[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR] = CONTROL;
  data_required[CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR] =
    CONTROL_MESH_REMOVE;

  // GNU: an inactive element is deleted from the mesh (as a really removed
  // one) and kept in these records, indexed by its element number: the
  // element record (name and nodes), its element group, and the
  // coordinates (node, then node_start_refined) of its nodes, which the
  // mesh change deletes when no active element uses them (nod_nod). The
  // element record itself is absent, so no data_required.

  type[ELEMENT_REMOVE_INACTIVE] = INTEGER;
  data_length[ELEMENT_REMOVE_INACTIVE] = 1+MNOL;
  fixed_length[ELEMENT_REMOVE_INACTIVE] = 0;
  data_class[ELEMENT_REMOVE_INACTIVE] = ELEMENT;

  type[ELEMENT_REMOVE_INACTIVE_GROUP] = INTEGER;
  data_length[ELEMENT_REMOVE_INACTIVE_GROUP] = 1;
  data_class[ELEMENT_REMOVE_INACTIVE_GROUP] = ELEMENT;

  type[ELEMENT_REMOVE_INACTIVE_NODE] = DOUBLE_PRECISION;
  data_length[ELEMENT_REMOVE_INACTIVE_NODE] = 2*MNOL*MDIM;
  fixed_length[ELEMENT_REMOVE_INACTIVE_NODE] = 0;
  data_class[ELEMENT_REMOVE_INACTIVE_NODE] = ELEMENT;

  type[GROUP_MATERI_PLASTI_CAMCLAY] = DOUBLE_PRECISION;
  // manual Professional 6.689: index M kappa lambda (3 values). The
  // preconsolidation pressure p0 is a HISTORY variable
  // (materi_plasti_camclay_history / node_dof cchis0/cchis1), NOT a
  // fourth material parameter (the GNU legacy 4th value N is derived
  // from the initial state instead).
  // The record is VARIABLE-LENGTH 3..4 (manual-developer
  // materi_plasti_camclay_history.md): the Professional layout is
  // M kappa lambda, and the legacy GNU form appends the NCL parameter N
  // (M kappa lambda N). data_length is the MAXIMUM stride; with
  // fixed_length=0 a 3-value record stores the DBL_MAX sentinel in slot
  // 3 and db_len() returns 3, while a 4-value record returns 4 and
  // plasti.cc reads plasti_data[3] (the legacy N fallback). A
  // data_length of 3 rejected the documented 4-value form at parse time
  // ("Length too small ... should become at least 4").
  data_length[GROUP_MATERI_PLASTI_CAMCLAY] = 4;
  fixed_length[GROUP_MATERI_PLASTI_CAMCLAY] = 0;
  data_class[GROUP_MATERI_PLASTI_CAMCLAY] = MATERI;
  data_required[GROUP_MATERI_PLASTI_CAMCLAY] = GROUP_TYPE;

  // manual Professional 6.700 gives no parameters ("index ..."). GNU
  // definition (Nova bonded-soil model with Lagioia-Puzrin-Potts yield and
  // potential surfaces, manual-user page of the same name): 11 values
  // mu_f alpha_f M_f mu_g alpha_g M_g rho_s xi_s rho_m xi_m k.

  type[GROUP_MATERI_PLASTI_GENCAM_BONDED] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_GENCAM_BONDED] = 11;
  data_class[GROUP_MATERI_PLASTI_GENCAM_BONDED] = MATERI;
  data_required[GROUP_MATERI_PLASTI_GENCAM_BONDED] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL] = 4;
  data_class[GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_CAP] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_CAP] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_PLASTI_CAP] = MATERI;
  fixed_length[GROUP_MATERI_PLASTI_CAP] = 0;
  data_required[GROUP_MATERI_PLASTI_CAP] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_CAP1] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_CAP1] = 8;
  data_class[GROUP_MATERI_PLASTI_CAP1] = MATERI;
  data_required[GROUP_MATERI_PLASTI_CAP1] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HARDSOIL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HARDSOIL] = 4;
  data_class[GROUP_MATERI_PLASTI_HARDSOIL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HARDSOIL] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_COMPRESSION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_COMPRESSION] = 1;
  data_class[GROUP_MATERI_PLASTI_COMPRESSION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_COMPRESSION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DIPRISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_DIPRISCO] = 10;
  data_class[GROUP_MATERI_PLASTI_DIPRISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DIPRISCO] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DIPRISCO_RT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_DIPRISCO_RT] = 1;
  data_class[GROUP_MATERI_PLASTI_DIPRISCO_RT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DIPRISCO_RT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DIPRISCO_DENSITY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_DIPRISCO_DENSITY] = 22;
  data_class[GROUP_MATERI_PLASTI_DIPRISCO_DENSITY] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DIPRISCO_DENSITY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING] = 7;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING] = GROUP_TYPE;

  // manual Professional (dam_building): the "direct" variant of the
  // hardening-softening record - same 7 values (phi_0 c_0 phiflow_0
  // phi_1 c_1 phiflow_1 kappashear_crit) but the angles are in DEGREES
  // like every group_materi_plasti_mohr_coul_direct record.

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING] = 7;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL] = 3;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DRUCKPRAG] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_DRUCKPRAG] = 3;
  data_class[GROUP_MATERI_PLASTI_DRUCKPRAG] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DRUCKPRAG] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF] = 1;
  data_class[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT] = 1;
  data_class[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_GURSON] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_GURSON] = 4;
  data_class[GROUP_MATERI_PLASTI_GURSON] = MATERI;
  data_required[GROUP_MATERI_PLASTI_GURSON] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HLC] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HLC] = 5;
  data_class[GROUP_MATERI_PLASTI_HLC] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HLC] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HEAT_GENERATION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HEAT_GENERATION] = 1;
  data_class[GROUP_MATERI_PLASTI_HEAT_GENERATION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HEAT_GENERATION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT] = 1;
  data_class[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT_VISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT_VISCO] = 1;
  data_class[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT_VISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_COMPRESSION_DIRECT_VISCO] = GROUP_MATERI_PLASTI_COMPRESSION_DIRECT;

  type[GROUP_MATERI_PLASTI_PRESSURE_LIMIT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_PRESSURE_LIMIT] = 1;
  data_class[GROUP_MATERI_PLASTI_PRESSURE_LIMIT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_PRESSURE_LIMIT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_COORD_LIMIT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_COORD_LIMIT] = 1;
  data_class[GROUP_MATERI_PLASTI_COORD_LIMIT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_COORD_LIMIT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HEATGENERATION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HEATGENERATION] = 1;
  data_class[GROUP_MATERI_PLASTI_HEATGENERATION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HEATGENERATION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_LOWANGLES] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_LOWANGLES] = 10;
  data_class[GROUP_MATERI_PLASTI_HYPO_LOWANGLES] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_LOWANGLES] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_COHESION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_COHESION] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_COHESION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_COHESION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN] = DOUBLE_PRECISION;
  // manual Professional 6.715: R mR mT beta_r chi theta (6 params).
  // theta is the exponent of the rho^theta f_d N S_hat term in the
  // stiffness; for monotonic loading the manual recommends theta=chi,
  // and the GNU kernel evaluates that term with chi, so both coincide.
  // The Professional parser accepts a variable list (its corpus files
  // give 5 values, omitting theta), so the record is registered
  // variable-length with 6 as the maximum: a short 5-value list stops at
  // the next keyword instead of swallowing it. The consumer
  // (hypoplas.cc) reads with GET, so it accepts 5 or 6 values.
  data_length[GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN] = 6;
  fixed_length[GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN] = 0;
  data_class[GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF] = 8;
  data_class[GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN] = 5;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE] = 3;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_OCR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_OCR] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_OCR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_OCR] = GROUP_TYPE;

  type[CONTROL_MATERI_DAMAGE_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_DAMAGE_APPLY] = 1;
  data_class[CONTROL_MATERI_DAMAGE_APPLY] = CONTROL;

  // materi_damage_apply (manual Professional 6.798): global form of
  // control_materi_damage_apply, no index

  type[MATERI_DAMAGE_APPLY] = INTEGER;
  data_length[MATERI_DAMAGE_APPLY] = 1;
  data_class[MATERI_DAMAGE_APPLY] = CONTROL;
  no_index[MATERI_DAMAGE_APPLY] = 1;

  // groundflow_apply (manual Professional 6.555): -no skips the
  // groundflow equation and ignores all groundflow data (general.cc
  // groundflow_apply_transform, elem.cc); default -yes

  type[GROUNDFLOW_APPLY] = INTEGER;
  data_length[GROUNDFLOW_APPLY] = 1;
  data_class[GROUNDFLOW_APPLY] = CONTROL;
  no_index[GROUNDFLOW_APPLY] = 1;

  // linear_calculation_apply (manual Professional 6.797): -yes rewrites
  // the database to a linear calculation at the start of top()
  // (general.cc linear_calculation_apply_transform); default -no

  type[LINEAR_CALCULATION_APPLY] = INTEGER;
  data_length[LINEAR_CALCULATION_APPLY] = 1;
  data_class[LINEAR_CALCULATION_APPLY] = CONTROL;
  no_index[LINEAR_CALCULATION_APPLY] = 1;

  // control_input (manual Professional 6.139): -yes reads the data
  // records of the file <index>.dat at the start of control index
  // <index> (input.cc input_control_input)

  type[CONTROL_INPUT] = INTEGER;
  data_length[CONTROL_INPUT] = 1;
  data_class[CONTROL_INPUT] = CONTROL;

  // control_mesh_gid_batch index switch (manual Professional 6.200): -yes
  // writes the mesh_gid_* records as the GiD batch file GidMeshBatch.bch
  // and, when gid is on the PATH, meshes it into <index>.dat before
  // control_input of the same index reads it (mesh_gid.cc).

  type[CONTROL_MESH_GID_BATCH] = INTEGER;
  data_length[CONTROL_MESH_GID_BATCH] = 1;
  data_class[CONTROL_MESH_GID_BATCH] = CONTROL;

  // mesh_gid_* GiD geometry records (manual Professional 6.818-6.853).
  // They are only read by control_mesh_gid_batch (mesh_gid.cc); without
  // it they are accepted and ignored, as in the Professional.
    // index line_0 line_1 ... (geometry_list 11..20)

  type[MESH_GID_ASSIGN_CONDITIONS_LINE] = INTEGER;
  data_length[MESH_GID_ASSIGN_CONDITIONS_LINE] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_ASSIGN_CONDITIONS_LINE] = 0;
    // index point_0 point_1 ... (geometry_list 1..10)

  type[MESH_GID_ASSIGN_CONDITIONS_POINT] = INTEGER;
  data_length[MESH_GID_ASSIGN_CONDITIONS_POINT] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_ASSIGN_CONDITIONS_POINT] = 0;
    // index surface_0 surface_1 ... (geometry_list 21..30)

  type[MESH_GID_ASSIGN_CONDITIONS_SURFACE] = INTEGER;
  data_length[MESH_GID_ASSIGN_CONDITIONS_SURFACE] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_ASSIGN_CONDITIONS_SURFACE] = 0;
    // index x_0 y_0 x_1 y_1 x_2 y_2

  type[MESH_GID_ARC_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_ARC_COORD] = 6;
    // index x y

  type[MESH_GID_CIRCLE_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_CIRCLE_COORD] = 2;

  type[MESH_GID_CIRCLE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_CIRCLE_ELEMENT_GROUP] = 1;

  type[MESH_GID_CIRCLE_HOLLOW] = INTEGER;
  data_length[MESH_GID_CIRCLE_HOLLOW] = 1;

  type[MESH_GID_CIRCLE_RADIUS] = DOUBLE_PRECISION;
  data_length[MESH_GID_CIRCLE_RADIUS] = 1;
    // index x y z

  type[MESH_GID_CYLINDER_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_CYLINDER_COORD] = 3;

  type[MESH_GID_CYLINDER_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_CYLINDER_ELEMENT_GROUP] = 1;

  type[MESH_GID_CYLINDER_HEIGHT] = DOUBLE_PRECISION;
  data_length[MESH_GID_CYLINDER_HEIGHT] = 1;

  type[MESH_GID_CYLINDER_HOLLOW] = INTEGER;
  data_length[MESH_GID_CYLINDER_HOLLOW] = 1;
    // index normal_x normal_y normal_z

  type[MESH_GID_CYLINDER_NORMAL] = DOUBLE_PRECISION;
  data_length[MESH_GID_CYLINDER_NORMAL] = 3;

  type[MESH_GID_CYLINDER_RADIUS] = DOUBLE_PRECISION;
  data_length[MESH_GID_CYLINDER_RADIUS] = 1;
    // index weight_start weight_end, each in [-1,+1]

  type[MESH_GID_LINE_STRUCTURED_CONCENTRATE] = DOUBLE_PRECISION;
  data_length[MESH_GID_LINE_STRUCTURED_CONCENTRATE] = 2;

  type[MESH_GID_LINE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_LINE_ELEMENT_GROUP] = 1;
    // index point_0 point_1

  type[MESH_GID_LINE_POINT] = INTEGER;
  data_length[MESH_GID_LINE_POINT] = 2;

  type[MESH_GID_LINE_SIZE] = DOUBLE_PRECISION;
  data_length[MESH_GID_LINE_SIZE] = 1;

  type[MESH_GID_LINE_STRUCTURED_NEL] = INTEGER;
  data_length[MESH_GID_LINE_STRUCTURED_NEL] = 1;

  type[MESH_GID_LINE_STRUCTURED_SIZE] = DOUBLE_PRECISION;
  data_length[MESH_GID_LINE_STRUCTURED_SIZE] = 1;
    // index x y (2D) or x y z (3D)

  type[MESH_GID_POINT_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_POINT_COORD] = ini.ndim;
    // index x_0 x_1 y_0 y_1

  type[MESH_GID_RECTANGLE_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_RECTANGLE_COORD] = 4;

  type[MESH_GID_RECTANGLE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_RECTANGLE_ELEMENT_GROUP] = 1;

  type[MESH_GID_RECTANGLE_HOLLOW] = INTEGER;
  data_length[MESH_GID_RECTANGLE_HOLLOW] = 1;
    // element_size (no index)

  type[MESH_GID_SIZE] = DOUBLE_PRECISION;
  data_length[MESH_GID_SIZE] = 1;
  no_index[MESH_GID_SIZE] = 1;
    // index x y z

  type[MESH_GID_SPHERE_COORD] = DOUBLE_PRECISION;
  data_length[MESH_GID_SPHERE_COORD] = 3;

  type[MESH_GID_SPHERE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_SPHERE_ELEMENT_GROUP] = 1;

  type[MESH_GID_SPHERE_HOLLOW] = INTEGER;
  data_length[MESH_GID_SPHERE_HOLLOW] = 1;

  type[MESH_GID_SPHERE_RADIUS] = DOUBLE_PRECISION;
  data_length[MESH_GID_SPHERE_RADIUS] = 1;
    // index element_type (-tria3 ... -hex27)

  type[MESH_GID_SURFACE_ELEMENT] = INTEGER;
  data_length[MESH_GID_SURFACE_ELEMENT] = 1;

  type[MESH_GID_SURFACE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_SURFACE_ELEMENT_GROUP] = 1;
    // index line_0 line_1 ...

  type[MESH_GID_SURFACE_LINE] = INTEGER;
  data_length[MESH_GID_SURFACE_LINE] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_SURFACE_LINE] = 0;
    // index nel_0 nel_1 ... (one per surface line)

  type[MESH_GID_SURFACE_STRUCTURED_NEL] = INTEGER;
  data_length[MESH_GID_SURFACE_STRUCTURED_NEL] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_SURFACE_STRUCTURED_NEL] = 0;

  type[MESH_GID_SURFACE_STRUCTURED_SIZE] = DOUBLE_PRECISION;
  data_length[MESH_GID_SURFACE_STRUCTURED_SIZE] = 1;

  type[MESH_GID_VOLUME_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_GID_VOLUME_ELEMENT_GROUP] = 1;
    // index surface_0 surface_1 ...

  type[MESH_GID_VOLUME_SURFACE] = INTEGER;
  data_length[MESH_GID_VOLUME_SURFACE] = DATA_ITEM_SIZE;
  fixed_length[MESH_GID_VOLUME_SURFACE] = 0;

  type[CONTROL_MATERI_DYNAMIC] = DOUBLE_PRECISION;
  data_length[CONTROL_MATERI_DYNAMIC] = 1;
  data_class[CONTROL_MATERI_DYNAMIC] = CONTROL;

  type[MATERI_DYNAMIC] = DOUBLE_PRECISION;
  data_length[MATERI_DYNAMIC] = 1;
  data_class[MATERI_DYNAMIC] = CONTROL;
  no_index[MATERI_DYNAMIC] = 1;

  type[CONTROL_MATERI_ELASTI_K0] = INTEGER;
  data_length[CONTROL_MATERI_ELASTI_K0] = 1;
  data_class[CONTROL_MATERI_ELASTI_K0] = CONTROL;

  type[CONTROL_MATERI_ELASTI_YOUNG_POWER_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_ELASTI_YOUNG_POWER_APPLY] = 1;
  data_class[CONTROL_MATERI_ELASTI_YOUNG_POWER_APPLY] = CONTROL;

  type[CONTROL_MATERI_FAILURE_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_FAILURE_APPLY] = 1;
  data_class[CONTROL_MATERI_FAILURE_APPLY] = CONTROL;

  // materi_failure_apply (manual Professional 6.801): global form of
  // control_materi_failure_apply, no index

  type[MATERI_FAILURE_APPLY] = INTEGER;
  data_length[MATERI_FAILURE_APPLY] = 1;
  data_class[MATERI_FAILURE_APPLY] = CONTROL;
  no_index[MATERI_FAILURE_APPLY] = 1;

  // control_plasti_apply (manual Professional 6.257, per timestep index)
  // and plasti_apply (6.899, global, no index): -no ignores any
  // plasticity data (consumed in set_stress, stress.cc)

  type[CONTROL_PLASTI_APPLY] = INTEGER;
  data_length[CONTROL_PLASTI_APPLY] = 1;
  data_class[CONTROL_PLASTI_APPLY] = CONTROL;

  type[PLASTI_APPLY] = INTEGER;
  data_length[PLASTI_APPLY] = 1;
  data_class[PLASTI_APPLY] = CONTROL;
  no_index[PLASTI_APPLY] = 1;

  type[GROUP_PLASTI_APPLY] = INTEGER;
  data_length[GROUP_PLASTI_APPLY] = 1;
  data_class[GROUP_PLASTI_APPLY] = MATERI;
  data_required[GROUP_PLASTI_APPLY] = GROUP_TYPE;

  type[CONTROL_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = 1;
  data_class[CONTROL_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL] = CONTROL;

  type[CONTROL_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR_APPLY] = 1;
  data_class[CONTROL_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR_APPLY] = CONTROL;

  type[CONTROL_MATERI_PLASTI_HYPO_PRESSURE_DEPENDENT_VOID_RATIO] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HYPO_PRESSURE_DEPENDENT_VOID_RATIO] = 1;
  data_class[CONTROL_MATERI_PLASTI_HYPO_PRESSURE_DEPENDENT_VOID_RATIO] = CONTROL;

  type[CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING] = 1;
  data_class[CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING] = CONTROL;

  // global switch (manual 6.803; the Professional takes no index, the
  // manual header shows one); the control record of the current
  // timestep wins (hypoplas.cc)

  type[MATERI_PLASTI_HYPO_SUBSTEPPING] = INTEGER;
  data_length[MATERI_PLASTI_HYPO_SUBSTEPPING] = 1;
  data_class[MATERI_PLASTI_HYPO_SUBSTEPPING] = MATERI;
  no_index[MATERI_PLASTI_HYPO_SUBSTEPPING] = 1;

  // GNU extension (feature hypo-step-doubling T6): -first (default, the
  // Professional step doubling) or -second (second-order substepping,
  // hypo.c hypo_); read by hypoplas.cc

  type[MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER] = INTEGER;
  data_length[MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER] = 1;
  data_class[MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER] = MATERI;
  no_index[MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER] = 1;

  type[CONTROL_MATERI_PLASTI_TENSION_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_TENSION_APPLY] = 1;
  data_class[CONTROL_MATERI_PLASTI_TENSION_APPLY] = CONTROL;

  type[CONTROL_MATERI_PLASTI_VISCO_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_VISCO_APPLY] = 1;
  data_class[CONTROL_MATERI_PLASTI_VISCO_APPLY] = CONTROL;

  type[MATERI_PLASTI_TENSION_APPLY] = INTEGER;
  data_length[MATERI_PLASTI_TENSION_APPLY] = 1;
  data_class[MATERI_PLASTI_TENSION_APPLY] = CONTROL;
  no_index[MATERI_PLASTI_TENSION_APPLY] = 1;

  type[MATERI_PLASTI_VISCO_APPLY] = INTEGER;
  data_length[MATERI_PLASTI_VISCO_APPLY] = 1;
  data_class[MATERI_PLASTI_VISCO_APPLY] = CONTROL;
  no_index[MATERI_PLASTI_VISCO_APPLY] = 1;

  type[CONTROL_MATERI_UNDRAINED_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_UNDRAINED_APPLY] = 1;
  data_class[CONTROL_MATERI_UNDRAINED_APPLY] = CONTROL;

  // UNDRAINED-CAPACITY FAMILY (2026-09-05, manual Professional 6.760,
  // 6.441, 6.153 + theory 2.2.7): group_materi_undrained_capacity C
  // models an undrained groundwater analysis without adding the
  // groundwater equation to the system matrix: the total groundwater
  // pressure change of an element follows from C * p_dot =
  // div(v_material), solved on the element level. The pressure is stored
  // per element (one slot per integration point; the average record
  // holds the mean over the integration points). control_materi_
  // undrained_apply (registered above) switches the analysis on/off
  // (default -yes).

  type[GROUP_MATERI_UNDRAINED_CAPACITY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_UNDRAINED_CAPACITY] = 1;
  data_class[GROUP_MATERI_UNDRAINED_CAPACITY] = MATERI;
  data_required[GROUP_MATERI_UNDRAINED_CAPACITY] = GROUP_TYPE;

  type[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = ini.npointmax;
  data_class[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = ELEMENT;
  data_required[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = ELEMENT;
  // version_all like ELEMENT_INTPNT_DOF: the step-end version copy promotes
  // the converged per-step value to VERSION_NORMAL (materi() reads the
  // previous step value from VERSION_NORMAL and stores the current
  // iterate in VERSION_NEW). fixed_length 0: the record holds one slot
  // per integration point of the element (variable record length).
  version_all[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = 1;
  fixed_length[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE] = 0;

  // damage effective stress (2026-09-29): the effective (undamaged)
  // stress of materi_damage per integration point (manual Professional
  // 2.2.5: sigma_damaged = (1-d) sigma_undamaged; the stress dofs keep
  // the damaged stress). MSTRESS_EFF_SLOTS values per integration point:
  // a flag (1 = stored) and the 6 stresses in stress_indx order. INTERNAL
  // record (external 0: not in the input file nor in the printed
  // database; the Professional has no such record). version_all like
  // element_intpnt_materi_undrained_pressure: materi() reads the previous
  // step from VERSION_NORMAL and writes the iterate to VERSION_NEW; the
  // step-end version copy promotes it. Pre-allocated in top().

  type[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] =
    MPOINT*MSTRESS_EFF_SLOTS;
  data_class[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = ELEMENT;
  data_required[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = ELEMENT;
  external[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = 0;
  version_all[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = 1;
  fixed_length[ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE] = 0;

  type[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE_AVERAGE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE_AVERAGE] = 1;
  data_class[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE_AVERAGE] = ELEMENT;
  data_required[ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE_AVERAGE] = ELEMENT;

  // post_calcul operator values -young_apparent/-poisson_apparent
  // (manual Professional 6.903): the apparent Young modulus and Poisson
  // ratio from the INCREMENTAL strains and INCREMENTAL stresses of the
  // last time step (0 when the determination is not possible, e.g.
  // almost zero incremental strains). Resolved like -safety_piping as
  // INTEGER name entries of the post_calcul record.

  type[YOUNG_APPARENT] = INTEGER;
  data_length[YOUNG_APPARENT] = 1;

  type[POISSON_APPARENT] = INTEGER;
  data_length[POISSON_APPARENT] = 1;

  type[CONTROL_MATERI_UPDATED_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_UPDATED_APPLY] = 1;
  data_class[CONTROL_MATERI_UPDATED_APPLY] = CONTROL;

  type[CONTROL_MATERI_VISCOSITY_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_VISCOSITY_APPLY] = 1;
  data_class[CONTROL_MATERI_VISCOSITY_APPLY] = CONTROL;

  type[CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY] = 1;
  data_class[CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY] = CONTROL;
  // per-timestep switch indexed by ICONTROL (manual 6.147): no group
  // is required at the same index.

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY] = 5;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS] = 4;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR] = 1;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE] = 3;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO] = 2;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM] = 5;
  data_class[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM] = GROUP_TYPE;

  type[CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY] = INTEGER;
  data_length[CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY] = 1;
  data_class[CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY] = CONTROL;
  // per-timestep switch indexed by ICONTROL (manual 6.147): no group
  // is required at the same index.

  type[GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY] = 7;
  data_class[GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_SANISAND] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_SANISAND] = 19;
  data_class[GROUP_MATERI_PLASTI_SANISAND] = MATERI;
  data_required[GROUP_MATERI_PLASTI_SANISAND] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_ERASERECENTHISTORY] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_ERASERECENTHISTORY] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_ERASERECENTHISTORY] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_ERASERECENTHISTORY] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_FEERROR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_FEERROR] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_FEERROR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_FEERROR] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_FESUBSTEPS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_FESUBSTEPS] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_FESUBSTEPS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_FESUBSTEPS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_MAXSUBSTEPS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_MAXSUBSTEPS] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_MAXSUBSTEPS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_MAXSUBSTEPS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_MINSUBSTEPS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_MINSUBSTEPS] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_MINSUBSTEPS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_MINSUBSTEPS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_PRINTF] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_PRINTF] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_PRINTF] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_PRINTF] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_INCREMENTAL_USEMATRIX] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_INCREMENTAL_USEMATRIX] = 1;
  data_class[GROUP_MATERI_PLASTI_INCREMENTAL_USEMATRIX] = MATERI;
  data_required[GROUP_MATERI_PLASTI_INCREMENTAL_USEMATRIX] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_KINEMATIC_HARDENING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_KINEMATIC_HARDENING] = 1;
  data_class[GROUP_MATERI_PLASTI_KINEMATIC_HARDENING] = MATERI;
  data_required[GROUP_MATERI_PLASTI_KINEMATIC_HARDENING] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MATSUOKANAKAI] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MATSUOKANAKAI] = 3;
  data_class[GROUP_MATERI_PLASTI_MATSUOKANAKAI] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MATSUOKANAKAI] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MATSUOKANAKAI_TENSIONCUTOFF] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_MATSUOKANAKAI_TENSIONCUTOFF] = 1;
  data_class[GROUP_MATERI_PLASTI_MATSUOKANAKAI_TENSIONCUTOFF] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MATSUOKANAKAI_TENSIONCUTOFF] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS] = 1;
  data_class[GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS] = GROUP_TYPE;

  // global Professional record (manual 6.804); the GNU group record
  // above wins for its group (stress.cc)

  type[MATERI_PLASTI_MAXIMUM_ITERATIONS] = INTEGER;
  data_length[MATERI_PLASTI_MAXIMUM_ITERATIONS] = 1;
  data_class[MATERI_PLASTI_MAXIMUM_ITERATIONS] = MATERI;
  no_index[MATERI_PLASTI_MAXIMUM_ITERATIONS] = 1;

  type[GROUP_MATERI_PLASTI_MOHRCOUL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHRCOUL] = 3;
  data_class[GROUP_MATERI_PLASTI_MOHRCOUL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHRCOUL] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING] = 7;
  data_class[GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF] = 1;
  data_class[GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT] = 3;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL] = 3;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL] = GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT;
  // the plane normal is ndim-flexible (manual Professional 6.727:
  // "In 1d only specify normal_x, etc."; in 2D nx ny; in 3D nx ny nz)
  fixed_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL] = 0;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC] = 1;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC] = GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_VISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_VISCO] = 1;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_VISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_VISCO] = GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_WALL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_WALL] = 3;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_WALL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_WALL] = GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT;

  type[GROUP_MATERI_PLASTI_STRESS] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_STRESS] = 1;
  data_class[GROUP_MATERI_PLASTI_STRESS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_STRESS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_TENSION] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TENSION] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_TENSION_DIRECT] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TENSION_DIRECT] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION_DIRECT] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION_DIRECT] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL] = 3;
  data_class[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL] = MATERI;
  // no tension_direct prerequisite (Professional 02-08-2026 accepts the
  // normal alone: with mohr_coul_direct the tension law then cuts at
  // sigy = 0 on this plane, manual 6.738; without either direct law the
  // record has no effect). The _automatic switch keeps its prerequisite
  // (the Professional rejects it without tension_direct).
  data_required[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL] = GROUP_TYPE;
  // ndim-flexible plane normal (manual Professional 6.739)
  fixed_length[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL] = 0;

  type[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC] = GROUP_MATERI_PLASTI_TENSION_DIRECT;

  type[GROUP_MATERI_PLASTI_TENSION_DIRECT_VISCO] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TENSION_DIRECT_VISCO] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION_DIRECT_VISCO] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION_DIRECT_VISCO] = GROUP_MATERI_PLASTI_TENSION_DIRECT;

  type[GROUP_MATERI_PLASTI_TENSION_DIRECT_WALL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TENSION_DIRECT_WALL] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION_DIRECT_WALL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION_DIRECT_WALL] = GROUP_MATERI_PLASTI_TENSION_DIRECT;

  // GNU extension (C116): -yes restores the former GNU norm criterion of
  // group_materi_plasti_tension (biaxial interaction)

  type[GROUP_MATERI_PLASTI_TENSION_NORM] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_TENSION_NORM] = 1;
  data_class[GROUP_MATERI_PLASTI_TENSION_NORM] = MATERI;
  data_required[GROUP_MATERI_PLASTI_TENSION_NORM] = GROUP_MATERI_PLASTI_TENSION;

  type[GROUP_MATERI_PLASTI_TSKH] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_TSKH] = DATA_ITEM_SIZE;
  data_class[GROUP_MATERI_PLASTI_TSKH] = MATERI;
  fixed_length[GROUP_MATERI_PLASTI_TSKH] = 0;
  data_required[GROUP_MATERI_PLASTI_TSKH] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_USER] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_USER] = 1;
  data_class[GROUP_MATERI_PLASTI_USER] = MATERI;
  data_required[GROUP_MATERI_PLASTI_USER] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_ALWAYS] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_VISCO_ALWAYS] = 1;
  data_class[GROUP_MATERI_PLASTI_VISCO_ALWAYS] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_ALWAYS] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL] = 2;
  data_class[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_EXPONENTIAL] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VISCO_POWER] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VISCO_POWER] = 3;
  data_class[GROUP_MATERI_PLASTI_VISCO_POWER] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VISCO_POWER] = GROUP_TYPE;
  // variable length: Professional layout (eta p, manual 6.748) and the
  // legacy GNU layout (eta p f_ref) are both accepted
  fixed_length[GROUP_MATERI_PLASTI_VISCO_POWER] = 0;

  type[GROUP_MATERI_PLASTI_VONMISES] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VONMISES] = 1;
  data_class[GROUP_MATERI_PLASTI_VONMISES] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VONMISES] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_VONMISES_NADAI] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_VONMISES_NADAI] = 3;
  data_class[GROUP_MATERI_PLASTI_VONMISES_NADAI] = MATERI;
  data_required[GROUP_MATERI_PLASTI_VONMISES_NADAI] = GROUP_TYPE;

  type[GROUP_MATERI_STOKES] = INTEGER;
  data_length[GROUP_MATERI_STOKES] = 1;
  data_class[GROUP_MATERI_STOKES] = MATERI;
  data_required[GROUP_MATERI_STOKES] = GROUP_TYPE;

  type[GROUP_MATERI_VISCOSITY] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_VISCOSITY] = 1;
  data_class[GROUP_MATERI_VISCOSITY] = MATERI;
  data_required[GROUP_MATERI_VISCOSITY] = GROUP_TYPE;

  type[GROUP_MATERI_VISCOSITY_HEATGENERATION] = INTEGER;
  data_length[GROUP_MATERI_VISCOSITY_HEATGENERATION] = 1;
  data_class[GROUP_MATERI_VISCOSITY_HEATGENERATION] = MATERI;
  data_required[GROUP_MATERI_VISCOSITY_HEATGENERATION] = GROUP_TYPE;

  type[GROUP_MATERI_VISCOSITY_USER] = INTEGER;
  data_length[GROUP_MATERI_VISCOSITY_USER] = 1;
  data_class[GROUP_MATERI_VISCOSITY_USER] = MATERI;
  data_required[GROUP_MATERI_VISCOSITY_USER] = GROUP_TYPE;

  type[GROUP_MATRIX_SECOND_VALUES] = DOUBLE_PRECISION;
  data_length[GROUP_MATRIX_SECOND_VALUES] = 0; // set run-time
  fixed_length[GROUP_MATRIX_SECOND_VALUES] = 0;
  data_class[GROUP_MATRIX_SECOND_VALUES] = GROUP_MATRIX_SECOND_VALUES;
  external[GROUP_MATRIX_SECOND_VALUES] = 0;
  data_required[GROUP_MATRIX_SECOND_VALUES] = GROUP_TYPE;

  type[GROUP_MATRIX_UNKNOWNS] = INTEGER;
  data_length[GROUP_MATRIX_UNKNOWNS] = 0; // set run-time
  fixed_length[GROUP_MATRIX_UNKNOWNS] = 0;
  data_class[GROUP_MATRIX_UNKNOWNS] = GROUP_MATRIX_UNKNOWNS;
  external[GROUP_MATRIX_UNKNOWNS] = 0;
  data_required[GROUP_MATRIX_UNKNOWNS] = GROUP_TYPE;

  type[GROUP_MATRIX_VALUES] = DOUBLE_PRECISION;
  data_length[GROUP_MATRIX_VALUES] = 0; // set run-time
  fixed_length[GROUP_MATRIX_VALUES] = 0;
  data_class[GROUP_MATRIX_VALUES] = GROUP_MATRIX_VALUES;
  external[GROUP_MATRIX_VALUES] = 0;
  data_required[GROUP_MATRIX_VALUES] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_EIGEN] = INTEGER;
  data_length[GROUP_MAXWELL_FREQUENCY_EIGEN] = 1;
  data_class[GROUP_MAXWELL_FREQUENCY_EIGEN] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_EIGEN] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_EPSILON] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_EPSILON] = 2;
  data_class[GROUP_MAXWELL_FREQUENCY_EPSILON] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_EPSILON] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC] = MDIM*2;
  data_class[GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_EPSILON_ANISOTROPIC] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_J] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_J] = 2*MDIM;
  data_class[GROUP_MAXWELL_FREQUENCY_J] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_J] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_MU] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_MU] = 2;
  data_class[GROUP_MAXWELL_FREQUENCY_MU] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_MU] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_PENALTY] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_PENALTY] = 1;
  data_class[GROUP_MAXWELL_FREQUENCY_PENALTY] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_PENALTY] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU] = 2;
  data_class[GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_PML_EPSILONANDMU] = GROUP_TYPE;

  type[GROUP_MAXWELL_FREQUENCY_PML_PLANES] = INTEGER;
  data_length[GROUP_MAXWELL_FREQUENCY_PML_PLANES] = 2;
  data_class[GROUP_MAXWELL_FREQUENCY_PML_PLANES] = MAXWELL_FREQUENCY;
  data_required[GROUP_MAXWELL_FREQUENCY_PML_PLANES] = GROUP_TYPE;

  type[GROUP_MAXWELL_TIME_EPSILON] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_TIME_EPSILON] = 1;
  data_class[GROUP_MAXWELL_TIME_EPSILON] = MAXWELL_TIME;
  data_required[GROUP_MAXWELL_TIME_EPSILON] = GROUP_TYPE;

  type[GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC] = MDIM;
  data_class[GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC] = MAXWELL_TIME;
  data_required[GROUP_MAXWELL_TIME_EPSILON_ANISOTROPIC] = GROUP_TYPE;

  type[GROUP_MAXWELL_TIME_J] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_TIME_J] = MDIM;
  data_class[GROUP_MAXWELL_TIME_J] = MAXWELL_TIME;
  data_required[GROUP_MAXWELL_TIME_J] = GROUP_TYPE;

  type[GROUP_MAXWELL_TIME_MU] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_TIME_MU] = 1;
  data_class[GROUP_MAXWELL_TIME_MU] = MAXWELL_TIME;
  data_required[GROUP_MAXWELL_TIME_MU] = GROUP_TYPE;

  type[GROUP_MAXWELL_TIME_PENALTY] = DOUBLE_PRECISION;
  data_length[GROUP_MAXWELL_TIME_PENALTY] = 1;
  data_class[GROUP_MAXWELL_TIME_PENALTY] = MAXWELL_TIME;
  data_required[GROUP_MAXWELL_TIME_PENALTY] = GROUP_TYPE;

  type[GROUP_SPRING_DIRECTION] = DOUBLE_PRECISION;
  data_length[GROUP_SPRING_DIRECTION] = ini.ndim;
  data_class[GROUP_SPRING_DIRECTION] = SPRING;
  data_required[GROUP_SPRING_DIRECTION] = GROUP_TYPE;

  type[GROUP_SPRING_STIFFNESS] = DOUBLE_PRECISION;
  data_length[GROUP_SPRING_STIFFNESS] = 1;
  data_class[GROUP_SPRING_STIFFNESS] = SPRING;
  data_required[GROUP_SPRING_STIFFNESS] = GROUP_TYPE;

  type[GROUP_SPRING_PLASTI] = DOUBLE_PRECISION;
  data_length[GROUP_SPRING_PLASTI] = 1;
  data_class[GROUP_SPRING_PLASTI] = SPRING;
  data_required[GROUP_SPRING_PLASTI] = GROUP_TYPE;

  type[GROUP_TIME] = DOUBLE_PRECISION;
  data_length[GROUP_TIME] = 2;
  data_class[GROUP_TIME] = GROUP_TIME;
  data_required[GROUP_TIME] = GROUP_TYPE;

  // manual 6.770: birth_empty birth_filled death

  type[GROUP_TIME_FILL] = DOUBLE_PRECISION;
  data_length[GROUP_TIME_FILL] = 3;
  data_class[GROUP_TIME_FILL] = GROUP_TIME;
  data_required[GROUP_TIME_FILL] = GROUP_TYPE;

  type[GROUP_TRUSS_AREA] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_AREA] = 1;
  data_class[GROUP_TRUSS_AREA] = TRUSS;
  data_required[GROUP_TRUSS_AREA] = GROUP_TYPE;

  type[GROUP_TRUSS_DENSITY] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_DENSITY] = 1;
  data_class[GROUP_TRUSS_DENSITY] = TRUSS;
  data_required[GROUP_TRUSS_DENSITY] = GROUP_TYPE;

  type[GROUP_TRUSS_MEMORY] = INTEGER;
  data_length[GROUP_TRUSS_MEMORY] = 1;
  data_class[GROUP_TRUSS_MEMORY] = TRUSS;
  data_required[GROUP_TRUSS_MEMORY] = GROUP_TYPE;

  type[GROUP_TRUSS_ROPE] = INTEGER;
  data_length[GROUP_TRUSS_ROPE] = 1;
  data_class[GROUP_TRUSS_ROPE] = TRUSS;
  data_required[GROUP_TRUSS_ROPE] = GROUP_TYPE;

  type[TRUSS_ROPE_APPLY] = INTEGER;
  data_length[TRUSS_ROPE_APPLY] = 1;
  data_class[TRUSS_ROPE_APPLY] = CONTROL;
  no_index[TRUSS_ROPE_APPLY] = 1;

  type[CONTROL_TRUSS_ROPE_APPLY] = INTEGER;
  data_length[CONTROL_TRUSS_ROPE_APPLY] = 1;
  data_class[CONTROL_TRUSS_ROPE_APPLY] = CONTROL;

  type[GROUP_TRUSS_PLASTI] = DOUBLE_PRECISION;
  // Professional: compression and tension limit (stress); one value is
  // the GNU symmetric limit (LINCALC, 2026-11-26).
  data_length[GROUP_TRUSS_PLASTI] = 2;
  fixed_length[GROUP_TRUSS_PLASTI] = 0;
  data_class[GROUP_TRUSS_PLASTI] = TRUSS;
  data_required[GROUP_TRUSS_PLASTI] = GROUP_TYPE;

  type[GROUP_TRUSS_YOUNG] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_YOUNG] = 1;
  data_class[GROUP_TRUSS_YOUNG] = TRUSS;
  data_required[GROUP_TRUSS_YOUNG] = GROUP_TYPE;

  // manual 6.773: truss force versus elongation/initial length diagram

  type[GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM] = DATA_ITEM_SIZE;
  fixed_length[GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM] = 0;
  data_class[GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM] = TRUSS;
  data_required[GROUP_TRUSS_ELASTI_ELONGATION_FORCE_DIAGRAM] = GROUP_TYPE;

  type[GROUP_TRUSS_EXPANSION] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_EXPANSION] = 1;
  data_class[GROUP_TRUSS_EXPANSION] = TRUSS;
  data_required[GROUP_TRUSS_EXPANSION] = GROUP_TYPE;

  type[GROUP_TRUSS_INITIAL_FORCE] = DOUBLE_PRECISION;
  data_length[GROUP_TRUSS_INITIAL_FORCE] = 1;
  data_class[GROUP_TRUSS_INITIAL_FORCE] = TRUSS;
  data_required[GROUP_TRUSS_INITIAL_FORCE] = GROUP_TYPE;

  type[GROUP_TYPE] = INTEGER;
  data_length[GROUP_TYPE] = MTYPE;
  fixed_length[GROUP_TYPE] = 0;
  data_required[GROUP_TYPE] = GROUP_TYPE;

  type[GROUP_USER_DATA] = DOUBLE_PRECISION;
  data_length[GROUP_USER_DATA] = DATA_ITEM_SIZE;
  fixed_length[GROUP_USER_DATA] = 0;
  data_required[GROUP_USER_DATA] = GROUP_TYPE;

  type[GROUP_USER_UMAT] = INTEGER;
  data_length[GROUP_USER_UMAT] = 1;
  data_required[GROUP_USER_UMAT] = GROUP_TYPE;

  type[GROUP_VOLUME_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_VOLUME_FACTOR] = 1;
  version_all[GROUP_VOLUME_FACTOR] = 1;
  data_class[GROUP_VOLUME_FACTOR] = VOLUME;
  data_required[GROUP_VOLUME_FACTOR] = GROUP_TYPE;

  type[GROUP_WAVE_SPEED_OF_SOUND] = DOUBLE_PRECISION;
  data_length[GROUP_WAVE_SPEED_OF_SOUND] = 1;
  data_class[GROUP_WAVE_SPEED_OF_SOUND] = WAVE;
  data_required[GROUP_WAVE_SPEED_OF_SOUND] = GROUP_TYPE;

  type[ICONTROL] = INTEGER;
  data_length[ICONTROL] = 1;
  no_index[ICONTROL] = 1;
  external[ICONTROL] = 0;

  type[INCLUDE] = INTEGER;
  data_length[INCLUDE] = 1;
  no_index[INCLUDE] = 1;
  external[INCLUDE] = 0;

  type[INITIALIZATION_VALUES] = INTEGER;
  data_length[INITIALIZATION_VALUES] = DATA_ITEM_SIZE;
  no_index[INITIALIZATION_VALUES] = 1;
  external[INITIALIZATION_VALUES] = 0;
  fixed_length[INITIALIZATION_VALUES] = 0;

  type[INPUT_ABAQUS] = INTEGER;
  data_length[INPUT_ABAQUS] = 1;
  no_index[INPUT_ABAQUS] = 1;
  external[INPUT_ABAQUS] = 0;

  type[INPUT_ABAQUS_CONTINUE] = INTEGER;
  data_length[INPUT_ABAQUS_CONTINUE] = 1;
  no_index[INPUT_ABAQUS_CONTINUE] = 1;
  external[INPUT_ABAQUS_CONTINUE] = 0;

  type[INPUT_ABAQUS_GROUP] = INTEGER;
  data_length[INPUT_ABAQUS_GROUP] = 1;
  no_index[INPUT_ABAQUS_GROUP] = 1;
  external[INPUT_ABAQUS_GROUP] = 0;

  type[INPUT_ABAQUS_MESH] = INTEGER;
  data_length[INPUT_ABAQUS_MESH] = 1;
  no_index[INPUT_ABAQUS_MESH] = 1;
  external[INPUT_ABAQUS_MESH] = 0;

  type[INPUT_ABAQUS_NAME] = INTEGER;
  data_length[INPUT_ABAQUS_NAME] = DATA_ITEM_SIZE;
  no_index[INPUT_ABAQUS_NAME] = 1;
  external[INPUT_ABAQUS_NAME] = 0;
  fixed_length[INPUT_ABAQUS_NAME] = 0;

  type[INPUT_ABAQUS_SET] = INTEGER;
  data_length[INPUT_ABAQUS_SET] = DATA_ITEM_SIZE;
  no_index[INPUT_ABAQUS_SET] = 1;
  external[INPUT_ABAQUS_SET] = 0;
  fixed_length[INPUT_ABAQUS_SET] = 0;

  type[INPUT_FEFLOW_FEM] = INTEGER;
  data_length[INPUT_FEFLOW_FEM] = 1;
  no_index[INPUT_FEFLOW_FEM] = 1;
  external[INPUT_FEFLOW_FEM] = 0;

  type[INPUT_FEFLOW_MESH] = INTEGER;
  data_length[INPUT_FEFLOW_MESH] = 1;
  no_index[INPUT_FEFLOW_MESH] = 1;
  external[INPUT_FEFLOW_MESH] = 0;

  type[INPUT_FEFLOW_MESH_HYDRAULIC_HEAD] = INTEGER;
  data_length[INPUT_FEFLOW_MESH_HYDRAULIC_HEAD] = 1;
  no_index[INPUT_FEFLOW_MESH_HYDRAULIC_HEAD] = 1;
  external[INPUT_FEFLOW_MESH_HYDRAULIC_HEAD] = 0;

  type[INPUT_GMSH] = INTEGER;
  data_length[INPUT_GMSH] = 1;
  no_index[INPUT_GMSH] = 1;
  external[INPUT_GMSH] = 0;

  type[INVERSE_HISTORY] = DOUBLE_PRECISION;
  data_length[INVERSE_HISTORY] = 2;
  no_index[INVERSE_HISTORY] = 1;
  external[INVERSE_HISTORY] = 0;
  data_class[INVERSE_HISTORY] = INVERSE;

  type[INVERSE_ITERATIONS] = INTEGER;
  data_length[INVERSE_ITERATIONS] = 1;
  no_index[INVERSE_ITERATIONS] = 1;
  data_class[INVERSE_ITERATIONS] = INVERSE;

  type[INVERSE_ITERATION_NUMBER] = INTEGER;
  data_length[INVERSE_ITERATION_NUMBER] = 1;
  no_index[INVERSE_ITERATION_NUMBER] = 1;
  data_class[INVERSE_ITERATION_NUMBER] = INVERSE;

  type[INVERSE_PARAMETER] = INTEGER;
  data_length[INVERSE_PARAMETER] = 3;
  data_class[INVERSE_PARAMETER] = INVERSE;

  type[INVERSE_PARAMETER_LIMITS] = DOUBLE_PRECISION;
  data_length[INVERSE_PARAMETER_LIMITS] = 2;
  data_class[INVERSE_PARAMETER_LIMITS] = INVERSE;
  data_required[INVERSE_PARAMETER_LIMITS] = INVERSE_PARAMETER;

  type[INVERSE_PARAMETER_SENSITIVITY] = DOUBLE_PRECISION;
  data_length[INVERSE_PARAMETER_SENSITIVITY] = 3;
  external[INVERSE_PARAMETER_SENSITIVITY] = 0;
  data_class[INVERSE_PARAMETER_SENSITIVITY] = INVERSE;
  data_required[INVERSE_PARAMETER_SENSITIVITY] = INVERSE_PARAMETER;

  type[INVERSE_PARAMETER_STEP] = DOUBLE_PRECISION;
  data_length[INVERSE_PARAMETER_STEP] = 1;
  data_class[INVERSE_PARAMETER_STEP] = INVERSE;
  data_required[INVERSE_PARAMETER_STEP] = INVERSE_PARAMETER;

  type[INVERSE_PARAMETER_VARIATION] = DOUBLE_PRECISION;
  data_length[INVERSE_PARAMETER_VARIATION] = 1;
  data_class[INVERSE_PARAMETER_VARIATION] = INVERSE;
  data_required[INVERSE_PARAMETER_VARIATION] = INVERSE_PARAMETER;

  type[INVERSE_TARGET] = INTEGER;
  data_length[INVERSE_TARGET] = 3;
  data_class[INVERSE_TARGET] = INVERSE;

  type[INVERSE_TARGET_DATA] = DOUBLE_PRECISION;
  data_length[INVERSE_TARGET_DATA] = 3;
  fixed_length[INVERSE_TARGET_DATA] = 0;
  data_class[INVERSE_TARGET_DATA] = INVERSE;
  data_required[INVERSE_TARGET_DATA] = INVERSE_TARGET;

  type[INVERSE_TARGET_TIMESTEP] = INTEGER;
  data_length[INVERSE_TARGET_TIMESTEP] = 1;
  data_class[INVERSE_TARGET_TIMESTEP] = INVERSE;
  data_required[INVERSE_TARGET_TIMESTEP] = INVERSE_TARGET;

  // C80: -reduced value of group_integration_method (manual 6.620)

  // C80.1 / C80.2: -volumetric / -lambda values of
  // group_element_selective_reduced_integration (GNU-only extension;
  // the C80.1 -both value was removed, input.cc rejects it)

  type[MATERI_DENSITY_MINIMUM] = DOUBLE_PRECISION;
  data_length[MATERI_DENSITY_MINIMUM] = 1;
  no_index[MATERI_DENSITY_MINIMUM] = 1;

  type[MATERI_DIFFUSION_MINIMUM] = DOUBLE_PRECISION;
  data_length[MATERI_DIFFUSION_MINIMUM] = 1;
  no_index[MATERI_DIFFUSION_MINIMUM] = 1;

  type[MATERI_DIFFUSION_ADJUST_GEOMETRY] = INTEGER;
  data_length[MATERI_DIFFUSION_ADJUST_GEOMETRY] = 4;
  data_class[MATERI_DIFFUSION_ADJUST_GEOMETRY] = MATERI_DIFFUSION;

  type[MATERI_DIFFUSION_CORRECT] = INTEGER;
  data_length[MATERI_DIFFUSION_CORRECT] = 1;
  data_class[MATERI_DIFFUSION_CORRECT] = MATERI_DIFFUSION;
  no_index[MATERI_DIFFUSION_CORRECT] = 1;

  type[MATERI_DIFFUSION_FILL_GEOMETRY] = INTEGER;
  data_length[MATERI_DIFFUSION_FILL_GEOMETRY] = 2;
  data_class[MATERI_DIFFUSION_FILL_GEOMETRY] = MATERI_DIFFUSION;

  type[MATERI_DIFFUSION_FILL_EPSVELOCITY] = DOUBLE_PRECISION;
  data_length[MATERI_DIFFUSION_FILL_EPSVELOCITY] = 1;
  data_class[MATERI_DIFFUSION_FILL_EPSVELOCITY] = MATERI_DIFFUSION;
  no_index[MATERI_DIFFUSION_FILL_EPSVELOCITY] = 1;

  type[MATERI_DIFFUSION_SMOOTH] = INTEGER;
  data_length[MATERI_DIFFUSION_SMOOTH] = 1;
  data_class[MATERI_DIFFUSION_SMOOTH] = MATERI_DIFFUSION;
  no_index[MATERI_DIFFUSION_SMOOTH] = 1;

  type[MATERI_DIFFUSION_TEMPERATURE] = DOUBLE_PRECISION;
  data_length[MATERI_DIFFUSION_TEMPERATURE] = 1;
  data_class[MATERI_DIFFUSION_TEMPERATURE] = MATERI_DIFFUSION;
  no_index[MATERI_DIFFUSION_TEMPERATURE] = 1;

  type[MATERI_DISPLACEMENT_RELATIVE_REF] = DOUBLE_PRECISION;
  data_length[MATERI_DISPLACEMENT_RELATIVE_REF] = 1;
  no_index[MATERI_DISPLACEMENT_RELATIVE_REF] = 1;
  version_all[MATERI_DISPLACEMENT_RELATIVE_REF] = 1;
  data_class[MATERI_DISPLACEMENT_RELATIVE_REF] = MATERI;

  // mrange / mstring (manual Professional 4.55 / 4.56): initialization
  // part keywords (read in input.cc, not stored as data records)

  // words of materi_plasti_hypo_substepping_order

  type[MAXWELL_FREQUENCY_EXCITATION] = DOUBLE_PRECISION;
  data_length[MAXWELL_FREQUENCY_EXCITATION] = 1;
  data_class[MAXWELL_FREQUENCY_EXCITATION] = MAXWELL_FREQUENCY;
  no_index[MAXWELL_FREQUENCY_EXCITATION] = 1;

  type[MAXWELL_SCATTER_ENERGYCONSERVATION] = INTEGER;
  data_length[MAXWELL_SCATTER_ENERGYCONSERVATION] = 1;
  data_class[MAXWELL_SCATTER_ENERGYCONSERVATION] = MAXWELL;
  no_index[MAXWELL_SCATTER_ENERGYCONSERVATION] = 1;

  type[MAXWELL_SCATTER_MATRIX_AMPLITUDE] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_MATRIX_AMPLITUDE] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_MATRIX_AMPLITUDE] = MAXWELL;
  fixed_length[MAXWELL_SCATTER_MATRIX_AMPLITUDE] = 0;
  no_index[MAXWELL_SCATTER_MATRIX_AMPLITUDE] = 1;

  type[MAXWELL_SCATTER_MATRIX_AMPLITUDEDB] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_MATRIX_AMPLITUDEDB] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_MATRIX_AMPLITUDEDB] = MAXWELL;
  fixed_length[MAXWELL_SCATTER_MATRIX_AMPLITUDEDB] = 0;
  no_index[MAXWELL_SCATTER_MATRIX_AMPLITUDEDB] = 1;

  type[MAXWELL_SCATTER_MATRIX_IMAGINARY] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_MATRIX_IMAGINARY] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_MATRIX_IMAGINARY] = MAXWELL;
  fixed_length[MAXWELL_SCATTER_MATRIX_IMAGINARY] = 0;
  no_index[MAXWELL_SCATTER_MATRIX_IMAGINARY] = 1;

  type[MAXWELL_SCATTER_MATRIX_PHASE] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_MATRIX_PHASE] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_MATRIX_PHASE] = MAXWELL;
  fixed_length[MAXWELL_SCATTER_MATRIX_PHASE] = 0;
  no_index[MAXWELL_SCATTER_MATRIX_PHASE] = 1;

  type[MAXWELL_SCATTER_MATRIX_REAL] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_MATRIX_REAL] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_MATRIX_REAL] = MAXWELL;
  fixed_length[MAXWELL_SCATTER_MATRIX_REAL] = 0;
  no_index[MAXWELL_SCATTER_MATRIX_REAL] = 1;

  type[MAXWELL_SCATTER_PORT_INPUT] = INTEGER;
  data_length[MAXWELL_SCATTER_PORT_INPUT] = 2;
  data_class[MAXWELL_SCATTER_PORT_INPUT] = MAXWELL;
  no_index[MAXWELL_SCATTER_PORT_INPUT] = 1;

  type[MAXWELL_SCATTER_PORT_OUTPUT] = INTEGER;
  data_length[MAXWELL_SCATTER_PORT_OUTPUT] = DATA_ITEM_SIZE;
  data_class[MAXWELL_SCATTER_PORT_OUTPUT] = MAXWELL;
  no_index[MAXWELL_SCATTER_PORT_OUTPUT] = 1;
  fixed_length[MAXWELL_SCATTER_PORT_OUTPUT] = 0;

  type[MAXWELL_SCATTER_PARAMETERS] = DOUBLE_PRECISION;
  data_length[MAXWELL_SCATTER_PARAMETERS] = 2;
  data_class[MAXWELL_SCATTER_PARAMETERS] = MAXWELL;
  no_index[MAXWELL_SCATTER_PARAMETERS] = 1;

  type[MESH_ACTIVATE_GRAVITY_ELEMENT] = INTEGER;
  data_length[MESH_ACTIVATE_GRAVITY_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[MESH_ACTIVATE_GRAVITY_ELEMENT] = 0;
  data_class[MESH_ACTIVATE_GRAVITY_ELEMENT] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_ACTIVATE_GRAVITY_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[MESH_ACTIVATE_GRAVITY_ELEMENT_GROUP] = 0;
  data_class[MESH_ACTIVATE_GRAVITY_ELEMENT_GROUP] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_GEOMETRY] = INTEGER;
  data_length[MESH_ACTIVATE_GRAVITY_GEOMETRY] = 2;
  data_class[MESH_ACTIVATE_GRAVITY_GEOMETRY] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_METHOD] = INTEGER;
  data_length[MESH_ACTIVATE_GRAVITY_METHOD] = 1;
  data_class[MESH_ACTIVATE_GRAVITY_METHOD] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_STIFFNESS_FACTOR] = DOUBLE_PRECISION;
  data_length[MESH_ACTIVATE_GRAVITY_STIFFNESS_FACTOR] = 1;
  data_class[MESH_ACTIVATE_GRAVITY_STIFFNESS_FACTOR] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_TIME] = DOUBLE_PRECISION;
  data_length[MESH_ACTIVATE_GRAVITY_TIME] = 2;
  data_class[MESH_ACTIVATE_GRAVITY_TIME] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_TIME_INITIAL] = DOUBLE_PRECISION;
  data_length[MESH_ACTIVATE_GRAVITY_TIME_INITIAL] = 1;
  data_class[MESH_ACTIVATE_GRAVITY_TIME_INITIAL] = CONTROL;

  type[MESH_ACTIVATE_GRAVITY_TIME_STRAIN_SETTLEMENT] = INTEGER;
  data_length[MESH_ACTIVATE_GRAVITY_TIME_STRAIN_SETTLEMENT] = 1;
  data_class[MESH_ACTIVATE_GRAVITY_TIME_STRAIN_SETTLEMENT] = CONTROL;

  type[NODE] = DOUBLE_PRECISION;
  data_length[NODE] = ini.ndim;
  version_all[NODE] = 1;
  data_class[NODE] = NODE;

  type[NODE_ADJUST] = INTEGER;
  data_length[NODE_ADJUST] = 1;
  version_all[NODE_ADJUST] = 1;
  data_class[NODE_ADJUST] = NODE;
  external[NODE_ADJUST] = 0;
  data_required[NODE_ADJUST] = NODE;

  type[NODE_BOUNDARY] = INTEGER;
  data_length[NODE_BOUNDARY] = 1;
  version_all[NODE_BOUNDARY] = 1;
  data_class[NODE_BOUNDARY] = NODE;
  data_required[NODE_BOUNDARY] = NODE;

  type[NODE_BOUNDED] = INTEGER;
  data_length[NODE_BOUNDED] = ini.npuknwn;
  external[NODE_BOUNDED] = 0;
  data_class[NODE_BOUNDED] = NODE;
  data_required[NODE_BOUNDED] = NODE;

  type[NODE_BOUNDED_INDEX] = INTEGER;
  data_length[NODE_BOUNDED_INDEX] = ini.npuknwn;
  print_only[NODE_BOUNDED_INDEX] = 1;
  data_class[NODE_BOUNDED_INDEX] = NODE;
  data_required[NODE_BOUNDED_INDEX] = NODE;

  // element_print_group_data_values (6.446): per element the values of
  // the print_group_data records (group.cc, F5 T2 V4)

  type[ELEMENT_PRINT_GROUP_DATA_VALUES] = DOUBLE_PRECISION;
  data_length[ELEMENT_PRINT_GROUP_DATA_VALUES] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_PRINT_GROUP_DATA_VALUES] = 0;
  print_only[ELEMENT_PRINT_GROUP_DATA_VALUES] = 1;
  data_class[ELEMENT_PRINT_GROUP_DATA_VALUES] = ELEMENT;

  // element_intpnt_h / _iso_coord / _method / _npoint (manual Professional
  // 6.438 / 6.439 / 6.442 / 6.443): the integration rule of the element,
  // filled in every step_start() (polynom.cc element_intpnt_set, F5 T2
  // V4b). h: per point the nnol values; iso_coord: per point ndim values.

  type[ELEMENT_INTPNT_H] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_H] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_INTPNT_H] = 0;
  print_only[ELEMENT_INTPNT_H] = 1;
  data_class[ELEMENT_INTPNT_H] = ELEMENT;

  type[ELEMENT_INTPNT_ISO_COORD] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_ISO_COORD] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_INTPNT_ISO_COORD] = 0;
  print_only[ELEMENT_INTPNT_ISO_COORD] = 1;
  data_class[ELEMENT_INTPNT_ISO_COORD] = ELEMENT;

  type[ELEMENT_INTPNT_METHOD] = INTEGER;
  data_length[ELEMENT_INTPNT_METHOD] = 1;
  print_only[ELEMENT_INTPNT_METHOD] = 1;
  data_class[ELEMENT_INTPNT_METHOD] = ELEMENT;

  type[ELEMENT_INTPNT_NPOINT] = INTEGER;
  data_length[ELEMENT_INTPNT_NPOINT] = 1;
  print_only[ELEMENT_INTPNT_NPOINT] = 1;
  data_class[ELEMENT_INTPNT_NPOINT] = ELEMENT;

  // element_intpnt_coord / _detf / _dof_average (2026-12-01, measured on
  // the Professional 02-08-2026): per point the ndim physical
  // coordinates; per point 1 + the linear volumetric strain of the
  // displacement (1 without materi_displacement); the plain mean over the
  // points of element_intpnt_dof (nuknwn values). Set by
  // element_intpnt_set every step_start and before a database print.

  type[ELEMENT_INTPNT_COORD] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_COORD] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_INTPNT_COORD] = 0;
  print_only[ELEMENT_INTPNT_COORD] = 1;
  data_class[ELEMENT_INTPNT_COORD] = ELEMENT;

  type[ELEMENT_INTPNT_DETF] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_DETF] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_INTPNT_DETF] = 0;
  print_only[ELEMENT_INTPNT_DETF] = 1;
  data_class[ELEMENT_INTPNT_DETF] = ELEMENT;

  type[ELEMENT_INTPNT_DOF_AVERAGE] = DOUBLE_PRECISION;
  data_length[ELEMENT_INTPNT_DOF_AVERAGE] = DATA_ITEM_SIZE;
  fixed_length[ELEMENT_INTPNT_DOF_AVERAGE] = 0;
  print_only[ELEMENT_INTPNT_DOF_AVERAGE] = 1;
  data_class[ELEMENT_INTPNT_DOF_AVERAGE] = ELEMENT;

  type[NODE_DAMPING] = DOUBLE_PRECISION;
  data_length[NODE_DAMPING] = ini.ndim;
  version_all[NODE_DAMPING] = 1;
  data_class[NODE_DAMPING] = NODE;
  data_required[NODE_DAMPING] = NODE;

  type[NODE_CONVECTION_APPLY] = INTEGER;
  data_length[NODE_CONVECTION_APPLY] = 1;
  version_all[NODE_CONVECTION_APPLY] = 1;
  data_class[NODE_CONVECTION_APPLY] = NODE;
  data_required[NODE_CONVECTION_APPLY] = NODE;

  type[NODE_DYNAMIC_PRESSURE] = DOUBLE_PRECISION;
  data_length[NODE_DYNAMIC_PRESSURE] = 1;
  version_all[NODE_DYNAMIC_PRESSURE] = 1;
  data_class[NODE_DYNAMIC_PRESSURE] = NODE;
  data_required[NODE_DYNAMIC_PRESSURE] = NODE;

  type[NODE_FORCE] = DOUBLE_PRECISION;
  data_length[NODE_FORCE] = ini.ndim;
  version_all[NODE_FORCE] = 1;
  data_class[NODE_FORCE] = NODE;
  data_required[NODE_FORCE] = NODE;

  type[NODE_INERTIA] = DOUBLE_PRECISION;
  data_length[NODE_INERTIA] = ini.ndim;
  version_all[NODE_INERTIA] = 1;
  data_class[NODE_INERTIA] = NODE;
  data_required[NODE_INERTIA] = NODE;

  type[NODE_DOF] = DOUBLE_PRECISION;
  data_length[NODE_DOF] = ini.nuknwn;
  version_all[NODE_DOF] = 1;
  data_class[NODE_DOF] = NODE;
  data_required[NODE_DOF] = NODE;

  type[NODE_DOF_CALCUL] = DOUBLE_PRECISION;
  data_length[NODE_DOF_CALCUL] = MCALCUL_START;
  fixed_length[NODE_DOF_CALCUL] = 0;
  version_all[NODE_DOF_CALCUL] = 1;
  data_class[NODE_DOF_CALCUL] = NODE;
  data_required[NODE_DOF_CALCUL] = NODE;

  type[NODE_DOF_START_REFINED] = DOUBLE_PRECISION;
  data_length[NODE_DOF_START_REFINED] = ini.nuknwn;
  version_all[NODE_DOF_START_REFINED] = 1;
  data_class[NODE_DOF_START_REFINED] = NODE;
  data_required[NODE_DOF_START_REFINED] = NODE;

  // node_dof_previous_step: INTERNAL snapshot of the node dofs at the
  // START of the current time step (captured by top() before the
  // equilibrium iterations, one copy per step). Consumed by the
  // post_calcul operators -materi_stress -young_apparent and
  // -poisson_apparent (manual Professional 6.903): the apparent E and
  // Poisson ratio are determined from the INCREMENTAL strains and
  // stresses of the last time step, i.e. the difference between the
  // converged node dofs (VERSION_NORMAL at step_close) and this
  // snapshot. Not printed to the .dbs (external 0) and not versioned.

  type[NODE_DOF_PREVIOUS_STEP] = DOUBLE_PRECISION;
  data_length[NODE_DOF_PREVIOUS_STEP] = ini.nuknwn;
  external[NODE_DOF_PREVIOUS_STEP] = 0;
  data_class[NODE_DOF_PREVIOUS_STEP] = NODE;
  data_required[NODE_DOF_PREVIOUS_STEP] = NODE;

  type[NODE_DOF_TMP] = DOUBLE_PRECISION;
  data_length[NODE_DOF_TMP] = ini.nuknwn;
  external[NODE_DOF_TMP] = 0;
  data_class[NODE_DOF_TMP] = NODE;
  data_required[NODE_DOF_TMP] = NODE;

  type[NODE_EIGEN] = DOUBLE_PRECISION;
  data_length[NODE_EIGEN] = DATA_ITEM_SIZE;
  fixed_length[NODE_EIGEN] = 0;
  version_all[NODE_EIGEN] = 1;
  data_class[NODE_EIGEN] = NODE;
  data_required[NODE_EIGEN] = NODE;

  type[NODE_ELEMENT] = INTEGER;
  data_length[NODE_ELEMENT] = 0; // set run-time
  external[NODE_ELEMENT] = 0;
  fixed_length[NODE_ELEMENT] = 0;
  version_all[NODE_ELEMENT] = 1;
  data_class[NODE_ELEMENT] = NODE;
  data_required[NODE_ELEMENT] = NODE;

  type[NODE_LHSIDE] = DOUBLE_PRECISION;
  data_length[NODE_LHSIDE] = ini.npuknwn;
  // C184 (2026-12-12): printed, as the Professional 02-08-2026 does
  // (0 for the solved dofs, the element count for the recovered materi
  // dofs, set after the step by node_rhside_recovered_absolute); the
  // record is reset at every iteration_start, so an input value is inert.
  external[NODE_LHSIDE] = 1;
  data_class[NODE_LHSIDE] = NODE;
  data_required[NODE_LHSIDE] = NODE;

  type[NODE_MACRO_GENERATE] = INTEGER;
  data_length[NODE_MACRO_GENERATE] = 1;
  version_all[NODE_MACRO_GENERATE] = 1;
  data_class[NODE_MACRO_GENERATE] = NODE;
  data_required[NODE_MACRO_GENERATE] = NODE;
  external[NODE_MACRO_GENERATE] = 0;

  type[NODE_MASS] = DOUBLE_PRECISION;
  // FIX (2026-08-24): was 1, so node_mass in 2D/3D consumed only the
  // first component and the parser choked on the rest (node_mass was
  // effectively unusable since the GNU origins; node_damping and
  // node_stiffness correctly use ndim)
  data_length[NODE_MASS] = ini.ndim;
  version_all[NODE_MASS] = 1;
  data_class[NODE_MASS] = NODE;
  data_required[NODE_MASS] = NODE;

  type[NODE_NEL] = INTEGER;
  data_length[NODE_NEL] = 1;
  external[NODE_NEL] = 0;
  version_all[NODE_NEL] = 1;
  data_class[NODE_NEL] = NODE;
  data_required[NODE_NEL] = NODE;

  type[NODE_NODE] = INTEGER;
  data_length[NODE_NODE] = 0; // set run-time
  external[NODE_NODE] = 0;
  fixed_length[NODE_NODE] = 0;
  version_all[NODE_NODE] = 1;
  data_class[NODE_NODE] = NODE;
  data_required[NODE_NODE] = NODE;

  type[NODE_NONLOCAL] = INTEGER;
  data_length[NODE_NONLOCAL] = NONLOCAL_ITEM_SIZE;
  external[NODE_NONLOCAL] = 0;
  version_all[NODE_NONLOCAL] = 1;
  fixed_length[NODE_NONLOCAL] = 0;
  data_class[NODE_NONLOCAL] = NODE;
  data_required[NODE_NONLOCAL] = NODE;

  type[NODE_NONLOCAL_WEIGHT] = DOUBLE_PRECISION;
  data_length[NODE_NONLOCAL_WEIGHT] = NONLOCAL_ITEM_SIZE;
  external[NODE_NONLOCAL_WEIGHT] = 0;
  version_all[NODE_NONLOCAL_WEIGHT] = 1;
  fixed_length[NODE_NONLOCAL_WEIGHT] = 0;
  data_class[NODE_NONLOCAL_WEIGHT] = NODE;
  data_required[NODE_NONLOCAL_WEIGHT] = NODE;

  type[NODE_PHREATICLEVEL] = INTEGER;
  data_length[NODE_PHREATICLEVEL] = 1;
  version_all[NODE_PHREATICLEVEL] = 1;
  data_class[NODE_PHREATICLEVEL] = NODE;
  data_required[NODE_PHREATICLEVEL] = NODE;
  external[NODE_PHREATICLEVEL] = 0;

  type[NODE_PRINT] = DOUBLE_PRECISION;
  data_length[NODE_PRINT] = ini.ndim;
  version_all[NODE_PRINT] = 1;
  data_class[NODE_PRINT] = NODE;
  external[NODE_PRINT] = 0;

  type[NODE_REMESH_ALLOWED] = INTEGER;
  data_length[NODE_REMESH_ALLOWED] = ini.ndim;
  version_all[NODE_REMESH_ALLOWED] = 1;
  external[NODE_REMESH_ALLOWED] = 0;
  data_class[NODE_REMESH_ALLOWED] = NODE;
  data_required[NODE_REMESH_ALLOWED] = NODE;

  type[NODE_REMESH_VELOCITY] = DOUBLE_PRECISION;
  data_length[NODE_REMESH_VELOCITY] = ini.ndim;
  version_all[NODE_REMESH_VELOCITY] = 1;
  external[NODE_REMESH_VELOCITY] = 0;
  data_class[NODE_REMESH_VELOCITY] = NODE;
  data_required[NODE_REMESH_VELOCITY] = NODE;

  type[NODE_RHSIDE] = DOUBLE_PRECISION;
  data_length[NODE_RHSIDE] = ini.npuknwn;
  data_class[NODE_RHSIDE] = NODE;
  data_required[NODE_RHSIDE] = NODE;

  type[NODE_RHSIDE_PREVIOUS] = DOUBLE_PRECISION;
  data_length[NODE_RHSIDE_PREVIOUS] = ini.npuknwn;
  data_class[NODE_RHSIDE_PREVIOUS] = NODE;

  type[NODE_RHSIDE_PRINT] = DOUBLE_PRECISION;
  data_length[NODE_RHSIDE_PRINT] = ini.npuknwn;
  version_all[NODE_RHSIDE_PRINT] = 1;
  external[NODE_RHSIDE_PRINT] = 0;
  data_required[NODE_RHSIDE_PRINT] = NODE;

  type[NODE_START_REFINED] = DOUBLE_PRECISION;
  data_length[NODE_START_REFINED] = ini.ndim;
  version_all[NODE_START_REFINED] = 1;
  data_class[NODE_START_REFINED] = NODE;
  data_required[NODE_START_REFINED] = NODE;

  type[NODE_MESH] = INTEGER;
  data_length[NODE_MESH] = ini.ndim; // as mesh (C163; the Professional needs ndim words)
  version_all[NODE_MESH] = 1;
  data_class[NODE_MESH] = NODE;
  data_required[NODE_MESH] = NODE;

  type[NODE_SLIDE] = INTEGER;
  data_length[NODE_SLIDE] = 1;
  version_all[NODE_SLIDE] = 1;
  data_class[NODE_SLIDE] = NODE;
  data_required[NODE_SLIDE] = NODE;

  // Output records of the elastic-plastic slide law (slide.cc, manual
  // Professional 6.1042-6.1047): node_slide_direction = the local slide
  // frame (3 values normal + 3 values tangential), node_slide_f = the
  // plastic yield function value and node_slide_force = the slide forces
  // (first value = force on the slide geometry along the normal, second
  // = force on the slide geometry along the tangential direction; scaled
  // by 2*pi*r in axisymmetric problems). Computed per slide node at every
  // equilibrium iteration; the target_item tests (slide2) read them at
  // the end of the calculation.

  type[NODE_SLIDE_DIRECTION] = DOUBLE_PRECISION;
  data_length[NODE_SLIDE_DIRECTION] = 6;
  version_all[NODE_SLIDE_DIRECTION] = 1;
  data_class[NODE_SLIDE_DIRECTION] = NODE;
  data_required[NODE_SLIDE_DIRECTION] = NODE;

  type[NODE_SLIDE_F] = DOUBLE_PRECISION;
  data_length[NODE_SLIDE_F] = 1;
  version_all[NODE_SLIDE_F] = 1;
  data_class[NODE_SLIDE_F] = NODE;
  data_required[NODE_SLIDE_F] = NODE;

  type[NODE_SLIDE_FORCE] = DOUBLE_PRECISION;
  data_length[NODE_SLIDE_FORCE] = ini.ndim;
  version_all[NODE_SLIDE_FORCE] = 1;
  data_class[NODE_SLIDE_FORCE] = NODE;
  data_required[NODE_SLIDE_FORCE] = NODE;

    // C221: the slide displacement the slide_stiffness springs act on when
    // the model has no displacement dofs (a mesh fixed in space without
    // materi_displacement / materi_velocity_integrated): the sum of the
    // node velocity times the time step (slide.cc slide_spring).

  type[NODE_SLIDE_DISPLACEMENT] = DOUBLE_PRECISION;
  data_length[NODE_SLIDE_DISPLACEMENT] = ini.ndim;
  version_all[NODE_SLIDE_DISPLACEMENT] = 1;
  data_class[NODE_SLIDE_DISPLACEMENT] = NODE;
  data_required[NODE_SLIDE_DISPLACEMENT] = NODE;

  type[NODE_STATIC_PRESSURE] = DOUBLE_PRECISION;
  data_length[NODE_STATIC_PRESSURE] = 1;
  version_all[NODE_STATIC_PRESSURE] = 1;
  data_class[NODE_STATIC_PRESSURE] = NODE;
  data_required[NODE_STATIC_PRESSURE] = NODE;

  type[NODE_TOTAL_PRESSURE] = DOUBLE_PRECISION;
  data_length[NODE_TOTAL_PRESSURE] = 1;
  version_all[NODE_TOTAL_PRESSURE] = 1;
  data_class[NODE_TOTAL_PRESSURE] = NODE;
  data_required[NODE_TOTAL_PRESSURE] = NODE;
  type[NODE_DEFORMED_MESH] = DOUBLE_PRECISION;
  data_length[NODE_DEFORMED_MESH] = 1;
  version_all[NODE_DEFORMED_MESH] = 1;
  data_class[NODE_DEFORMED_MESH] = NODE;
  data_required[NODE_DEFORMED_MESH] = NODE;

  type[NODE_SET] = INTEGER;
  data_length[NODE_SET] = 1;
  version_all[NODE_SET] = 1;
  data_class[NODE_SET] = NODE;

  type[NODE_STIFFNESS] = DOUBLE_PRECISION;
  data_length[NODE_STIFFNESS] = ini.ndim;
  version_all[NODE_STIFFNESS] = 1;
  data_class[NODE_STIFFNESS] = NODE;
  data_required[NODE_STIFFNESS] = NODE;

  type[NONLOCAL_ELEMENT_INFO] = DOUBLE_PRECISION;
  data_length[NONLOCAL_ELEMENT_INFO] = 1+ini.npointmax*ini.ndim+ini.npointmax+2;
  version_all[NONLOCAL_ELEMENT_INFO] = 0;
  external[NONLOCAL_ELEMENT_INFO] = 0;
  data_class[NONLOCAL_ELEMENT_INFO] = ELEMENT;
  data_required[NONLOCAL_ELEMENT_INFO] = ELEMENT;

  type[NUMBER_ITERATIONS] = INTEGER;
  version_all[NUMBER_ITERATIONS] = 1;
  data_length[NUMBER_ITERATIONS] = 1;
  no_index[NUMBER_ITERATIONS] = 1;
  // C156 (2026-12-03): printed in the database, as the Professional
  // 02-08-2026 (iterations of the last time step)
  external[NUMBER_ITERATIONS] = 1;
  data_class[NUMBER_ITERATIONS] = NUMBER_ITERATIONS;

  // C156 (2026-12-03): step counters of the Professional 02-08-2026
  // (top.cc step_start / step_close): all time steps (number_steps and
  // number_timesteps_total) and the time steps of the current control
  // index (number_timesteps, 0 when the index is entered)

  type[NUMBER_STEPS] = INTEGER;
  data_length[NUMBER_STEPS] = 1;
  no_index[NUMBER_STEPS] = 1;
  external[NUMBER_STEPS] = 1;

  type[NUMBER_TIMESTEPS] = INTEGER;
  data_length[NUMBER_TIMESTEPS] = 1;
  no_index[NUMBER_TIMESTEPS] = 1;
  external[NUMBER_TIMESTEPS] = 1;

  type[NUMBER_TIMESTEPS_TOTAL] = INTEGER;
  data_length[NUMBER_TIMESTEPS_TOTAL] = 1;
  no_index[NUMBER_TIMESTEPS_TOTAL] = 1;
  external[NUMBER_TIMESTEPS_TOTAL] = 1;

  type[OPTIONS_CONVECTION] = INTEGER;
  data_length[OPTIONS_CONVECTION] = 1;
  no_index[OPTIONS_CONVECTION] = 1;

  type[OPTIONS_ELEMENT_DOF] = INTEGER;
  data_length[OPTIONS_ELEMENT_DOF] = 1;
  no_index[OPTIONS_ELEMENT_DOF] = 1;

  // global_element_dof_from_node_dof (manual Professional 6.554): -yes
  // initialises the element_intpnt_dof records that are not in the input
  // from the node_dof records, -no (default) starts them at zero (top.cc).

  type[GLOBAL_ELEMENT_DOF_FROM_NODE_DOF] = INTEGER;
  data_length[GLOBAL_ELEMENT_DOF_FROM_NODE_DOF] = 1;
  no_index[GLOBAL_ELEMENT_DOF_FROM_NODE_DOF] = 1;

  // convection_intpnt_apply (C73, GNU extension): -yes convects the
  // integration-point state with the material velocity on a mesh fixed in
  // space (map.cc convect_intpnt_state), -no (default) keeps it at the
  // points, as the Professional 02-08-2026.

  type[CONVECTION_INTPNT_APPLY] = INTEGER;
  data_length[CONVECTION_INTPNT_APPLY] = 1;
  no_index[CONVECTION_INTPNT_APPLY] = 1;

  // global_node_dof_empty (manual Professional 6.552): -yes (default) sets
  // the dofs of a node that is only connected to empty elements to zero
  // (bounda.cc node_dof_empty_apply).

  type[GLOBAL_NODE_DOF_EMPTY] = INTEGER;
  data_length[GLOBAL_NODE_DOF_EMPTY] = 1;
  no_index[GLOBAL_NODE_DOF_EMPTY] = 1;

  type[OPTIONS_ELEMENTLOOP] = INTEGER;
  data_length[OPTIONS_ELEMENTLOOP] = 1;
  no_index[OPTIONS_ELEMENTLOOP] = 1;

  type[OPTIONS_INERTIA] = INTEGER;
  data_length[OPTIONS_INERTIA] = 1;
  no_index[OPTIONS_INERTIA] = 1;

  type[OPTIONS_MATRIX_GROUP] = INTEGER;
  data_length[OPTIONS_MATRIX_GROUP] = 1;
  no_index[OPTIONS_MATRIX_GROUP] = 1;
  external[OPTIONS_MATRIX_GROUP] = 0;

  type[OPTIONS_MATRIX_LENGTH] = INTEGER;
  data_length[OPTIONS_MATRIX_LENGTH] = 1;
  no_index[OPTIONS_MATRIX_LENGTH] = 1;

  type[OPTIONS_MESH] = INTEGER;
  data_length[OPTIONS_MESH] = ini.ndim;
  no_index[OPTIONS_MESH] = 1;

  type[OPTIONS_NONLOCAL] = DOUBLE_PRECISION;
  data_length[OPTIONS_NONLOCAL] = 1;
  no_index[OPTIONS_NONLOCAL] = 1;

  type[OPTIONS_NONLOCAL_SOFTVAR] = DOUBLE_PRECISION;
  data_length[OPTIONS_NONLOCAL_SOFTVAR] = 1;
  no_index[OPTIONS_NONLOCAL_SOFTVAR] = 1;

  // nonlocal_name (manual Professional 6.898): the name of the
  // plasticity model treated nonlocal. The GNU applies the nonlocal
  // yield rule contribution to every model (plasti.cc), so the record
  // is accepted but has no per-model gate (partial).

  type[NONLOCAL_NAME] = INTEGER;
  data_length[NONLOCAL_NAME] = 1;
  no_index[NONLOCAL_NAME] = 1;

  type[OPTIONS_PROCESSORS] = INTEGER;
  data_length[OPTIONS_PROCESSORS] = 1;
  no_index[OPTIONS_PROCESSORS] = 1;

  type[PROCESSORS_MAXIMUM] = INTEGER;
  data_length[PROCESSORS_MAXIMUM] = 1;
  no_index[PROCESSORS_MAXIMUM] = 1;

  type[PROCESSORS_PARTITION] = INTEGER;
  data_length[PROCESSORS_PARTITION] = 1;
  no_index[PROCESSORS_PARTITION] = 1;

  type[OPTIONS_RELAXATION] = DOUBLE_PRECISION;
  data_length[OPTIONS_RELAXATION] = ini.nprinc;
  no_index[OPTIONS_RELAXATION] = 1;

  type[OPTIONS_RESIDUEFACTOR] = DOUBLE_PRECISION;
  data_length[OPTIONS_RESIDUEFACTOR] = ini.nprinc;
  no_index[OPTIONS_RESIDUEFACTOR] = 1;

  type[OPTIONS_SKIP_GRAVITY] = INTEGER;
  data_length[OPTIONS_SKIP_GRAVITY] = 1;
  no_index[OPTIONS_SKIP_GRAVITY] = 1;

  type[OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = INTEGER;
  data_length[OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = 1;
  no_index[OPTIONS_SKIP_GROUNDFLOW_NONLINEAR] = 1;

  type[OPTIONS_SKIP_PLASTICITY] = INTEGER;
  data_length[OPTIONS_SKIP_PLASTICITY] = 1;
  no_index[OPTIONS_SKIP_PLASTICITY] = 1;

  type[OPTIONS_SOLVER] = INTEGER;
  data_length[OPTIONS_SOLVER] = 1;
  no_index[OPTIONS_SOLVER] = 1;

  type[OPTIONS_SOLVER_BICG_ERROR] = DOUBLE_PRECISION;
  data_length[OPTIONS_SOLVER_BICG_ERROR] = 1;
  no_index[OPTIONS_SOLVER_BICG_ERROR] = 1;

  type[OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = DOUBLE_PRECISION;
  data_length[OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = 1;
  no_index[OPTIONS_SOLVER_BICG_ERROR_MINIMUM] = 1;

  type[OPTIONS_STABILIZATION] = INTEGER;
  data_length[OPTIONS_STABILIZATION] = 1;
  no_index[OPTIONS_STABILIZATION] = 1;

  type[POINT_MATERI_DIFFUSION] = DOUBLE_PRECISION;
  data_length[POINT_MATERI_DIFFUSION] = ini.ndim;
  version_all[POINT_MATERI_DIFFUSION] = 1;
  external[POINT_MATERI_DIFFUSION] = 0;

  type[POINT_MATERI_DIFFUSION_PREVIOUS] = DOUBLE_PRECISION;
  data_length[POINT_MATERI_DIFFUSION_PREVIOUS] = ini.ndim;
  version_all[POINT_MATERI_DIFFUSION_PREVIOUS] = 1;
  external[POINT_MATERI_DIFFUSION_PREVIOUS] = 0;

  type[POST_CALCUL] = INTEGER;
  data_length[POST_CALCUL] = 2*MCALCUL_PAIRS; // C138
  no_index[POST_CALCUL] = 1;
  fixed_length[POST_CALCUL] = 0;
  data_class[POST_CALCUL] = POST;

  type[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE] = 1;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGE] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON] = 1;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_EXCLUDE_EPSILON] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON] = 1;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_DIRECTION_INCLUDE_EPSILON] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_ELEMENT_GROUP] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_OUTER] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_OUTER] = 1;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_OUTER] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_OUTER] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_OUTER] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_PLOT_SWITCH] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_REFERENCE_POINT] = POST_CALCUL;

  type[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = 0;
  no_index[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = POST;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_THICKNESS_SWITCH] = POST_CALCUL;

  // per-node flag record of the -force family: -YES when the node
  // received the AVERAGED results of the quad9 middle plane
  // (post_calcul_materi_stress_force_average -yes), consumed by
  // control_print_materi_stress_force -primary through the
  // msf_node_is_averaged() hook (print_materi_stress_force.cc).
  // NODE class + version_all=1 so that db_version_copy and the
  // renumbering of the print (VERSION_PRINT) carry it like
  // NODE_DOF_CALCUL.

  type[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE] = INTEGER;
  data_length[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE] = 1;
  version_all[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE] = 1;
  data_class[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE] = NODE;
  data_required[POST_CALCUL_MATERI_STRESS_FORCE_AVERAGED_NODE] = NODE;

  // item names of post_calcul -materi_stress -force (manual
  // Professional 6.913): -norx_sig, -nory_sig, -nors_sig, ... are the
  // VALUE names of target_item records against the flat NODE_DOF_CALCUL
  // layout (target_item N -node_dof_calcul <node> -norx_sig). These are
  // PURE NAME entries (no record: type/class stay default): exit_tn
  // (miscel.cc) maps them to the slot of the item via post_calcul_names.

  // item names of the groundflow pressure split (manual Professional
  // 6.913 area): post_calcul -groundflow_pressure -total_pressure/
  // -static_pressure/-dynamic_pressure generate the item names -to_pres,
  // -st_pres, -dy_pres (target_item N -post_point_dof_calcul <post> -to_pres).
  // Pure name entries, same resolution as the *_sig family.

  type[POST_CALCUL_SCAL_VEC_MAT] = INTEGER;
  data_length[POST_CALCUL_SCAL_VEC_MAT] = MCALCUL;
  fixed_length[POST_CALCUL_SCAL_VEC_MAT] = 0;
  no_index[POST_CALCUL_SCAL_VEC_MAT] = 1;
  external[POST_CALCUL_SCAL_VEC_MAT] = 0;
  data_class[POST_CALCUL_SCAL_VEC_MAT] = POST;

  type[POST_CALCUL_UNKNOWN_OPERAT] = INTEGER;
  data_length[POST_CALCUL_UNKNOWN_OPERAT] = 2*MCALCUL;
  fixed_length[POST_CALCUL_UNKNOWN_OPERAT] = 0;
  no_index[POST_CALCUL_UNKNOWN_OPERAT] = 1;
  external[POST_CALCUL_UNKNOWN_OPERAT] = 0;
  data_class[POST_CALCUL_UNKNOWN_OPERAT] = POST;

  type[POST_ERROR_ITEM] = INTEGER;
  data_length[POST_ERROR_ITEM] = 3;
  data_class[POST_ERROR_ITEM] = POST;

  type[POST_ERROR_MESH1] = DOUBLE_PRECISION;
  data_length[POST_ERROR_MESH1] = 1;
  external[POST_ERROR_MESH1] = 0;
  data_class[POST_ERROR_MESH1] = POST;

  type[POST_ERROR_MESH2] = DOUBLE_PRECISION;
  data_length[POST_ERROR_MESH2] = 1;
  external[POST_ERROR_MESH2] = 0;
  data_class[POST_ERROR_MESH2] = POST;

  type[POST_ERROR_RESULT] = DOUBLE_PRECISION;
  data_length[POST_ERROR_RESULT] = 1;
  data_class[POST_ERROR_RESULT] = POST;

  type[POST_FORCE_EDGE_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_FORCE_EDGE_SUMMED] = ini.ndim;
  data_class[POST_FORCE_EDGE_SUMMED] = POST;
  no_index[POST_FORCE_EDGE_SUMMED] = 1;

  type[POST_GLOBAL] = INTEGER;
  data_length[POST_GLOBAL] = DATA_ITEM_SIZE;
  data_class[POST_GLOBAL] = POST;
  fixed_length[POST_GLOBAL] = 0;
  no_index[POST_GLOBAL] = 1;

  type[POST_INTEGRATE] = INTEGER;
  data_length[POST_INTEGRATE] = 3;
  data_class[POST_INTEGRATE] = POST;

  type[POST_INTEGRATE_RESULT] = DOUBLE_PRECISION;
  data_length[POST_INTEGRATE_RESULT] = 1;
  data_class[POST_INTEGRATE_RESULT] = POST;

  type[POST_LINE] = DOUBLE_PRECISION;
  data_length[POST_LINE] = 2*ini.ndim;
  data_class[POST_LINE] = POST;

  type[POST_LINE_DOF] = DOUBLE_PRECISION;
  data_length[POST_LINE_DOF] = ini.nuknwn;
  data_class[POST_LINE_DOF] = POST;

  type[POST_LINE_DOF_CALCUL] = DOUBLE_PRECISION;
  data_length[POST_LINE_DOF_CALCUL] = MCALCUL_START;
  fixed_length[POST_LINE_DOF_CALCUL] = 0;
  data_class[POST_LINE_DOF_CALCUL] = POST;

  type[POST_LINE_MOMENT] = INTEGER;
  data_length[POST_LINE_MOMENT] = 1;
  data_class[POST_LINE_MOMENT] = POST;

  type[POST_LINE_N] = INTEGER;
  data_length[POST_LINE_N] = 1;
  data_class[POST_LINE_N] = POST;

  type[POST_LINE_OPERAT] = INTEGER;
  data_length[POST_LINE_OPERAT] = 1;
  data_class[POST_LINE_OPERAT] = POST;

  type[POST_NODE] = INTEGER;
  // index data_item operat and a geometry entity, -all, a node number or a
  // node range -ra .. -ra (manual Professional 6.947; C175)
  data_length[POST_NODE] = DATA_ITEM_SIZE;
  fixed_length[POST_NODE] = 0;
  data_class[POST_NODE] = POST;

  type[POST_NODE_RESULT] = DOUBLE_PRECISION;
  data_length[POST_NODE_RESULT] = MCALCUL;
  fixed_length[POST_NODE_RESULT] = 0;
  data_class[POST_NODE_RESULT] = POST;

  type[POST_NODE_RHSIDE_FIXED] = DOUBLE_PRECISION;
  data_length[POST_NODE_RHSIDE_FIXED] = ini.npuknwn;
  data_class[POST_NODE_RHSIDE_FIXED] = POST;
  no_index[POST_NODE_RHSIDE_FIXED] = 1;

  type[POST_NODE_RHSIDE_FREE] = DOUBLE_PRECISION;
  data_length[POST_NODE_RHSIDE_FREE] = ini.npuknwn;
  data_class[POST_NODE_RHSIDE_FREE] = POST;
  no_index[POST_NODE_RHSIDE_FREE] = 1;

  type[POST_NODE_RHSIDE_RATIO] = DOUBLE_PRECISION;
  data_length[POST_NODE_RHSIDE_RATIO] = 1;
  data_class[POST_NODE_RHSIDE_RATIO] = POST;
  no_index[POST_NODE_RHSIDE_RATIO] = 1;

  type[POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES] = INTEGER;
  data_length[POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES] = DATA_ITEM_SIZE;
  data_class[POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES] = POST;
  fixed_length[POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES] = 0;
  no_index[POST_NODE_RHSIDE_RATIO_UNKNOWNTYPES] = 1;

  type[POST_POINT] = DOUBLE_PRECISION;
  data_length[POST_POINT] = ini.ndim;
  data_class[POST_POINT] = POST;

  type[POST_POINT_DOF] = DOUBLE_PRECISION;
  data_length[POST_POINT_DOF] = ini.nuknwn;
  data_class[POST_POINT_DOF] = POST;

  type[POST_POINT_DOF_CALCUL] = DOUBLE_PRECISION;
  data_length[POST_POINT_DOF_CALCUL] = MCALCUL_START;
  fixed_length[POST_POINT_DOF_CALCUL] = 0;
  data_class[POST_POINT_DOF_CALCUL] = POST;

  type[POST_POINT_MOVE] = INTEGER;
  data_length[POST_POINT_MOVE] = 1;
  no_index[POST_POINT_MOVE] = 1;
  data_class[POST_POINT_MOVE] = POST;

  type[POST_QUADRILATERAL] = DOUBLE_PRECISION;
  data_length[POST_QUADRILATERAL] = 4*ini.ndim;
  data_class[POST_QUADRILATERAL] = POST;

  type[POST_QUADRILATERAL_DOF] = DOUBLE_PRECISION;
  data_length[POST_QUADRILATERAL_DOF] = ini.nuknwn;
  data_class[POST_QUADRILATERAL_DOF] = POST;

  type[POST_QUADRILATERAL_DOF_CALCUL] = DOUBLE_PRECISION;
  data_length[POST_QUADRILATERAL_DOF_CALCUL] = DATA_ITEM_SIZE;
  fixed_length[POST_QUADRILATERAL_DOF_CALCUL] = 0;
  data_class[POST_QUADRILATERAL_DOF_CALCUL] = POST;

  type[POST_QUADRILATERAL_N] = INTEGER;
  data_length[POST_QUADRILATERAL_N] = 1;
  data_class[POST_QUADRILATERAL_N] = POST;

  type[PRINT_ARITHMETIC] = INTEGER;
  data_length[PRINT_ARITHMETIC] = 1;
  no_index[PRINT_ARITHMETIC] = 1;

  type[PRINT_CONTROL] = INTEGER;
  data_length[PRINT_CONTROL] = 1;
  no_index[PRINT_CONTROL] = 1;

  type[PRINT_DEFINE] = INTEGER;
  data_length[PRINT_DEFINE] = 1;
  no_index[PRINT_DEFINE] = 1;

  // print_debug -yes/-no (Professional input of slide3): switches the
  // routine-level debug prints (set_swit) on/off. Parsed for
  // compatibility; the GNU's debug output is driven by print_where.

  type[PRINT_DEBUG] = INTEGER;
  data_length[PRINT_DEBUG] = 1;
  data_class[PRINT_DEBUG] = PRINT;
  no_index[PRINT_DEBUG] = 1;

  type[PRINT_FAILURE] = INTEGER;
  data_length[PRINT_FAILURE] = 1;
  data_class[PRINT_FAILURE] = PRINT;
  no_index[PRINT_FAILURE] = 1;

  type[PRINT_MESH_DOF] = INTEGER;
  data_length[PRINT_MESH_DOF] = DATA_ITEM_SIZE;
  fixed_length[PRINT_MESH_DOF] = 0;
  no_index[PRINT_MESH_DOF] = 1;
  data_class[PRINT_MESH_DOF] = PRINT;

  type[PRINT_MESH_DOF_GEOMETRY] = INTEGER;
  data_length[PRINT_MESH_DOF_GEOMETRY] = 2;
  no_index[PRINT_MESH_DOF_GEOMETRY] = 1;
  data_class[PRINT_MESH_DOF_GEOMETRY] = PRINT;

  type[PRINT_MESH_DOF_VALUES] = DOUBLE_PRECISION;
  data_length[PRINT_MESH_DOF_VALUES] = DATA_ITEM_SIZE;
  fixed_length[PRINT_MESH_DOF_VALUES] = 0;
  no_index[PRINT_MESH_DOF_VALUES] = 1;
  data_class[PRINT_MESH_DOF_VALUES] = PRINT;

  type[PRINT_FILTER] = INTEGER;
  data_length[PRINT_FILTER] = DATA_ITEM_SIZE;
  fixed_length[PRINT_FILTER] = 0;
  data_class[PRINT_FILTER] = PRINT;

  type[PRINT_LASTDATABASE] = INTEGER;
  data_length[PRINT_LASTDATABASE] = 1;
  data_class[PRINT_LASTDATABASE] = PRINT;
  no_index[PRINT_LASTDATABASE] = 1;

  type[PRINT_SOLVER] = INTEGER;
  data_length[PRINT_SOLVER] = 1;
  no_index[PRINT_SOLVER] = 1;

  type[PRINT_WHERE] = INTEGER;
  data_length[PRINT_WHERE] = 1;
  data_class[PRINT_WHERE] = PRINT;
  no_index[PRINT_WHERE] = 1;

  type[REPEAT_CALCULATE_RESULT] = DOUBLE_PRECISION;
  data_length[REPEAT_CALCULATE_RESULT] = 2;
  data_class[REPEAT_CALCULATE_RESULT] = CALCUL;

  type[REPEAT_SAVE_RESULT] = DOUBLE_PRECISION;
  data_length[REPEAT_SAVE_RESULT] = MCALCUL_START;
  fixed_length[REPEAT_SAVE_RESULT] = 0;
  data_class[REPEAT_SAVE_RESULT] = CALCUL;

  // -plus_displacement (manual 6.540 / 6.976 / 6.996): node coordinates
  // plus nodal displacements in geometry_node_type and the *_geometry_
  // present_node_type records; the enum existed (geometry()) but the word
  // was never registered, so the parser rejected it (F5 T2 V3).

  type[SLIDE_AXISYMMETRIC] = INTEGER;
  data_length[SLIDE_AXISYMMETRIC] = 1;
  data_class[SLIDE_AXISYMMETRIC] = SLIDE;

  type[SLIDE_FRICTION] = DOUBLE_PRECISION;
  data_length[SLIDE_FRICTION] = 1;
  data_class[SLIDE_FRICTION] = SLIDE;

  type[SLIDE_GEOMETRY] = INTEGER;
  data_length[SLIDE_GEOMETRY] = 2;
  data_class[SLIDE_GEOMETRY] = SLIDE;

  type[SLIDE_PENALTY] = DOUBLE_PRECISION;
  data_length[SLIDE_PENALTY] = 1;
  data_class[SLIDE_PENALTY] = SLIDE;

  // slide_plasti_friction (manual Professional 6.1042): phi c — friction
  // angle in RADIANS + cohesion of the slide (slide_geometry) law.
  // Maximum slide friction force = c + Fn*tan(phi).

  type[SLIDE_PLASTI_FRICTION] = DOUBLE_PRECISION;
  data_length[SLIDE_PLASTI_FRICTION] = 2;
  data_class[SLIDE_PLASTI_FRICTION] = SLIDE;
  data_required[SLIDE_PLASTI_FRICTION] = SLIDE_GEOMETRY;

  // slide_plasti_tension (manual Professional 6.1043): maximum tensile
  // (pull-off) force of the slide connection.

  type[SLIDE_PLASTI_TENSION] = DOUBLE_PRECISION;
  data_length[SLIDE_PLASTI_TENSION] = 1;
  data_class[SLIDE_PLASTI_TENSION] = SLIDE;
  data_required[SLIDE_PLASTI_TENSION] = SLIDE_GEOMETRY;

  // slide_stiffness (manual Professional 6.1046): stiffness_n
  // stiffness_t of the elastic slide connection (per node).

  type[SLIDE_STIFFNESS] = DOUBLE_PRECISION;
  data_length[SLIDE_STIFFNESS] = 2;
  data_class[SLIDE_STIFFNESS] = SLIDE;
  data_required[SLIDE_STIFFNESS] = SLIDE_GEOMETRY;

  // slide_plasti_residual_stiffness (manual Professional 6.1047 area):
  // residual stiffness fraction after plastification; the Professional
  // writes default 1e-2 1e-2 into its .dbs when the record is absent.

  type[SLIDE_PLASTI_RESIDUAL_STIFFNESS] = DOUBLE_PRECISION;
  data_length[SLIDE_PLASTI_RESIDUAL_STIFFNESS] = 2;
  data_class[SLIDE_PLASTI_RESIDUAL_STIFFNESS] = SLIDE;
  data_required[SLIDE_PLASTI_RESIDUAL_STIFFNESS] = SLIDE_GEOMETRY;

  // control_slide_plasti_apply (manual Professional 6.371): -no turns
  // the slide plasti law off (keeps the elastic slide).

  type[CONTROL_SLIDE_PLASTI_APPLY] = INTEGER;
  data_length[CONTROL_SLIDE_PLASTI_APPLY] = 1;
  data_class[CONTROL_SLIDE_PLASTI_APPLY] = CONTROL;

  // control_slide_stiffness_apply (manual Professional 6.372): -no turns
  // the elastic slide stiffness off.

  type[CONTROL_SLIDE_STIFFNESS_APPLY] = INTEGER;
  data_length[CONTROL_SLIDE_STIFFNESS_APPLY] = 1;
  data_class[CONTROL_SLIDE_STIFFNESS_APPLY] = CONTROL;

  // slide_damping (6.1045), slide_user (6.1044), control_slide_damping_apply
  // (6.370), F5 T5 U2.

  type[SLIDE_DAMPING] = DOUBLE_PRECISION;
  data_length[SLIDE_DAMPING] = 2;
  data_class[SLIDE_DAMPING] = SLIDE;
  data_required[SLIDE_DAMPING] = SLIDE_GEOMETRY;

  type[SLIDE_USER] = INTEGER;
  data_length[SLIDE_USER] = 1;
  data_class[SLIDE_USER] = SLIDE;
  data_required[SLIDE_USER] = SLIDE_GEOMETRY;

  type[CONTROL_SLIDE_DAMPING_APPLY] = INTEGER;
  data_length[CONTROL_SLIDE_DAMPING_APPLY] = 1;
  data_class[CONTROL_SLIDE_DAMPING_APPLY] = CONTROL;

  type[STRAIN_SETTLEMENT_DIAGRAM] = DOUBLE_PRECISION;
  data_length[STRAIN_SETTLEMENT_DIAGRAM] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_SETTLEMENT_DIAGRAM] = 0;
  data_class[STRAIN_SETTLEMENT_DIAGRAM] = CONTROL;
  data_required[STRAIN_SETTLEMENT_DIAGRAM] = STRAIN_SETTLEMENT_PARAMETERS;

  type[STRAIN_SETTLEMENT_DIAGRAM_DOF] = INTEGER;
  data_length[STRAIN_SETTLEMENT_DIAGRAM_DOF] = 1;
  data_class[STRAIN_SETTLEMENT_DIAGRAM_DOF] = CONTROL;
  data_required[STRAIN_SETTLEMENT_DIAGRAM_DOF] = STRAIN_SETTLEMENT_DIAGRAM;

  type[STRAIN_SETTLEMENT_DIAGRAM_NUMBER] = INTEGER;
  data_length[STRAIN_SETTLEMENT_DIAGRAM_NUMBER] = 1;
  data_class[STRAIN_SETTLEMENT_DIAGRAM_NUMBER] = CONTROL;
  data_required[STRAIN_SETTLEMENT_DIAGRAM_NUMBER] = STRAIN_SETTLEMENT_DIAGRAM;

  type[STRAIN_SETTLEMENT_ELEMENT_GROUP] = INTEGER;
  data_length[STRAIN_SETTLEMENT_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_SETTLEMENT_ELEMENT_GROUP] = 0;
  data_class[STRAIN_SETTLEMENT_ELEMENT_GROUP] = CONTROL;
  data_required[STRAIN_SETTLEMENT_ELEMENT_GROUP] = STRAIN_SETTLEMENT_PARAMETERS;

  type[STRAIN_SETTLEMENT_PARAMETERS] = DOUBLE_PRECISION;
  data_length[STRAIN_SETTLEMENT_PARAMETERS] = 6;
  data_class[STRAIN_SETTLEMENT_PARAMETERS] = CONTROL;

  type[TARGET_ITEM] = INTEGER;
  data_length[TARGET_ITEM] = 3;
  data_class[TARGET_ITEM] = TARGET;
  data_required[TARGET_ITEM] = TARGET_VALUE;

  type[TARGET_VALUE] = DOUBLE_PRECISION;
  data_length[TARGET_VALUE] = 2;
  data_class[TARGET_VALUE] = TARGET;
  data_required[TARGET_VALUE] = TARGET_ITEM;

  type[TENDON] = DOUBLE_PRECISION;
  data_length[TENDON] = 2*ini.ndim + 1;
  data_class[TENDON] = TENDON;

  type[TENDON_ELASTI] = DOUBLE_PRECISION;
  data_length[TENDON_ELASTI] = 1;
  data_class[TENDON_ELASTI] = TENDON;
  data_required[TENDON_ELASTI] = TENDON;

  type[TENDON_EXPANSION] = DOUBLE_PRECISION;
  data_length[TENDON_EXPANSION] = 1;
  data_class[TENDON_EXPANSION] = TENDON;
  data_required[TENDON_EXPANSION] = TENDON;

  type[TENDON_PLASTI] = DOUBLE_PRECISION;
  data_length[TENDON_PLASTI] = 1;
  data_class[TENDON_PLASTI] = TENDON;
  data_required[TENDON_PLASTI] = TENDON;

  type[TENDON_SPLIT] = DOUBLE_PRECISION;
  data_length[TENDON_SPLIT] = 2;
  external[TENDON_SPLIT] = 0;
  data_class[TENDON_SPLIT] = TENDON;
  data_required[TENDON_SPLIT] = TENDON;

  type[TENDON_SPLIT_ELEMENT] = INTEGER;
  data_length[TENDON_SPLIT_ELEMENT] = MTENDON;
  fixed_length[TENDON_SPLIT_ELEMENT] = 0;
  external[TENDON_SPLIT_ELEMENT] = 0;
  data_class[TENDON_SPLIT_ELEMENT] = TENDON;
  data_required[TENDON_SPLIT_ELEMENT] = TENDON;

  type[TENDON_STRESS] = DOUBLE_PRECISION;
  data_length[TENDON_STRESS] = 1;
  data_class[TENDON_STRESS] = TENDON;
  data_required[TENDON_STRESS] = TENDON;

  type[TENDON_STRESS_TIME] = DOUBLE_PRECISION;
  data_length[TENDON_STRESS_TIME] = DATA_ITEM_SIZE;
  fixed_length[TENDON_STRESS_TIME] = 0;
  data_class[TENDON_STRESS_TIME] = TENDON;
  data_required[TENDON_STRESS_TIME] = TENDON;

  type[TIME_AT_START] = INTEGER;
  data_length[TIME_AT_START] = 1;
  external[TIME_AT_START] = 0;
  data_class[TIME_AT_START] = TIME;

  type[TIME_CURRENT] = DOUBLE_PRECISION;
  data_length[TIME_CURRENT] = 1;
  no_index[TIME_CURRENT] = 1;
  version_all[TIME_CURRENT] = 1;
  data_class[TIME_CURRENT] = TIME;

  type[TIME_CALCULATION] = INTEGER;
  data_length[TIME_CALCULATION] = 1;
  no_index[TIME_CALCULATION] = 1;
  data_class[TIME_CALCULATION] = TIME;

  type[TIME_NEW] = DOUBLE_PRECISION;
  external[TIME_NEW] = 0;
  data_length[TIME_NEW] = 1;
  no_index[TIME_NEW] = 1;
  version_all[TIME_NEW] = 1;
  data_class[TIME_NEW] = TIME;

  type[TIME_OLD] = DOUBLE_PRECISION;
  external[TIME_OLD] = 0;
  data_length[TIME_OLD] = 1;
  no_index[TIME_OLD] = 1;
  version_all[TIME_OLD] = 1;
  data_class[TIME_OLD] = TIME;

  // Sprint 13 lote 1: support_edge_normal - the distributed Winkler
  // support of an edge (manual Professional 6.1067-6.1078). Master
  // record: stiffness_normal + stiffness_tangential per unit length
  // (2D) / area (3D). Companions: the side selectors (geometry /
  // element_side / element_node / node) and the element_group
  // restriction, same-index. Output: node_support_edge_normal_force
  // (the consistent nodal support forces, filled by area()).

  type[SUPPORT_EDGE_NORMAL] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL] = 2;
  data_class[SUPPORT_EDGE_NORMAL] = FORCE;
  // the _GEOMETRY record is required by the area() machinery (it can
  // carry a geometry entity OR a node list); the other companions
  // (element_side / element_node / node / element_group) are
  // additional restrictions on top of it, manual Professional 6.1067
  // "Also the record support_edge_normal_geometry should be specified"
  data_required[SUPPORT_EDGE_NORMAL] = SUPPORT_EDGE_NORMAL_GEOMETRY;

  type[SUPPORT_EDGE_NORMAL_GEOMETRY] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_GEOMETRY] = 0;
  data_class[SUPPORT_EDGE_NORMAL_GEOMETRY] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_GEOMETRY] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_ELEMENT] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_ELEMENT] = 0;
  data_class[SUPPORT_EDGE_NORMAL_ELEMENT] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_ELEMENT] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_ELEMENT_GROUP] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_ELEMENT_GROUP] = 0;
  data_class[SUPPORT_EDGE_NORMAL_ELEMENT_GROUP] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_ELEMENT_GROUP] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_ELEMENT_SIDE] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_ELEMENT_SIDE] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_ELEMENT_SIDE] = 0;
  data_class[SUPPORT_EDGE_NORMAL_ELEMENT_SIDE] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_ELEMENT_SIDE] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_ELEMENT_NODE] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_ELEMENT_NODE] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_ELEMENT_NODE] = 0;
  data_class[SUPPORT_EDGE_NORMAL_ELEMENT_NODE] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_ELEMENT_NODE] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_NODE] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_NODE] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_NODE] = 0;
  data_class[SUPPORT_EDGE_NORMAL_NODE] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_NODE] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_DAMPING] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_DAMPING] = 2;
  data_class[SUPPORT_EDGE_NORMAL_DAMPING] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_DAMPING] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC] = 1;
  data_class[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT] = 1;
  data_class[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_DENSITY] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_DENSITY] = 2;
  data_class[SUPPORT_EDGE_NORMAL_DENSITY] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_DENSITY] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_FACTOR] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_FACTOR] = 0;
  data_class[SUPPORT_EDGE_NORMAL_FACTOR] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_FACTOR] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_FORCE_INITIAL] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_FORCE_INITIAL] = 2;
  data_class[SUPPORT_EDGE_NORMAL_FORCE_INITIAL] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_FORCE_INITIAL] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_TIME] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_TIME] = DATA_ITEM_SIZE;
  fixed_length[SUPPORT_EDGE_NORMAL_TIME] = 0;
  data_class[SUPPORT_EDGE_NORMAL_TIME] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_TIME] = SUPPORT_EDGE_NORMAL;

  type[NODE_SUPPORT_EDGE_NORMAL_FORCE] = DOUBLE_PRECISION;
  data_length[NODE_SUPPORT_EDGE_NORMAL_FORCE] = ini.ndim;
  version_all[NODE_SUPPORT_EDGE_NORMAL_FORCE] = 1;
  data_class[NODE_SUPPORT_EDGE_NORMAL_FORCE] = NODE;
  data_required[NODE_SUPPORT_EDGE_NORMAL_FORCE] = NODE;

  type[SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION] = 2;
  data_class[SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_PLASTI_FRICTION] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_PLASTI_FRICTION] = 2;
  data_class[SUPPORT_EDGE_NORMAL_PLASTI_FRICTION] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_PLASTI_FRICTION] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS] = 1;
  data_class[SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_PLASTI_TENSION] = INTEGER;
  data_length[SUPPORT_EDGE_NORMAL_PLASTI_TENSION] = 1;
  data_class[SUPPORT_EDGE_NORMAL_PLASTI_TENSION] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_PLASTI_TENSION] = SUPPORT_EDGE_NORMAL;

  type[SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE] = DOUBLE_PRECISION;
  data_length[SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE] = 1;
  data_class[SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE] = FORCE;
  data_required[SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE] = SUPPORT_EDGE_NORMAL;

  type[NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS] = INTEGER;
  data_length[NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS] = 1;
  version_all[NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS] = 1;
  data_class[NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS] = NODE;
  data_required[NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS] = NODE;

  type[CONTROL_SUPPORT_EDGE_NORMAL_DAMPING_APPLY] = INTEGER;
  data_length[CONTROL_SUPPORT_EDGE_NORMAL_DAMPING_APPLY] = 1;
  data_class[CONTROL_SUPPORT_EDGE_NORMAL_DAMPING_APPLY] = CONTROL;

  type[CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE] = INTEGER;
  data_length[CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE] = 1;
  data_class[CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE] = CONTROL;

  type[CONTROL_SYSTEM_CALL] = INTEGER;
  data_length[CONTROL_SYSTEM_CALL] = 1;
  data_class[CONTROL_SYSTEM_CALL] = CONTROL;

  // Sprint 13: Professional convergence backlog (CORPUS-BASELINE)

  type[GROUP_BEAM_SHEAR] = DOUBLE_PRECISION;
  data_length[GROUP_BEAM_SHEAR] = 1;
  data_class[GROUP_BEAM_SHEAR] = BEAM;

  // F5 T5 U10: group_beam_force_moment_plasti (manual Professional
  // 6.589): ideally plastic limits of the local end forces and moments
  // fx fy fz mx my mz of node 1, then of node 2 (beam.cc
  // beam_plastic_hinges)

  type[GROUP_BEAM_FORCE_MOMENT_PLASTI] = DOUBLE_PRECISION;
  data_length[GROUP_BEAM_FORCE_MOMENT_PLASTI] = 12;
  data_class[GROUP_BEAM_FORCE_MOMENT_PLASTI] = BEAM;

  // F5 T6: slip-surface safety factor (manual Professional 6.369,
  // 6.1034-6.1037; safety_slip.cc). control_safety_slip: -yes or the
  // number of refinement passes.

  type[CONTROL_SAFETY_SLIP] = INTEGER;
  data_length[CONTROL_SAFETY_SLIP] = 1;
  data_class[CONTROL_SAFETY_SLIP] = CONTROL;

  // control_print_gid_safety_slip_critical (6.310): -yes plots only the
  // critical slip surfaces in GiD

  type[CONTROL_PRINT_GID_SAFETY_SLIP_CRITICAL] = INTEGER;
  data_length[CONTROL_PRINT_GID_SAFETY_SLIP_CRITICAL] = 1;
  data_class[CONTROL_PRINT_GID_SAFETY_SLIP_CRITICAL] = CONTROL;

  // safety_slip_circle_grid_* (6.1009-6.1014) and safety_slip_circle_line_*
  // (6.1015-6.1020): circles, middles first [last], radii first [last]

  type[SAFETY_SLIP_CIRCLE_GRID_MIDDLE] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_GRID_MIDDLE] = 4;
  fixed_length[SAFETY_SLIP_CIRCLE_GRID_MIDDLE] = 0;
  data_class[SAFETY_SLIP_CIRCLE_GRID_MIDDLE] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_GRID_MIDDLE_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_GRID_MIDDLE_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_GRID_MIDDLE_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_GRID_MIDDLE_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_GRID_RADIUS] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_GRID_RADIUS] = 2;
  fixed_length[SAFETY_SLIP_CIRCLE_GRID_RADIUS] = 0;
  data_class[SAFETY_SLIP_CIRCLE_GRID_RADIUS] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_GRID_RADIUS] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_GRID_RADIUS_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_GRID_RADIUS_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_GRID_RADIUS_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_GRID_RADIUS_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_GRID_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_GRID_RESULT] = 4;
  fixed_length[SAFETY_SLIP_CIRCLE_GRID_RESULT] = 0;
  data_class[SAFETY_SLIP_CIRCLE_GRID_RESULT] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_GRID_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_GRID_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_GRID_SEGMENT_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_GRID_SEGMENT_N] = SAFETY_SLIP_CIRCLE_GRID_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_MIDDLE] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_LINE_MIDDLE] = 4;
  fixed_length[SAFETY_SLIP_CIRCLE_LINE_MIDDLE] = 0;
  data_class[SAFETY_SLIP_CIRCLE_LINE_MIDDLE] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_MIDDLE_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_LINE_MIDDLE_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_LINE_MIDDLE_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_LINE_MIDDLE_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_RADIUS] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_LINE_RADIUS] = 2;
  fixed_length[SAFETY_SLIP_CIRCLE_LINE_RADIUS] = 0;
  data_class[SAFETY_SLIP_CIRCLE_LINE_RADIUS] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_LINE_RADIUS] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_RADIUS_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_LINE_RADIUS_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_LINE_RADIUS_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_LINE_RADIUS_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_CIRCLE_LINE_RESULT] = 4;
  fixed_length[SAFETY_SLIP_CIRCLE_LINE_RESULT] = 0;
  data_class[SAFETY_SLIP_CIRCLE_LINE_RESULT] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  type[SAFETY_SLIP_CIRCLE_LINE_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_CIRCLE_LINE_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_CIRCLE_LINE_SEGMENT_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;
  data_required[SAFETY_SLIP_CIRCLE_LINE_SEGMENT_N] = SAFETY_SLIP_CIRCLE_LINE_MIDDLE;

  // safety_slip_combined_linear (6.1021-6.1024): independent line pieces

  type[SAFETY_SLIP_COMBINED_LINEAR] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_COMBINED_LINEAR] = DATA_ITEM_SIZE;
  fixed_length[SAFETY_SLIP_COMBINED_LINEAR] = 0;
  data_class[SAFETY_SLIP_COMBINED_LINEAR] = SAFETY_SLIP_COMBINED_LINEAR;

  type[SAFETY_SLIP_COMBINED_LINEAR_N] = INTEGER;
  data_length[SAFETY_SLIP_COMBINED_LINEAR_N] = 1;
  data_class[SAFETY_SLIP_COMBINED_LINEAR_N] = SAFETY_SLIP_COMBINED_LINEAR;
  data_required[SAFETY_SLIP_COMBINED_LINEAR_N] = SAFETY_SLIP_COMBINED_LINEAR;

  type[SAFETY_SLIP_COMBINED_LINEAR_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_COMBINED_LINEAR_RESULT] = DATA_ITEM_SIZE+1;
  fixed_length[SAFETY_SLIP_COMBINED_LINEAR_RESULT] = 0;
  data_class[SAFETY_SLIP_COMBINED_LINEAR_RESULT] = SAFETY_SLIP_COMBINED_LINEAR;

  type[SAFETY_SLIP_COMBINED_LINEAR_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_COMBINED_LINEAR_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_COMBINED_LINEAR_SEGMENT_N] = SAFETY_SLIP_COMBINED_LINEAR;
  data_required[SAFETY_SLIP_COMBINED_LINEAR_SEGMENT_N] = SAFETY_SLIP_COMBINED_LINEAR;

  // safety_slip_ellipsoide (6.1025-6.1029, 3D): middle x y z, base1 x y z,
  // base2 x y z, a b c of the first ellipsoid, optionally 12 more for
  // the last one (with _n); _method -safety_slip_ellipsoide (default),
  // -materi_displacement, -materi_velocity or -materi_velocity_integrated

  type[SAFETY_SLIP_ELLIPSOIDE] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_ELLIPSOIDE] = 24;
  fixed_length[SAFETY_SLIP_ELLIPSOIDE] = 0;
  data_class[SAFETY_SLIP_ELLIPSOIDE] = SAFETY_SLIP_ELLIPSOIDE;

  type[SAFETY_SLIP_ELLIPSOIDE_METHOD] = INTEGER;
  data_length[SAFETY_SLIP_ELLIPSOIDE_METHOD] = 1;
  data_class[SAFETY_SLIP_ELLIPSOIDE_METHOD] = SAFETY_SLIP_ELLIPSOIDE;
  data_required[SAFETY_SLIP_ELLIPSOIDE_METHOD] = SAFETY_SLIP_ELLIPSOIDE;

  type[SAFETY_SLIP_ELLIPSOIDE_N] = INTEGER;
  data_length[SAFETY_SLIP_ELLIPSOIDE_N] = 1;
  data_class[SAFETY_SLIP_ELLIPSOIDE_N] = SAFETY_SLIP_ELLIPSOIDE;
  data_required[SAFETY_SLIP_ELLIPSOIDE_N] = SAFETY_SLIP_ELLIPSOIDE;

  type[SAFETY_SLIP_ELLIPSOIDE_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_ELLIPSOIDE_RESULT] = 13;
  data_class[SAFETY_SLIP_ELLIPSOIDE_RESULT] = SAFETY_SLIP_ELLIPSOIDE;

  type[SAFETY_SLIP_ELLIPSOIDE_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_ELLIPSOIDE_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_ELLIPSOIDE_SEGMENT_N] = SAFETY_SLIP_ELLIPSOIDE;
  data_required[SAFETY_SLIP_ELLIPSOIDE_SEGMENT_N] = SAFETY_SLIP_ELLIPSOIDE;

  // safety_slip_grd (6.1030-6.1033, 3D): -yes reads the Surfer grid file
  // <index>.grd; _method -safety_slip_grd_direction (default, with
  // _method_direction), -materi_displacement, -materi_velocity or
  // -materi_velocity_integrated; _result: the safety factor

  type[SAFETY_SLIP_GRD] = INTEGER;
  data_length[SAFETY_SLIP_GRD] = 1;
  data_class[SAFETY_SLIP_GRD] = SAFETY_SLIP_GRD;

  type[SAFETY_SLIP_GRD_METHOD] = INTEGER;
  data_length[SAFETY_SLIP_GRD_METHOD] = 1;
  data_class[SAFETY_SLIP_GRD_METHOD] = SAFETY_SLIP_GRD;
  data_required[SAFETY_SLIP_GRD_METHOD] = SAFETY_SLIP_GRD;

  type[SAFETY_SLIP_GRD_METHOD_DIRECTION] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_GRD_METHOD_DIRECTION] = 3;
  data_class[SAFETY_SLIP_GRD_METHOD_DIRECTION] = SAFETY_SLIP_GRD;
  data_required[SAFETY_SLIP_GRD_METHOD_DIRECTION] = SAFETY_SLIP_GRD;

  type[SAFETY_SLIP_GRD_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_GRD_RESULT] = 1;
  data_class[SAFETY_SLIP_GRD_RESULT] = SAFETY_SLIP_GRD;

  type[SAFETY_SLIP_GRD_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_GRD_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_GRD_SEGMENT_N] = SAFETY_SLIP_GRD;
  data_required[SAFETY_SLIP_GRD_SEGMENT_N] = SAFETY_SLIP_GRD;

  type[SAFETY_SLIP_MULTI_LINEAR] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_MULTI_LINEAR] = DATA_ITEM_SIZE;
  fixed_length[SAFETY_SLIP_MULTI_LINEAR] = 0;
  data_class[SAFETY_SLIP_MULTI_LINEAR] = SAFETY_SLIP_MULTI_LINEAR;

  type[SAFETY_SLIP_MULTI_LINEAR_N] = INTEGER;
  data_length[SAFETY_SLIP_MULTI_LINEAR_N] = 1;
  data_class[SAFETY_SLIP_MULTI_LINEAR_N] = SAFETY_SLIP_MULTI_LINEAR;
  data_required[SAFETY_SLIP_MULTI_LINEAR_N] = SAFETY_SLIP_MULTI_LINEAR;

  type[SAFETY_SLIP_MULTI_LINEAR_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_MULTI_LINEAR_RESULT] = DATA_ITEM_SIZE+1;
  fixed_length[SAFETY_SLIP_MULTI_LINEAR_RESULT] = 0;
  data_class[SAFETY_SLIP_MULTI_LINEAR_RESULT] = SAFETY_SLIP_MULTI_LINEAR;

  type[SAFETY_SLIP_MULTI_LINEAR_SEGMENT_N] = INTEGER;
  data_length[SAFETY_SLIP_MULTI_LINEAR_SEGMENT_N] = 1;
  data_class[SAFETY_SLIP_MULTI_LINEAR_SEGMENT_N] = SAFETY_SLIP_MULTI_LINEAR;
  data_required[SAFETY_SLIP_MULTI_LINEAR_SEGMENT_N] = SAFETY_SLIP_MULTI_LINEAR;

  // safety_slip_set (6.1038): indices of the slip surface records (all
  // types) that form a set; safety_slip_set_result (6.1039): its minimum

  type[SAFETY_SLIP_SET] = INTEGER;
  data_length[SAFETY_SLIP_SET] = DATA_ITEM_SIZE;
  fixed_length[SAFETY_SLIP_SET] = 0;
  data_class[SAFETY_SLIP_SET] = SAFETY_SLIP_SET;

  type[SAFETY_SLIP_SET_RESULT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SET_RESULT] = 1;
  data_class[SAFETY_SLIP_SET_RESULT] = SAFETY_SLIP_SET;

    // the evaluated slip surfaces (index = surface number, as the
    // Professional): sample point weights, point pairs separated by
    // -none (2D) or point triples (3D triangles), point coordinates x y
    // z, critical flag, safety factor,
    // sigma_n tau per point, tau_mc per point, index and name of the
    // defining record; the lengths are maxima, safety_slip() sets them
    // to the largest surface of the step

  type[SAFETY_SLIP_SURFACE_AREAS] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SURFACE_AREAS] = SAFETY_SLIP_MPOINT;
  fixed_length[SAFETY_SLIP_SURFACE_AREAS] = 0;
  data_class[SAFETY_SLIP_SURFACE_AREAS] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_CRITICAL] = INTEGER;
  data_length[SAFETY_SLIP_SURFACE_CRITICAL] = 1;
  data_class[SAFETY_SLIP_SURFACE_CRITICAL] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_DATA_INDEX] = INTEGER;
  data_length[SAFETY_SLIP_SURFACE_DATA_INDEX] = 1;
  data_class[SAFETY_SLIP_SURFACE_DATA_INDEX] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_DATA_NAME] = INTEGER;
  data_length[SAFETY_SLIP_SURFACE_DATA_NAME] = 1;
  data_class[SAFETY_SLIP_SURFACE_DATA_NAME] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_ELEMENTS] = INTEGER;
  data_length[SAFETY_SLIP_SURFACE_ELEMENTS] = 6*SAFETY_SLIP_MPOINT;
  fixed_length[SAFETY_SLIP_SURFACE_ELEMENTS] = 0;
  data_class[SAFETY_SLIP_SURFACE_ELEMENTS] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_FACTOR] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SURFACE_FACTOR] = 1;
  data_class[SAFETY_SLIP_SURFACE_FACTOR] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_NODES] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SURFACE_NODES] = 3*SAFETY_SLIP_MPOINT;
  fixed_length[SAFETY_SLIP_SURFACE_NODES] = 0;
  data_class[SAFETY_SLIP_SURFACE_NODES] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_STRESSES] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SURFACE_STRESSES] = 2*SAFETY_SLIP_MPOINT;
  fixed_length[SAFETY_SLIP_SURFACE_STRESSES] = 0;
  data_class[SAFETY_SLIP_SURFACE_STRESSES] = SAFETY_SLIP_SURFACE_AREAS;

  type[SAFETY_SLIP_SURFACE_STRESS_LIMIT] = DOUBLE_PRECISION;
  data_length[SAFETY_SLIP_SURFACE_STRESS_LIMIT] = SAFETY_SLIP_MPOINT;
  fixed_length[SAFETY_SLIP_SURFACE_STRESS_LIMIT] = 0;
  data_class[SAFETY_SLIP_SURFACE_STRESS_LIMIT] = SAFETY_SLIP_SURFACE_AREAS;

  // Sprint 13: post_element_force family (manual Professional 6.927-
  // 6.935): cross-section forces/moments from the element internal
  // nodal forces (the free-body statics of the L5 machinery)

  type[POST_ELEMENT_FORCE] = DOUBLE_PRECISION;
  data_length[POST_ELEMENT_FORCE] = DATA_ITEM_SIZE;
  fixed_length[POST_ELEMENT_FORCE] = 0;

  type[POST_ELEMENT_FORCE_GEOMETRY] = INTEGER;
  data_length[POST_ELEMENT_FORCE_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[POST_ELEMENT_FORCE_GEOMETRY] = 0;
  data_required[POST_ELEMENT_FORCE_GEOMETRY] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_GROUP] = INTEGER;
  data_length[POST_ELEMENT_FORCE_GROUP] = DATA_ITEM_SIZE;
  fixed_length[POST_ELEMENT_FORCE_GROUP] = 0;
  data_required[POST_ELEMENT_FORCE_GROUP] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_NUMBER] = INTEGER;
  data_length[POST_ELEMENT_FORCE_NUMBER] = DATA_ITEM_SIZE;
  fixed_length[POST_ELEMENT_FORCE_NUMBER] = 0;
  data_required[POST_ELEMENT_FORCE_NUMBER] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_NORMAL] = INTEGER;
  data_length[POST_ELEMENT_FORCE_NORMAL] = 1;
  data_required[POST_ELEMENT_FORCE_NORMAL] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_FORCE] = INTEGER;
  data_length[POST_ELEMENT_FORCE_FORCE] = 1;
  data_required[POST_ELEMENT_FORCE_FORCE] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_INERTIA] = INTEGER;
  data_length[POST_ELEMENT_FORCE_INERTIA] = 1;
  data_required[POST_ELEMENT_FORCE_INERTIA] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_MULTIPLY_FACTOR] = DOUBLE_PRECISION;
  data_length[POST_ELEMENT_FORCE_MULTIPLY_FACTOR] = 1;
  data_required[POST_ELEMENT_FORCE_MULTIPLY_FACTOR] = POST_ELEMENT_FORCE;

  type[POST_ELEMENT_FORCE_RESULT] = DOUBLE_PRECISION;
  data_length[POST_ELEMENT_FORCE_RESULT] = 5;
  // C84: 3D five values, 2D three (normal, shear0, moment0; manual
  // 6.927 and the Professional 02-08-2026 record); 1D one value (the
  // normal force, Professional force16)
  fixed_length[POST_ELEMENT_FORCE_RESULT] = 0;

  type[PRINT_APPLY] = INTEGER;
  data_length[PRINT_APPLY] = 1;
  no_index[PRINT_APPLY] = 1;

  type[VOLUME_FACTOR] = DOUBLE_PRECISION;
  data_length[VOLUME_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[VOLUME_FACTOR] = 0;
  no_index[VOLUME_FACTOR] = 1;
  data_class[VOLUME_FACTOR] = VOLUME;

  // Sprint 12 lot 3: the Professional's global solver_* family (manual
  // 6.1047-6.1056), timestep_predict_velocity / _iterations_automatic_
  // apply (6.1089-6.1090), tochnog_version (6.1091), volume_factor_x
  // (6.1094) and zip (6.1095). Plain (non-indexed) records, unlike
  // their control_solver_* counterparts of Sprint 9.

  type[SOLVER] = INTEGER;
  data_length[SOLVER] = 1;
  no_index[SOLVER] = 1;

  type[SOLVER_BICG_ERROR] = DOUBLE_PRECISION;
  data_length[SOLVER_BICG_ERROR] = 1;
  no_index[SOLVER_BICG_ERROR] = 1;

  type[SOLVER_BICG_RESTART] = INTEGER;
  data_length[SOLVER_BICG_RESTART] = 1;
  no_index[SOLVER_BICG_RESTART] = 1;

  type[SOLVER_BICG_STOP] = INTEGER;
  data_length[SOLVER_BICG_STOP] = 1;
  no_index[SOLVER_BICG_STOP] = 1;

  type[SOLVER_MATRIX_SAVE] = INTEGER;
  data_length[SOLVER_MATRIX_SAVE] = 1;
  no_index[SOLVER_MATRIX_SAVE] = 1;

  type[SOLVER_MATRIX_SYMMETRIC] = INTEGER;
  data_length[SOLVER_MATRIX_SYMMETRIC] = 1;
  no_index[SOLVER_MATRIX_SYMMETRIC] = 1;

  type[SOLVER_PARDISO_ORDERING] = INTEGER;
  data_length[SOLVER_PARDISO_ORDERING] = 1;
  no_index[SOLVER_PARDISO_ORDERING] = 1;

  type[SOLVER_PARDISO_OUT_OF_CORE] = INTEGER;
  data_length[SOLVER_PARDISO_OUT_OF_CORE] = 1;
  no_index[SOLVER_PARDISO_OUT_OF_CORE] = 1;

  type[SOLVER_PARDISO_PROCESSORS] = INTEGER;
  data_length[SOLVER_PARDISO_PROCESSORS] = 1;
  no_index[SOLVER_PARDISO_PROCESSORS] = 1;

  type[SOLVER_PARDISO_PROCESSORS_MAXIMUM] = INTEGER;
  data_length[SOLVER_PARDISO_PROCESSORS_MAXIMUM] = 1;
  no_index[SOLVER_PARDISO_PROCESSORS_MAXIMUM] = 1;

  type[TIMESTEP_ITERATIONS_AUTOMATIC_APPLY] = INTEGER;
  data_length[TIMESTEP_ITERATIONS_AUTOMATIC_APPLY] = 1;
  no_index[TIMESTEP_ITERATIONS_AUTOMATIC_APPLY] = 1;

  type[TIMESTEP_PREDICT_VELOCITY] = INTEGER;
  data_length[TIMESTEP_PREDICT_VELOCITY] = 1;
  no_index[TIMESTEP_PREDICT_VELOCITY] = 1;

  type[TOCHNOG_VERSION] = INTEGER;
  data_length[TOCHNOG_VERSION] = 3;

  type[VOLUME_FACTOR_X] = DOUBLE_PRECISION;
  data_length[VOLUME_FACTOR_X] = DATA_ITEM_SIZE;
  fixed_length[VOLUME_FACTOR_X] = 0;
  no_index[VOLUME_FACTOR_X] = 1;
  data_class[VOLUME_FACTOR_X] = VOLUME;

  type[ZIP] = INTEGER;
  data_length[ZIP] = 1;
  no_index[ZIP] = 1;

  type[CONTROL_ZIP] = INTEGER;
  data_length[CONTROL_ZIP] = 1;
  data_class[CONTROL_ZIP] = CONTROL;

  type[MESSAGE] = INTEGER;
  data_length[MESSAGE] = 1;
  no_index[MESSAGE] = 1;

  type[PRINT_DATA_NAME] = INTEGER;
  data_length[PRINT_DATA_NAME] = 1;
  no_index[PRINT_DATA_NAME] = 1;

  type[PRINT_PRECISION] = INTEGER;
  data_length[PRINT_PRECISION] = 1;
  no_index[PRINT_PRECISION] = 1;

  // --- corpus parser keywords (registered for the parser only; the
  //     consumption of these families is PENDING, see
  //     SEGUIMIENTO-CONVERGENCIA.md) ---

  // post_calcul_length (written by the Professional in the .dbs and
  // used as input by the corpus tests): length of the post_calcul
  // record. The GNU derives the length from the parsed values.
  // bounda_used (written by the Professional in the .dbs database):
  // switch whether the bounda record with the index was applied in the
  // step. Output record for .dbs parity.

  type[BOUNDA_USED] = INTEGER;
  data_length[BOUNDA_USED] = 1;
  data_class[BOUNDA_USED] = BOUNDA;

  type[POST_CALCUL_LENGTH] = INTEGER;
  data_length[POST_CALCUL_LENGTH] = 1;
  no_index[POST_CALCUL_LENGTH] = 1;
  data_class[POST_CALCUL_LENGTH] = POST;

  // family mpc_* (manual Professional 6.856-6.875): multi point
  // constraints. Consumption PENDING.

  type[MPC_ELEMENT_GROUP] = INTEGER;
  data_length[MPC_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[MPC_ELEMENT_GROUP] = 0;
  data_class[MPC_ELEMENT_GROUP] = CONTROL;

  type[MPC_ELEMENT_GROUP_DOF] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_DOF] = DATA_ITEM_SIZE;
  fixed_length[MPC_ELEMENT_GROUP_DOF] = 0;
  data_class[MPC_ELEMENT_GROUP_DOF] = CONTROL;

  type[MPC_ELEMENT_GROUP_GEOMETRY] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[MPC_ELEMENT_GROUP_GEOMETRY] = 0;
  data_class[MPC_ELEMENT_GROUP_GEOMETRY] = CONTROL;

  // mpc_element_group options (manual Professional 6.859-6.865, F5 T4
  // U6): switches and tolerance per mpc_element_group index

  type[MPC_ELEMENT_GROUP_ALWAYS] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_ALWAYS] = 1;
  data_required[MPC_ELEMENT_GROUP_ALWAYS] = MPC_ELEMENT_GROUP;
  data_class[MPC_ELEMENT_GROUP_ALWAYS] = CONTROL;

  type[MPC_ELEMENT_GROUP_CLOSEST] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_CLOSEST] = 1;
  data_required[MPC_ELEMENT_GROUP_CLOSEST] = MPC_ELEMENT_GROUP;
  data_class[MPC_ELEMENT_GROUP_CLOSEST] = CONTROL;

  type[MPC_ELEMENT_GROUP_COORD_GEOMETRY] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_COORD_GEOMETRY] = 1;
  data_required[MPC_ELEMENT_GROUP_COORD_GEOMETRY] = MPC_ELEMENT_GROUP;
  data_class[MPC_ELEMENT_GROUP_COORD_GEOMETRY] = CONTROL;

  type[MPC_ELEMENT_GROUP_EPS_ISO] = DOUBLE_PRECISION;
  data_length[MPC_ELEMENT_GROUP_EPS_ISO] = 1;
  data_required[MPC_ELEMENT_GROUP_EPS_ISO] = MPC_ELEMENT_GROUP;
  data_class[MPC_ELEMENT_GROUP_EPS_ISO] = CONTROL;

  type[MPC_ELEMENT_GROUP_KEEP] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_KEEP] = 1;
  data_required[MPC_ELEMENT_GROUP_KEEP] = MPC_ELEMENT_GROUP;
  data_class[MPC_ELEMENT_GROUP_KEEP] = CONTROL;

  // internal: index range [start count] of the mpc_node_number records
  // kept for an mpc_element_group index with mpc_element_group_keep -yes

  type[MPC_ELEMENT_GROUP_KEPT] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_KEPT] = 2;
  fixed_length[MPC_ELEMENT_GROUP_KEPT] = 2;
  external[MPC_ELEMENT_GROUP_KEPT] = 0;
  data_class[MPC_ELEMENT_GROUP_KEPT] = CONTROL;

  type[CONTROL_MPC_ELEMENT_GROUP] = INTEGER;
  data_length[CONTROL_MPC_ELEMENT_GROUP] = 1;
  data_class[CONTROL_MPC_ELEMENT_GROUP] = CONTROL;

  type[MPC_APPLY] = INTEGER;
  data_length[MPC_APPLY] = 1;
  no_index[MPC_APPLY] = 1;
  data_class[MPC_APPLY] = CONTROL;

  type[CONTROL_MPC_APPLY] = INTEGER;
  data_length[CONTROL_MPC_APPLY] = 1;
  data_class[CONTROL_MPC_APPLY] = CONTROL;

  type[MPC_GEOMETRY] = INTEGER;
  data_length[MPC_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[MPC_GEOMETRY] = 0;
  data_class[MPC_GEOMETRY] = CONTROL;

  type[MPC_GEOMETRY_DOF] = INTEGER;
  data_length[MPC_GEOMETRY_DOF] = DATA_ITEM_SIZE;
  fixed_length[MPC_GEOMETRY_DOF] = 0;
  data_class[MPC_GEOMETRY_DOF] = CONTROL;

  type[MPC_GEOMETRY_SWITCH] = INTEGER;
  data_length[MPC_GEOMETRY_SWITCH] = DATA_ITEM_SIZE;
  fixed_length[MPC_GEOMETRY_SWITCH] = 0;
  data_class[MPC_GEOMETRY_SWITCH] = CONTROL;

  // mpc_geometry_method (manual Professional 6.867): -method0 (default),
  // -method1 or -method2; mpc_geometry_tolerance (6.869): coordinate
  // tolerance, default 1.e-4. Consumed by mpc.cc mpc_geometry_generate.

  type[MPC_GEOMETRY_METHOD] = INTEGER;
  data_length[MPC_GEOMETRY_METHOD] = 1;
  data_class[MPC_GEOMETRY_METHOD] = CONTROL;
  data_required[MPC_GEOMETRY_METHOD] = MPC_GEOMETRY;

  type[MPC_GEOMETRY_TOLERANCE] = DOUBLE_PRECISION;
  data_length[MPC_GEOMETRY_TOLERANCE] = 1;
  data_class[MPC_GEOMETRY_TOLERANCE] = CONTROL;
  data_required[MPC_GEOMETRY_TOLERANCE] = MPC_GEOMETRY;

  // mpc_from_geometry: marker -yes beside each mpc_node_number record
  // generated by mpc_geometry (the Professional .dbs writes the same);
  // mpc_geometry_mesh_fingerprint: INTERNAL bookkeeping record of that
  // generation, [mesh fingerprint, start_index, count] (the
  // mpc_element_group pattern).

  type[MPC_FROM_GEOMETRY] = INTEGER;
  data_length[MPC_FROM_GEOMETRY] = 1;
  fixed_length[MPC_FROM_GEOMETRY] = 0;
  data_class[MPC_FROM_GEOMETRY] = CONTROL;

  type[MPC_GEOMETRY_MESH_FINGERPRINT] = INTEGER;
  data_length[MPC_GEOMETRY_MESH_FINGERPRINT] = 3;
  fixed_length[MPC_GEOMETRY_MESH_FINGERPRINT] = 3;
  external[MPC_GEOMETRY_MESH_FINGERPRINT] = 0;
  no_index[MPC_GEOMETRY_MESH_FINGERPRINT] = 1;
  data_class[MPC_GEOMETRY_MESH_FINGERPRINT] = CONTROL;

  type[MPC_LINEAR_QUADRATIC] = INTEGER;
  data_length[MPC_LINEAR_QUADRATIC] = 1;
  no_index[MPC_LINEAR_QUADRATIC] = 1;
  data_class[MPC_LINEAR_QUADRATIC] = CONTROL;

  type[MPC_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[MPC_NODE_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[MPC_NODE_FACTOR] = 0;
  data_class[MPC_NODE_FACTOR] = CONTROL;

  type[MPC_NODE_NUMBER] = INTEGER;
  data_length[MPC_NODE_NUMBER] = DATA_ITEM_SIZE;
  fixed_length[MPC_NODE_NUMBER] = 0;
  data_class[MPC_NODE_NUMBER] = CONTROL;

  // mpc_linear_quadratic_mesh_fingerprint: INTERNAL record (external 0,
  // never written to the .dbs) that stores the mesh fingerprint of the
  // last mpc_linear_quadratic tie generation plus the index range of the
  // generated mpc_node_number/mpc_node_factor records:
  // [fingerprint, start_index, count].

  type[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = INTEGER;
  data_length[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = 3;
  fixed_length[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = 3;
  external[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = 0;
  no_index[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = 1;
  data_class[MPC_LINEAR_QUADRATIC_MESH_FINGERPRINT] = CONTROL;

  // mpc_element_group_mesh_fingerprint: INTERNAL bookkeeping record of
  // the mpc_element_group tie generation (same layout as the
  // mpc_linear_quadratic one): [mesh fingerprint, start_index, count].

  type[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = INTEGER;
  data_length[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = 3;
  fixed_length[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = 3;
  external[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = 0;
  no_index[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = 1;
  data_class[MPC_ELEMENT_GROUP_MESH_FINGERPRINT] = CONTROL;

  // -veln family (manual Professional 6.22): VELN is the keyword a
  // bounda_dof/bounda_unknown record lists as dof to prescribe the
  // zero velocity NORMAL to a plane (geometry normal or the bounda_normal
  // of the same index). MPC_FROM_BOUNDA marks the mpc_node_number/
  // mpc_node_factor records that the -veln bounda generated (index k =
  // -yes beside the generated record k; the Professional .dbs stores the
  // same marker). BOUNDA_VELN_MESH_FINGERPRINT is the INTERNAL
  // bookkeeping record of the generator (indexed by bounda record,
  // [mesh fingerprint, start_index, count] - the mpc_linear_quadratic
  // pattern). See bounda.cc::bounda_veln_mpc().

  type[MPC_FROM_BOUNDA] = INTEGER;
  data_length[MPC_FROM_BOUNDA] = 1;
  fixed_length[MPC_FROM_BOUNDA] = 0;
  data_class[MPC_FROM_BOUNDA] = CONTROL;

  type[BOUNDA_VELN_MESH_FINGERPRINT] = INTEGER;
  data_length[BOUNDA_VELN_MESH_FINGERPRINT] = 3;
  fixed_length[BOUNDA_VELN_MESH_FINGERPRINT] = 3;
  external[BOUNDA_VELN_MESH_FINGERPRINT] = 0;
  data_class[BOUNDA_VELN_MESH_FINGERPRINT] = CONTROL;

  // control_mesh_truss_distribute_mpc family (manual Professional
  // 6.245-6.254): tie the truss nodes with multi point constraints to
  // the isoparametric elements the trusses run through; _exact splits
  // the trusses at the element entries. Consumed by mpc.cc
  // mesh_truss_distribute_mpc (once, at its own control index).

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC] = 1;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC] = 1;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC] = CONTROL;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT] = 1;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT] = 1;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT] = CONTROL;

  // _element_group_truss / _isoparametric (6.248 / 6.249): element group
  // lists; _geometry_truss / _isoparametric (6.253 / 6.254): geometry
  // (name, index) pairs; _dof (6.247): dof list; _air (6.246),
  // _exact_minimal_length (6.251) and _connect (6.252).

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS] =
    DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS] = 0;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS] =
    CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC] =
    DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC] = 0;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC] =
    CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_ISOPARAMETRIC] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS] =
    DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS] = 0;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS] = CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC] =
    DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC] = 0;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC] =
    CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_ISOPARAMETRIC] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF] = DATA_ITEM_SIZE;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF] = 0;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF] = CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_DOF] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR] = INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR] = 1;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR] = 1;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR] = CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_AIR] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH] =
    DOUBLE_PRECISION;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH] = 1;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH] = 1;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH] = CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT;

  type[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT] =
    INTEGER;
  data_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT] = 1;
  fixed_length[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT] = 1;
  data_class[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT] =
    CONTROL;
  data_required[CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT_MINIMAL_LENGTH_CONNECT] =
    CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_EXACT;

  // mpc_from_truss_distribute_mpc: marker -yes beside each generated
  // mpc_node_number record (the Professional .dbs writes the same)

  type[MPC_FROM_TRUSS_DISTRIBUTE_MPC] = INTEGER;
  data_length[MPC_FROM_TRUSS_DISTRIBUTE_MPC] = 1;
  fixed_length[MPC_FROM_TRUSS_DISTRIBUTE_MPC] = 0;
  data_class[MPC_FROM_TRUSS_DISTRIBUTE_MPC] = CONTROL;

  // strain_volume_* (manual Professional 6.1062-6.1066): prescribed
  // volume strain of a set of elements (strain_volume_eigen, materi.cc).

  type[STRAIN_VOLUME_ABSOLUTE_TIME] = DOUBLE_PRECISION;
  data_length[STRAIN_VOLUME_ABSOLUTE_TIME] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_VOLUME_ABSOLUTE_TIME] = 0;
  data_class[STRAIN_VOLUME_ABSOLUTE_TIME] = CONTROL;

  type[STRAIN_VOLUME_RELATIVE_TIME] = DOUBLE_PRECISION;
  data_length[STRAIN_VOLUME_RELATIVE_TIME] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_VOLUME_RELATIVE_TIME] = 0;
  data_class[STRAIN_VOLUME_RELATIVE_TIME] = CONTROL;

  type[STRAIN_VOLUME_ELEMENT] = INTEGER;
  data_length[STRAIN_VOLUME_ELEMENT] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_VOLUME_ELEMENT] = 0;
  data_class[STRAIN_VOLUME_ELEMENT] = CONTROL;

  type[STRAIN_VOLUME_ELEMENT_GROUP] = INTEGER;
  data_length[STRAIN_VOLUME_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[STRAIN_VOLUME_ELEMENT_GROUP] = 0;
  data_class[STRAIN_VOLUME_ELEMENT_GROUP] = CONTROL;

  type[STRAIN_VOLUME_GEOMETRY] = INTEGER;
  data_length[STRAIN_VOLUME_GEOMETRY] = 2;
  data_class[STRAIN_VOLUME_GEOMETRY] = CONTROL;

  // strain_volume output items (manual Professional 6.965-6.967), filled
  // by post_count_data_volume (post.cc).

  type[POST_STRAIN_VOLUME_ABSOLUTE] = DOUBLE_PRECISION;
  data_length[POST_STRAIN_VOLUME_ABSOLUTE] = 1;
  data_class[POST_STRAIN_VOLUME_ABSOLUTE] = POST;

  type[POST_STRAIN_VOLUME_RELATIVE] = DOUBLE_PRECISION;
  data_length[POST_STRAIN_VOLUME_RELATIVE] = 1;
  data_class[POST_STRAIN_VOLUME_RELATIVE] = POST;

  // PRISM15 element type (DEV-B prism15 sprint): the 15-node quadratic
  // prism of the Professional (corpus prism15.dat). Registered at the
  // end like the appended enum value (see tochnog.h): only the name is
  // needed, the ELEMENT record machinery is name-generic.

  // PRISM18 (F5 T4 U9b, manual 6.413): the 18-node quadratic prism, the
  // product of the tria6 and the 3-node line (polynom.cc prism18_shape).
  // Like PRISM15 only the word is registered.

  // PRISM12 (manual 6.413, F5 T4 U9c): the 12-node prism, the product of
  // the tria6 and the 2-node line (polynom.cc prism12_shape). Like PRISM15
  // only the word is registered.

  // INCREMENTAL_DRIVER FAMILY (DEV-A sprint, manual Professional 6.784).
  // Registered at the end like the appended enum values (see tochnog.h).
  // Ground truth + probes: ProjectDocs/manual-developer/incremental_driver.md.

  type[INCREMENTAL_NTIME] = INTEGER;
  data_length[INCREMENTAL_NTIME] = 1;
  no_index[INCREMENTAL_NTIME] = 1;

  type[INCREMENTAL_DRIVER] = INTEGER;
  data_length[INCREMENTAL_DRIVER] = 1;

  type[INCREMENTAL_DRIVER_COMBINED] = INTEGER;
  data_length[INCREMENTAL_DRIVER_COMBINED] = DATA_ITEM_SIZE;
  fixed_length[INCREMENTAL_DRIVER_COMBINED] = 0;

  type[INCREMENTAL_DRIVER_ELEMENT_GROUP] = INTEGER;
  data_length[INCREMENTAL_DRIVER_ELEMENT_GROUP] = 1;

  type[INCREMENTAL_DRIVER_EXPERIMENT_FORCE_CONTROLLED] = INTEGER;
  data_length[INCREMENTAL_DRIVER_EXPERIMENT_FORCE_CONTROLLED] = 1;

  type[INCREMENTAL_DRIVER_EXPERIMENT_TIME] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_EXPERIMENT_TIME] = DATA_ITEM_SIZE;
  fixed_length[INCREMENTAL_DRIVER_EXPERIMENT_TIME] = 0;

  type[INCREMENTAL_DRIVER_INTERGRANULAR_STRAIN] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_INTERGRANULAR_STRAIN] = 6;
  fixed_length[INCREMENTAL_DRIVER_INTERGRANULAR_STRAIN] = 1;

  type[INCREMENTAL_DRIVER_ISA_STRAIN] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_ISA_STRAIN] = 6;
  fixed_length[INCREMENTAL_DRIVER_ISA_STRAIN] = 1;

  type[INCREMENTAL_DRIVER_LENGTH_X] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_LENGTH_X] = 1;

  type[INCREMENTAL_DRIVER_LENGTH_Y] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_LENGTH_Y] = 1;

  type[INCREMENTAL_DRIVER_LENGTH_Z] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_LENGTH_Z] = 1;

  type[INCREMENTAL_DRIVER_PRESSURE] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_PRESSURE] = 1;

  type[INCREMENTAL_DRIVER_STRESS] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_STRESS] = 6;
  fixed_length[INCREMENTAL_DRIVER_STRESS] = 1;

  type[INCREMENTAL_DRIVER_VOID_RATIO] = DOUBLE_PRECISION;
  data_length[INCREMENTAL_DRIVER_VOID_RATIO] = 1;

  type[INCREMENTAL_DRIVER_VOLUME_CONSTANT] = INTEGER;
  data_length[INCREMENTAL_DRIVER_VOLUME_CONSTANT] = 1;

  // group_materi_plasti_mohr_coul_direct_incremental_driver_{c,phi,psi}
  // (manual Professional 6.726 companion records): piecewise (gamma,value)
  // tables for the driver's mohr_coul_direct. Registered for parsing; the
  // driver reads the base group_materi_plasti_mohr_coul_direct values
  // (none of the corpus incremental_driver targets uses the tables).

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C] =
    DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C] =
    DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C] = 0;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C] =
    MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_C] =
    GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI] =
    DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI] =
    DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI] = 0;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI] =
    MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PHI] =
    GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI] =
    DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI] =
    DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI] = 0;
  data_class[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI] =
    MATERI;
  data_required[GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_INCREMENTAL_DRIVER_PSI] =
    GROUP_TYPE;

  // Professional ISA records. They are stored as metadata only; GNU has no
  // ISA/Niemunis material implementation.

  type[GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA] = DOUBLE_PRECISION;
  // The Professional syntax fixture stores exactly two values (20., .017).
  // Their constitutive meaning is deliberately not inferred here.
  data_length[GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA] = 2;
  data_class[GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA] = MATERI;
  data_required[GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA] = GROUP_TYPE;

  for ( idat=0; idat<MDAT; idat++ ) {
    if ( data_length[idat]<1 ) data_length[idat] = 1;
  }

  idat = LAST_DUMMY;
  for ( ipuknwn=0; ipuknwn<ini.npuknwn; ipuknwn++ ) {
    iuknwn = ipuknwn*ini.nder;
    if      ( dof_type[iuknwn]==-BEAM_ROTATION ) {
      if ( iuknwn==ini.rot_indx ) n = 0;
      n++;
      if ( ini.ndim==2 ) {
        assert( n==1 );
        strcpy( basename, "rotz"  );
      }
      else {
        assert( ini.ndim==3 );
        if      ( n==1 ) strcpy( basename, "rotx"  );
        else if ( n==2 ) strcpy( basename, "roty"  );
        else if ( n==3 ) strcpy( basename, "rotz"  );
      }
    }
    else if ( dof_type[iuknwn]==-CONDIF_TEMPERATURE )
      strcpy( basename, "temp"  );
    else if ( dof_type[iuknwn]==-GROUNDFLOW_PRESSURE )
      strcpy( basename, "pres" );
    else if ( dof_type[iuknwn]==-GROUNDFLOW_VELOCITY ) {
      if ( iuknwn==ini.gvel_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "gvelx"  );
      else if ( n==2 ) strcpy( basename, "gvely"  );
      else if ( n==3 ) strcpy( basename, "gvelz"  );
    }
    else if ( dof_type[iuknwn]==-GROUNDFLOW_SATURATION )
      strcpy( basename, "gsat" );
    else if ( dof_type[iuknwn]==-GROUNDFLOW_PRESSURE_GRADIENT ) {
      // manual Professional 4.7: the gradient of the hydraulic pressure
      // head dh/dx, dh/dy, dh/dz added to the node_dof records
      // (Professional basenames pres_gradx/pres_grady/pres_gradz)
      if ( iuknwn==ini.pres_grad_indx ) n = 0;
      n++;
      strcpy( basename, "pres_grad" );
      if      ( n==1 ) strcat( basename, "x" );
      else if ( n==2 ) strcat( basename, "y" );
      else if ( n==3 ) strcat( basename, "z" );
    }
    else if ( dof_type[iuknwn]==-MATERI_DAMAGE )
      strcpy( basename, "dam" );
    else if ( dof_type[iuknwn]==-MATERI_DENSITY )
      strcpy( basename, "dens" );
    else if ( dof_type[iuknwn]==-MATERI_DIFFUSION )
      strcpy( basename, "diff" );
    else if ( dof_type[iuknwn]==-MATERI_DISPLACEMENT ) {
      if ( iuknwn==ini.dis_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "disx"  );
      else if ( n==2 ) strcpy( basename, "disy"  );
      else if ( n==3 ) strcpy( basename, "disz"  );
    }
    else if ( dof_type[iuknwn]==-MATERI_DISPLACEMENT_RELATIVE ) {
      if ( iuknwn==ini.dis_rel_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "disrx"  );
      else if ( n==2 ) strcpy( basename, "disry"  );
      else if ( n==3 ) strcpy( basename, "disrz"  );
    }
    else if ( dof_type[iuknwn]==-MATERI_HISTORY_VARIABLES ) {
      if ( iuknwn==ini.hisv_indx ) n = 0;
      // manual Professional 4.18: materi_plasti_diprisco_history declares
      // n history variables named dipriscohis0..dipriscohis(n-1) in the
      // node_dof records (the generic name is hisv<n>)
      if ( ini.materi_plasti_diprisco_history )
        strcpy( basename, "dipriscohis" );
      else
        strcpy( basename, "hisv" );
      long_to_a( n, str );
      strcat( basename, str );
      n++;
    }
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_HYPO_HISTORY ) {
      // manual Professional 4.23: hyhis0..hyhis7 (void ratio e,
      // substep size, mobilized friction angle, stiffness measure,
      // structure s, OCR, density index, intergranular rho)
      if ( iuknwn==ini.hisv_indx ) n = 0;
      strcpy( basename, "hyhis" );
      long_to_a( n, str );
      strcat( basename, str );
      n++;
    }
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_CAMCLAY_HISTORY ) {
      // manual Professional 4.16: cchis0 = void ratio e0 and
      // cchis1 = preconsolidation pressure p0 of the camclay model
      if ( iuknwn==ini.hisv_indx ) n = 0;
      strcpy( basename, "cchis" );
      long_to_a( n, str );
      strcat( basename, str );
      n++;
    }
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_GENCAM_BONDED_HISTORY ) {
      // manual Professional 4.21: gencamhis0 = p_s (stress memory),
      // gencamhis1 = p_m (bonding) of the bonded-soil Cam clay model
      if ( iuknwn==ini.hisv_indx ) n = 0;
      strcpy( basename, "gencamhis" );
      long_to_a( n, str );
      strcat( basename, str );
      n++;
    }
    else if ( dof_type[iuknwn]==-MATERI_MAXWELL_STRESS ) {
      if ( iuknwn==ini.mstres_indx ) {
        m = 1;
        n = 0;
      }
      n++;
      if ( n>6 ) {
        m++;
        n = 1;
      }
      if      ( n==1 ) strcpy( tmpname, "msigxx" );
      else if ( n==2 ) strcpy( tmpname, "msigxy" );
      else if ( n==3 ) strcpy( tmpname, "msigxz" );
      else if ( n==4 ) strcpy( tmpname, "msigyy" );
      else if ( n==5 ) strcpy( tmpname, "msigyz" );
      else if ( n==6 ) strcpy( tmpname, "msigzz" );
      long_to_a( m, basename );
      strcat( basename, tmpname );
    }
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_F )
      strcpy( basename, "f" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_F_NONLOCAL )
      strcpy( basename, "fn" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_INCREMENTAL_SUBSTEPS )
      strcpy( basename, "substeps" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_KAPPA )
      strcpy( basename, "kap" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_KAPPA_SHEAR )
      strcpy( basename, "kapsh" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_CAP1_HISTORY )
      // C68b: Professional name of the cap1 history (stored <= 0).
      strcpy( basename, "c1his" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_HARDSOIL_HISTORY )
      // maximum |p| history of the hardsoil model (manual Professional
      // 4.22): same concept as materi_stress_pressure_history (4.50),
      // own dof (hshis_indx, C171); Professional name hshis (C157,
      // pro_other/hardsoil1 resets -hshis)
      strcpy( basename, "hshis" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_RHO ) {
      if ( iuknwn==ini.rho_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "rhoxx" );
      else if ( n==2 ) strcpy( basename, "rhoxy" );
      else if ( n==3 ) strcpy( basename, "rhoxz" );
      else if ( n==4 ) strcpy( basename, "rhoyy" );
      else if ( n==5 ) strcpy( basename, "rhoyz" );
      else if ( n==6 ) strcpy( basename, "rhozz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_SOFTVAR_LOCAL )
      strcpy( basename, "softvar_loc" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_SOFTVAR_NONLOCAL )
      strcpy( basename, "softvar_nonloc" );
    else if ( dof_type[iuknwn]==-MATERI_STRAINENERGY )
      strcpy( basename, "ener" );
    else if ( dof_type[iuknwn]==-MATERI_PLASTI_PHIMOB )
      strcpy( basename, "phimob" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_ELASTI ) {
      if ( iuknwn==ini.epe_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "epexx" );
      else if ( n==2 ) strcpy( basename, "epexy" );
      else if ( n==3 ) strcpy( basename, "epexz" );
      else if ( n==4 ) strcpy( basename, "epeyy" );
      else if ( n==5 ) strcpy( basename, "epeyz" );
      else if ( n==6 ) strcpy( basename, "epezz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_INTERGRANULAR ) {
      if ( iuknwn==ini.epi_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "epixx" );
      else if ( n==2 ) strcpy( basename, "epixy" );
      else if ( n==3 ) strcpy( basename, "epixz" );
      else if ( n==4 ) strcpy( basename, "epiyy" );
      else if ( n==5 ) strcpy( basename, "epiyz" );
      else if ( n==6 ) strcpy( basename, "epizz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_ISA_C ) {
      if ( iuknwn==ini.isac_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "episa_cxx" );
      else if ( n==2 ) strcpy( basename, "episa_cxy" );
      else if ( n==3 ) strcpy( basename, "episa_cxz" );
      else if ( n==4 ) strcpy( basename, "episa_cyy" );
      else if ( n==5 ) strcpy( basename, "episa_cyz" );
      else if ( n==6 ) strcpy( basename, "episa_czz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_ISA_EACC )
      strcpy( basename, "episa_eacc" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI ) {
      if ( iuknwn==ini.epp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppxx" );
      else if ( n==2 ) strcpy( basename, "eppxy" );
      else if ( n==3 ) strcpy( basename, "eppxz" );
      else if ( n==4 ) strcpy( basename, "eppyy" );
      else if ( n==5 ) strcpy( basename, "eppyz" );
      else if ( n==6 ) strcpy( basename, "eppzz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_CAP ) {
      // cap plastic strain (manual Professional 4.35): same
      // 6-component layout as materi_strain_plasti, dedicated dof
      if ( iuknwn==ini.capepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppcaxx" );
      else if ( n==2 ) strcpy( basename, "eppcaxy" );
      else if ( n==3 ) strcpy( basename, "eppcaxz" );
      else if ( n==4 ) strcpy( basename, "eppcayy" );
      else if ( n==5 ) strcpy( basename, "eppcayz" );
      else if ( n==6 ) strcpy( basename, "eppcazz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_COMPRESSION ) {
      // compression plastic strain (manual Professional 4.36)
      if ( iuknwn==ini.cepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppcoxx" );
      else if ( n==2 ) strcpy( basename, "eppcoxy" );
      else if ( n==3 ) strcpy( basename, "eppcoxz" );
      else if ( n==4 ) strcpy( basename, "eppcoyy" );
      else if ( n==5 ) strcpy( basename, "eppcoyz" );
      else if ( n==6 ) strcpy( basename, "eppcozz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_DIPRISCO ) {
      // di Prisco plastic strain (manual Professional 4.37)
      if ( iuknwn==ini.depp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppdixx" );
      else if ( n==2 ) strcpy( basename, "eppdixy" );
      else if ( n==3 ) strcpy( basename, "eppdixz" );
      else if ( n==4 ) strcpy( basename, "eppdiyy" );
      else if ( n==5 ) strcpy( basename, "eppdiyz" );
      else if ( n==6 ) strcpy( basename, "eppdizz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_DRUCKPRAG ) {
      // drucker-prager plastic strain (manual Professional 4.39)
      if ( iuknwn==ini.dpepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppdrxx" );
      else if ( n==2 ) strcpy( basename, "eppdrxy" );
      else if ( n==3 ) strcpy( basename, "eppdrxz" );
      else if ( n==4 ) strcpy( basename, "eppdryy" );
      else if ( n==5 ) strcpy( basename, "eppdryz" );
      else if ( n==6 ) strcpy( basename, "eppdrzz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_HARDSOIL ) {
      // hardsoil plastic strain (manual Professional 4.40): same
      // 6-component layout as materi_strain_plasti, dedicated dof
      if ( iuknwn==ini.hsepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "epphaxx" );
      else if ( n==2 ) strcpy( basename, "epphaxy" );
      else if ( n==3 ) strcpy( basename, "epphaxz" );
      else if ( n==4 ) strcpy( basename, "epphayy" );
      else if ( n==5 ) strcpy( basename, "epphayz" );
      else if ( n==6 ) strcpy( basename, "epphazz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_CAMCLAY ) {
      // camclay plastic strain (manual Professional 4.34, F5 T2 V7)
      if ( iuknwn==ini.camepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppccxx" );
      else if ( n==2 ) strcpy( basename, "eppccxy" );
      else if ( n==3 ) strcpy( basename, "eppccxz" );
      else if ( n==4 ) strcpy( basename, "eppccyy" );
      else if ( n==5 ) strcpy( basename, "eppccyz" );
      else if ( n==6 ) strcpy( basename, "eppcczz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_GENCAM_BONDED ) {
      // bonded-soil Cam clay plastic strain (manual Professional 4.38)
      if ( iuknwn==ini.gencamepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppgencamxx" );
      else if ( n==2 ) strcpy( basename, "eppgencamxy" );
      else if ( n==3 ) strcpy( basename, "eppgencamxz" );
      else if ( n==4 ) strcpy( basename, "eppgencamyy" );
      else if ( n==5 ) strcpy( basename, "eppgencamyz" );
      else if ( n==6 ) strcpy( basename, "eppgencamzz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_MOHR_COUL ) {
      // mohr-coulomb plastic strain (manual Professional 4.41, F5 T2 V7)
      if ( iuknwn==ini.mcepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppmoxx" );
      else if ( n==2 ) strcpy( basename, "eppmoxy" );
      else if ( n==3 ) strcpy( basename, "eppmoxz" );
      else if ( n==4 ) strcpy( basename, "eppmoyy" );
      else if ( n==5 ) strcpy( basename, "eppmoyz" );
      else if ( n==6 ) strcpy( basename, "eppmozz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_TENSION ) {
      // tension plastic strain (manual Professional 4.42, F5 T2 V7)
      if ( iuknwn==ini.tnepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "epptexx" );
      else if ( n==2 ) strcpy( basename, "epptexy" );
      else if ( n==3 ) strcpy( basename, "epptexz" );
      else if ( n==4 ) strcpy( basename, "eppteyy" );
      else if ( n==5 ) strcpy( basename, "eppteyz" );
      else if ( n==6 ) strcpy( basename, "epptezz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_PLASTI_VONMISES ) {
      // von Mises plastic strain (manual Professional 4.43, F5 T2 V7)
      if ( iuknwn==ini.vmepp_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eppvoxx" );
      else if ( n==2 ) strcpy( basename, "eppvoxy" );
      else if ( n==3 ) strcpy( basename, "eppvoxz" );
      else if ( n==4 ) strcpy( basename, "eppvoyy" );
      else if ( n==5 ) strcpy( basename, "eppvoyz" );
      else if ( n==6 ) strcpy( basename, "eppvozz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_TOTAL_KAPPA )
      strcpy( basename, "kapto" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_TOTAL_COMPRESSION_KAPPA )
      strcpy( basename, "strtocokap" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_TOTAL_SHEAR_KAPPA )
      strcpy( basename, "strtoshkap" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_TOTAL_TENSION_KAPPA )
      strcpy( basename, "strtotekap" );
    else if ( dof_type[iuknwn]==-MATERI_STRAIN_TOTAL ) {
      if ( iuknwn==ini.ept_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eptxx" );
      else if ( n==2 ) strcpy( basename, "eptxy" );
      else if ( n==3 ) strcpy( basename, "eptxz" );
      else if ( n==4 ) strcpy( basename, "eptyy" );
      else if ( n==5 ) strcpy( basename, "eptyz" );
      else if ( n==6 ) strcpy( basename, "eptzz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRESS ) {
      if ( iuknwn==ini.stres_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "sigxx" );
      else if ( n==2 ) strcpy( basename, "sigxy" );
      else if ( n==3 ) strcpy( basename, "sigxz" );
      else if ( n==4 ) strcpy( basename, "sigyy" );
      else if ( n==5 ) strcpy( basename, "sigyz" );
      else if ( n==6 ) strcpy( basename, "sigzz" );
    }
    else if ( dof_type[iuknwn]==-MATERI_STRESS_PRESSURE_HISTORY )
      strcpy( basename, "sph" );
    else if ( dof_type[iuknwn]==-MATERI_ACCELERATION ) {
      if ( iuknwn==ini.acc_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "accx"  );
      else if ( n==2 ) strcpy( basename, "accy"  );
      else if ( n==3 ) strcpy( basename, "accz"  );
    }
    else if ( dof_type[iuknwn]==-MATERI_VELOCITY ) {
      if ( iuknwn==ini.vel_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "velx"  );
      else if ( n==2 ) strcpy( basename, "vely"  );
      else if ( n==3 ) strcpy( basename, "velz"  );
    }
    else if ( dof_type[iuknwn]==-MATERI_VELOCITY_INTEGRATED ) {
      if ( iuknwn==ini.veli_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "velix"  );
      else if ( n==2 ) strcpy( basename, "veliy"  );
      else if ( n==3 ) strcpy( basename, "veliz"  );
    }
    else if ( dof_type[iuknwn]==-MATERI_VOID_FRACTION )
      strcpy( basename, "void" );
    else if ( dof_type[iuknwn]==-MATERI_WORK )
      strcpy( basename, "work" );
    else if ( dof_type[iuknwn]==-MAXWELL_E ) {
      if ( iuknwn==ini.maxe_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "ex"  );
      else if ( n==2 ) strcpy( basename, "ey"  );
      else if ( n==3 ) strcpy( basename, "ez"  );
    }
    else if ( dof_type[iuknwn]==-MAXWELL_EI ) {
      if ( iuknwn==ini.maxei_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "eix"  );
      else if ( n==2 ) strcpy( basename, "eiy"  );
      else if ( n==3 ) strcpy( basename, "eiz"  );
    }
    else if ( dof_type[iuknwn]==-MAXWELL_ER ) {
      if ( iuknwn==ini.maxer_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "erx"  );
      else if ( n==2 ) strcpy( basename, "ery"  );
      else if ( n==3 ) strcpy( basename, "erz"  );
    }
    else if ( dof_type[iuknwn]==-MAXWELL_FE ) {
      if ( iuknwn==ini.maxfe_indx ) n = 0;
      n++;
      if      ( n==1 ) strcpy( basename, "fex"  );
      else if ( n==2 ) strcpy( basename, "fey"  );
      else if ( n==3 ) strcpy( basename, "fez"  );
    }
    else if ( dof_type[iuknwn]==-RESIDUE )
      strcpy( basename, "res" );
    else if ( dof_type[iuknwn]==-WAVE_SCALAR )
      strcpy( basename, "scal"  );
    else if ( dof_type[iuknwn]==-WAVE_FSCALAR )
      strcpy( basename, "fscal"  );

    if ( dof_type[iuknwn]==-MATERI_PLASTI_PHIMOB )
      // the label word "phimob" is also the post_calcul operator PHIMOB,
      // which db_number() finds first: the dof label reuses that number
      // so that -phimob names the dof in target_item / print records
      dof_label[iuknwn] = -PHIMOB;
    else {
      idat++; assert( idat<MDAT );
      copy_record_name( idat, basename );
      dof_label[iuknwn] = -idat;
    }

    if ( ini.derivatives ) {
      for ( idim=0; idim<ini.ndim; idim++ ) {
        iuknwn++;
        if      ( idim==0 ) strcpy( str, "x" );
        else if ( idim==1 ) strcpy( str, "y" );
        else if ( idim==2 ) strcpy( str, "z" );
        strcat( str, basename );
        idat++; copy_record_name( idat, str );
        dof_label[iuknwn] = -idat;
      }
      iuknwn++;
      strcpy( str, "t" );
      strcat( str, basename );
      idat++; copy_record_name( idat, str );
      dof_label[iuknwn] = -idat;
    }
  }

    // 2D beam_rotation keeps the single in-plane rotation rotz. The
    // Professional 2D beam keeps all three rotation dofs, and its inputs
    // fix the out-of-plane ones with bounda_dof ... -rotx -roty. The two
    // names are registered here as words without a dof, so they parse
    // and bounda() skips them; rotz stays free unless named itself.
  if ( ini.ndim==2 && ini.beam_rotation ) {
    idat++; assert( idat<MDAT ); copy_record_name( idat, "rotx" );
    idat++; assert( idat<MDAT ); copy_record_name( idat, "roty" );
  }

  // ------------------------------------------------------------------
  // KEYWORDS BATCH C (2026-09-04): small keyword clusters blocking
  // corpus tests. All records appended at the END of the enum (see
  // tochnog.h); registration blocks below stay at the end of
  // db_initialize so the enumeration order is irrelevant.
  // ------------------------------------------------------------------

  // spring memory/nonlinear-stiffness records (family group_type
  // springs; spring1/spring6 of the corpus). group_spring_memory:
  // memory model -updated_linear/-total_linear/-updated (manual
  // Professional 6.765); parse-consumed by the spring element only for
  // the diagram variant, the memory model itself is accepted (the GNU
  // spring law is incremental on the current configuration, which
  // equals -updated_linear; -total_linear coincides in the 1D corpus
  // tests).

  type[GROUP_SPRING_MEMORY] = INTEGER;
  data_length[GROUP_SPRING_MEMORY] = 1;
  data_class[GROUP_SPRING_MEMORY] = SPRING;
  data_required[GROUP_SPRING_MEMORY] = GROUP_TYPE;

  // group_spring_stiffness_nonlinear (manual Professional 6.768):
  // diagram epsilon0 k0 epsilon1 k1 ... of the spring stiffness vs the
  // total spring elongation (strain). Consumed in spring.cc when the
  // linear group_spring_stiffness record is absent.

  type[GROUP_SPRING_STIFFNESS_NONLINEAR] = DOUBLE_PRECISION;
  data_length[GROUP_SPRING_STIFFNESS_NONLINEAR] = DATA_ITEM_SIZE;
  fixed_length[GROUP_SPRING_STIFFNESS_NONLINEAR] = 0;
  data_class[GROUP_SPRING_STIFFNESS_NONLINEAR] = SPRING;
  data_required[GROUP_SPRING_STIFFNESS_NONLINEAR] = GROUP_TYPE;

  // element_spring_strain (manual Professional spring family): total
  // spring strain (= total elongation of the spring) written per
  // element, sibling of element_spring_force.

  type[ELEMENT_SPRING_STRAIN] = DOUBLE_PRECISION;
  data_length[ELEMENT_SPRING_STRAIN] = 1;
  version_all[ELEMENT_SPRING_STRAIN] = 1;
  print_only[ELEMENT_SPRING_STRAIN] = 1;
  data_class[ELEMENT_SPRING_STRAIN] = ELEMENT;
  data_required[ELEMENT_SPRING_STRAIN] = ELEMENT;

  // dependency_apply / control_dependency_apply (manual Professional
  // 6.126/6.125): global/per-timestep switches that enable or disable
  // the dependency_item/dependency_diagram machinery (get_group_data in
  // group.cc). Precedence: control_* overrides the global record;
  // default -yes.

  type[DEPENDENCY_APPLY] = INTEGER;
  data_length[DEPENDENCY_APPLY] = 1;
  no_index[DEPENDENCY_APPLY] = 1;
  data_class[DEPENDENCY_APPLY] = DEPENDENCY;

  type[CONTROL_DEPENDENCY_APPLY] = INTEGER;
  data_length[CONTROL_DEPENDENCY_APPLY] = 1;
  data_class[CONTROL_DEPENDENCY_APPLY] = CONTROL;

  // dependency_geometry / _method / _number / _type (manual Professional
  // 6.404-6.408, F5 T4 U3): modifiers of the dependency_item with the
  // same index, consumed in get_group_data (group.cc).
  //   dependency_geometry index -geometry_xxx index: only elements with
  //     all nodes inside the geometry use the dependency.
  //   dependency_method index -use/-multiply (default -use).
  //   dependency_number index number/-all (default -all): the value of
  //     the record that is made dependent.
  //   dependency_type index -cosinus/-sinus/-tangent: work on the
  //     cosinus/sinus/tangent of the value.

  type[DEPENDENCY_GEOMETRY] = INTEGER;
  data_length[DEPENDENCY_GEOMETRY] = 2;
  data_class[DEPENDENCY_GEOMETRY] = DEPENDENCY;
  data_required[DEPENDENCY_GEOMETRY] = DEPENDENCY_ITEM;

  type[DEPENDENCY_METHOD] = INTEGER;
  data_length[DEPENDENCY_METHOD] = 1;
  data_class[DEPENDENCY_METHOD] = DEPENDENCY;
  data_required[DEPENDENCY_METHOD] = DEPENDENCY_ITEM;

  type[DEPENDENCY_NUMBER] = INTEGER;
  data_length[DEPENDENCY_NUMBER] = 1;
  data_class[DEPENDENCY_NUMBER] = DEPENDENCY;
  data_required[DEPENDENCY_NUMBER] = DEPENDENCY_ITEM;

  type[DEPENDENCY_TYPE] = INTEGER;
  data_length[DEPENDENCY_TYPE] = 1;
  data_class[DEPENDENCY_TYPE] = DEPENDENCY;
  data_required[DEPENDENCY_TYPE] = DEPENDENCY_ITEM;

  // geometry options and entities of the 2026 manual (F5 T4 U2,
  // consumed in geometry(), geometry.cc). Options are indexed by the
  // geometry index, as geometry_element_group.
  //   geometry_boundary index -yes/-no (6.509): only nodes on / not on the
  //     mesh boundary.
  //   geometry_circle_part index xc yc angle_start angle_end radius
  //     tolerance (6.515), 2D.
  //   geometry_cylinder_part index x0 y0 z0 x1 y1 z1 radius a_s0 a_e0
  //     [a_s1 a_e1 ...] tolerance (6.518) + _start_vector vx vy vz (6.519).
  //   geometry_element_geometry index set_0 ... (6.522) + _method
  //     -any/-all/-only (6.523).
  //   geometry_exclude index -geometry_xxx gindex ... (6.521).
  //   geometry_hexahedral index 8 corner points (6.528), 3D.
  //   geometry_line_eps_iso / geometry_quadrilateral_eps_iso index eps
  //     (6.530 / 6.545).
  //   geometry_mpc index -yes/-no (6.539): only slave nodes of an mpc.
  //   geometry_tetrahedral index 4 corner points (6.549), 3D.

  type[GEOMETRY_BOUNDARY] = INTEGER;
  data_length[GEOMETRY_BOUNDARY] = 1;
  data_class[GEOMETRY_BOUNDARY] = GEOMETRY;

  type[GEOMETRY_CIRCLE_PART] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CIRCLE_PART] = ini.ndim+4;
  data_class[GEOMETRY_CIRCLE_PART] = GEOMETRY;

  type[GEOMETRY_CYLINDER_PART] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CYLINDER_PART] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_CYLINDER_PART] = 0;
  data_class[GEOMETRY_CYLINDER_PART] = GEOMETRY;

  type[GEOMETRY_CYLINDER_PART_START_VECTOR] = DOUBLE_PRECISION;
  data_length[GEOMETRY_CYLINDER_PART_START_VECTOR] = ini.ndim;
  data_class[GEOMETRY_CYLINDER_PART_START_VECTOR] = GEOMETRY;
  data_required[GEOMETRY_CYLINDER_PART_START_VECTOR] = GEOMETRY_CYLINDER_PART;

  type[GEOMETRY_ELEMENT_GEOMETRY] = INTEGER;
  data_length[GEOMETRY_ELEMENT_GEOMETRY] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_ELEMENT_GEOMETRY] = 0;
  data_class[GEOMETRY_ELEMENT_GEOMETRY] = GEOMETRY;

  type[GEOMETRY_ELEMENT_GEOMETRY_METHOD] = INTEGER;
  data_length[GEOMETRY_ELEMENT_GEOMETRY_METHOD] = 1;
  data_class[GEOMETRY_ELEMENT_GEOMETRY_METHOD] = GEOMETRY;
  data_required[GEOMETRY_ELEMENT_GEOMETRY_METHOD] = GEOMETRY_ELEMENT_GEOMETRY;

  type[GEOMETRY_EXCLUDE] = INTEGER;
  data_length[GEOMETRY_EXCLUDE] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_EXCLUDE] = 0;
  data_class[GEOMETRY_EXCLUDE] = GEOMETRY;

  type[GEOMETRY_HEXAHEDRAL] = DOUBLE_PRECISION;
  data_length[GEOMETRY_HEXAHEDRAL] = 8*ini.ndim;
  data_class[GEOMETRY_HEXAHEDRAL] = GEOMETRY;

  type[GEOMETRY_LINE_EPS_ISO] = DOUBLE_PRECISION;
  data_length[GEOMETRY_LINE_EPS_ISO] = 1;
  data_class[GEOMETRY_LINE_EPS_ISO] = GEOMETRY;

  type[GEOMETRY_MPC] = INTEGER;
  data_length[GEOMETRY_MPC] = 1;
  data_class[GEOMETRY_MPC] = GEOMETRY;

  type[GEOMETRY_QUADRILATERAL_EPS_ISO] = DOUBLE_PRECISION;
  data_length[GEOMETRY_QUADRILATERAL_EPS_ISO] = 1;
  data_class[GEOMETRY_QUADRILATERAL_EPS_ISO] = GEOMETRY;

  type[GEOMETRY_TETRAHEDRAL] = DOUBLE_PRECISION;
  data_length[GEOMETRY_TETRAHEDRAL] = 4*ini.ndim;
  data_class[GEOMETRY_TETRAHEDRAL] = GEOMETRY;

  // geometry_method (manual Professional 6.532): -all/-any/-average
  // element selection by the geometry with the same index (default -all).
  // Consumed through element_in_geometry (geometry.cc) by
  // element_geometry_present and dependency_geometry, the consumers the
  // Professional 02-08-2026 applies it to.

  type[GEOMETRY_METHOD] = INTEGER;
  data_length[GEOMETRY_METHOD] = 1;
  data_class[GEOMETRY_METHOD] = GEOMETRY;

  // geometry_element_group (manual Professional 6.524/6.525): restrict
  // the geometry record with the same index to nodes that are also a
  // node of elements of one of the specified element groups. Method
  // (geometry_element_group_method) -all/-any/-only; the GNU consumes
  // the filter inside geometry() for node tests (see geometry.cc).

  type[GEOMETRY_ELEMENT_GROUP] = INTEGER;
  data_length[GEOMETRY_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[GEOMETRY_ELEMENT_GROUP] = 0;
  data_class[GEOMETRY_ELEMENT_GROUP] = GEOMETRY;

  type[GEOMETRY_ELEMENT_GROUP_METHOD] = INTEGER;
  data_length[GEOMETRY_ELEMENT_GROUP_METHOD] = 1;
  data_class[GEOMETRY_ELEMENT_GROUP_METHOD] = GEOMETRY;
  data_required[GEOMETRY_ELEMENT_GROUP_METHOD] = GEOMETRY_ELEMENT_GROUP;

  // group_materi_plasti_element_group/_factor (manual Professional
  // 6.698/6.699): model frictional slip of granular materials on other
  // materials (concrete/steel): phi/c/phiflow (and the equivalents of
  // the other plasticity models) of the granular element_group are
  // reduced with a factor (default 2./3., group_materi_plasti_element_
  // group_factor overrides per neighbor group) for granular elements
  // which are a DIRECT NEIGHBOR of an element of one of the listed
  // groups group_0 group_1 ...

  type[GROUP_MATERI_PLASTI_ELEMENT_GROUP] = INTEGER;
  data_length[GROUP_MATERI_PLASTI_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_ELEMENT_GROUP] = 0;
  data_class[GROUP_MATERI_PLASTI_ELEMENT_GROUP] = MATERI;
  data_required[GROUP_MATERI_PLASTI_ELEMENT_GROUP] = GROUP_TYPE;

  type[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = DOUBLE_PRECISION;
  data_length[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = 0;
  data_class[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = MATERI;
  data_required[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = GROUP_MATERI_PLASTI_ELEMENT_GROUP;

  // post_calcul_static_pressure_height (manual Professional 6.921/6.922):
  // determine the static pressure (post_calcul -groundflow_pressure
  // -static_pressure) relative to a reference height instead of a
  // groundwater level. Record values: region triples (coord_min,
  // coord_max, height_ref) along the vertical coordinate; the
  // post_calcul_static_pressure_height_element_group record restricts
  // each region to an element group (-all = any group).

  type[POST_CALCUL_STATIC_PRESSURE_HEIGHT] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_STATIC_PRESSURE_HEIGHT] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_STATIC_PRESSURE_HEIGHT] = 0;
  no_index[POST_CALCUL_STATIC_PRESSURE_HEIGHT] = 1;
  data_class[POST_CALCUL_STATIC_PRESSURE_HEIGHT] = POST;

  type[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] = INTEGER;
  data_length[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] = 0;
  no_index[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] = 1;
  data_class[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] = POST;
  data_required[POST_CALCUL_STATIC_PRESSURE_HEIGHT_ELEMENT_GROUP] =
    POST_CALCUL_STATIC_PRESSURE_HEIGHT;

  // post_calcul_safety_method (manual Professional 6.919): how the
  // hydraulic piping/lifting safety factors of post_calcul
  // -materi_stress -safety_piping/-safety_lifting are determined:
  // -vertical (default, one value) / -prival (three values, principal
  // stresses) / -global (three values, global normal stresses).
  // post_calcul_safety_maximum (6.918) caps the factor.

  type[POST_CALCUL_SAFETY_METHOD] = INTEGER;
  data_length[POST_CALCUL_SAFETY_METHOD] = 1;
  no_index[POST_CALCUL_SAFETY_METHOD] = 1;
  data_class[POST_CALCUL_SAFETY_METHOD] = POST;

  type[POST_CALCUL_SAFETY_MAXIMUM] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_SAFETY_MAXIMUM] = 1;
  no_index[POST_CALCUL_SAFETY_MAXIMUM] = 1;
  data_class[POST_CALCUL_SAFETY_MAXIMUM] = POST;

  // F5 T2 V8: modifiers of the post_calcul results (calcul.cc).
  // post_calcul_absolute (6.902) / post_calcul_apparent_total (6.903):
  // -yes/-no switches. post_calcul_multiply (6.916) one factor and
  // post_calcul_limit (6.905) one lower/upper pair per post_calcul
  // dof/operat item. post_calcul_safety_default (6.917) eps and value of
  // the safety factors with a near-zero pressure denominator.
  // post_calcul_static_pressure (6.920) the static pressure of the
  // complete domain in postprocessing. post_calcul_label (6.904) is an
  // output record: print_db.cc writes the item names, the input accepts
  // and ignores it (input.cc), so a database file can be read back.

  type[POST_CALCUL_ABSOLUTE] = INTEGER;
  data_length[POST_CALCUL_ABSOLUTE] = 1;
  no_index[POST_CALCUL_ABSOLUTE] = 1;
  data_class[POST_CALCUL_ABSOLUTE] = POST;

  type[POST_CALCUL_APPARENT_TOTAL] = INTEGER;
  data_length[POST_CALCUL_APPARENT_TOTAL] = 1;
  no_index[POST_CALCUL_APPARENT_TOTAL] = 1;
  data_class[POST_CALCUL_APPARENT_TOTAL] = POST;

  type[POST_CALCUL_LABEL] = INTEGER;
  data_length[POST_CALCUL_LABEL] = DATA_ITEM_SIZE;
  fixed_length[POST_CALCUL_LABEL] = 0;
  no_index[POST_CALCUL_LABEL] = 1;
  data_class[POST_CALCUL_LABEL] = POST;

  type[POST_CALCUL_LIMIT] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_LIMIT] = 2*MCALCUL_PAIRS; // C138: two per pair
  fixed_length[POST_CALCUL_LIMIT] = 0;
  no_index[POST_CALCUL_LIMIT] = 1;
  data_class[POST_CALCUL_LIMIT] = POST;

  type[POST_CALCUL_MULTIPLY] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_MULTIPLY] = MCALCUL_PAIRS; // C138: one per pair
  fixed_length[POST_CALCUL_MULTIPLY] = 0;
  no_index[POST_CALCUL_MULTIPLY] = 1;
  data_class[POST_CALCUL_MULTIPLY] = POST;

  type[POST_CALCUL_SAFETY_DEFAULT] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_SAFETY_DEFAULT] = 2;
  fixed_length[POST_CALCUL_SAFETY_DEFAULT] = 1;
  no_index[POST_CALCUL_SAFETY_DEFAULT] = 1;
  data_class[POST_CALCUL_SAFETY_DEFAULT] = POST;

  type[POST_CALCUL_STATIC_PRESSURE] = DOUBLE_PRECISION;
  data_length[POST_CALCUL_STATIC_PRESSURE] = 1;
  no_index[POST_CALCUL_STATIC_PRESSURE] = 1;
  data_class[POST_CALCUL_STATIC_PRESSURE] = POST;

  // F5 T2 V9: post records. post_count (6.923) data items whose active
  // indices are counted into post_count_result. post_data (6.924-6.926)
  // triplets (name, index, number) summed with post_data_factor into
  // post_data_result. post_group_volume_summed (6.937) volume per element
  // group and post_strain_volume_initial (6.966) initial volume of the
  // strain_volume_element elements (outputs, post.cc). post_node_factor
  // (6.946) multiplies post_node_result. post_node_rhside_ratio_method
  // (6.952) -post_node_rhside_free. post_point_element_group /
  // _eps_iso / _node_type (6.954, 6.957, 6.959) and
  // post_quadrilateral_element_group (6.963) steer the post point search.

  type[POST_COUNT] = INTEGER;
  data_length[POST_COUNT] = DATA_ITEM_SIZE;
  fixed_length[POST_COUNT] = 0;
  no_index[POST_COUNT] = 1;
  data_class[POST_COUNT] = POST;

  type[POST_COUNT_RESULT] = INTEGER;
  data_length[POST_COUNT_RESULT] = DATA_ITEM_SIZE;
  fixed_length[POST_COUNT_RESULT] = 0;
  no_index[POST_COUNT_RESULT] = 1;
  data_class[POST_COUNT_RESULT] = POST;

  type[POST_DATA] = INTEGER;
  data_length[POST_DATA] = DATA_ITEM_SIZE;
  fixed_length[POST_DATA] = 0;
  data_class[POST_DATA] = POST;

  type[POST_DATA_FACTOR] = DOUBLE_PRECISION;
  data_length[POST_DATA_FACTOR] = DATA_ITEM_SIZE;
  fixed_length[POST_DATA_FACTOR] = 0;
  data_class[POST_DATA_FACTOR] = POST;
  data_required[POST_DATA_FACTOR] = POST_DATA;

  type[POST_DATA_RESULT] = DOUBLE_PRECISION;
  data_length[POST_DATA_RESULT] = 1;
  data_class[POST_DATA_RESULT] = POST;

  type[POST_GROUP_VOLUME_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_GROUP_VOLUME_SUMMED] = DATA_ITEM_SIZE;
  fixed_length[POST_GROUP_VOLUME_SUMMED] = 0;
  no_index[POST_GROUP_VOLUME_SUMMED] = 1;
  data_class[POST_GROUP_VOLUME_SUMMED] = POST;

  // post_global *_summed items (C162, 2026-12-09; Professional 02-08-2026)

  type[POST_NODE_SUMMED] = INTEGER;
  data_length[POST_NODE_SUMMED] = 1;
  no_index[POST_NODE_SUMMED] = 1;
  data_class[POST_NODE_SUMMED] = POST;

  type[POST_ELEMENT_SUMMED] = INTEGER;
  data_length[POST_ELEMENT_SUMMED] = 1;
  no_index[POST_ELEMENT_SUMMED] = 1;
  data_class[POST_ELEMENT_SUMMED] = POST;

  type[POST_GROUP_SUMMED] = INTEGER;
  data_length[POST_GROUP_SUMMED] = DATA_ITEM_SIZE;
  fixed_length[POST_GROUP_SUMMED] = 0;
  no_index[POST_GROUP_SUMMED] = 1;
  data_class[POST_GROUP_SUMMED] = POST;

  type[POST_ELEMENT_VOLUME_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_ELEMENT_VOLUME_SUMMED] = 1;
  no_index[POST_ELEMENT_VOLUME_SUMMED] = 1;
  data_class[POST_ELEMENT_VOLUME_SUMMED] = POST;

  type[POST_ELEMENT_MASS_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_ELEMENT_MASS_SUMMED] = 1;
  no_index[POST_ELEMENT_MASS_SUMMED] = 1;
  data_class[POST_ELEMENT_MASS_SUMMED] = POST;

  type[POST_FORCE_GRAVITY_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_FORCE_GRAVITY_SUMMED] = ini.ndim;
  no_index[POST_FORCE_GRAVITY_SUMMED] = 1;
  data_class[POST_FORCE_GRAVITY_SUMMED] = POST;

  type[POST_NODE_DOF_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_NODE_DOF_SUMMED] = DATA_ITEM_SIZE;
  fixed_length[POST_NODE_DOF_SUMMED] = 0;
  no_index[POST_NODE_DOF_SUMMED] = 1;
  data_class[POST_NODE_DOF_SUMMED] = POST;

  // post_bounda_force_summed (C162, manual 6.936): the bounda_force
  // loads of the current time summed per principal dof (bounda.cc).

  type[POST_BOUNDA_FORCE_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_BOUNDA_FORCE_SUMMED] = ini.npuknwn;
  fixed_length[POST_BOUNDA_FORCE_SUMMED] = 0;
  no_index[POST_BOUNDA_FORCE_SUMMED] = 1;
  data_class[POST_BOUNDA_FORCE_SUMMED] = POST;

  // post_materi_inertia_summed (C162, manual 6.936): the material inertia
  // force (mass times acceleration, no gravity) summed per velocity
  // direction (general.cc accumulates it, elem.cc stores it).

  type[POST_MATERI_INERTIA_SUMMED] = DOUBLE_PRECISION;
  data_length[POST_MATERI_INERTIA_SUMMED] = MDIM;
  fixed_length[POST_MATERI_INERTIA_SUMMED] = 0;
  no_index[POST_MATERI_INERTIA_SUMMED] = 1;
  data_class[POST_MATERI_INERTIA_SUMMED] = POST;

  type[POST_NODE_FACTOR] = DOUBLE_PRECISION;
  data_length[POST_NODE_FACTOR] = 1;
  fixed_length[POST_NODE_FACTOR] = 1;
  data_class[POST_NODE_FACTOR] = POST;
  data_required[POST_NODE_FACTOR] = POST_NODE;

  type[POST_NODE_RHSIDE_RATIO_METHOD] = INTEGER;
  data_length[POST_NODE_RHSIDE_RATIO_METHOD] = 1;
  no_index[POST_NODE_RHSIDE_RATIO_METHOD] = 1;
  data_class[POST_NODE_RHSIDE_RATIO_METHOD] = POST;

  type[POST_POINT_ELEMENT_GROUP] = INTEGER;
  data_length[POST_POINT_ELEMENT_GROUP] = 1;
  fixed_length[POST_POINT_ELEMENT_GROUP] = 1;
  data_class[POST_POINT_ELEMENT_GROUP] = POST;
  data_required[POST_POINT_ELEMENT_GROUP] = POST_POINT;

  type[POST_POINT_EPS_ISO] = DOUBLE_PRECISION;
  data_length[POST_POINT_EPS_ISO] = 1;
  fixed_length[POST_POINT_EPS_ISO] = 1;
  data_class[POST_POINT_EPS_ISO] = POST;
  data_required[POST_POINT_EPS_ISO] = POST_POINT;

  type[POST_POINT_NODE_TYPE] = INTEGER;
  data_length[POST_POINT_NODE_TYPE] = 1;
  fixed_length[POST_POINT_NODE_TYPE] = 1;
  data_class[POST_POINT_NODE_TYPE] = POST;
  data_required[POST_POINT_NODE_TYPE] = POST_POINT;

  type[POST_QUADRILATERAL_ELEMENT_GROUP] = INTEGER;
  data_length[POST_QUADRILATERAL_ELEMENT_GROUP] = 1;
  fixed_length[POST_QUADRILATERAL_ELEMENT_GROUP] = 1;
  data_class[POST_QUADRILATERAL_ELEMENT_GROUP] = POST;
  data_required[POST_QUADRILATERAL_ELEMENT_GROUP] = POST_QUADRILATERAL;

  type[POST_STRAIN_VOLUME_INITIAL] = DOUBLE_PRECISION;
  data_length[POST_STRAIN_VOLUME_INITIAL] = 1;
  data_class[POST_STRAIN_VOLUME_INITIAL] = POST;

  // post_calcul operator values -safety_piping/-safety_lifting (manual
  // Professional 6.9xx post_calcul command): the operators resolve as
  // INTEGER data items (like -force/-total_pressure) so the input
  // parser accepts them in the post_calcul record. Pure name entries.

  type[SAFETY_PIPING] = INTEGER;
  data_length[SAFETY_PIPING] = 1;

  type[SAFETY_LIFTING] = INTEGER;
  data_length[SAFETY_LIFTING] = 1;

  // safety method selector values -vertical/-global (pure name entries,
  // the same resolution pattern as -prival; manual Professional 6.919).

  type[VERTICAL] = INTEGER;
  data_length[VERTICAL] = 1;

  type[GLOBAL] = INTEGER;
  data_length[GLOBAL] = 1;

  // item names of the hydraulic safety factors in the post_calcul_label
  // of the .dbs (manual Professional 6.919): with method -prival the
  // names are <safety>_prival_0..2 and with -global <safety>_global_x/y/z;
  // the -vertical method reuses the plain names safety_piping/
  // safety_lifting (one value). Pure name entries so target_item
  // records parse and resolve the generated slots (same resolution
  // pattern as -to_pres/-st_pres/-dy_pres).

  // group_groundflow_expansion (manual Professional 6.614): thermal
  // expansion coefficient of the pore fluid/soil used by the
  // heat-exchanger groundflow analyses (corpus heat_exchanger_pile_dt
  // and _load_dt). Registered parse-only in this batch (consumption
  // belongs to the coupled thermo-groundflow sprint).

  type[GROUP_GROUNDFLOW_EXPANSION] = DOUBLE_PRECISION;
  data_length[GROUP_GROUNDFLOW_EXPANSION] = 1;
  data_class[GROUP_GROUNDFLOW_EXPANSION] = GROUNDFLOW;
  data_required[GROUP_GROUNDFLOW_EXPANSION] = GROUP_TYPE;

  // control_print_gid_contact_spring2 (manual Professional 6.297):
  // number of nodes (1 or 2) used to draw the contact_spring2 elements
  // in the GiD output. Pure rendering switch - registered parse-only
  // (the GNU GiD printer draws the contact springs with the element
  // nodes of the model).
  // control_print_gid_contact_spring2 (manual Professional 6.297):
  // number of nodes (1 or 2) used to draw the contact_spring2 elements
  // in the GiD output. Pure rendering switch - registered parse-only
  // (the GNU GiD printer draws the contact springs with the element
  // nodes of the model). no_index: the corpus spelling
  // "print_gid_contact_spring2 1" (tutorial_3) carries the node count
  // as the only value; the manual "index" behaves as a run-wide switch.

  type[CONTROL_PRINT_GID_CONTACT_SPRING2] = INTEGER;
  data_length[CONTROL_PRINT_GID_CONTACT_SPRING2] = 1;
  no_index[CONTROL_PRINT_GID_CONTACT_SPRING2] = 1;
  data_class[CONTROL_PRINT_GID_CONTACT_SPRING2] = CONTROL;

  // control_mesh_macro_concentrate (manual Professional 6.207): mesh
  // fineness concentration factors of the -rectangle macro (two factors
  // per direction: at the beginning and at the end). Registered
  // parse-only in this batch (the graded-macro generation belongs to
  // the mesh macro sprint).

  type[CONTROL_MESH_MACRO_CONCENTRATE] = DOUBLE_PRECISION;
  data_length[CONTROL_MESH_MACRO_CONCENTRATE] = 4;
  data_class[CONTROL_MESH_MACRO_CONCENTRATE] = CONTROL;

  // mesh_interface_triangle family (manual Professional 6.856/6.857/
  // 6.201, interface11 of the corpus): generate zero-thickness interface
  // elements by cutting a 3D tet4 mesh with a triangulated plane.
  //   mesh_interface_triangle_coordinate  index x0 y0 z0 x1 y1 z1 x2 y2 z2
  //     [x3 y3 z3 ...]   - the plane triangle(s), 9 coordinates each.
  //     The SINGULAR spelling "coordinate" is the one the Professional
  //     binary 25-10-2023 accepts and echoes (the manual text/TOC say
  //     "coordinates"; the corpus and the Pro .dbs use "coordinate").
  //   mesh_interface_triangle_element_group index element_group - the
  //     group attributed to the generated interface elements.
  //   control_mesh_interface_triangle index -yes/-no - switch that
  //     activates the generation at the given control index.
  // The interface elements are generated by generate_interface_triangle()
  // in generate.cc (dispatch in step_start, top.cc).

  type[MESH_INTERFACE_TRIANGLE_COORDINATE] = DOUBLE_PRECISION;
  data_length[MESH_INTERFACE_TRIANGLE_COORDINATE] = DATA_ITEM_SIZE;
  fixed_length[MESH_INTERFACE_TRIANGLE_COORDINATE] = 0;
  data_class[MESH_INTERFACE_TRIANGLE_COORDINATE] = CONTROL;

  type[MESH_INTERFACE_TRIANGLE_ELEMENT_GROUP] = INTEGER;
  data_length[MESH_INTERFACE_TRIANGLE_ELEMENT_GROUP] = 1;
  data_class[MESH_INTERFACE_TRIANGLE_ELEMENT_GROUP] = CONTROL;

  type[CONTROL_MESH_INTERFACE_TRIANGLE] = INTEGER;
  data_length[CONTROL_MESH_INTERFACE_TRIANGLE] = 1;
  data_class[CONTROL_MESH_INTERFACE_TRIANGLE] = CONTROL;

  // control_print_gid_method (manual Professional 6.29x): GiD output
  // method selector (-element / -all_nodes / ...). Registered parse-only:
  // the corpus test interface11 carries the record and the GNU GiD
  // printer is self-contained (it does not dispatch on the method).

  type[CONTROL_PRINT_GID_METHOD] = INTEGER;
  data_length[CONTROL_PRINT_GID_METHOD] = 1;
  data_class[CONTROL_PRINT_GID_METHOD] = CONTROL;

}
