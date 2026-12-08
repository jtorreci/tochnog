# post_calcul_static_pressure_height — developer

Enum + registration (DOUBLE, variable DATA_ITEM_SIZE, no_index 1, class
POST). Consumed in groundflow_phreatic_coord() (groundfl.cc): when no
phreatic level applied to the node (found == 0) and the record exists, the
regions (triples coord_min/coord_max/height_ref along the vertical
coordinate) are searched; on a match with the element-group restriction
(post_calcul_static_pressure_height_element_group, INTEGER no_index 1)
static_pressure = force_gravity[ndim-1]*dens*(height_ref - coord_y),
found = 1. The region gives ONLY the static pressure; the total is
total_pressure = pres - rho*g_vert*z as everywhere (K09, 2026-11-25; before,
total = pres + static, which gave -90 in a probe where the Professional gives
-40). Group check uses
node_attached_element_groups() (group.cc); -ALL values pass any node.
Verified against the Professional .dbs: ground13 st_pres = -1220 EXACT.
ground13 now passes entirely: the bounda_dof -topres prescription (total
pressure) converts the prescribed p_total into the pres dof value
`pres = load + rho*g_vert*z` inside a height region (p_total = load), so the
resulting to_pres matches the Professional (see manual-developer/bounda_dof.md).
