# Track A — Interface elements (technical design)

Date: 2026-08-13. Status: DESIGN (phase 1 pending implementation).

## Objective

Implement the Tochnog Professional interface-element family:
elements that model joints/discontinuities between blocks of material
(e.g. between a pile and the soil). The family covers the element itself,
its constitutive law (`group_interface_*`), automatic conversion
(`control_mesh_convert`), and post-processing
(`control_print_interface_stress*`).

## Physical model

In an interface element the **strains are displacement
differences between the two opposite sides** of the element (not field
gradients). With local coordinates (n, t1, t2):

- `strain_normal = (u_n^side2 - u_n^side1) / h` (or simply the
  normal displacement difference if h = 1).
- `strain_shear1 = (u_t1^side2 - u_t1^side1) / h`.
- `strain_shear2 = (u_t2^side2 - u_t2^side1) / h` (3D).

The `-bar2` element (2 nodes) is "lado 1"; when converted to `-quad4`
(4 nodes), nodes 3-4 form "lado 2". The conversion adds nodes and
connects them to the neighboring isoparametric elements.

## Implementation phases

### Phase 1 — Interface element + elastic stiffness (kn, kt)

- New element type handled in `elem.cc`: when the group has
  `group_interface -yes`, the element is processed with the interface law.
- `group_interface_materi_elasti_stiffness kn kt,first kt,second`:
  - `stress_normal = kn * strain_normal`
  - `stress_shear1 = kt,first * shear_gamma1` (shear_gamma = 2*strain)
  - `stress_shear2 = kt,second * shear_gamma2`
- The element matrix and rhs are assembled with these stresses.
- 2D elements supported first: `-quad4` (from bar2) and `-quad6`
  (from bar3/quad8/quad9).

### Phase 2 — Automatic conversion

- `control_mesh_convert index switch`: bar2→quad4, bar3→quad6, tria3→
  prism6, quad4→hex8, etc. when the group is an interface.
- `control_mesh_convert_element_group`: helps connect the correct
  sides (groups on one side of the interface).
- `control_mesh_generate_interface_geometry`.

### Phase 3 — Complete interface constitutive law

- `group_interface_materi_elasti_stiffness` (kn/kt stiffnesses).
- `group_interface_materi_plasti_mohr_coul_direct phi c phi_flow`:
  maximum friction = c + Fn*tan(phi).
- `group_interface_materi_plasti_tension_direct tension_limit`.
- `group_interface_gap gap` (initial gap; close only if the
  normal strain < gap).
- `group_interface_materi_residual_stiffness factor`.
- `group_interface_materi_memory -updated_linear | -total_linear`.
- `group_interface_condif_conductivity k`.
- `group_interface_groundflow_capacity C`, `_permeability pe`,
  `_total_pressure_tension`.
- `group_interface_materi_expansion_normal`.
- `group_interface_tangential_reference_point`.

### Phase 4 — Post-processing

- `control_print_interface_stress*`: interface stresses.
- `control_reset_interface*`, `control_reset_interface_strain`.

## Validation considerations

- **No reference tests**: the sfnet suite has no interface tests
  (only contac*, which are contact springs). There is no complete numerical
  example in the manual (the bar2→hex8 example is incomplete with "...").
- **Proposed validation**: build a dedicated 2D test with a quad4
  interface between two blocks, with `group_interface -yes` + `_elasti_
  stiffness`, and verify that (a) with high kn the interface transmits
  displacement (as if it were continuous), (b) with low kn there is a
  displacement jump, (c) the stresses follow stress=kn*strain.
- Verify against the behavior of the same model WITHOUT an interface
  (connected blocks) for the kn→∞ limit.

## Dependencies and decisions

- The interface element is integrated into `elem.cc` (the solver core),
  not as a separate module — that is where stiffness is assembled.
- It requires understanding how `elem()` constructs `element_lhside` /
  `element_matrix` for isoparametric elements and duplicating the pattern
  for the interface law.
- `group_interface` is a new keyword (data_class GROUP, type INTEGER).

## Numerical non-interpenetration strategy (decided 2026-08-13)

**Chosen option: implicit penalty + iterations** (Tochnog
pattern, validated in Phase 1).

- The elastic interface uses `kn`/`kt` as penalties. With high `kn` the
  sides are coupled (limit = welded blocks); with low `kn` they slide.
- The solver solves **implicitly** (Newton) with
  `control_timestep_iterations`: interpenetration is corrected
  iteratively within the step, not by substeps.
- In Phase 3 (unilaterality: `group_interface_gap`,
  `_tension_direct`, `_mohr_coul_direct`), stiffness is **updated
  within the iterations**: if the interface opens (tension or
  normal strain > gap), `kn` → residual stiffness
  (`_residual_stiffness`); if it closes, `kn` is reactivated. This is the
  same pattern as `group_contactspring` in conspr.cc.
- **Neither** line-search **nor** arc-length **is used**: implicit Newton handles the
  closed/open transition nonlinearity. Line-search would be reconsidered
  only if convergence fails in Phase 3.

### Phase 1 validation (2026-08-13)

Two-block test (`iface2.dat`): left block fixed, right block pushed,
connected by the interface.

| kn | velix(node6) | Behavior |
|----|-------------|----------------|
| 100 | 0.044 | partially coupled |
| 1000 | 0.0018 | nearly welded |
| 1e6 | -0.0032 | ≈ welded |
| 0.001 | ≈1.0 | free sliding |
| (without interface) | -0.0066 | welded reference |

Correct limits: kn→∞ → welded, kn→0 → free. The nodal force uses
`-sign*stress*dir` (virtual-work principle); the inverted sign
made the interface push instead of resist.

## Phase 2 — Automatic conversion (design 2026-08-13)

### Objective

`control_mesh_convert` automatically converts low-dimensional interface
elements to their isoparametric equivalent, creating the nodes on the
opposite side of the interface. Main 2D case: `-bar2` → `-quad4`.

### Usage flow (from the Professional manual)

```
element 1 -bar2 101 102
element_group 1 10
group_interface 10 -yes
control_mesh_convert 110 -yes
control_mesh_convert_element_group 110 0 1   (groups on one side of the interface)
```

The user generates a mesh with `-bar2` elements at the interface
with GiD (between pile and soil), and `control_mesh_convert` creates the
duplicate nodes and reconnects the neighbors.

### Algorithm (2D bar2 → quad4 case)

For each `-bar2` element whose group has `group_interface -yes`:

1. **Read the bar2**: nodes {a, b} — they form side 1 of the interface.
2. **Calculate the interface normal**: perpendicular to line a-b,
   in the mesh plane (2D).
3. **Create 2 new nodes** {a', b'} = copies of {a, b} displaced along the
   normal (direction toward the other side). Copy NODE, NODE_START_REFINED,
   NODE_DOF, NODE_DOF_START_REFINED (generate.cc:340-390 pattern).
4. **Rewrite the element** as `-quad4` with nodes {a, b, a', b'}.
5. **Reconnect the neighbors**: for each neighboring element sharing
   nodes {a, b}:
   - If the neighbor is in a `control_mesh_convert_element_group` group
     (one side of the interface): it keeps {a, b}.
   - If the neighbor is on the OTHER side: replace {a, b} with {a', b'} in
     its connectivity.
6. **Rebuild the mesh**: `mesh_has_changed(VERSION_NORMAL)` to
   update NODE_NODE/NODE_ELEMENT.

### Side identification

- `control_mesh_convert_element_group index g0 g1 ...` defines the groups on
  ONE side of the interface. Neighbors in those groups use the original
  nodes; the other neighbors (which share the side) use the new ones.
- The normal points from the specified side toward the other one.

### Validity conditions (from the manual)

- Each interface must have isoparametric neighbors sharing a complete side.
- Surfaces with interfaces must not intersect.

### Invocation in top.cc

The conversion is inserted into `mesh_changed()` (or after `generate_spring`),
like the other generation operations: check that `CONTROL_MESH_CONVERT` is
active and call `interface_convert()`.

### 3D cases (future)

- `-tria3` → `-prism6`, `-quad4` → `-hex8` (3D), etc. They follow the same
  pattern with more new nodes.

### Risks

- Neighbor reconnection is the delicate part: correctly identify which
  neighbors are on each side without double-connecting.
- Adding nodes changes numbering; it requires consistent renumbering.
- The new nodes' dofs must be initialized (copied from the original).

## Risks

- `elem.cc` is complex (1007 lines) and touches global assembly; an
  interface error can corrupt the solution of ALL elements.
- Conversion (`control_mesh_convert`) involves remeshing (adding
  nodes) — sensitive renumbering infrastructure.

## Code-base analysis (2026-08-13) — how the interface fits

### Assembly structure

`elem()` (elem.cc, 1007 lines) processes each element:
1. It reads `new_dof`/`old_dof` (nuknwn values per node) and constructs
   `coord`/`new_coord`.
2. For discrete elements (spring/truss/beam) it calls dedicated
   functions: `spring()`, `truss()`, `beam_3d()` (same pattern).
3. For isoparametric elements: `pol()` calculates shape functions `h`,
   `old_d`/`new_d` gradients and volume; then for each integration
   point it calls `general()` (general.cc), which calculates stresses
   via `materi_*` and assembles `element_lhside`/`element_rhside`/
   `element_matrix`.

### Reference pattern: `spring()` (spring.cc)

The interface is a **generalized spring2**: its strain is the
displacement difference between the 2 sides. `spring()` shows the
exact pattern:

- Signature: `spring(element, name, element_group, coord, old_dof, new_dof,
  element_lhside, element_matrix, element_rhside)`.
- It reads `GROUP_SPRING_STIFFNESS` from the group; calculates the incremental
  length; assembles forces and matrix with `fac=±1` per node.
- It writes `ELEMENT_SPRING_FORCE` (history) with `PUT` in VERSION_NEW.

### Phase 1 implementation strategy

1. **New file `interface.cc`** with `interface_element(element, name,
   element_group, coord, old_dof, new_dof, element_lhside, element_matrix,
   element_rhside)` — copy the `spring()` pattern.

2. **Interface geometry (2D, quadrilateral)**: the element has 4
   nodes (2 per side, converted from bar2). Sides: nodes {0,1} = side 1,
   nodes {2,3} = side 2.
   - Normal vector `n` (perpendicular to the mean line).
   - Tangential vector `t` (along the interface).
   - Displacement difference: `du = u^lado2 - u^lado1` per node.

3. **Strains** (per integration point, using `h` from `pol()`):
   - `strain_normal = (du · n) / h` (h = thickness, or 1 if h is absorbed into
     kn).
   - `strain_shear = (du · t) / h`.

4. **Stresses** (elastic, `GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS`):
   - `stress_normal = kn * strain_normal`.
   - `stress_shear = kt * 2 * strain_shear` (shear gamma = 2*strain).
   - Apply tensile stress only if the interface is closed
     (`group_interface_gap`), with residual stiffness (`_residual_stiffness`)
     if it is open (phase 3).

5. **Assembly**: for each node, `element_rhside[i] -= stress *
   du/ddoflow` and the matrix with the derivative (kn*dtime in the
   spring pattern). The matrix is `[K -K; -K K]` on the displacement
   DOFs (vel_indx for velocity_integrated, or dis_indx).

6. **Connection in elem.cc**: in `elem()`, before standard isoparametric
   processing, if the group's `GROUP_INTERFACE` is `-YES`,
   call `interface_element()` and skip the rest (like spring/truss).

### Phase 1 enums and keywords

- New enums: `GROUP_INTERFACE`, `GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS`
  (in the GROUP_* family).
- Keywords: `group_interface index switch`, `group_interface_materi_elasti_
  stiffness index kn kt,first kt,second` (data_class GROUP, DOUBLE).
- The converted element (interface quad4) is a normal `-quad4` with the
  group flag; it does not need a new element type.

### Pending design steps

- **Representation in pol()**: the interface quad4 (from bar2) has 4
  nodes but its strain is the difference between 2 sides. Options:
  (a) use `pol()` with `-QUAD4` and in `interface_element()` ignore the
  gradients, using only `h` and the coordinates of the 4 nodes to
  calculate the mean normal and the displacement differences per side;
  (b) treat the interface as a "thickened" `-BAR2`. Option (a) is
  cleaner because it reuses pol's shape functions and integration.
- **Strain dof**: use `vel_indx` (velocity_integrated) or
  `dis_indx` (displacement), as in spring.cc (veli if velocity_integrated,
  dis if displacement).
- **Stiffness matrix**: `[K -K; -K K]` blocked on the displacement
  DOFs of the 2 sides, with K = kn (normal) and kt (tangential)
  projected onto the normal/tangent.
- **Validation test** (design before coding):
  - Model: 2 blocks (quad4) connected by an interface (interface quad4
    between them), loaded.
  - Verification 1 (high kn, high kt): behavior tends toward directly
    connected blocks (without an interface) — continuous.
  - Verification 2 (low kn): normal displacement jump between sides.
  - Verification 3 (low kt): tangential sliding.
  - Verification 4: stress_normal = kn * strain_normal numerically.
  - This dedicated test is the only validation (there is no sfnet reference).
