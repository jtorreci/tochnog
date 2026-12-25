# Input file

A Tochnog input file has an initialization part followed by a data part, closed by `end_initia` and `end_data`, respectively.

## General remarks

The input is free-format text. Whitespace and line breaks separate words; they do not assign values to fixed columns. `input()` in `input.cc` first reads the initialization part and then the data part. Parentheses enclose comments:

```
( This comment may occupy one or more lines. )
echo -no
number_of_space_dimensions 2
<other initialization records>
end_initia
<mesh, material, loading, control and output records>
end_data
```

`input_skip_comment()` removes comments and converts input words to lower case. Record names and option words are therefore case-insensitive. Indentation is only for readability. Each feature page shows whether a record has an index and how many values it takes; the parser uses the record table to find the end of one record and the start of the next.

`echo -yes` echoes the input for debugging and `echo -no` suppresses the echo. `number_of_space_dimensions` sets the model dimension to 1, 2 or 3. `end_initia` and `end_data` are required.

## A complete mechanical input

The following one-element model is the starting point for the mechanism examples below. Nodes 3 and 4 are the upper left and upper right corners because `quad4` uses tensor order. Material group 0 supplies elastic constants. The left and bottom edges are supported, the right edge has a prescribed x velocity, and control index 0 performs one step.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

Save this as `minimal.dat` and run `tochnog minimal.dat`. The run exits with status 0, writes `minimal.dbs`, and gives node 2 an accumulated `-disx` value of 0.001. See [Conventions](conventions.md) for units, signs and degree-of-freedom labels, and the [elastic-block tutorial](tutorial_elastic_block.md) for a multi-element model.

## Initialization part

The initialization part selects run-wide options and the fields stored at the nodes. Principal fields are solved by the equilibrium equations; other fields hold derived, recovered or history values. The records below are all the names accepted by the initialization loop in `input()` in `input.cc`.

### Required order

| Record | Meaning |
|---|---|
| `echo -yes` or `echo -no` | Must be the first record. |
| `number_of_space_dimensions ndim` or `ndim ndim` | Must be the second record. The value is 1, 2 or 3. `ndim` is the short alias. |
| [derivatives](derivatives.md) | Optional, but when present it must be the third record. It adds space and time derivatives of every unknown. |
| `end_initia` | Closes the initialization part. |

### Run-wide settings

| Record | Meaning |
|---|---|
| [mrange](mrange.md) `limit` | Sets the run-time limit for an expanded range. `range_expand()` in `range.cc` checks this limit when a range is used. |
| [mstring](mstring.md) `limit` | Sets the maximum number of strings in one define block. |
| `number_of_integration_points number` | Sets the maximum number of integration points used for the run. |
| `beam_rotation` | Activates beam-rotation principal unknowns: one component in 2D and three in 3D. |

### Heat and groundwater fields

| Record | Field selected |
|---|---|
| `condif_temperature` | Scalar temperature and a principal heat-equation unknown. |
| `groundflow_pressure` | Scalar groundwater pressure and a principal groundwater-flow unknown. |
| `groundflow_velocity` | Groundwater velocity vector. |
| `groundflow_saturation` | Scalar groundwater saturation. |
| [groundflow_pressure_gradient](groundflow_pressure_gradient.md) | Hydraulic pressure-head gradient vector. |

### Mechanical primary fields and kinematics

| Record | Field selected |
|---|---|
| `materi_velocity` | Velocity vector and principal mechanical unknowns. |
| `materi_displacement` | Accumulated displacement vector. |
| [materi_displacement_relative](materi_displacement_relative.md) | Displacement relative to a reference state. |
| `materi_velocity_integrated` | Integrated velocity vector. |
| [materi_acceleration](materi_acceleration.md) | Acceleration vector. |
| `materi_strain_total` | Six-component total-strain tensor. |
| `materi_strain_elasti` | Six-component elastic-strain tensor. |

### Stress, strain and material state

`materi_stress` selects the six-component stress tensor. `materi_strain_plasti` selects the general six-component plastic-strain tensor. The following records select dedicated six-component strain tensors for particular models or mechanisms:

- `materi_strain_intergranular`;
- `materi_strain_isa_c`;
- [materi_strain_plasti_camclay](materi_strain_plasti_camclay.md);
- [materi_strain_plasti_cap](materi_strain_plasti_cap.md);
- [materi_strain_plasti_compression](materi_strain_plasti_compression.md);
- [materi_strain_plasti_diprisco](materi_strain_plasti_diprisco.md);
- [materi_strain_plasti_druckprag](materi_strain_plasti_druckprag.md);
- [materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils](materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md);
- [materi_strain_plasti_hardsoil](materi_strain_plasti_hardsoil.md);
- [materi_strain_plasti_mohr_coul](materi_strain_plasti_mohr_coul.md);
- [materi_strain_plasti_tension](materi_strain_plasti_tension.md);
- [materi_strain_plasti_vonmises](materi_strain_plasti_vonmises.md).

The scalar material-state records are:

| Record | Field selected |
|---|---|
| `materi_damage` | Damage variable. |
| `materi_density` | Density field for density/diffusion analyses. |
| `materi_diffusion` | Diffusion field; it cannot be combined with `materi_density`. |
| `materi_void_fraction` | Void fraction. |
| `materi_work` | Mechanical work. |
| `materi_strainenergy` | Strain energy. [materi_strain_energy](materi_strain_energy.md) is accepted as an alias. |
| [materi_stress_pressure_history](materi_stress_pressure_history.md) | Running maximum absolute pressure. |
| `materi_strain_isa_eacc` | Accumulated ISA strain. |
| [materi_strain_total_kappa](materi_strain_total_kappa.md) | History maximum of the total-strain measure. |
| [materi_strain_total_compression_kappa](materi_strain_total_compression_kappa.md) | Compression history maximum. |
| [materi_strain_total_shear_kappa](materi_strain_total_shear_kappa.md) | Shear history maximum. |
| [materi_strain_total_tension_kappa](materi_strain_total_tension_kappa.md) | Tension history maximum. |

### History variables and plasticity

`materi_history_variables number` selects the requested number of general history variables. [materi_history_variable](materi_history_variable.md) is normalized to the same record. Model-specific forms are:

| Record | History storage selected |
|---|---|
| [materi_plasti_diprisco_history](materi_plasti_diprisco_history.md) `number` | Numbered di Prisco history variables. |
| [materi_plasti_hypo_history](materi_plasti_hypo_history.md) | Eight fixed hypoplasticity history variables. |
| [materi_plasti_camclay_history](materi_plasti_camclay_history.md) | Two fixed Cam-clay history variables. |
| [materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md) | Two fixed bonded-soil Cam-clay history variables; this form cannot be combined with another history initialization. |

The remaining plasticity and stress-state records are:

| Record | Field selected |
|---|---|
| `materi_maxwell_stress number` | Six stress components for each Maxwell chain. |
| `materi_plasti_f` | Scalar yield-function value. |
| `materi_plasti_f_nonlocal` | Scalar nonlocal yield-function value. |
| [materi_plasti_kappa](materi_plasti_kappa.md) | Scalar isotropic-hardening variable. |
| [materi_plasti_kappa_shear](materi_plasti_kappa_shear.md) | Scalar shear-hardening variable. |
| [materi_plasti_cap1_history](materi_plasti_cap1_history.md) | Scalar cap-model history variable. |
| [materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md) | Scalar hardening-soil pressure history. |
| [materi_plasti_phimob](materi_plasti_phimob.md) | Scalar mobilized friction angle. |
| [materi_plasti_rho](materi_plasti_rho.md) | Six-component kinematic-hardening tensor. |
| `materi_plasti_softvar_local` | Scalar local softening variable. |
| `materi_plasti_softvar_nonlocal` | Scalar nonlocal softening variable. |
| `materi_plasti_incremental_substeps` | Scalar incremental-plasticity substep field. |

### Other field equations

| Record | Field selected |
|---|---|
| `maxwell_e` | Maxwell field vector with dof basename `e`. |
| `maxwell_fe` | Maxwell principal field vector with dof basename `fe`. |
| `maxwell_er` | Maxwell field vector with dof basename `er`. |
| `maxwell_ei` | Maxwell field vector with dof basename `ei`. |
| `residue` | Scalar equation residue. |
| `wave_scalar` | Scalar wave field. |
| `wave_fscalar` | Principal scalar-wave unknown. |

The Maxwell names allocate and label fields, but they do not provide a working electromagnetic analysis in this version: `maxwell()` in `maxwell.cc` stops with “maxwell is not available.”

### Initialization dependencies

After `end_initia`, `input()` checks field combinations. The principal dependencies are:

| Selected field | Required or excluded initialization |
|---|---|
| `residue` | Requires `derivatives`. |
| `materi_damage` | Requires `materi_strain_elasti` and `materi_stress`. |
| `materi_displacement` | Requires `materi_velocity`. |
| `materi_displacement_relative` | Requires `materi_displacement`, `materi_velocity` and `materi_velocity_integrated`. |
| `materi_work` | Requires `materi_stress` and `materi_velocity`. |
| `materi_plasti_f` | Requires `materi_stress`; `materi_plasti_f_nonlocal` also requires `materi_plasti_f`. |
| `materi_plasti_phimob` | Requires `materi_stress`. |
| `materi_strainenergy` | Requires `materi_stress` and `materi_strain_elasti`. |
| Any `materi_strain_total_*_kappa` record | Requires `materi_strain_total`. |
| `maxwell_e` and `maxwell_fe` | Require each other. |
| `maxwell_er` and `maxwell_ei` | Require each other. |
| `wave_scalar` and `wave_fscalar` | Require each other. |
| `materi_density` and `materi_diffusion` | Mutually exclusive. |

## Data part

The data part defines data items and ends with `end_data`. `input_read_string()` in `input.cc` handles records together with includes, substitutions and control words. It also supplies the mechanisms described below.

### Data items and indexes

A data item starts with a record name registered in `db_records.cc`. Most records then take an integer index:

```
<record> <index> <values ...>
```

`db_no_index()` identifies records that omit this index; their internal index is 0. Otherwise the index is an integer or a range accepted by `range_scan()`. Indices are labels, not array positions that must be consecutive. Reusing an index within a family links related records, such as `bounda_dof` and `bounda_time`.

Values can be integers, floating-point numbers, option words or literal values defined by the record. Option words and degree-of-freedom names begin with `-`, as in `-yes`, `-quad4` and `-velx`. A record has the fixed or variable length registered in the record table; line breaks do not extend or terminate it.

### Ranges

An index range opens and closes with `-ra`. It can contain explicit integers and generated sequences. `range_scan()` and `range_expand()` in `range.cc` implement both forms:

```
-ra 1 4 7 9 -ra
-ra -from 1 -to 9 -step 2 -ra
```

The first selects exactly 1, 4, 7 and 9. The second selects 1, 3, 5, 7 and 9. `-from` must be no greater than `-to`, and `-step` must be positive. An omitted step defaults to 1. `-ra 1 100 -ra` is a list of two indices, not the sequence from 1 through 100.

This complete input uses an explicit range for the left support and a generated range for the bottom support:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra -from 1 -to 2 -step 1 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

### Define blocks

A define block associates a unique word with one or more replacement strings:

```
start_define <word> <string ...> end_define
```

Use the word later in the data part to insert its strings in order. Define names and strings are converted to lower case. A define must contain at least one string. Defines cannot be nested, and `plus`, `minus`, `multiply` and `divide` are reserved for arithmetic blocks. `mstring` limits the number of strings in one block.

Here `elastic_modulus` expands to `1000` in the Young-modulus record:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
start_define elastic_modulus 1000 end_define
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 elastic_modulus
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

### Arithmetic blocks

An arithmetic block assigns a numeric value to a unique word:

```
start_arithmetic <word> <value> <operator> <value> ... end_arithmetic
```

The operators are `plus`, `minus`, `multiply` and `divide`. Evaluation is strictly left to right; there is no operator precedence or parenthesized expression syntax. An operand can refer to a previous arithmetic word. Define words are not recognized inside arithmetic blocks. After the block, the arithmetic word can appear where a numeric value is expected.

The following calculates `(500 + 250) * 2 = 1500` and uses that value as the Young modulus:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
start_arithmetic elastic_modulus 500 plus 250 multiply 2 end_arithmetic
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 elastic_modulus
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

### Conditional blocks

`start_if <define> ... end_if` processes its contents when the first string of the define is `true` and skips them when it is `false`. `start_if_not <define> ... end_if_not` reverses that choice. The define must exist and its first string must be exactly `true` or `false`. Conditional blocks cannot be nested. A comment is rejected directly after `start_if` and inside a skipped block; a comment inside an applied block is allowed.

In this input, the `start_if` branch enables VTK output. The `start_if_not` branch is skipped, so it does not enable Gmsh output:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
start_define write_vtk true end_define
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
start_if write_vtk
control_print_vtk 0 -yes
end_if
start_if_not write_vtk
control_print_gmsh 0 -yes
end_if_not
end_data
```

### Counters

`counter_a`, `counter_b`, `counter_c` and `counter_d` start at 0. Each occurrence is replaced by its current integer value and then increments that counter. The `_apply` forms substitute the current value. `counter_a_apply`, `counter_b_apply` and `counter_d_apply` do not increment. In the current implementation, `counter_c_apply` also increments `counter_c`: `input_read_string()` does so, while `input_skip_comment()` substitutes the value without incrementing. This differs from the older GNU manual's general statement that every `_apply` form leaves its counter unchanged.

The four node records below produce indices 0, 1, 2 and 3. The last one uses `counter_a_apply`, so it takes the current value 3 without advancing the counter. `counter_b` and `counter_b_apply` similarly give the element and material group index 0:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node counter_a 0 0
node counter_a 1 0
node counter_a 0 1
node counter_a_apply 1 1
group_type counter_b_apply -materi
element counter_b -quad4 0 1 2 3
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 0 2 -ra -velx
bounda_dof 1 -ra 0 1 -ra -vely
bounda_dof 2 -ra 1 3 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

### Control indices

Control indices order the calculation. Records with the same control index act together. In particular, `control_timestep` supplies the increment and number of steps, while `control_print_*`, `control_mesh_*` and other control records select actions for that index. Indices need not be consecutive.

This input performs one step of size 0.5 at control index 0, writes VTK output, then performs one step of size 0.5 at control index 1 and writes VTK output again:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 0.5
control_print_vtk 0 -yes
control_timestep 1 1 0.5
control_print_vtk 1 -yes
end_data
```

The runtime files read by `input_runtime()` and `input_control_input()` are different: `input_simple_records()` reads only simple records and does not provide comments, defines, arithmetic or ranges.

## Sources

- Dennis Roddeman, *Tochnog Manual 3.0* (2014), chapters 5–7: “Input file, general remarks,” “Input file, initialization part,” and “Input file, data part.” GNU GPL. [Manual contents](https://tochnog.sourceforge.net/tnu/tnu.html).
- Current syntax and behavior were checked against `input.cc` (`input()`, `input_read_string()`, `input_skip_comment()` and `input_simple_records()`) and `range.cc` (`range_scan()` and `range_expand()`). Where the older GNU description and the current source differ, this chapter follows the source and states the difference explicitly.
