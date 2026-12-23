# Validation suite

Regression inputs, companion data files, and constitutive reference folders executed by [scripts/build_safe.sh](../scripts/build_safe.sh). For the overall verification architecture and current pass counts, see [ProjectDocs/VERIFICATION.md](../ProjectDocs/VERIFICATION.md).

## Directory layout

| Path | Versioned in git? | Contents |
|---|---|---|
| `validation-suite/test-2014/` | **Yes** (`*.dat` inputs only; **244** files) | Historical and reconstructed suite inputs plus feature-family models (`hypo*`, `iface_*`, `groundflow_*`, `condif_*`, `msf_*`, `qsri*`, `tslv_*`, `tsup_*`). **226** inputs run in the main loop from [scripts/build_safe_tests.txt](../scripts/build_safe_tests.txt); the other **18** are expected-error inputs (`materi_direct_auto.dat`, `msf_errors_*.dat`), optional/archive helpers (`tslv_zip.dat`, `dbmeth20.dat`), or standalone Professional comparison models (`gbeam2d.dat`, `gforce7q4.dat`, `gforce10.dat`, `tpef_force10.dat`, `tquad6_iface.dat`, `validation_3_kappa.dat`, `validation_14_pass1.dat`). Note: `print_mesh_dof.dat` is an output written by `meshdoff.dat` and is gitignored. |
| `validation-suite/test-2026/` | **Yes** (`*.dat`, `*.smc`, `*.bch`, plus tracked `.grd`, `.dbs`, `.txt`; **1440** files) | Focused regression, analytic, Professional-oracle, and expected-error tests (**1413** `.dat` files in `test-2026/` and **1** in `test-2026/second-run/unknown_keyword1.dat` for embedded second-run unit tests, plus **26** companion inputs: **11** `.smc` seismic records, **5** `.grd` 3D slip-surface grids, **4** `.bch` GiD mesh batch references, **4** `.dbs` restart/reference dumps, and **2** `.txt` include/table files). Run outputs and `control_mesh_rotate`-generated `*_rotate3d.dat` / `*_rotate3d_mesh.dat` files are gitignored. |
| `validation-suite/reference-masin/` | **No** (gitignored) | Standalone Fortran Abaqus `UMAT` (`umat_hcea.for`), single-element driver (`masin_ref_driver.f90`), and reference stress-path outputs (`iso_path1.txt`, `iso_path2.txt`, `aniso_path2.txt`) for Mašín clay hypoplasticity (`group_materi_plasti_hypo_masin`). |
| `validation-suite/reference-sanisand/` | **No** (gitignored) | Standalone Fortran Abaqus `UMAT` (`umat.for`), single-element driver (`sanisand_ref.f90`), and drained triaxial reference (`ref_triaxial.txt`) for Dafalias-Manzari SANISAND (`group_materi_plasti_sanisand`). |

## How positive tests verify results

Positive `.dat` models normally carry internal `target_item` and `target_value` records. At normal run completion, `exit_tn()` in `miscel.cc` evaluates every active `target_item` / `target_value` pair (unless `check_target -no` is set):

- If the target record or index does not exist in the database, `tochnog` writes `Error in calculation` to `tn.log` and exits with status `1`.
- Otherwise, `exit_tn()` checks `value - tolerance <= actual <= value + tolerance` (written as `!(actual >= low && actual <= high)` for floating-point records so `NaN` always fails). Any value outside tolerance exits with status `1`; meeting all targets exits with status `0`.

In addition to `rc=0`, [scripts/build_safe.sh](../scripts/build_safe.sh) runs post-execution shell/awk assertions (`check_ok`, `check_fail`, `check_skip`) on generated `.dbs`, `.vtk`, `.frd`, `.flavia.msh`/`.res`, `.his`, and tabular output files.

## Pass markers for expected-error tests

Negative tests (inputs that must be rejected with a clean diagnostic rather than crashing or silently continuing) place comment markers inside a Tochnog `(...)` comment block in the `.dat` file and are executed through `expected_error_ok <dir> <test_name>` in [scripts/build_safe.sh](../scripts/build_safe.sh).

`expected_error_ok()` parses the **first** occurrence of each marker line in `<test_name>.dat` (leading spaces and any trailing spaces or closing `)` on the marker line are stripped):

| Marker | Required? | How `scripts/build_safe.sh` evaluates it |
|---|---|---|
| `EXPECTED_ERROR: <text>` | **Required** | If absent or empty, the check fails immediately (`no EXPECTED_ERROR marker in <test>.dat`). The `tochnog` run must exit with **`rc=1`** and its combined `stdout`/`stderr` must contain `<text>` as a **fixed string** (`grep -qF -- "$msg"`). Exiting `0`, aborting on a signal (`rc != 1`), or printing a different error fails the check. |
| `EXPECTED_FILE: <file>` | Optional | Single filename token relative to `<dir>`. Deleted (`rm -f`) before running `tochnog`. After the run, `<dir>/<file>` **must exist** as a regular file (`[ -f "$dir/$want_file" ]`), or the check fails (`expected file '<file>' not written`). Used to verify error-stop dumps such as `<test>_error_flavia.msh` or `.res`. |
| `NOT_EXPECTED_FILE: <file>` | Optional | Single filename token relative to `<dir>`. Deleted (`rm -f`) before running `tochnog`. After the run, `<dir>/<file>` **must not exist** (`[ ! -f "$dir/$no_file" ]`), or the check fails (`unexpected file '<file>' written`). |
| `NOT_EXPECTED: <text>` | Optional | Checked against combined `stdout`/`stderr` with **fixed-string** matching (`grep -qF -- "$bad"`) before confirming `EXPECTED_ERROR`. If `<text>` appears anywhere in the output, the check fails (`unexpected output '<text>' found`) even if `rc=1` and `EXPECTED_ERROR` matched. Used to forbid cascading secondary diagnostics after an input error. |

Example header comment in a negative test (`validation-suite/test-2026/extrude_error1.dat`, marker lines quoted):

```
 EXPECTED_FILE: extrude_error1_error_flavia.res
 NOT_EXPECTED_FILE: extrude_error1.flavia.msh
 EXPECTED_ERROR: Error: control_mesh_extrude_element_group_new needs the old groups )
```

A second negative test shows the `NOT_EXPECTED` marker (`validation-suite/test-2026/elasti_poisson_illegal1.dat`, marker lines quoted):

```
 EXPECTED_FILE: elasti_poisson_illegal1_error_flavia.msh
 EXPECTED_ERROR: Error, illegal poisson ratio detected.
 NOT_EXPECTED: Error detected for data item)
```

Note: eight older section-force validation tests in `test-2014` (`msf_errors_*`, all of them outside the loop) use a dedicated `msf_error_ok <test> "<regex>"` helper in `scripts/build_safe.sh` that matches `rc=1` and a regular expression passed in the script. That helper ignores the `EXPECTED_ERROR` comment marker those `.dat` files carry, so the regex of the script is the criterion. `msf_errors_2dwarn` is the ninth `msf_errors_*` input and runs in the loop: it warns and exits `0`, so it is not an expected error.

## Registering a new test

1. **Positive regression test (preferred location: `validation-suite/test-2026/<name>.dat`):**
   - Include `target_item` and `target_value` records so a wrong answer fails with `rc=1` (`RED` on the unfixed binary, `GREEN` on the fixed binary).
   - Register the run in [scripts/build_safe.sh](../scripts/build_safe.sh) with:
     ```bash
     run_ok "$T2026" <name>
     ```
     `run_ok` enforces `ulimit -v "$TN_MEMLIMIT_KB"` and a default `60` s timeout (pass an explicit third argument `run_ok "$T2026" <name> 180` if a multi-step test needs a longer timeout), and records one `check_ok` / `check_fail` entry.
   - If the test also requires inspecting auxiliary output files (`.vtk`, `.frd`, `.flavia.*`, `.dbs` formatting), add an explicit `check_ok` / `check_fail` block (or `check_skip` when gated on an optional solver in `TN_SOLVERS_BUILT`).
2. **Expected-error test (`validation-suite/test-2026/<name>.dat`):**
   - Add `EXPECTED_ERROR: <exact substring>` (plus optional `EXPECTED_FILE:`, `NOT_EXPECTED_FILE:`, or `NOT_EXPECTED:` lines) inside the opening `(...)` comment of `<name>.dat`.
   - Register the check in [scripts/build_safe.sh](../scripts/build_safe.sh) with:
     ```bash
     expected_error_ok "$T2026" <name>
     ```
   - Never add an expected-error input to [scripts/build_safe_tests.txt](../scripts/build_safe_tests.txt): every entry in `build_safe_tests.txt` runs inside the `test-2014` loop where any non-zero exit code fails the build.

## Running tests

Run the full clean build, C++ unit tests, 226 loop runs, and all file/standalone checks:

```bash
./scripts/build_safe.sh --clean
```

Run the `.dat` suite alone against an already compiled `build/tochnog` binary (skipping compilation and C++ unit tests):

```bash
TN_CHECK_ONLY=1 ./scripts/build_safe.sh
```

Run a single `.dat` input manually (always apply the 4 GB virtual-memory limit, `LC_ALL=C`, `LD_LIBRARY_PATH`, and `timeout` from `AGENTS.md` so an errant model cannot trigger a host out-of-memory kill):

```bash
( cd validation-suite/test-2026 &&
  ulimit -v 4000000 &&
  LD_LIBRARY_PATH=../../external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
  LC_ALL=C timeout 60 ../../build/tochnog <name>.dat )
```

Under an `ASan` + `UBSan` binary (`build/tochnog-asan`), omit `ulimit -v` and cap resident memory via `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1` instead.
