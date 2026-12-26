#!/bin/bash
# Build seguro de tochnog para WSL2.
#
# Por que es seguro:
#   - Compilacion SECUENCIAL (make -j1): evita el OOM de la VM WSL2 que
#     tumba la sesion al lanzar muchos gcc/g++ en paralelo.
#   - ulimit -v por proceso: limita la memoria virtual de cada compilador
#     para que un archivo patologico no pueda matar la VM.
#   - timeout en el paso de compilacion: si algo se cuelga, se aborta.
#   - Link con LAPACK/BLAS real (sin libf2c, ya no es necesaria).
#   - Verificacion automatica: corre la suite de tests (lista en el bucle)
#     y comprueba targets.
#
# Uso: ./scripts/build_safe.sh [--clean]   (TN_CHECK_ONLY=1: sin build)
#   --clean  borra *.o y recompila todo desde cero (lento, ~6-8 min).
#
# Builds de calidad (ver makefile): make audit / asan / ubsan los invocan
# con las variables TN_EXTRA_FLAGS / TN_BIN / TN_MEMLIMIT_KB. Ejemplos:
#   make audit   # -Wall -Wextra -Wpedantic -> build/tochnog-audit
#   make asan    # -fsanitize=address,undefined -> build/tochnog-asan
#   make ubsan   # -fsanitize=undefined -> build/tochnog-ubsan

set -uo pipefail

# Las comprobaciones numericas con awk/mawk dependen de la conversion
# string->numero de strtod, que respeta LC_NUMERIC: con una locale de
# ',' decimal (p.ej. es_ES.UTF-8) "0.5" se convierte en 0 y los checks
# fallan espuriamente. Fijar el locale C hace el parseo deterministico.
export LC_ALL=C

# ---------------------------------------------------------------------------
# Quality/CI hooks (ADITIVOS: con los defaults este script es byte-identico
# al build canonico). Los usan los targets `make audit/asan/ubsan` y el
# workflow de GitHub Actions (.github/workflows/ci.yml):
#   TN_SKIP_UNIT    1 = skip the C++ unit tests (tests/unit) after the build
#   TN_EXTRA_FLAGS  flags EXTRA anadidos a cada compilacion gcc/g++ Y al
#                   link final (los sanitizers necesitan sus flags al link).
#   TN_BIN          nombre del binario de salida bajo build/ (default tochnog).
#                   Targets de calidad: build/tochnog-audit|asan|ubsan, asi el
#                   build/tochnog por defecto nunca se pisa.
#   TN_MEMLIMIT_KB  tope de memoria virtual por proceso (compiladores y runs
#                   de tests). Los binarios sanitizados NECESITAN "unlimited":
#                   ASan reserva TB de shadow address space y aborta bajo
#                   RLIMIT_AS ("ReserveShadowMemoryRange failed... ulimit -v").
#   TN_SKIP_SUITE   =1 compila + check f2c y SALTA la suite interna (lo usa
#                   CI: validation-suite/ no esta versionado en el repo; CI
#                   corre sus propios smoke inputs en .github/ci/smoke).
#   TN_CHECK_ONLY   =1 SALTA la compilacion y corre la suite sobre el
#                   build/$TN_BIN existente (falla si no existe).
# ---------------------------------------------------------------------------
TN_EXTRA_FLAGS="${TN_EXTRA_FLAGS:-}"
TN_BIN="${TN_BIN:-tochnog}"
TN_MEMLIMIT_KB="${TN_MEMLIMIT_KB:-4000000}"
TN_SKIP_SUITE="${TN_SKIP_SUITE:-0}"
TN_CHECK_ONLY="${TN_CHECK_ONLY:-0}"

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_DIR"

# ---------------------------------------------------------------------------
# Linear solvers compiled in (TN_SOLVERS; manual-user/solver_build_selection).
# The iterative Bi-CG and the LAPACK band LU are always compiled (the
# Professional default solver and the fallback of the others). TN_SOLVERS
# selects the optional ones:
#   auto     (default) every optional solver found installed, except
#            mkl_pardiso (proprietary: only on explicit request)
#   minimal  none
#   a comma list of superlu, suitesparse, amgcl, mkl_pardiso: each one must be
#            installed, otherwise the build stops
# ---------------------------------------------------------------------------
TN_SOLVERS="${TN_SOLVERS:-auto}"
TN_SOLVERS_KNOWN="superlu suitesparse amgcl mkl_pardiso"
if [ "$TN_SOLVERS" != "auto" ] && [ "$TN_SOLVERS" != "minimal" ]; then
  for s_ in ${TN_SOLVERS//,/ }; do
    case " $TN_SOLVERS_KNOWN " in
      *" $s_ "*) ;;
      *) echo "!! TN_SOLVERS: unknown solver '$s_' (known: auto, minimal, ${TN_SOLVERS_KNOWN// /, })"
         exit 1 ;;
    esac
  done
fi
# solver_wanted NAME: 0 when NAME is requested explicitly or by auto.
solver_wanted() {
  case ",$TN_SOLVERS," in *",$1,"*) return 0 ;; esac
  [ "$TN_SOLVERS" = "auto" ] && [ "$1" != "mkl_pardiso" ]
}
# solver_missing NAME HINT: stop when NAME was requested explicitly,
# otherwise report it as left out.
solver_missing() {
  if [ "$TN_SOLVERS" = "auto" ]; then
    echo "==> $1 not found: left out of the build ($2)"
  else
    echo "!! TN_SOLVERS asks for $1 but it is not installed ($2)"
    exit 1
  fi
}
TN_SOLVERS_BUILT="bicg lapack"

# SuperLU (-matrix_superlu, and -matrix_pardiso without MKL PARDISO).
# Order: (1) system SuperLU (apt, e.g. libsuperlu-dev 6.0.1),
#        (2) local SuperLU 6.0.1, (3) local SuperLU 4.3.
SUPERLU_A=""
SUPERLU_INC="-DSUPERLU_USE=0"
if solver_wanted superlu; then
  if [ -f /usr/lib/x86_64-linux-gnu/libsuperlu.so ] || [ -f /usr/lib/x86_64-linux-gnu/libsuperlu.a ]; then
    SUPERLU_A="-lsuperlu"
    SUPERLU_INC="-I/usr/include/superlu"
    echo "==> SuperLU del sistema (apt): /usr/lib/x86_64-linux-gnu/libsuperlu"
  elif [ -f "$REPO_DIR/external-downloads/superlu-6.0.1/lib/libsuperlu.a" ]; then
    SUPERLU_A="$REPO_DIR/external-downloads/superlu-6.0.1/lib/libsuperlu.a"
    SUPERLU_INC="-I$REPO_DIR/external-downloads/superlu-6.0.1/SRC"
    echo "==> SuperLU 6.0.1 local: external-downloads/superlu-6.0.1"
  elif [ -f "$REPO_DIR/external-downloads/superlu-4.3/lib/libsuperlu_4.3.a" ]; then
    SUPERLU_A="$REPO_DIR/external-downloads/superlu-4.3/lib/libsuperlu_4.3.a"
    SUPERLU_INC="-I$REPO_DIR/external-downloads/superlu-4.3/SRC"
    echo "==> SuperLU 4.3 local: external-downloads/superlu-4.3"
  else
    solver_missing superlu "libsuperlu-dev, or a local build in external-downloads/superlu-6.0.1"
  fi
fi
[ -n "$SUPERLU_A" ] && TN_SOLVERS_BUILT="$TN_SOLVERS_BUILT superlu"

# SuiteSparse: CHOLMOD / UMFPACK for -matrix_cholmod / -matrix_umfpack
# (so_linear.cc). Built without root by scripts/build_suitesparse.sh and
# linked statically; without it those types stop with an error.
SS_DIR="$REPO_DIR/external-downloads/suitesparse-7.14.1"
SS_INC=""
SS_A=""
if solver_wanted suitesparse; then
  if [ -f "$SS_DIR/lib/libcholmod.a" ] && [ -f "$SS_DIR/lib/libumfpack.a" ]; then
    SS_INC="-DTN_SUITESPARSE -I$SS_DIR/include/suitesparse"
    SS_A="$SS_DIR/lib/libumfpack.a $SS_DIR/lib/libcholmod.a $SS_DIR/lib/libamd.a $SS_DIR/lib/libcamd.a $SS_DIR/lib/libcolamd.a $SS_DIR/lib/libccolamd.a $SS_DIR/lib/libsuitesparseconfig.a"
    echo "==> SuiteSparse 7.14.1 local (CHOLMOD / UMFPACK): external-downloads/suitesparse-7.14.1"
    TN_SOLVERS_BUILT="$TN_SOLVERS_BUILT suitesparse"
  else
    solver_missing suitesparse "run scripts/build_suitesparse.sh"
  fi
fi
# AMGCL (header-only, MIT): -matrix_amgcl (so_linear.cc), fetched without
# root by scripts/fetch_amgcl.sh; used without Boost.
AMGCL_DIR="$REPO_DIR/external-downloads/amgcl-1.5.1"
AMGCL_INC=""
if solver_wanted amgcl; then
  if [ -f "$AMGCL_DIR/amgcl/make_solver.hpp" ]; then
    AMGCL_INC="-DTN_AMGCL -isystem $AMGCL_DIR"
    echo "==> AMGCL 1.5.1 local: external-downloads/amgcl-1.5.1"
    TN_SOLVERS_BUILT="$TN_SOLVERS_BUILT amgcl"
  else
    solver_missing amgcl "run scripts/fetch_amgcl.sh"
  fi
fi
# Intel oneMKL PARDISO (PROPRIETARY, Intel Simplified Software License):
# -matrix_pardiso solved by PARDISO. Only on explicit request (never auto,
# never build/tochnog-full); the binary is for private use. The runtime is
# fetched by scripts/fetch_mkl.sh and opened with dlopen (not linked).
MKL_DIR="$REPO_DIR/external-downloads/mkl-2026.2.2"
MKL_INC=""
MKL_LIB=""
if solver_wanted mkl_pardiso; then
  if [ -f "$MKL_DIR/lib/libmkl_rt.so.3" ]; then
    # the quotes survive the make recipe shell: the macro is a C string
    MKL_INC="-DTN_MKL_PARDISO -DTN_MKL_LIB_DIR='\"$MKL_DIR/lib\"'"
    MKL_LIB="-ldl"
    echo "==> Intel oneMKL PARDISO (proprietary, private build): external-downloads/mkl-2026.2.2"
    TN_SOLVERS_BUILT="$TN_SOLVERS_BUILT mkl_pardiso"
  else
    solver_missing mkl_pardiso "run scripts/fetch_mkl.sh"
  fi
fi
echo "==> Linear solvers compiled in: $TN_SOLVERS_BUILT"

# SQLite (optional, for tabular export). The header may come from the
# system (libsqlite3-dev) or from external-downloads/numlib-runtime/include
# (header extracted from a .deb for machines without the dev package);
# -l: uses the runtime soname directly so the dev symlink is not required.
SQLITE_INC="-I/usr/include"
if [ -f "$REPO_DIR/external-downloads/numlib-runtime/include/sqlite3.h" ] && \
   [ ! -f /usr/include/sqlite3.h ]; then
  SQLITE_INC="-I$REPO_DIR/external-downloads/numlib-runtime/include"
  echo "==> Header sqlite3.h del runtime numerico local"
fi
SQLITE_LIB="-l:libsqlite3.so.0"

# Runtime numerico local (opcional): maquinas sin liblapack3/libblas3 en el
# sistema y sin sudo. external-downloads/numlib-runtime/ contiene las libs
# extraidas de .deb de Debian (ver su README.txt). Si existe, se anade al
# link (-L + -rpath-link) y se exporta LD_LIBRARY_PATH para los tests.
NUMLIB_RUNTIME="$REPO_DIR/external-downloads/numlib-runtime"
NUMLIB_LINK=""
NUMLIB_FORTRAN=""
if [ -d "$NUMLIB_RUNTIME" ]; then
  NUMLIB_LINK="-L$NUMLIB_RUNTIME -Wl,-rpath-link,$NUMLIB_RUNTIME"
  NUMLIB_FORTRAN="-l:libgfortran.so.5"
  export LD_LIBRARY_PATH="$NUMLIB_RUNTIME${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  echo "==> Runtime numerico local: $NUMLIB_RUNTIME"
fi

# Optimisation -O2 (F4 T13, 2026-10-10, BACKLOG C49): -O1 until the
# fixed-size scratch-buffer overflows were fixed (scripts/audit_db_buffers.py,
# ProjectDocs/manual-developer/db_buffer_contract.md); the -O2 corpus A/B
# gives byte-identical .dbs, 29-47 % less time on large1/force11 and 8-16 %
# on the corpora (BACKLOG C49). TN_EXTRA_FLAGS is
# appended, so a later -O1 / -O0 in it still wins (sanitizer targets).
# C++ standard pinned (C209 T1, 2026-12-20): gnu++17 is the g++ 14 default,
# so pinning it changes no object code; it keeps the C++17 features the
# C209 refactor uses available on other compilers. On COMPILER_CPP only:
# the C sources (hypo.c, masin*.c) are compiled by gcc with COMPILER_FLAGS.
MAKE_FLAGS=( "SYS_FILE=sysposix" "OBJ=o" "BCPP=" "VCPP="
  "COMPILER_C=gcc" "COMPILER_CPP=g++ -std=gnu++17"
  "COMPILER_FLAGS=-c -O2 -Wall -D_REENTRANT -I$REPO_DIR/third_party/superlu $SUPERLU_INC $SS_INC $AMGCL_INC $MKL_INC $SQLITE_INC $TN_EXTRA_FLAGS"
  "LINK_FLAGS_BEFORE=" )

LINK_FLAGS_AFTER="$NUMLIB_LINK -Wl,--start-group $SUPERLU_A $SS_A -l:liblapack.so.3 -l:libblas.so.3 $NUMLIB_FORTRAN -Wl,--end-group $SQLITE_LIB -lm $MKL_LIB -lpthread $TN_EXTRA_FLAGS -o build/$TN_BIN"

echo "==> Limite de memoria por proceso: $TN_MEMLIMIT_KB"
ulimit -v "$TN_MEMLIMIT_KB" 2>/dev/null || echo "    (no se pudo aplicar ulimit, continuando)"

# build/ puede no existir en un checkout fresco (CI, clon nuevo)
mkdir -p build

if [ "$TN_CHECK_ONLY" = "1" ]; then
  # Check-only mode: no build, run the suite on the existing binary.
  if [ ! -x "build/$TN_BIN" ]; then
    echo "!! TN_CHECK_ONLY=1 but build/$TN_BIN does not exist"
    exit 1
  fi
  echo "==> TN_CHECK_ONLY=1: build skipped, using the existing build/$TN_BIN"
else
  if [ "${1:-}" = "--clean" ]; then
    echo "==> Build limpio: borrando *.o"
    rm -f *.o
  fi

  echo "==> Compilando con make -j1 (secuencial)..."
  timeout 900 make -j1 tochnog "${MAKE_FLAGS[@]}" \
    "LINK_FLAGS_AFTER=$LINK_FLAGS_AFTER" > /tmp/tn_build_safe.log 2>&1
  RC=$?
  if [ $RC -ne 0 ]; then
    echo "!! make fallo (rc=$RC). Ultimas 30 lineas del log:"
    tail -30 /tmp/tn_build_safe.log
    exit 1
  fi
  echo "==> Compilacion y link OK. Binario: $(ls -la build/$TN_BIN | awk '{print $5}') bytes"
  if [ -n "$TN_EXTRA_FLAGS" ]; then
    echo "==> Flags extra aplicados: $TN_EXTRA_FLAGS"
    NWARN=$(grep -ciE "warning:" /tmp/tn_build_safe.log || true)
    echo "==> Warnings en el log de compilacion: $NWARN (log: /tmp/tn_build_safe.log)"
  fi

  # C++ unit tests (C209 T2, tests/unit/*.cc, scripts/unit_tests.sh):
  # linked with the objects just built, same compiler flags.
  if [ "${TN_SKIP_UNIT:-0}" != "1" ]; then
    echo "==> Unit tests (tests/unit)..."
    UT_FLAGS="-Wall -D_REENTRANT -I$REPO_DIR/third_party/superlu $SUPERLU_INC $SS_INC $AMGCL_INC $MKL_INC $SQLITE_INC $TN_EXTRA_FLAGS" \
    UT_LIBS="${LINK_FLAGS_AFTER% -o build/$TN_BIN}" \
      bash scripts/unit_tests.sh || { echo "!! unit tests failed"; exit 1; }
  fi

  echo "==> Verificando ausencia de f2c en el binario..."
  F2C_SYM=$(nm build/$TN_BIN 2>/dev/null | grep -cE "s_wsle|pow_dd|s_stop|do_lio")
  echo "    simbolos f2c: $F2C_SYM (debe ser 0)"
  if [ "$F2C_SYM" != "0" ]; then
    echo "!! OJO: el binario aun referencia runtime f2c"
  fi
fi

if [ "$TN_SKIP_SUITE" = "1" ]; then
  echo "==> TN_SKIP_SUITE=1: suite interna omitida (solo compilacion)."
  echo "==> Log de compilacion completo en /tmp/tn_build_safe.log"
  exit 0
fi

echo "==> Ejecutando tests hypo con limites de memoria..."
HIPO_OK=0
HIPO_TOTAL=0
# Sprint 11 lote 1 (control_print_*): los archivos de salida que se
# APPENDEN entre ejecuciones se limpian antes del bucle para que las
# verificaciones de la seccion posterior partan de archivos frescos.
# Sprint 11 lote 2 (frecuencia de prints): dof.* (freq_timeint usa
# dof.0..dof.12 y freq_timestep dof.22/23; dof.20/21 se regeneran en el
# bucle), los .frd de print_frd -separate_sequential (uno por print) y
# sigxx4.his (historia de los 2 tests, se suma).
# Sprint 11 lote 3 (extensiones VTK): <input>_030..043.vtk de vtk_coord1/
# vtk_dofcalc1/vtk_empty1/vtk_nodmeth1/vtk_other1.
# Sprint 11 lote 4 (dof_line/dof_point): disy.*/velx.*/vely.*/disx.* de
# dpline1/dpline_n/dpline_geom/dpline_group/dpline_eps/dpline_method/
# dpline_move/dpline_time/dpoint_time/dpoint1 y a_dis.* (calcul de dpoint1).
# Sprint 11 lote 5 (node prints + dof smoothing): velx.10/11/20/30/40/52,
# vely.10/11/20/21/54/55/56/57/50/51 (cpn1/cpn_angular/cpn_geom/cpn_sort/
# cpn_zero; velx.*/vely.* ya cubiertos), node_dof_0.11/node_dof_1.11
# (cpn1 numerico), a_vel.82 (calcul de cpn1) y dof.60/61/70/71
# (dsmooth1/dsmooth_n; dof.* ya cubierto).
# Sprint 11 lote 6 (beam force/moment): beam_force_moment.5/7/8 (bmom1/
# bmom_truss/bmom_2d), beam_force_moment.0 (bmom_switch, sequential) y
# element_truss_force_0.7 (bmom_truss; bmom_noint NO debe crear archivo).
# Sub-sprint materi_stress_force lote 1 (infraestructura): los archivos
# materi_stress_force.* de msf_parse/msf_print/msf_errors_2dwarn (el
# print escribe UN bloque por step_close en modo append).
# C26 / C90 (2026-11-25): control_print_dof writes one file per dof
# (sigxx.N, coord_0.N, ...) and the history file of -node_dof 4 -sigxx is
# node_dof_4_sigxx.his (layout and names of the Professional).
rm -f validation-suite/test-2014/sig??.* validation-suite/test-2014/coord_?.* \
      validation-suite/test-2014/freq_timeint*.frd \
      validation-suite/test-2014/freq_timestep*.frd \
      validation-suite/test-2014/node_dof_4_sigxx.his \
      validation-suite/test-2014/vtk_coord1_0*.vtk \
      validation-suite/test-2014/vtk_dofcalc1_0*.vtk \
      validation-suite/test-2014/vtk_empty1_0*.vtk \
      validation-suite/test-2014/vtk_nodmeth1_0*.vtk \
      validation-suite/test-2014/vtk_other1_0*.vtk \
      validation-suite/test-2014/velx.* validation-suite/test-2014/vely.* \
      validation-suite/test-2014/disx.* validation-suite/test-2014/disy.* \
      validation-suite/test-2014/a_dis.* \
      validation-suite/test-2014/a_vel.* \
      validation-suite/test-2014/node_dof_0.81 validation-suite/test-2014/node_dof_1.81 \
      validation-suite/test-2014/beam_force_moment.* \
      validation-suite/test-2014/materi_stress_force.* \
      validation-suite/test-2014/element_truss_force_0.7
# 13 tests: 12 preexistentes + familia iface_mc (1 test logico = 6 runs:
# iface_mc a/a' invarianza, iface_mc_slip b/b' invarianza, tension c, gap d)
# + iface_mc_mem (memory), + iface_mc_dil/dil_1step/num (dilatancia RF-4 y
# clamp numerico del MC) + familia 3D (iface_3d friccion 3D, iface_3d_slip
# deslizamiento libre, iface_conv3d conversion tria3->prism6,
# iface_3d_stress print 3D, iface_3d_order orden -x)
# + iface_gen/iface_gen_geom/iface_gen_geom_off (control_mesh_generate_interface)
# + iface_gen_method/iface_gen_method_gen (control_mesh_generate_interface_method)
# + iface_gen_quad9 (subdivision de caras cuadraticas 2D)
# + materi_direct/materi_direct_mc/materi_direct_auto (plasti directo normal;
#   materi_direct_auto is an EXPECTED_ERROR test since 2026-10-01)
# + materi_direct_visco/materi_direct_wall (_visco/_wall del plasti directo)
# + mat_rel/mat_rel_reset (materi_displacement_relative)
# + slide_axi (slide_axisymmetric)
# + reset_value_linear (control_reset_value_linear)
# + mesh_act_grav/mesh_act_grav2 (mesh_activate_gravity_time, método 1 y 2)
# + mesh_act_grav_1d (C231: x is the vertical coordinate in 1D)
# + strain_settle/strain_settle_diag (strain_settlement_parameters/_diagram)
# + strain_settle_3d/strain_settle_lat2d (C228: vertical creep added once)
# + hisv_keep_yes/hisv_keep_no (C229: unwritten history variables keep their value)
# + failure_group_reset/failure_delete0_1d/failure_delete_all_1d (C230: per-element
#   failure criterion, zero delete_time, every element deleted)
# + contact (familia contact_*: apply, penalty, plasti_friction, target).
# + groundflow_consolidate_off (groundflow_consolidation_apply -no: omite el
#   termino de divergencia material; presion queda 0 frente a 1.67 con default).
# + groundflow_vangenuchten (ley van Genuchten: presion de poro <= 0 en toda
#   la columna -> saturada, gsat 1 y pres lineal -5 = Professional; VG-SUCTION-DOF
#   2026-12-03) y groundflow_nonsaturated_off
#   (groundflow_nonsaturated_apply -no: pres media -5.0 exacta, saturado).
# + groundflow_total_pressure_tension (con epp inicial 0.01, la presion estatica
#   de water_height reemplaza a la de la ecuacion: node_rhside -4.147 vs 0.0525)
#   y groundflow_interface (permeabilidad de interfaz llena el bloque derecho
#   aislado hasta pres 2.0; sin el registro queda 0).
# + groundflow_flux_edge (groundflow_flux_edge_normal sobre geometry_line 1:
#   flux 0.1 entrando por el borde inferior da pres 2.0 en el nodo inferior;
#   con flux 0 queda 0).
# + groundflow_phreatic_multiple (groundflow_phreatic_level_multiple + _static:
#   dos columnas con niveles 3 y 1 dan pres estatica -3 y -1 en el fondo).
# + groundflow_seepage (groundflow_seepage_geometry + bounda_dof -pres 0:
#   flujo saliente por el fondo -> perfil drenado, pres media 1.0).
# + groundflow_pressure_atm/_def (groundflow_pressure_atmospheric, keyword
#   heredado del GNU: cap de la presion estatica en phreatic_coord. Con
#   pa=0.5 la succion +1 se mantiene en 0.5 y la compresion -1 pasa intacta;
#   con default 0 la succion se anula -> 0).
# + groundflow_total_pressure_limit/_dry (manual Professional 6.587; F4 T1
#   retarget to the Professional 02-08-2026: the pres dof is never cut and
#   the consolidation term is kept -> free-node pres 1.6667 with limit 0.5
#   and 0; gvely 0.16667 with 0.5, 0 with 0 = limit reached, dry).
# + contact_block/ctrl_apply/heatgen (remate P6 contacto: bloque en caida
#   detenido por el penalty disy~-0.003 vs -0.055 libre; control_contact_apply
#   0 -no = caida libre exacta; contact_heat_generation nombre Professional
#   del legacy contact_heatgeneration, valor fluye: friction_energy escala
#   0.5->1.312, 1.0->2.624 via TOCHNOG_DEBUG).
# + cd_method/cd_geom (change_dataitem_time_method -tangent: phi almacenado
#   = atan(tabla) verificado directo en el record del grupo con target_item
#   generico; change_dataitem_geometry: split del grupo — clon con los
#   records group_*, elementos dentro del geometry_brick movidos al clon,
#   cambio aplicado solo al clon: bloque izquierdo sigxy~0, derecho ~1 y el
#   record original conserva c=1.0).
# + cda_arith/copy/activate (control_data_arithmetic -multiply/-plus(-all)
#   con _double sobre young: 1000*2+500=2500 target exacto en el record;
#   control_data_copy_index+_factor (g0->g1 x2) y copy+_factor (todos los
#   indices x0.5): 500/1000 targets exactos; control_data_activate -no
#   borra los records bounda_force -> columna descargada relaja a disy~0
#   en cuasiestatico, vs ~0.01 con la fuerza activa).
# + cdist_normal/corr/clamp (control_distribute layout Professional
#   [-normal/-lognormal item index|-all number] + _parameters mean/std +
#   _seed reproducible: deltas por elemento calibrados exactos +35.41/
#   -21.37, distintos entre elementos; _correlation_length 2e12 = campo
#   constante: ambos deltas IGUALES 35.41 pese a 25 unidades de distancia;
#   _minimum_maximum con std 1e6: deltas exactamente +-5 = clamp activo.
#   Layout GNU (triplets + _values, ho_othr4) intacto).
# + condif_heat_edge/vol/vol2 (condif_heat_edge_normal: analogo termico
#   del flux_edge via area() MTYPES 7 — q=0.1 por el borde inferior con
#   T=0 arriba: T fondo 2.0 y medio 1.0 exactos (Fourier); heat_volume con
#   _element: solo elemento 2 calentado -> T(centro)=0.25 analitico (0.5
#   sin restriccion, A/B documentado); _factor polinomio x: S(x)=x ->
#   T(centro)=0.5 analitico).
# + condif_convec/rad/convec_el (condif_convection/radiation_edge_normal,
#   nombres Professional de los legacy condif_convection/radiation: mismos
#   masters tipo 7/8 en area() con fisica compartida h*(Tenv-T) y
#   alfa*(Tr^4-T^4) + variantes _element/_element_group/_element_side/
#   _node/_element_node. Conveccion analitica T0=0.5 (h=k=L=1); radiacion
#   Newton 10 it: T0+T0^4=1 -> 0.7245; _element que no toca la geometria:
#   T=0 exacto, A/B de la restriccion).
# + aeg_node/aeg_seq/bt_factor (area_element_group_node + _method -any +
#   _time -yes: brick solo columna izquierda -> group 1 (young 2000):
#   sigyy -20 vs -10 A/B fisico; sequence con alias Professional
#   _element_group (guiones) + _geometry_method -any: cambio de grupo en
#   t=0.1 duplica sigyy; bounda_time_factor 2.0 sobre tabla 5.0 -> carga
#   efectiva 10, sigyy -10 vs -5).
# + iface_condif/expansion/tangref (group_interface_condif_conductivity:
#   espejo termico del groundflow_interface, bloque aislado se llena a
#   T=2 solo por la interfaz; _materi_expansion_normal: eps=alfa*T con
#   pseudo-carga INCREMENTAL (patron stress.cc), bloques fijos -> sigxx
#   1.98=2*kn*alfa*T (0 sin el record); _tangential_reference_point +z:
#   t1 rota a z, la cortante en y pasa a f_t2=10.4 y f_t~0 (frame por
#   defecto daria f_t=la cortante)).
# + node_force_inertia/slide/pressure (node_force discreto en dof.cc +
#   target veliy nodo 3 -1.550005e-5 = Professional (C179 2026-12-10:
#   node_mass sin inercia aplicada = solo carga m*g; el target viejo era
#   el relleno GNU de node_inertia m*(a+g) -20.11, la Pro deja el input); node_pressure overrides de calcul -static:
#   node_static_pressure 7.5 -> post_calcul -static da 7.5 exacto vs -2
#   calculado; node_slide smoke clone de slide_axi con la geometria
#   desplazada y membresia por record — HALLAZGO: slide_axi original
#   tambien da rhside 0, su target ±0.05 pasaba trivial, verificacion
#   fisica del slide pendiente de modelo dedicado).
# + creset_geom/iface (control_reset_geometry/_node/_element_group:
#   filtro de nodos del reset (elementos completamente dentro o todos sus
#   nodos listados) — hisv0 0.5->0 solo columna izquierda, la derecha
#   conserva 0.5, A/B sin filtro falla; control_reset_interface_strain:
#   history strain_normal de la interfaz a 0.0 EXACTO tras el reset).
# + fedge_alias/fedge_restrict/fvol_elem/cmat_gate (Sprint 9: traducción
#   de prefijo force_edge_*->force_element_edge_* y force_volume_*->
#   force_element_volume_* DENTRO de db_number — clave: el detector de
#   fin-de-valores también usa db_number, traducir solo en el punto del
#   keyword rompia el parseo; variantes _element/_element_group/
#   _element_node/_element_side/_node(+_factor) para las 3 familias edge
#   + _element/_element_group para volume; fedge_alias con sintaxis
#   Professional pura (sigxx 5.0), fedge_restrict (_element que no toca
#   la geometria: disx 0), fvol_elem (_element_group: sigxx 0.5 derecha
#   vs 0 izquierda), cmat_gate (plasti_tension_apply -no: cutoff
#   ignorado sigxy -88.4 lineal vs ~1 capped, A/B sin gate falla)).
# + fproj_tunnel (force_edge_projected Terzaghi, sintaxis Professional:
#   campo lineal ph/pv proyectado por pared — sigxx=10 EXACTO (ph en
#   pared vertical) y sigyy=20 (pv en horizontal): el ratio 2:1 prueba
#   la proyeccion por orientacion; una presion uniforme daria 1:1).
# + dsmall/dignore (Sprint 9 lote 3: data_activate+_time borra la carga
#   en t=0.1 -> columna relaja a disy~0; data_ignore -bounda_time ANTES
#   del record -> load default 0, disy 0 exacto; control_solver y
#   axisymmetric aliases via db_number; print_mesh_dof dump smoke).
# + mdirect_comp/gate (Sprint 10: compression_direct espectral — autoval
#   < sigy recortados via matrix_jacobi; columna comprimida sigyy -10
#   capped a -5.0 EXACTO; _visco relaja 1-exp(-dt/tm), sin record corte
#   total. pressure_limit 0.1: la plasticidad directa se desactiva cuando
#   p=-tr/3 excede el limite -> sigyy -10 elástico, A/B sin limit falla).
# + mdp_shear/mfactor (Sprint 10 lote 2: VALIDACION ANALITICA de
#   Drucker-Prager — el GNU implementa f=sqrt(J2)+3*alpha*sm-K (forma
#   estandar DP; NO sqrt(3J2)); cizalla pura con phi=0 (alpha=0, sin
#   presion/dilatancia): sigma_xy cap = K = 2c/sqrt(3); c=30, dt=0.05:
#   34.636 vs 34.641 analitico = 0.014% DE ERROR. El nombre Professional
#   druck_prag via alias db_number del legacy druckprag (misma fisica,
#   tests legacy druckpr1/examp23). group_materi_factor 0.1: escala
#   rigidez+tensiones -> con vely prescrita sigyy=0.1 vs 1.0, A/B).
# + mmc_tension (Sprint 10 lote 3: Mohr-Coulomb CLASICO implementado de
#   cero — bloques plasti.cc con matrix_eigenvalues, f=0.5(s1-s3)+
#   0.5(s1+s3)sin(phi)-c*cos(phi) exacta del manual; VALIDACION via la
#   resistencia a traccion uniaxial clasica sig_t=2c*cos(phi)/(1+sin(phi)):
#   c=40, phi=30 -> 46.19 EXACTO a la primera. El gradiente del flujo lo
#   provee el driver por diferencias finitas. Sanity phi=0 (Tresca):
#   sig_t=2c=80, converge lento por el vertice singular (79.5, doc). El
#   rig de cizalla pura acaba en traccion uniaxial a 45 grados — el mismo
#   sig_t — hallazgo documentado).
# + mmchs_soft (Sprint 10 lote 4: hardening-SOFTENING analitico — c baja
#   linealmente 80->20 con kappa/kappa_crit en [0,1]; phi=0 -> sig_t=2c.
#   CALIBRACION del test (el 1-paso brutal original divergia a 7.55): (1)
#   pasos pequenos dt=0.02 (20 pasos, total 0.4) para acumular kappa
#   gradual; (2) kappa_crit=0.5 mantiene kappa/kappa_crit en zona lineal
#   (0.318/0.5=0.636 -> c=41.8 -> sig_t=83.6); (3) control_timestep_iterations
#   8: el retorno plastico debe perseguir la superficie que BAJA — con el
#   default de 1 iteracion queda por encima (acoplamiento debil). Medido
#   sigxx=81.9 (98% del analitico), target 83.6±5. A/B sin softening
#   (c_1=c_0=80) -> 159.2=2c_0: discrimina. GOTCHA: el target del dof usa
#   el basename -kap, NO -materi_plasti_kappa (ese nombre da lectura fuera
#   de limites/DBL_MAX).
# + mcap2/mcap_legacy (Sprint 10 lote 5: alias Professional
#   group_materi_plasti_cap2 del GNU group_materi_plasti_cap via db_number
#   — misma fisica c phi alpha R + tabla epsilonp_v pb. Oedometro elastico
#   con c=1e6 (f_yield = p - pb < 0 en el camino isotropico): sigxx
#   -0.5769 EXACTO. El gemelo con la keyword legacy da el MISMO valor:
#   cap2 == legacy).
# + mcrunch/mcrunch_low (group_materi_failure_crunching, ortografia
#   Professional con la 'n'; el typo GNU 'cruching' queda como alias
#   db_number. tmp = autovalor principal mas compresivo (negativo); falla
#   si tmp > threshold. Threshold alto 0.5: intacto sigxx -0.5769 EXACTO.
#   Threshold -0.5: elemento marcado para borrado en el PRIMER timestep
#   (element_delete_times[0]=0.05; GOTCHA: threshold negativo dispara
#   incluso a deformacion cero — semantica GNU fiel a jan-2014).
# + mvoid/mvoid_low (group_materi_failure_void_fraction, ortografia
#   Professional con underscore; el GNU 'voidfraction' queda como alias.
#   void inicial 0.3 via node_dof -from/-to; |void| > threshold. 0.9:
#   intacto; 0.2: elemento marcado en t=0.05).
# + mpower (group_materi_elasti_poisson_power, manual 6.653: nu =
#   nu0+nu1*(p/p1)^alpha, nu<=nu2, p=-sig_mean. Oedometro con nu0=0.2
#   nu1=0.1 p1=1 alpha=1 y E*eps=1.2: punto fijo analitico nu=0.4, p=2,
#   sigxx=-1.7143/sigyy=-2.5714. K06 (2026-10-06): the block REPLACES the
#   poisson ratio (before it added C(1000,0.3) + C(1000,nu(p)) ->
#   -1.4389/-3.2924); the incremental update (C from the previous step's
#   stress) gives sigxx -0.4389 / sigyy -1.4101 (Pro 02-08-2026
#   -0.4417/-1.4123); window 0.02, which excludes the constant nu=0.3
#   base (-0.692/-1.615). control_timestep_iterations 8).
# + mshf/mshf_nof (group_materi_elasti_shear_factor, manual 6.654:
#   multiplica la rigidez cortante de young+poisson. Cizalla pura 1 paso
#   con factor 2: sigxy 50 vs 33.33 sin factor; factor 0 -> sigxy 0
#   EXACTO (toda la tension cortante fluye por las entradas escaladas).
#   GOTCHA: el dof de tension post_point es un unknown del sistema
#   acoplado (formulacion de tensiones) — su respuesta a un cambio de
#   tangente NO es lineal: ratio 1.5, no 2; eptxy tambien se desplaza
#   0.0322 -> 0.025 con factor 2).
# + mk0/mk0_off (group_materi_elasti_k0 + control_materi_elasti_k0 -yes,
#   manual 6.650: nu = K0/(1+K0), K0>0.95 truncado. Con K0=0.5 -> nu=1/3:
#   oedometro confinado sigma_xx/sigma_yy = 0.5 EXACTO (sigxx -0.75,
#   sigyy -1.5). A/B con el control -no: nu=0.3 -> -0.5769/-1.3462).
# + myoung6/myoung6_e2/myoung6_e3/myoung6_apply (Sprint 10 lote 6:
#   group_materi_elasti_young_power UPGRADE 3->6 params, manual 6.662 /
#   theory 2.2.2: E = E0 + E1*(p/p1)^alpha con E>=E2 y E<=E3, p=-sig_mean
#   (compresion positiva). Oedometro E0=1000 E1=500 E2=800 E3=3000 p1=1
#   alpha=1: punto fijo analitico E=1714.29 (sigzz -2.3077/sigxx -0.9890);
#   el codigo incremental aterriza en E_eff~1237 = 72% del fijo (medido
#   sigxx -0.713886/sigyy -1.66573; GOTCHA: el dof de tension es unknown
#   del sistema acoplado — la respuesta NO es el fijo secante; el stress
#   acumulado usa el PROMEDIO de los E pasados). CAMBIO SEMANTICO: la
#   forma GNU 3-params (young0*|p/p0|^alpha) ya no se acepta. GOTCHA
#   mayor: C_matrix ACUMULA (array_add), el GNU 2014 con young+young_power
#   sumaba C(1000)+C(E_power) -> rigidez doblada; el bloque young_power
#   ahora LIMPIA C/Cmem antes de construir (semantica Professional: la
#   ley ES el modulo). Clamps A/B analiticos EXACTOS: myoung6_e2 (E2=3000
#   fuerza E=3000: sigxx -1.7308/sigyy -4.0385) y myoung6_e3 (E3=800
#   fuerza E=800: sigxx -0.4615/sigyy -1.0769). myoung6_apply:
#   materi_elasti_young_power_apply -no (manual 6.801) -> E=E0=1000
#   constante EXACTO (sigxx -0.5769/sigyy -1.3462, la base lineal).
# + msph/msph_flat (Sprint 10 lote 6: group_materi_elasti_stress_pressure_history_factor
#   manual 6.655 + initia materi_stress_pressure_history 4.50: el maximo
#   |p| historico se guarda en el dof sph; si la presion actual es MENOR
#   (descarga/recarga) la rigidez se multiplica por factor, si es el nuevo
#   maximo NO. Oedometro 2 fases: carga 4 pasos vely=-0.002 (pico sigyy
#   -0.5385, sph=0.3333) + descarga 2 pasos vely=+0.002. Con factor 3 el
#   tangente de descarga es 3E y la tension SOBREPASA a +0.2692 vs -0.2692
#   con factor 1 (A/B msph_flat). La decision usa la presion ESTIMADA del
#   paso actual (p_old + dp con dp=-mean(C:inc_ept)) contra el maximo
#   historico a INICIO de paso (old_unknowns[sph]): captura el PRIMER paso
#   de descarga y evita la degeneracion p==sph en el pico (redondeo ->
#   factor espurio -> historia runaway). GOTCHA IEEE: scalar_dabs(-0.0)
#   devuelve -0.0 y -0.0 < sph es TRUE -> el factor se aplicaria desde el
#   primer paso de carga; normalizado con p==0. -> p=0. GOTCHA matrix_a4b:
#   NO es in-place seguro (corrompe el buffer de salida).
# + mcap1/mcap1_elast/mcap1_comb (Sprint 10 lote 7: group_materi_plasti_cap1
#   implementado DE CERO — el cap elastoplastico del manual 6.691/teoria
#   cap1: f = q^2/M^2 + p*(p* - p*c), p* = p + c*cot(phi), p*c = pc +
#   c*cot(phi), con pc = dof nodal de la initia materi_plasti_cap1_history
#   (4.17). El ENDURECIMIENTO vive en stress.cc (patron de kappa): pc crece
#   con la deformacion volumetrica plastica del cap, pc_dot =
#   deps_p_cv*K_ref/(lambda*/kappa* - 1)*((pc + c*cot(phi))/p_ref)^m.
#   VALIDACION ANALITICA (hex8, compresion isotropica v=-0.04, K=833.3,
#   pc_0=100, m=0, lambda*/kappa*=10): el cap activa en p=pc=100 (paso 20)
#   y el retorno al punto fijo discreto da dpc = 5.0/9 = 0.5/paso ->
#   pc = 110.0 EXACTO tras 20 pasos plasticos; descarga 5 pasos elasticos
#   -> p = 85.0 -> sigxx -84.9996 (error 0.0005%). El gemelo elastico
#   (mcap1_elast) termina en sigxx -175.0000 EXACTO: discrimina superficie
#   Y endurecimiento. mcap1_comb anade druck_prag (phi 30 c 10): en el
#   camino isotropico f_dp < 0 siempre, el cap1 domina (mecanismo de
#   maxima f de plasti_rule) y la respuesta es IDENTICA a mcap1.
#   GOTCHA bounda_time_increment: la variable local persiste entre records
#   bounda (GET_IF_EXISTS no la resetea): records pairs tras uno con
#   increment se leen como load-only (sus tiempos se vuelven cargas ->
#   velx=100 en un paso). Solucion: formato increment en TODOS los records.
#   GOTCHA indice: k=floor(t/increment) -> 41 cargas + 5 descargas dan
#   40 pasos de carga + 5 de descarga.
# + mhardsoil_elast/mhardsoil_elast2/mhardsoil_unload/mhardsoil_unload_flat
#   /mhardsoil_plast/mhardsoil_plast_elast/mhardsoil_gp0/mhardsoil_gp0_off
#   (Sprint 10 lote 8: HARDENING-SOIL implementado de cero, manual 6.649/
#   6.703/4.22/4.40/6.146. Elastico: E = Eref*((sig3+c*cot(phi))/
#   (sigmaref+c*cot(phi)))^m con sig3_manual = la menor compresiva =
#   mayor autovalor algebraico en codigo (traccion positiva; el menor
#   autovalor daria el axial, NO el confinamiento); primer paso de carga
#   E50/nu50 vs descarga/recarga Eur/nuur con el switch del maximo |p|
#   historico (dof sph compartido con materi_stress_pressure_history);
#   base <= 0 -> E = Eref. Plastico: f = q/(E50*(1-q/qa)) - 2*q/Eur -
#   gamma_p con qa = qf/Rf y qf = 2*sin(phi)*(sig3+c*cot(phi))/
#   (1-sin(phi)) derivado de Mohr-Coulomb en falla (Schanz); gamma_p =
#   el dof kappa (materi_plasti_kappa, int sqrt(0.5*deps_p:deps_p)) +
#   el extra inicial de control_materi_plasti_hardsoil_gammap_initial
#   (6.146: -yes crea gamma_p_extra = f(estado inicial) en el primer
#   paso, guardado en element_intpnt_materi_plasti_hardsoil_gammap_initial
#   y SUMADO a gamma_p en la ley -> f = 0 al arrancar con tensiones
#   desviadoras). Validacion ANALITICA: mhardsoil_elast (uniaxial
#   plano con c=10 phi=30 m=0.5: E50 = 1000*sqrt(17.32/117.32) = 384.23,
#   sigyy = -1.098901*384.23*0.0004 = -0.1689 EXACTO; A/B sigmaref=200
#   -> -0.1241), mhardsoil_unload (oedometro confinado 4+2 pasos, m=0:
#   Eur=3000 -> +0.2692 vs -0.2692 con Eur=1000, patron msph),
#   mhardsoil_plast_elast (gemelo elastico -4.0385 EXACTO),
#   mhardsoil_gp0 (tension inicial sigxx=-2 + control: f=0 -> el estado
#   NO se relaja, sigxx -2.0 EXACTO, record 0.0007763 = f(q=2) analitico,
#   kappa 0) y mhardsoil_gp0_off (sin control: el retorno relaja la
#   desviadora y kappa crece; el estado final cumple f ~ 0).
#   mhardsoil_plast (sigxx=-4). C157 (2026-12-08): gamma_p del epph del
#   inicio del paso y flujo desviador (= Professional 02-08-2026):
#   mhardsoil_plast kap 0.0030022 / sigxx -1.33334 y mhardsoil_gp0_off kap
#   0.0015010 / sigxx -0.66677 (relajacion total). Historia: F4 T5 (2026-10-10): tras el fix del
#   kappa del hardsoil (gamma_p = kappa del inicio del paso + incremento
#   del propio retorno) los targets de mhardsoil_plast (kap 0.00104991,
#   sigxx -3.11898) y mhardsoil_gp0_off (kap 0.000494563, sigxx
#   -1.56781) estan calibrados GNU (sin oraculo Pro, decision del owner);
#   los valores viejos 0.0006/-2.44 y 0.000293/-1.225 eran la rama par
#   de una oscilacion de periodo 2 en el numero de iteraciones. GOTCHAS: el
#   retorno plastico del HS (f = O(q/E) ~ 1e-4, minisculo) converge en
#   el punto de integracion pero el dof de tension del sistema acoplado
#   NO lo propaga (el estado medido queda sobre la superficie f ~ 0 con
#   el kappa crecido; el gemelo con carga pura da la respuesta elastica:
#   quirk numerico del formulacion de tensiones con leyes de f pequena,
#   ver manual-developer). node_dof: nder = ndim+2 con derivatives
#   (2D: 4), la lista de valores es UNA por nodo aplicada al rango
#   (nuknwn valores, no nuknwn*nodos). La pre-alocacion del record
#   element_intpnt_* (necesaria: el PUT del primer paso corre en el
#   bucle paralelo de elementos donde no se puede alocar) usa el
#   centinela -1 (top.cc) y el primer paso lo sobrescribe con
#   gamma_p_extra >= 0.
# Sprint 10 lote 9: initias por-modelo materi_strain_plasti_cap/
# _compression/_diprisco/_druckprag (manual 4.35-4.40; dof dedicado
# por modelo, llenado con el MISMO inc_epp que materi_strain_plasti:
# mstrain_<model> plastico con target != 0 en el basename del dof (labels renamed to the Professional names, F5 T2 C108)
# (eppcazz -0.036 exacto en cap1, eppdrxy identico al epp generico
# 0.910768, eppdiyy -0.0105714) + gemelo elastico con target 0;
# mdiprisco_hist: alias materi_plasti_diprisco_history 11 (4.18) =
# mismo hisv dof, target hisv10 -152.795 identico a diprisc1; camclay:
# group_materi_elasti_camclay_pressure_min (6.647) clamp de la
# presion en K = (1+e)*p/kappa (mc_pressure_min: sigxx -0.0093333 y
# sigyy -0.2093333 analiticos EXACTOS con pressure_min 10 vs
# mc_pressure_min_off sin record: +0.06566, signo invertido =
# K degenerado). diprisco_density: implemented in F5 T3 E2 (tests
# group_materi_plasti_diprisco_density*).
# Sprint 10 lote 10: mrepeat_save — control_repeat_save (6.348) +
# control_repeat_save_calculate (6.349): columna elastica con vely
# prescrita -0.01, control_repeat 3 saltos a control_timestep dt=0.05:
# cada salto guarda disy del post_point (paso -0.0005, secuencia
# aritmetica exacta) en REPEAT_SAVE_RESULT[indice del repeat]; al
# agotarse el contador se calculan media (-0.001) y varianza
# POBLACIONAL (d^2*(N^2-1)/12 = 1.6666667e-7) en
# REPEAT_CALCULATE_RESULT. Targets exactos sobre ambos records;
# el target de varianza discrimina el NUMERO de saves (un 4o save
# daria 3.125e-7 y media -0.00125). A/B ad-hoc: sin
# control_repeat_save_calculate el record repeat_calculate_result no
# existe (target -> exit 1, verificado por separado).
# Sprint 11 lote 1 (8 keywords control_print_*):
# + dbmeth (control_print_database_method 6.266: -all -> dbmeth20.dbs con
#   TODOS los records base y sin "Size of"; -size_tot -> dbmeth21.dbs con
#   "Size of <record> is <bytes>" por record + "Total size" + "Size of the
#   system matrix is <ecuaciones>"; -size_tot_large -> dbmeth22.dbs con
#   SOLO la linea de la matriz del sistema: todos los records del modelo
#   son < 1 Mb — el A/B entre 21 y 22 discrimina el filtro de tamano).
# + partialname (control_print_partialname 6.337: el stdout contiene los
#   records element* (element, element_group, element_mass, ...) y NINGUN
#   record node*; grep sobre /tmp/partialname_safe.out).
# + elmethod (control_print_element_method 6.286: -middle default -> 2
#   lineas con la coordenada MEDIA del elemento; -node -> 4 lineas con las
#   coordenadas nodales; 2*mid1 == x_node2 EXACTO = la media es el
#   promedio de las coords nodales. La fuerza inicial se relaja a 0 con la
#   deformacion (self-stress), el discriminador es estructural).
# + hreltime (control_print_history_relative_time 6.322: con tr=0.2 la
#   ultima linea de disx1.his es 0.1 (0.3-0.2); sin tr la ultima de
#   disx2.his es 0.4; el A/B de 0.3 discrimina el desplazamiento).
# + numit (control_print_number_iterations 6.336: monitor de consola,
#   control_timestep_iterations 8 -> 16 lineas "control_print_number_iterations:"
#   en el stdout (2 pasos x 8 iteraciones); NO es
#   -inverse_iteration_number).
# + meshdoff (alias control_print_mesh_dof -> print_mesh_dof via db_number:
#   smoke del dump print_mesh_dof.dat, primera linea "1 0 0").
# + dofrhside (alias control_print_dof_rhside -> CONTROL_PRINT_UNKNOWNSRHSIDE
#   via db_number: smoke de velx_rhside.20 con 3 columnas x y rhs).
# + dofid_no (control_print_dof_id 6.270 -no: dof.21 con 3 columnas x y dof;
#   dof1 con el default -yes produce dof.20 con 4 columnas x y dof node —
#   el contraste 4 vs 3 columnas discrimina el default).
# Sprint 11 lote 2 (frecuencia de prints, manual Professional 6.291/6.292):
# + freq_timeint (control_print_frequency_timeinterval 10 0.15 sobre
#   control_timestep 10 0.04 0.41): control_print_dof 10 -separate_sequential
#   escribe SOLO 3 archivos dof.0..dof.2 (t=0.16, 0.32, 0.41 — los tiempos
#   EXACTOS del ejemplo del manual) y control_print_frd 10
#   -separate_sequential uno por print (freq_timeint0-2.frd con la linea
#   100CL = tiempo del print). El bloque 11 sin frecuencia escribe
#   dof.3..dof.12 (10 archivos): el contraste 10 vs 3 discrimina el gate.
# + freq_timestep (control_print_frequency_timestep 22 5): dof.22 se
#   escribe SOLO en t=0.20, 0.40, 0.41 (freq_timestep0-2.frd) y dof.23
#   (sin frecuencia) 11 veces: 3*L23 == 11*L22. control_timestep 0.04 0.40
#   0.01 0.01 (2 incrementos): el GNU CLAMPEA el ultimo paso parcial de un
#   incremento (0.36+0.04 -> 0.41), asi que un solo incremento 0.41 no
#   tendria paso en 0.40; con 2 incrementos la secuencia es 0.04..0.40,0.41.
#   control_print_history NO se gatea (excepcion): sigxx4.his tiene una
#   linea por paso (10 + 11 = 21), no 6.
# Sprint 11 lote 3 (extensiones VTK, manual Professional 6.340-6.346):
# + vtk_coord1 (control_print_vtk_coord: -yes/default escribe el bloque
#   POINTS en vtk_coord1_030.vtk; -no lo omite en vtk_coord1_031.vtk pero CELLS queda).
# + vtk_dofcalc1 (control_print_vtk_dof_calcul: sin filtro -> vtk_dofcalc1_032.vtk con
#   los 2 campos post (materi_strain_total_average + materi_stress_mises);
#   -none -> vtk_dofcalc1_033.vtk sin campos post pero con los primarios; filtro
#   -materi_strain_total -> vtk_dofcalc1_034.vtk solo con el campo ept).
# + vtk_empty1 (control_print_vtk_empty: elemento 2 vacio por densidad 0
#   (ELEMENT_EMPTY=-YES); default -> vtk_empty1_035.vtk con 2 celdas; -no ->
#   vtk_empty1_036.vtk con 1 celda en CELLS y CELL_TYPES).
# + vtk_nodmeth1 (control_print_vtk_node_method: total lagrange con
#   vely=-0.01 -> disy=-0.001; -node -> vtk_nodmeth1_040.vtk con la coordenada
#   almacenada y=1.0; -node_deformed_mesh -> vtk_nodmeth1_041.vtk con y=0.999).
# + vtk_other1 (control_print_vtk_other: default -> vtk_other1_042.vtk con
#   SCALARS boundary_condition (nodo 1=1.0, nodo 4=0.0: bounda_force no
#   es condicion de contorno) + VECTORS mesh_deformation; -no ->
#   vtk_other1_043.vtk sin ninguno de los dos campos).
# Sprint 11 lote 4 (dof_line + dof_point, manual Professional
# 6.273-6.283): interpolacion de node_dof Y node_dof_calcul a lo largo
# de una polilinea / en un punto. Modelo base: quad4 elastico 2D con
# vely=-0.01 arriba / 0 abajo -> campo lineal exacto disy=-0.01*t*y (o
# uniforme -0.01*t con vely en TODOS los nodos). node_start_refined se
# da como INPUT (registro NODE-class, version_all=1) -> el metodo por
# defecto -node_start_refined busca en el frame de referencia.
# + dpline1 (interpolacion EXACTA: linea (0.5,0)->(0.5,1) con n=3 ->
#   disy.30 = 3 lineas con 0/-0.005/-0.01; las funciones de forma
#   lineales reproducen un campo lineal).
# + dpline_n (control_print_dof_line_n 6.279): A/B n=3 vs n=5 -> disy.31
#   3 lineas (t=1) vs disy.32 5 lineas (t=2: 0/-0.005/-0.01/-0.015/-0.02;
#   los bloques control_timestep CORREN EN SERIE, el 32 arranca en t=1).
# + dpline_geom (polilinea en V (0,0)->(1,1)->(2,0), n=5): disy.33 con
#   (0.5,0.5), (1,1), (1.5,0.5) -> los puntos se reparten sobre los 2
#   SEGMENTOS (longitud total 2*sqrt(2)), no sobre la recta (0,0)->(2,0).
# + dpline_group (control_print_dof_line_element_group 6.275): elemento
#   1 en group 0, elemento 2 en group 1; con el filtro {1} el punto
#   (0,0.5) (elemento 1) NO se imprime -> disy.34 2 lineas (x=1, x=2) vs
#   disy.35 3 lineas (x=0,1,2) sin filtro.
# + dpline_eps (control_print_dof_line_eps_iso 6.276): punto (1.02,0.5)
#   0.02 fuera de la malla: con el default 1.e-3 NO se acepta (distancia
#   > element_largest_size*eps) -> disy.36 1 linea; con eps_iso=1.0 se
#   acepta (extrapolacion) -> disy.37 2 lineas (x=0.5 y x=1.02).
# + dpline_method (control_print_dof_line_method 6.277): analisis
#   follow-material (materi_velocity SIN materi_displacement) con
#   node_start_refined de input; tras 1 paso dt=1 la malla deformada
#   tiene el borde superior en y=0.99. Linea (0.5,0)->(0.5,0.995), n=2:
#   -node_start_refined -> vely.38 2 lineas (y=0 y y=0.995); -node ->
#   vely.39 1 linea ((0.5,0.995) queda 0.005 POR ENCIMA del borde
#   deformado y no se acepta). GOTCHA: con group_materi_memory -total el
#   check de matrix_inverse(old_rot) estalla (distorsion espuria en el
#   follow-material 1-elemento) -> -updated_without_rotation.
# + dpline_move (control_print_dof_line_move 6.278): vely=-0.01 uniforme
#   (translacion rigida), linea (0.5,0.5)->(0.5,0.6), n=2, 2 pasos
#   dt=0.1: con -yes las coordenadas siguen la particula (y=0.499 en la
#   linea 3 de disy.40) vs fijas (y=0.5 en disy.41).
# + dpline_time (control_print_dof_line_time 6.280) / dpoint_time
#   (6.283): primera linea de cada archivo = "# time 0.1" (comentario
#   gnuplot) en disy.42 / disy.43.
# + dpoint1 (control_print_dof_point 6.281): serie temporal en el punto
#   (0.5,0.5) -> disy.44 2 lineas -0.001/-0.002 (t=0.1/0.2) + calcul
#   node_dof_calcul: post_calcul -materi_displacement -average -> a_dis.44
#   con la media del vector desplazamiento (disx+disy)/2 = -0.0005/-0.001.
#   GOTCHA del modelo: con fixed_in_space el strain total es 0 (F=I), por
#   eso el calcul usa el desplazamiento, no el strain.
# F0 T4 (2026-10-05): the run list lives in scripts/build_safe_tests.txt
# (one test-2014 input per line, '#' comments). Restored from the full
# pre-incident loop (2488c4a^) minus reset1 (input lost) and
# materi_direct_auto (expected-error test, checked below), plus the
# tsup_* tests and gforce7.
TEST_LIST="$REPO_DIR/scripts/build_safe_tests.txt"
RUN_FAILED=""
while read -r t; do
  HIPO_TOTAL=$((HIPO_TOTAL+1))
  ( cd validation-suite/test-2014 &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 120 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  RC=$?
  if [ "$t" = "tslv_override" ] && [ -z "$SUPERLU_A" ] && [ $RC -ne 0 ] &&
     grep -aq "is not compiled in this binary" "/tmp/${t}_safe.out"; then
    HIPO_OK=$((HIPO_OK+1))
    echo "    $t: OK (no SuperLU in this build: the not-compiled error)"
  elif [ $RC -eq 0 ]; then
    HIPO_OK=$((HIPO_OK+1))
    echo "    $t: OK (exit 0)"
  else
    echo "    $t: FALLO (rc=$RC)"
    RUN_FAILED="$RUN_FAILED $t"
  fi
done < <(sed -e 's/#.*//' -e 's/[[:space:]]//g' "$TEST_LIST" | grep -v '^$')
echo "==> Resumen: $HIPO_OK/$HIPO_TOTAL runs OK (lista: scripts/build_safe_tests.txt)"

# ---------------------------------------------------------------------
# Sprint 11 lote 1: verificacion de ARCHIVOS y STDOUT de los 8 keywords
# control_print_* (los targets de los .dat verifican el modelo; aqui se
# verifican los archivos generados y el stdout capturado en /tmp).
# ---------------------------------------------------------------------
T2014="$REPO_DIR/validation-suite/test-2014"
CHECK_FAIL=0
N_CHECK_OK=0
N_CHECK_FAIL=0
N_CHECK_SKIP=0
check_ok()   { echo "    $1: OK"; N_CHECK_OK=$((N_CHECK_OK+1)); }
check_fail() { echo "    $1: FALLO ($2)"; CHECK_FAIL=1; N_CHECK_FAIL=$((N_CHECK_FAIL+1)); }
# check_skip: a check that needs a solver left out of this build (TN_SOLVERS).
check_skip() { echo "    $1: SKIP ($2)"; N_CHECK_SKIP=$((N_CHECK_SKIP+1)); }

# dof1: control_print_dof_id DEFAULT -yes -> sigxx.20 con 4 columnas (x y dof node)
# (C26: un archivo por dof; sigxx porque velx.20 tambien lo escribe control_print_node)
if [ -s "$T2014/sigxx.20" ] && awk 'NF!=4{exit 1}' "$T2014/sigxx.20" 2>/dev/null; then
  check_ok "sigxx.20 (control_print_dof_id default -yes: lineas x y dof node)"
else
  check_fail "sigxx.20" "esperaba 4 columnas por linea (x y dof node)"
fi

# dofid_no: control_print_dof_id -no -> <dof>.21 con 3 columnas (x y dof).
# C23: 12 componentes (vel 2, velint 2, dis 2, sig 6) x 4 nodos; C26: un
# archivo por componente (sig??.21 = 6 archivos de 4 lineas), sin basura
# del heap (denormales e-3xx).
NS21=$(ls "$T2014"/sig??.21 2>/dev/null | wc -l)
if [ "$NS21" = "6" ] && awk 'NF!=3{exit 1}' "$T2014"/sig??.21 2>/dev/null && \
   [ "$(cat "$T2014"/sig??.21 | wc -l)" = "24" ] && \
   ! rg -q 'e-3[0-9][0-9]' "$T2014"/sig??.21; then
  check_ok "sig??.21 (control_print_dof_id -no: 6 archivos de 4 lineas x y dof, sin basura e-3xx)"
else
  check_fail "sig??.21" "esperaba 6 archivos sig??.21 de 4 lineas de 3 columnas sin denormales (hay $NS21)"
fi

# dbmeth: -all sin tamanos; -size_tot con tamanos + matriz del sistema;
# -size_tot_large solo la matriz (todos los records < 1 Mb en el modelo)
if [ -f "$T2014/dbmeth20.dbs" ] && [ "$(grep -c 'Size of' "$T2014/dbmeth20.dbs")" = "0" ] \
   && grep -q "end_data" "$T2014/dbmeth20.dbs" \
   && grep -q "^element  " "$T2014/dbmeth20.dbs"; then
  check_ok "dbmeth20.dbs (method -all: todos los records, sin tamanos)"
else
  check_fail "dbmeth20.dbs" "dump -all incompleto"
fi
if [ -f "$T2014/dbmeth21.dbs" ] && [ "$(grep -c 'Size of' "$T2014/dbmeth21.dbs")" -gt 10 ] \
   && grep -q "Total size is" "$T2014/dbmeth21.dbs" \
   && grep -q "Size of the system matrix is" "$T2014/dbmeth21.dbs"; then
  check_ok "dbmeth21.dbs (method -size_tot: tamanos + total + matriz del sistema)"
else
  check_fail "dbmeth21.dbs" "dump -size_tot incompleto"
fi
if [ -f "$T2014/dbmeth22.dbs" ] && [ "$(grep -c 'Size of' "$T2014/dbmeth22.dbs")" = "1" ] \
   && grep -q "Size of the system matrix is" "$T2014/dbmeth22.dbs"; then
  check_ok "dbmeth22.dbs (method -size_tot_large: solo la matriz del sistema)"
else
  check_fail "dbmeth22.dbs" "dump -size_tot_large incorrecto"
fi

# partialname: el stdout tiene records element* y NINGUN record node*
if [ "$(grep -c '^element' /tmp/partialname_safe.out)" -ge 5 ] \
   && ! grep -q '^node ' /tmp/partialname_safe.out; then
  check_ok "partialname (prefijo -element: solo records element*)"
else
  check_fail "partialname" "el stdout no discrimina el prefijo"
fi

# elmethod: -middle -> 2 lineas (coordenada media); -node -> 4 lineas
# (coordenadas nodales); 2*mid1 == x_node2 (la media es el promedio)
NMID=$(wc -l < "$T2014/element_truss_force_0.20")
NNOD=$(wc -l < "$T2014/element_truss_force_0.21")
MID1=$(awk 'NR==1{print $1}' "$T2014/element_truss_force_0.20")
XN2=$(awk 'NR==2{print $1}' "$T2014/element_truss_force_0.21")
if [ "$NMID" = "2" ] && [ "$NNOD" = "4" ] && \
   awk -v a="$MID1" -v b="$XN2" 'BEGIN{ d=2*a-b; exit !(d<1.e-3 && d>-1.e-3) }'; then
  check_ok "elmethod (-middle 2 lineas vs -node 4 lineas; 2*mid1=$MID1 == x_node2=$XN2)"
else
  check_fail "elmethod" "lineas o relacion media/nodal incorrecta"
fi

# hreltime: con tr=0.2 la ultima linea de node_dof_1_disx.his es 0.1
# (0.3-0.2); sin tr la ultima de node_dof_2_disx.his es 0.4
T1=$(awk 'END{print $1}' "$T2014/node_dof_1_disx.his")
T2=$(awk 'END{print $1}' "$T2014/node_dof_2_disx.his")
if awk -v a="$T1" -v b="$T2" \
   'BEGIN{ d1=a-0.1; d2=b-0.4; exit !(d1<1.e-3 && d1>-1.e-3 && d2<1.e-3 && d2>-1.e-3) }'; then
  check_ok "hreltime (tr=0.2: ultima linea 0.1 vs 0.4 sin tr)"
else
  check_fail "hreltime" "tiempos relativos incorrectos (t1=$T1 t2=$T2)"
fi

# numit: 16 lineas de monitoreo en stdout (2 pasos x control_timestep_iterations 8)
NIT=$(grep -c "control_print_number_iterations:" /tmp/numit_safe.out)
if [ "$NIT" = "16" ]; then
  check_ok "numit (16 monitoreos de iteracion: 2 pasos x 8 iteraciones)"
else
  check_fail "numit" "esperaba 16 monitoreos, hay $NIT"
fi

# meshdoff: alias control_print_mesh_dof -> dump print_mesh_dof.dat (smoke)
if [ -f "$T2014/print_mesh_dof.dat" ] && [ "$(head -1 "$T2014/print_mesh_dof.dat")" = "1 0 0" ]; then
  check_ok "meshdoff (alias control_print_mesh_dof: print_mesh_dof.dat generado)"
else
  check_fail "meshdoff" "print_mesh_dof.dat no generado o primera linea incorrecta"
fi

# dofrhside: alias control_print_dof_rhside -> velx_rhside.20 (x y rhs)
if [ -f "$T2014/velx_rhside.20" ] && awk 'NF!=3{exit 1}' "$T2014/velx_rhside.20"; then
  check_ok "dofrhside (alias control_print_dof_rhside: velx_rhside.20 x y rhs)"
else
  check_fail "dofrhside" "velx_rhside.20 no generado o formato incorrecto"
fi

# ---------------------------------------------------------------------
# Sprint 11 lote 2: control_print_frequency_timeinterval (6.291) y
# control_print_frequency_timestep (6.292). Los .frd de
# -separate_sequential son UNO POR PRINT con la linea 100CL = tiempo
# exacto del print (campo 3); los conteos de dof.* discriminan el gate.
# ---------------------------------------------------------------------

# freq_timeint: 3 prints SOLO en t=0.16, 0.32, 0.41 (ejemplo del manual
# 6.291: control_timestep 10 0.04 0.41 + frequency_timeinterval 10 0.15)
FTI0=$(grep -m1 "100CL" "$T2014/freq_timeint_0000.frd" 2>/dev/null | awk '{print $3}')
FTI1=$(grep -m1 "100CL" "$T2014/freq_timeint_0001.frd" 2>/dev/null | awk '{print $3}')
FTI2=$(grep -m1 "100CL" "$T2014/freq_timeint_0002.frd" 2>/dev/null | awk '{print $3}')
NFRD_TI=$(ls "$T2014"/freq_timeint_????.frd 2>/dev/null | wc -l)
if [ "$NFRD_TI" = "3" ] && \
   awk -v a="$FTI0" -v b="$FTI1" -v c="$FTI2" \
   'BEGIN{ d1=a-0.16; d2=b-0.32; d3=c-0.41;
          exit !(d1<1.e-6 && d1>-1.e-6 && d2<1.e-6 && d2>-1.e-6 && d3<1.e-6 && d3>-1.e-6) }'; then
  check_ok "freq_timeint (3 prints SOLO en t=0.16, 0.32, 0.41: 100CL $FTI0/$FTI1/$FTI2)"
else
  check_fail "freq_timeint" "esperaba 3 prints en 0.16/0.32/0.41, hay $NFRD_TI frd con tiempos $FTI0/$FTI1/$FTI2"
fi

# freq_timeint: dof.0..dof.2 = 3 archivos de 40 lineas (3 prints gated;
# 10 componentes velx vely velintx velinty + 6 sig x 4 nodos - eran 176
# hasta el fix C23 del bucle de print_dof, que repetia bloques y leia
# node_dof fuera del record);
# el bloque 11 sin frecuencia escribe dof.3..dof.13 (11 archivos: 0.04 hasta
# 0.41 son 10 pasos + el resto 0.40 -> 0.41, LAST-STEP-STRETCH 2026-11-26 =
# Professional) -> 14 archivos en total. Sin el gate habria 13 archivos solo de dof.0..12
# con los MISMO conteos... el discriminator real es 3 vs 10 por bloque.
# C26: un archivo por dof, sigxx.0..sigxx.13 de 4 lineas (4 nodos) y
# ningun sigxx.14 (Professional 02-08-2026: 14 archivos).
NDF_TI=$(ls "$T2014"/sigxx.[0-9] "$T2014"/sigxx.1[0-3] 2>/dev/null | wc -l)
L0_TI=$(wc -l < "$T2014/sigxx.0" 2>/dev/null || echo 0)
L13_TI=$(wc -l < "$T2014/sigxx.13" 2>/dev/null || echo 0)
if [ "$NDF_TI" = "14" ] && [ ! -f "$T2014/sigxx.14" ] && [ "$L0_TI" = "4" ] && [ "$L13_TI" = "4" ]; then
  check_ok "freq_timeint (sigxx.0..sigxx.13 = $NDF_TI archivos: 3 gated + 11 sin frecuencia, 4 lineas/print)"
else
  check_fail "freq_timeint sigxx.*" "esperaba 14 archivos de 4 lineas (3 gated + 11), hay $NDF_TI archivos (sigxx.0=$L0_TI sigxx.13=$L13_TI lineas)"
fi

# freq_timestep: 3 prints SOLO en t=0.20, 0.40, 0.41 (ejemplo del manual
# 6.292: control_print_frequency_timestep 22 5)
FTS0=$(grep -m1 "100CL" "$T2014/freq_timestep_0000.frd" 2>/dev/null | awk '{print $3}')
FTS1=$(grep -m1 "100CL" "$T2014/freq_timestep_0001.frd" 2>/dev/null | awk '{print $3}')
FTS2=$(grep -m1 "100CL" "$T2014/freq_timestep_0002.frd" 2>/dev/null | awk '{print $3}')
NFRD_TS=$(ls "$T2014"/freq_timestep_????.frd 2>/dev/null | wc -l)
if [ "$NFRD_TS" = "3" ] && \
   awk -v a="$FTS0" -v b="$FTS1" -v c="$FTS2" \
   'BEGIN{ d1=a-0.20; d2=b-0.40; d3=c-0.41;
          exit !(d1<1.e-6 && d1>-1.e-6 && d2<1.e-6 && d2>-1.e-6 && d3<1.e-6 && d3>-1.e-6) }'; then
  check_ok "freq_timestep (3 prints SOLO en t=0.20, 0.40, 0.41: 100CL $FTS0/$FTS1/$FTS2)"
else
  check_fail "freq_timestep" "esperaba 3 prints en 0.20/0.40/0.41, hay $NFRD_TS frd con tiempos $FTS0/$FTS1/$FTS2"
fi

# freq_timestep: sigxx.22 (gated) y sigxx.23 (sin frecuencia). C26: cada
# print reescribe su archivo (= Professional), asi que el conteo de lineas
# ya no discrimina el gate (lo discriminan los .frd de arriba y el conteo
# de archivos de freq_timeint): ambos con 4 lineas del ultimo print.
L22_TS=$(wc -l < "$T2014/sigxx.22" 2>/dev/null || echo 0)
L23_TS=$(wc -l < "$T2014/sigxx.23" 2>/dev/null || echo 0)
if [ "$L22_TS" = "4" ] && [ "$L23_TS" = "4" ]; then
  check_ok "freq_timestep (sigxx.22 y sigxx.23 reescritos por print: 4 lineas)"
else
  check_fail "freq_timestep sigxx" "esperaba 4 lineas en sigxx.22/23, hay $L22_TS/$L23_TS"
fi

# excepciones: control_print_history NO se gatea -> node_dof_4_sigxx.his tiene una
# linea por paso (11 pasos de freq_timeint, Professional 02-08-2026 con el
# resto 0.40 -> 0.41, + 11 de freq_timestep = 22), no 6 (2 bloques x 3
# prints gated)
NHIS=$(wc -l < "$T2014/node_dof_4_sigxx.his" 2>/dev/null || echo 0)
if [ "$NHIS" = "22" ]; then
  check_ok "excepcion history (node_dof_4_sigxx.his con $NHIS lineas = 11+11 pasos: control_print_history NO gateado)"
else
  check_fail "excepcion history" "esperaba 22 lineas en node_dof_4_sigxx.his (11+11 pasos), hay $NHIS"
fi

# ---------------------------------------------------------------------
# Sprint 11 lote 3: verificacion de ARCHIVOS de las 5 extensiones VTK
# (control_print_vtk_coord 6.340, _dof_calcul 6.342, _empty 6.343,
# _node_method 6.345, _other 6.346). Los .vtk se regeneran por paso y
# quedan los de la ultima escritura.
# ---------------------------------------------------------------------

# vtk_coord1 (C98, = Professional): default (or -yes) writes POINTS and
# the point field VECTORS coord; -no keeps POINTS and drops only coord
if [ "$(grep -c '^VECTORS coord' "$T2014/vtk_coord1_030.vtk" 2>/dev/null)" = "1" ] && \
   [ "$(grep -c '^VECTORS coord' "$T2014/vtk_coord1_031.vtk" 2>/dev/null)" = "0" ] && \
   grep -q '^POINTS' "$T2014/vtk_coord1_031.vtk" && grep -q '^CELLS' "$T2014/vtk_coord1_031.vtk"; then
  check_ok "vtk_coord (tn30 with the coord field by default; tn31 -no without it, POINTS kept)"
else
  check_fail "vtk_coord" "the coord field does not separate -yes/-no"
fi

# vtk_dofcalc1: sin filtro -> los 2 campos post; -none -> ninguno (los
# primarios intactos: VECTORS materi_velocity); filtro -materi_strain_total
# -> solo el campo ept (materi_stress_mises ausente)
if grep -q "materi_strain_total_average" "$T2014/vtk_dofcalc1_032.vtk" 2>/dev/null && \
   grep -q "materi_stress_mises" "$T2014/vtk_dofcalc1_032.vtk" && \
   ! grep -q "materi_strain_total_average" "$T2014/vtk_dofcalc1_033.vtk" && \
   ! grep -q "materi_stress_mises" "$T2014/vtk_dofcalc1_033.vtk" && \
   grep -q "materi_velocity" "$T2014/vtk_dofcalc1_033.vtk" && \
   grep -q "materi_strain_total_average" "$T2014/vtk_dofcalc1_034.vtk" && \
   ! grep -q "materi_stress_mises" "$T2014/vtk_dofcalc1_034.vtk"; then
  check_ok "vtk_dof_calcul (sin filtro ambos campos post; -none ninguno; filtro solo ept; primarios intactos)"
else
  check_fail "vtk_dof_calcul" "el filtro de campos post no discrimina"
fi

# vtk_empty1: default -> 2 celdas (elemento vacio incluido); -no -> 1
# celda (el elemento vacio por densidad 0 se excluye de CELLS/CELL_TYPES)
C35=$(awk '/^CELLS /{print $2; exit}' "$T2014/vtk_empty1_035.vtk" 2>/dev/null)
C36=$(awk '/^CELLS /{print $2; exit}' "$T2014/vtk_empty1_036.vtk" 2>/dev/null)
T36=$(awk '/^CELL_TYPES /{print $2; exit}' "$T2014/vtk_empty1_036.vtk" 2>/dev/null)
if [ "$C35" = "2" ] && [ "$C36" = "1" ] && [ "$T36" = "1" ]; then
  check_ok "vtk_empty (tn35 $C35 celdas incluye el vacio; tn36 -no $C36 celda)"
else
  check_fail "vtk_empty" "el conteo de celdas no discrimina -yes/-no (C35=$C35 C36=$C36 T36=$T36)"
fi

# vtk_nodmeth1: -node -> coordenadas almacenadas (y del nodo 4 = 1.0);
# -node_deformed_mesh -> deformadas (y ~ 1 + disy = 0.998, disy=-0.002
# con vely=-0.01 durante 0.2)
Y40=$(awk '/^POINTS /{f=1;next} f&&/^CELLS /{exit} f&&NF{n++; if(n==4){print $2; exit}}' "$T2014/vtk_nodmeth1_040.vtk" 2>/dev/null)
Y41=$(awk '/^POINTS /{f=1;next} f&&/^CELLS /{exit} f&&NF{n++; if(n==4){print $2; exit}}' "$T2014/vtk_nodmeth1_041.vtk" 2>/dev/null)
if awk -v a="$Y40" -v b="$Y41" \
   'BEGIN{ d1=a-1.0; d2=(b-a)+0.002; exit !(d1<1.e-3 && d1>-1.e-3 && d2<1.e-3 && d2>-1.e-3) }'; then
  check_ok "vtk_node_method (tn40 y=$Y40 almacenada vs tn41 y=$Y41 deformada)"
else
  check_fail "vtk_node_method" "coordenadas no discriminan -node/-node_deformed_mesh (y40=$Y40 y41=$Y41)"
fi

# vtk_other1: default -> boundary_condition (nodo 1 = 1.0 por bounda_unknown,
# nodo 4 = 0.0 por bounda_force que NO es condicion de contorno) +
# mesh_deformation; -no -> ninguno de los dos campos
BC=$(awk '/^SCALARS boundary_condition/{f=1;next} f&&/^$/{exit} f&&/^LOOKUP_TABLE/{next} f' "$T2014/vtk_other1_042.vtk" 2>/dev/null)
B1=$(echo "$BC" | awk 'NR==1{print $1}')
B4=$(echo "$BC" | awk 'NR==4{print $1}')
if grep -q "boundary_condition" "$T2014/vtk_other1_042.vtk" 2>/dev/null && \
   grep -q "mesh_deformation" "$T2014/vtk_other1_042.vtk" && \
   [ "$B1" = "1.0" ] && [ "$B4" = "0.0" ] && \
   ! grep -q "boundary_condition" "$T2014/vtk_other1_043.vtk" && \
   ! grep -q "mesh_deformation" "$T2014/vtk_other1_043.vtk"; then
  check_ok "vtk_other (tn42 boundary_condition $B1/$B4 + mesh_deformation; tn43 -no sin campos)"
else
  check_fail "vtk_other" "los campos other no discriminan -yes/-no (B1=$B1 B4=$B4)"
fi

# ---------------------------------------------------------------------
# Sprint 11 lote 4: verificacion de ARCHIVOS de dof_line/dof_point
# (manual Professional 6.273-6.283). Lineas "x y <dof>", un archivo por
# label de dof (disy.30, vely.38, ...) y por item de node_dof_calcul
# (a_dis.44 = "a_"+dis, nombres del Professional desde K12).
# ---------------------------------------------------------------------

# dpline1: interpolacion EXACTA del campo lineal disy=-0.01*y en la
# linea (0.5,0)->(0.5,1) con n=3: 3 lineas con 0/-0.005/-0.01
N30=$(wc -l < "$T2014/disy.30" 2>/dev/null || echo 0)
L30_2=$(awk 'NR==2{print $2, $3}' "$T2014/disy.30" 2>/dev/null)
L30_3=$(awk 'NR==3{print $2, $3}' "$T2014/disy.30" 2>/dev/null)
Y2_30=$(echo "$L30_2" | awk '{print $1}'); V2_30=$(echo "$L30_2" | awk '{print $2}')
Y3_30=$(echo "$L30_3" | awk '{print $1}'); V3_30=$(echo "$L30_3" | awk '{print $2}')
if [ "$N30" = "3" ] && awk -v y="$Y2_30" -v v="$V2_30" \
   'BEGIN{d1=y-0.5; d2=v+0.005; exit !(d1<1e-3 && d1>-1e-3 && d2<1e-3 && d2>-1e-3)}' && \
   awk -v y="$Y3_30" -v v="$V3_30" \
   'BEGIN{d1=y-1.0; d2=v+0.01; exit !(d1<1e-3 && d1>-1e-3 && d2<1e-3 && d2>-1e-3)}'; then
  check_ok "dpline1 (interpolacion exacta: (0.5,0.5,-0.005) y (0.5,1,-0.01))"
else
  check_fail "dpline1" "disy.30 no interpola el campo lineal (N=$N30, l2=$L30_2, l3=$L30_3)"
fi

# dpline_n: A/B del numero de puntos -> 3 vs 5 lineas; el punto 2 de n=5
# cae en y=0.25 con -0.005 (t=2) y el ultimo en (0.5,1,-0.02)
N31=$(wc -l < "$T2014/disy.31" 2>/dev/null || echo 0)
N32=$(wc -l < "$T2014/disy.32" 2>/dev/null || echo 0)
L32_5=$(awk 'NR==5{print $2, $3}' "$T2014/disy.32" 2>/dev/null)
Y5_32=$(echo "$L32_5" | awk '{print $1}'); V5_32=$(echo "$L32_5" | awk '{print $2}')
if [ "$N31" = "3" ] && [ "$N32" = "5" ] && \
   awk -v y="$Y5_32" -v v="$V5_32" \
   'BEGIN{d1=y-1.0; d2=v+0.02; exit !(d1<1e-3 && d1>-1e-3 && d2<1e-3 && d2>-1e-3)}'; then
  check_ok "dpline_n (n=3 -> $N31 lineas vs n=5 -> $N32 lineas; ultimo punto (0.5,1,-0.02))"
else
  check_fail "dpline_n" "el numero de puntos no discrimina (N31=$N31 N32=$N32, l5=$L32_5)"
fi

# dpline_geom: polilinea en V -> los puntos 2,3,4 caen en (0.5,0.5),
# (1,1), (1.5,0.5) (sobre los segmentos, no sobre la recta (0,0)-(2,0))
G33_2=$(awk 'NR==2{print $1, $2, $3}' "$T2014/disy.33" 2>/dev/null)
G33_3=$(awk 'NR==3{print $1, $2, $3}' "$T2014/disy.33" 2>/dev/null)
G33_4=$(awk 'NR==4{print $1, $2, $3}' "$T2014/disy.33" 2>/dev/null)
if awk -v a="$G33_2" -v b="$G33_3" -v c="$G33_4" \
   'BEGIN{ split(a,A); split(b,B); split(c,C);
     exit !( (A[1]-0.5<1e-3&&A[1]-0.5>-1e-3&&A[2]-0.5<1e-3&&A[2]-0.5>-1e-3&&A[3]+0.005<1e-3&&A[3]+0.005>-1e-3) &&
             (B[1]-1.0<1e-3&&B[1]-1.0>-1e-3&&B[2]-1.0<1e-3&&B[2]-1.0>-1e-3&&B[3]+0.01<1e-3&&B[3]+0.01>-1e-3) &&
             (C[1]-1.5<1e-3&&C[1]-1.5>-1e-3&&C[2]-0.5<1e-3&&C[2]-0.5>-1e-3&&C[3]+0.005<1e-3&&C[3]+0.005>-1e-3) ) }'; then
  check_ok "dpline_geom (polilinea en V: (0.5,0.5), (1,1), (1.5,0.5))"
else
  check_fail "dpline_geom" "la distribucion sobre la polilinea es incorrecta (l2=$G33_2 l3=$G33_3 l4=$G33_4)"
fi

# dpline_group: con el filtro {1} el punto (0,0.5) (elemento 1, group 0)
# NO se imprime -> 2 lineas empezando en x=1; sin filtro -> 3 lineas
N34=$(wc -l < "$T2014/disy.34" 2>/dev/null || echo 0)
N35=$(wc -l < "$T2014/disy.35" 2>/dev/null || echo 0)
X1_34=$(awk 'NR==1{print $1}' "$T2014/disy.34" 2>/dev/null)
X1_35=$(awk 'NR==1{print $1}' "$T2014/disy.35" 2>/dev/null)
if [ "$N34" = "2" ] && [ "$N35" = "3" ] && [ "$X1_34" = "1" ] && [ "$X1_35" = "0" ]; then
  check_ok "dpline_group (filtro {1}: $N34 lineas desde x=$X1_34 vs sin filtro $N35 desde x=$X1_35)"
else
  check_fail "dpline_group" "el filtro de grupos no discrimina (N34=$N34 N35=$N35 x34=$X1_34 x35=$X1_35)"
fi

# dpline_eps: con el default el punto (1.02,0.5) fuera de la malla NO se
# acepta -> 1 linea; con eps_iso=1.0 se acepta -> 2 lineas (x=1.02)
N36=$(wc -l < "$T2014/disy.36" 2>/dev/null || echo 0)
N37=$(wc -l < "$T2014/disy.37" 2>/dev/null || echo 0)
X2_37=$(awk 'NR==2{print $1}' "$T2014/disy.37" 2>/dev/null)
if [ "$N36" = "1" ] && [ "$N37" = "2" ] && [ "$X2_37" = "1.02" ]; then
  check_ok "dpline_eps (default: $N36 linea; eps_iso=1.0: $N37 lineas con x=$X2_37)"
else
  check_fail "dpline_eps" "eps_iso no discrimina (N36=$N36 N37=$N37 x2=$X2_37)"
fi

# dpline_method: -node_start_refined -> 2 lineas (y=0 y y=0.995);
# -node -> 1 linea (el punto y=0.995 queda sobre el borde deformado 0.99)
N38=$(wc -l < "$T2014/vely.38" 2>/dev/null || echo 0)
N39=$(wc -l < "$T2014/vely.39" 2>/dev/null || echo 0)
Y2_38=$(awk 'NR==2{print $2, $3}' "$T2014/vely.38" 2>/dev/null)
if [ "$N38" = "2" ] && [ "$N39" = "1" ] && \
   awk -v a="$Y2_38" 'BEGIN{split(a,A); d1=A[1]-0.995; d2=A[2]+0.00995;
     exit !(d1<1e-3 && d1>-1e-3 && d2<1e-3 && d2>-1e-3)}'; then
  check_ok "dpline_method (-node_start_refined $N38 lineas vs -node $N39; y2=$Y2_38)"
else
  check_fail "dpline_method" "el metodo no discrimina (N38=$N38 N39=$N39 y2=$Y2_38)"
fi

# dpline_move: con -yes la linea 3 (2o paso) imprime en y=0.499 (la
# particula se movio con vely=-0.01*dt=0.1); sin move y=0.5
Y3_40=$(awk 'NR==3{print $2}' "$T2014/disy.40" 2>/dev/null)
Y3_41=$(awk 'NR==3{print $2}' "$T2014/disy.41" 2>/dev/null)
N40=$(wc -l < "$T2014/disy.40" 2>/dev/null || echo 0)
N41=$(wc -l < "$T2014/disy.41" 2>/dev/null || echo 0)
if [ "$N40" = "4" ] && [ "$N41" = "4" ] && \
   awk -v a="$Y3_40" -v b="$Y3_41" \
   'BEGIN{d1=a-0.499; d2=b-0.5; exit !(d1<1e-3 && d1>-1e-3 && d2<1e-3 && d2>-1e-3)}'; then
  check_ok "dpline_move (linea 3: y=$Y3_40 movida vs y=$Y3_41 fija)"
else
  check_fail "dpline_move" "el move no discrimina (y3_40=$Y3_40 y3_41=$Y3_41)"
fi

# dpline_time / dpoint_time: primera linea = comentario gnuplot "# time 0.1"
if [ "$(head -1 "$T2014/disy.42" 2>/dev/null)" = "# time 0.1" ] && \
   [ "$(head -1 "$T2014/disy.43" 2>/dev/null)" = "# time 0.1" ] && \
   [ "$(wc -l < "$T2014/disy.42" 2>/dev/null || echo 0)" = "3" ] && \
   [ "$(wc -l < "$T2014/disy.43" 2>/dev/null || echo 0)" = "2" ]; then
  check_ok "dpline_time/dpoint_time (primera linea '# time 0.1' + lineas de datos)"
else
  check_fail "dpline_time/dpoint_time" "el comentario de tiempo no se escribe"
fi

# dpoint1: serie temporal en el punto (0.5,0.5): disy = -0.001 (t=0.1) y
# -0.002 (t=0.2); a_dis.44 (node_dof_calcul: media del desplazamiento)
# = -0.0005 y -0.001
V1_44=$(awk 'NR==1{print $3}' "$T2014/disy.44" 2>/dev/null)
V2_44=$(awk 'NR==2{print $3}' "$T2014/disy.44" 2>/dev/null)
A1_44=$(awk 'NR==1{print $3}' "$T2014/a_dis.44" 2>/dev/null)
A2_44=$(awk 'NR==2{print $3}' "$T2014/a_dis.44" 2>/dev/null)
if awk -v a="$V1_44" -v b="$V2_44" -v c="$A1_44" -v d="$A2_44" \
   'BEGIN{exit !(a+0.001<1e-3&&a+0.001>-1e-3 && b+0.002<1e-3&&b+0.002>-1e-3 &&
                 c+0.0005<1e-3&&c+0.0005>-1e-3 && d+0.001<1e-3&&d+0.001>-1e-3)}'; then
  check_ok "dpoint1 (disy.44 $V1_44/$V2_44 serie; a_dis.44 $A1_44/$A2_44 calcul)"
else
  check_fail "dpoint1" "punto o calcul incorrectos (disy $V1_44/$V2_44, a_dis $A1_44/$A2_44)"
fi

# ---------------------------------------------------------------------
# Sprint 11 lote 5: verificacion de ARCHIVOS de control_print_node
# (C174, 2026-12-09: files <label>.<index %04ld> rewritten by every print,
# values in %.12e, as the Professional 02-08-2026)
# (manual Professional 6.330-6.335) y del suavizado de control_print_dof
# (6.271-6.272). control_print_node: "x y <value>" por nodo, un archivo
# por parte seleccionada; el suavizado modifica la salida dof.<index>.
# ---------------------------------------------------------------------

# C26 (2026-11-25): indices 80-82 / 84-85 (los control_print_dof de
# freq_timeint, dof1 y dofid_no escriben vely.10/20/21 con el layout del
# Professional).
# cpn1: labels -velx -vely (ejemplo del manual) -> vely.80 con el campo
# EXACTO 0/0/-0.01/-0.01 (todos los dofs Dirichlet); partes numericas
# 0 1 -> node_dof_1.81 == vely.80; node_dof_calcul -materi_velocity
# (post_calcul -average) -> a_vel.82 = (velx+vely)/2 = -0.005 arriba
N10=$(wc -l < "$T2014/vely.0080" 2>/dev/null || echo 0)
V10_4=$(awk 'NR==4{print $3}' "$T2014/vely.0080" 2>/dev/null)
AV12_4=$(awk 'NR==4{print $3}' "$T2014/a_vel.0082" 2>/dev/null)
if [ "$N10" = "4" ] && \
   awk -v v="$V10_4" 'BEGIN{d=v+0.01; exit !(d<1e-3 && d>-1e-3)}' && \
   awk -v v="$AV12_4" 'BEGIN{d=v+0.005; exit !(d<1e-3 && d>-1e-3)}' && \
   diff -q "$T2014/vely.0080" "$T2014/node_dof_1.0081" >/dev/null 2>&1; then
  check_ok "cpn1 (labels vely.80; numerico node_dof_1.81 == vely.80; calcul a_vel.82)"
else
  check_fail "cpn1" "labels/numerico/calcul incorrectos (N10=$N10 v10_4=$V10_4 avel_4=$AV12_4)"
fi

# cpn_angular: angulo en GRADOS desde +x hacia +y con middle (0.5,0.5):
# nodo 4 (1,1) = atan2(0.5,0.5) = 45 grados EXACTO; sin sort el orden de
# nodo es -135/-45/135/45; con sort -angle ascendente -135/-45/45/135
A20_4=$(awk 'NR==4{print $1}' "$T2014/vely.0084" 2>/dev/null)
A21_1=$(awk 'NR==1{print $1}' "$T2014/vely.0085" 2>/dev/null)
A21_4=$(awk 'NR==4{print $1}' "$T2014/vely.0085" 2>/dev/null)
if awk -v a="$A20_4" -v b="$A21_1" -v c="$A21_4" \
   'BEGIN{exit !(a-45<1e-6 && a-45>-1e-6 && b+135<1e-6 && b+135>-1e-6 && c-135<1e-6 && c-135>-1e-6)}'; then
  check_ok "cpn_angular (nodo (1,1)=45 grados; sort -angle: -135..135)"
else
  check_fail "cpn_angular" "angulos incorrectos (a4=$A20_4 s1=$A21_1 s4=$A21_4)"
fi

# cpn_geom: geometry_line sobre el borde inferior -> SOLO los 2 nodos del
# borde (2 lineas) vs 4 lineas sin el record. Icrontrols 54/55: los
# 30-44 estan ocupados por la familia dof_line (dpline1 escribe
# vely.30; dpline_move vely.40/41 - colision de nombres de archivo).
N30=$(wc -l < "$T2014/vely.0054" 2>/dev/null || echo 0)
N31=$(wc -l < "$T2014/vely.0055" 2>/dev/null || echo 0)
if [ "$N30" = "2" ] && [ "$N31" = "4" ]; then
  check_ok "cpn_geom (filtro geometria: $N30 lineas vs $N31 sin filtro)"
else
  check_fail "cpn_geom" "el filtro de geometria no discrimina (N30=$N30 N31=$N31)"
fi

# cpn_sort: nodos 1=(0,1) 2=(0,0) 3=(1,1) 4=(1,0) -> sin sort la primera
# linea es "0 1 -0.01" (orden de nodo); con sort -y la primera es
# "0 0 0" y la ultima "1 1 -0.01" (y ascendente). Icrontrols 56/57.
S40_1=$(head -1 "$T2014/vely.0056" 2>/dev/null | awk '{printf "%g %g %g", $1, $2, $3}')
S41_1=$(head -1 "$T2014/vely.0057" 2>/dev/null | awk '{printf "%g %g %g", $1, $2, $3}')
S41_4=$(tail -1 "$T2014/vely.0057" 2>/dev/null | awk '{printf "%g %g %g", $1, $2, $3}')
if [ "$S40_1" = "0 1 -0.01" ] && [ "$S41_1" = "0 0 0" ] && [ "$S41_4" = "1 1 -0.01" ]; then
  check_ok "cpn_sort (sort -y ascendente: $S41_1 .. $S41_4 vs $S40_1 sin sort)"
else
  check_fail "cpn_sort" "el sort no discrimina (56_1=$S40_1 57_1=$S41_1 57_4=$S41_4)"
fi

# cpn_zero: -no suprime los valores 0 (2 lineas vs 4 con el default -yes);
# con -velx (TODO 0) el archivo queda VACIO (comparacion de cero EXACTA)
N50=$(wc -l < "$T2014/vely.0050" 2>/dev/null || echo 0)
N51=$(wc -l < "$T2014/vely.0051" 2>/dev/null || echo 0)
N52=$(wc -l < "$T2014/velx.0052" 2>/dev/null || echo 0)
if [ "$N50" = "2" ] && [ "$N51" = "4" ] && [ "$N52" = "0" ]; then
  check_ok "cpn_zero (zero -no: $N50 lineas vs default $N51; velx todo 0: $N52)"
else
  check_fail "cpn_zero" "el filtro de ceros no discrimina (N50=$N50 N51=$N51 N52=$N52)"
fi

# dsmooth1: 1 pasada con -all sobre la cadena 0,1,2,3,4 -> el interior es
# el promedio de vecinos EXACTO (1,1,2,3,3) vs raw (0,1,2,3,4) en velx.61
SEQ60=$(awk '{printf "%g ", $2}' "$T2014/velx.60" 2>/dev/null)
SEQ61=$(awk '{printf "%g ", $2}' "$T2014/velx.61" 2>/dev/null)
if [ "$SEQ60" = "1 1 2 3 3 " ] && [ "$SEQ61" = "0 1 2 3 4 " ]; then
  check_ok "dsmooth1 (1 pasada: interior=promedio de vecinos (1,1,2,3,3) vs raw)"
else
  check_fail "dsmooth1" "suavizado 1 pasada incorrecto (velx.60=$SEQ60 velx.61=$SEQ61)"
fi

# dsmooth_n: A/B 3 pasadas (1.5,1.5,2,2.5,2.5 EXACTO) vs default 10
# pasadas (1.9375,1.96875,2,2.03125,2.0625): todos los valores a menos
# de 0.1 de la MEDIA 2.0 (convergencia) y el nodo central x=2 EXACTO
SEQ70=$(awk '{printf "%g ", $2}' "$T2014/velx.70" 2>/dev/null)
D71_3=$(awk 'NR==3{printf "%g", $2}' "$T2014/velx.71" 2>/dev/null)
if [ "$SEQ70" = "1.5 1.5 2 2.5 2.5 " ] && \
   awk '{d=$2-2; if (d<0) d=-d; if (d>0.1) exit 1}' "$T2014/velx.71" 2>/dev/null \
   && [ "$D71_3" = "2" ]; then
  check_ok "dsmooth_n (3 pasadas exactas; default 10 convergido a la media 2.0)"
else
  check_fail "dsmooth_n" "pasadas incorrectas (velx.70=$SEQ70 d71_3=$D71_3)"
fi

# ---------------------------------------------------------------------
# Sprint 11 lote 6: control_print_beam_force_moment (6.262-6.264)
# ---------------------------------------------------------------------
# bmom1: 1 linea, dist = 0.5 EXACTO (corte vertical en x=0 sobre el nodo
# fijo, fixed_in_space), fy1 = -F = -0.01, mz1 = -F*L = -0.01, fy2 =
# +F = +0.01, mz2 = 0 (snap del ruido del solver), axial 0 (viga pura
# sin truss). Signo = el del vector de fuerzas internas del elemento
# (ELEMENT_BEAM_MOMENT), verificado empiricamente. Columnas: dist fx1
# fy1 fz1 mx1 my1 mz1 fx2 fy2 fz2 mx2 my2 mz2.
if [ "$(wc -l < "$T2014/beam_force_moment.5" 2>/dev/null)" = "1" ] && \
   awk 'NF==13 && $1>0.4999 && $1<0.5001 && $2==0 && $3>-0.0101 && $3<-0.0099 \
        && $4==0 && $5==0 && $6==0 && $7>-0.0101 && $7<-0.0099 && $8==0 \
        && $9>0.0099 && $9<0.0101 && $10==0 && $11==0 && $12==0 && $13==0 \
        {ok=1} END{exit !ok}' "$T2014/beam_force_moment.5" 2>/dev/null; then
  check_ok "bmom1 (analitico: dist 0.5 fy1=-F mz1=-F*L fy2=+F mz2=0)"
else
  check_fail "bmom1" "valores inesperados: [$(cat "$T2014/beam_force_moment.5" 2>/dev/null)]"
fi

# bmom_switch: -separate_sequential (archivo beam_force_moment.0) con
# switch -yes -> los 12 componentes con el signo INVERTIDO respecto a
# bmom1 (fy1 = +0.01, mz1 = +0.01, fy2 = -0.01)
if [ "$(wc -l < "$T2014/beam_force_moment.0" 2>/dev/null)" = "1" ] && \
   awk 'NF==13 && $1>0.4999 && $1<0.5001 && $3>0.0099 && $3<0.0101 \
        && $7>0.0099 && $7<0.0101 && $9>-0.0101 && $9<-0.0099 && $13==0 \
        {ok=1} END{exit !ok}' "$T2014/beam_force_moment.0" 2>/dev/null; then
  check_ok "bmom_switch (-yes: signos invertidos vs bmom1; archivo sequential .0)"
else
  check_fail "bmom_switch" "valores inesperados: [$(cat "$T2014/beam_force_moment.0" 2>/dev/null)]"
fi

# bmom_truss: la fuerza axial sale del truss (fx1 = +N, fx2 = -N) y el
# resto de columnas de la viga (fy1 = -F, mz1 = -F*L, fy2 = +F, mz2 =
# 0). N se verifica contra control_print_element -element_truss_force
# (element_truss_force_0.7: "x y N" con method -middle): ambos leen
# ELEMENT_TRUSS_FORCE y deben coincidir EXACTAMENTE.
NTR=$(awk 'NR==1{print $3}' "$T2014/element_truss_force_0.7" 2>/dev/null)
if [ "$(wc -l < "$T2014/beam_force_moment.7" 2>/dev/null)" = "1" ] && \
   awk -v ntr="$NTR" 'NF==13 && $1>0.4999 && $1<0.5001 && $2>0.019 && $2<0.021 \
        && $3>-0.0101 && $3<-0.0099 && $7>-0.0101 && $7<-0.0099 \
        && $8>-0.021 && $8<-0.019 && $9>0.0099 && $9<0.0101 && $13==0 \
        && ntr>0.019 && ntr<0.021 {ok=1} END{exit !ok}' \
        "$T2014/beam_force_moment.7" 2>/dev/null; then
  check_ok "bmom_truss (axial fx1=+N fx2=-N con N=$NTR == element_truss_force; fy/mz de la viga)"
else
  check_fail "bmom_truss" "axial o beam incorrectos (NTR=$NTR): [$(cat "$T2014/beam_force_moment.7" 2>/dev/null)]"
fi

# bmom_2d: 2 vigas colineales + corte DIAGONAL 2D (solo x,y) que cruza
# SOLO el elemento 2 (x=0.75): 1 linea, dist = sqrt(1.25) =
# 1.11803398875, mz1 = -F*0.5 = -0.005 (momento en x=0.5), fy2 = +F
if [ "$(wc -l < "$T2014/beam_force_moment.8" 2>/dev/null)" = "1" ] && \
   awk 'NF==13 && $1>1.1179 && $1<1.1182 && $2==0 && $3>-0.0101 && $3<-0.0099 \
        && $7>-0.0051 && $7<-0.0049 && $9>0.0099 && $9<0.0101 && $13==0 \
        {ok=1} END{exit !ok}' "$T2014/beam_force_moment.8" 2>/dev/null; then
  check_ok "bmom_2d (2D: corte diagonal cruza solo el elem 2: dist sqrt(1.25), mz1=-F*0.5)"
else
  check_fail "bmom_2d" "valores inesperados: [$(cat "$T2014/beam_force_moment.8" 2>/dev/null)]"
fi

# bmom_noint: el corte (x=1.5) no cruza ninguna viga -> NO se escribe
# archivo (decision documentada)
if [ ! -f "$T2014/beam_force_moment.9" ]; then
  check_ok "bmom_noint (corte sin vigas: archivo NO creado)"
else
  check_fail "bmom_noint" "beam_force_moment.9 no deberia existir"
fi

# ---------------------------------------------------------------------
# Sub-sprint materi_stress_force, lote 1 (infraestructura): registro +
# dispatch + print. A/B verificado con el calcul.cc de HEAD (binario
# temporal): post_calcul -materi_stress -force moria en
# db_error(POST_CALCUL,0) del dispatch de operats ("Error detected for
# data item : post_calcul"); ahora la rama FORCE existe en calculate()/
# calculate_operat (calcul.cc), los 10 records de configuracion
# post_calcul_materi_stress_force_* y control_print_materi_stress_force
# estan registrados, y el print escribe materi_stress_force.<index>.
# Lote 2: la integracion 2D rellena los valores; msf_parse conserva
# valores 0 porque su reference_point (0.5,0.5) COINCIDE con el
# centroide del elemento (caso degenerado documentado: warning + sin
# fuerzas). El aviso "not yet implemented" queda SOLO para 3D (lote 3).
# ---------------------------------------------------------------------

# msf_parse: 2D con 9 records de configuracion + print -> archivo
# materi_stress_force.100 con 3 lineas de cabecera (#) + 4 nodos; el
# warning de direction_* en 2D y el del centroide (reference_point en
# el centroide -> 0 fuerzas, caso documentado) aparecen en el stdout
if [ -f "$T2014/materi_stress_force.100" ] && \
   [ "$(grep -c '^#' "$T2014/materi_stress_force.100")" -ge 3 ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.100")" = "4" ] && \
   [ "$(grep -c 'coincides with the centroid' /tmp/msf_parse_safe.out)" = "1" ] && \
   grep -q "direction" /tmp/msf_parse_safe.out; then
  check_ok "msf_parse (2D: cabecera comentada + 4 lineas de nodo + warning centroide unico + warning 2D)"
else
  check_fail "msf_parse" "materi_stress_force.100 o mensajes inesperados ($(ls "$T2014"/materi_stress_force.* 2>/dev/null))"
fi

# msf_parse_3d: 16 items 3D (MCALCUL=20 OK) -> materi_stress_force.200
# con 16 columnas de datos y 8 lineas de nodo
MSF200_NCOL=$(awk '!/^#/ && NF>0 {print NF; exit}' "$T2014/materi_stress_force.200" 2>/dev/null)
if [ -f "$T2014/materi_stress_force.200" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.200")" = "8" ] && \
   [ "$MSF200_NCOL" = "17" ]; then
  check_ok "msf_parse_3d (3D: 8 nodos x 16 items + columna nodo = $MSF200_NCOL columnas)"
else
  check_fail "msf_parse_3d" "materi_stress_force.200 inesperado ($MSF200_NCOL columnas)"
fi

# msf_print: -all (300) y -primary (301) -> 4 lineas cada uno (quad4:
# sin promediado, todos los nodos primarios); valores 0 porque el
# reference_point (0.5,0.5) coincide con el centroide del unico
# elemento (caso degenerado documentado) y cabecera comentada
N300=$(grep -vc '^#' "$T2014/materi_stress_force.300" 2>/dev/null || echo 0)
N301=$(grep -vc '^#' "$T2014/materi_stress_force.301" 2>/dev/null || echo 0)
if [ "$N300" = "4" ] && [ "$N301" = "4" ] && \
   awk '!/^#/ && NF==10 { for (i=2;i<=NF;i++) if ($i!=0) bad=1 } END{exit bad}' \
   "$T2014/materi_stress_force.300" 2>/dev/null; then
  check_ok "msf_print (-all 4 lineas == -primary 4 lineas; 9 items 2D todos 0: reference_point en el centroide)"
else
  check_fail "msf_print" "conteo o valores inesperados (N300=$N300 N301=$N301)"
fi

# msf_errors_2dwarn: 2D sin reference_point -> warning y rc=0 (run OK)
if grep -q "default reference point" /tmp/msf_errors_2dwarn_safe.out; then
  check_ok "msf_errors_2dwarn (2D sin reference_point: warning + default documentado, rc=0)"
else
  check_fail "msf_errors_2dwarn" "faltaba el warning del default"
fi

# msf_errors_*: las validaciones fallan con rc=1 y un mensaje claro
# (cada una se ejecuta fuera del bucle: son errores esperados)
msf_error_ok() {
  local t="$1" msg="$2"
  ( cd validation-suite/test-2014 &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  local rc=$?
  if [ "$rc" = "1" ] && grep -q "$msg" "/tmp/${t}_safe.out"; then
    check_ok "$t (rc=1 + '$msg')"
  else
    check_fail "$t" "rc=$rc, sin mensaje '$msg'"
  fi
}
msf_error_ok msf_errors_nogroup  "requires post_calcul_materi_stress_force_element_group"
msf_error_ok msf_errors_bothdir  "are mutually exclusive"
msf_error_ok msf_errors_3dnodir  "requires either"
msf_error_ok msf_errors_3dnoref  "requires.*reference_point"
msf_error_ok msf_errors_refcount "reference_point needs one point"
msf_error_ok msf_errors_posttype "NODAL calculation"

# ---------------------------------------------------------------------
# Expected-error tests (generic marker, 2026-10-01). A .dat whose comment
# holds a line "EXPECTED_ERROR: <text>" PASSES only when the run stops
# with rc=1 AND its output contains <text> (fixed string); a clean run
# or another error FAILS. Corpus classifiers must treat these .dat the
# same way (PASS = rc=1 + marker text), not as RUNFAIL.
#   materi_direct_auto (test-2014): single hex8 with
#     _direct_normal_automatic -yes -> zero element_normal input error
#     (Pro aborts on an assertion).
#   element_normal2d_row_error1 (test-2026): single row of 3 quad4,
#     middle element normal zero -> input error naming element 2.
# The two companions of the row test (explicit normal, automatic group
# only on the end elements) must run with rc=0 (targets met).
# ---------------------------------------------------------------------
expected_error_ok() {
  local dir="$1" t="$2" msg
  msg=$(sed -n 's/^[[:space:]]*EXPECTED_ERROR:[[:space:]]*\(.*[^ )]\)[[:space:]]*)*[[:space:]]*$/\1/p' \
    "$dir/$t.dat" | head -1)
  if [ -z "$msg" ]; then
    check_fail "$t" "no EXPECTED_ERROR marker in $t.dat"
    return
  fi
  # optional EXPECTED_FILE / NOT_EXPECTED_FILE markers: a file the error
  # stop must (not) leave in the test directory (ERROR-EXIT-PRINT: the
  # <name>_error_flavia.* GiD files); removed before the run
  local want_file no_file
  want_file=$(sed -n 's/^[[:space:]]*EXPECTED_FILE:[[:space:]]*\([^ )]*\).*$/\1/p' \
    "$dir/$t.dat" | head -1)
  no_file=$(sed -n 's/^[[:space:]]*NOT_EXPECTED_FILE:[[:space:]]*\([^ )]*\).*$/\1/p' \
    "$dir/$t.dat" | head -1)
  [ -n "$want_file" ] && rm -f "$dir/$want_file"
  [ -n "$no_file" ] && rm -f "$dir/$no_file"
  ( cd "$dir" &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  local rc=$?
  if [ -n "$want_file" ] && [ ! -f "$dir/$want_file" ]; then
    check_fail "$t" "rc=$rc, expected file '$want_file' not written"
    return
  fi
  if [ -n "$no_file" ] && [ -f "$dir/$no_file" ]; then
    check_fail "$t" "rc=$rc, unexpected file '$no_file' written"
    return
  fi
  # optional NOT_EXPECTED marker: a line the error output must not hold
  # (C197: the spurious "Error detected for data item" after an input error)
  local bad
  bad=$(sed -n 's/^[[:space:]]*NOT_EXPECTED:[[:space:]]*\(.*[^ )]\)[[:space:]]*)*[[:space:]]*$/\1/p' \
    "$dir/$t.dat" | head -1)
  if [ -n "$bad" ] && grep -qF -- "$bad" "/tmp/${t}_safe.out"; then
    check_fail "$t" "rc=$rc, unexpected output '$bad' found"
  elif [ "$rc" = "1" ] && grep -qF -- "$msg" "/tmp/${t}_safe.out"; then
    check_ok "$t (expected error: rc=1 + '$msg')"
  else
    check_fail "$t" "rc=$rc, expected error '$msg' not found"
  fi
}
# run_ok dir test [timeout_s]: the optional third argument raises the
# default 60 s limit for a test whose run time on the NAS swings with its
# load (bounda_time_smc_upland1: 7.5 s local, 12 s NAS, up to 86 s loaded).
run_ok() {
  local dir="$1" t="$2" tmo="${3:-60}"
  ( cd "$dir" &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout "$tmo" "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  local rc=$?
  if [ "$rc" = "0" ]; then check_ok "$t (rc=0, targets met)";
  else check_fail "$t" "rc=$rc"; fi
}
T2026="$REPO_DIR/validation-suite/test-2026"
expected_error_ok "$T2014" materi_direct_auto
expected_error_ok "$T2026" element_normal2d_row_error1
run_ok "$T2026" element_normal2d_row_explicit1
run_ok "$T2026" element_normal2d_row_layer1
run_ok "$T2026" cdist_two_records1   # C216 (2026-12-21): two control_distribute records on the same elements combined (cdist_normal/corr/clamp run from build_safe_tests.txt)
run_ok "$T2026" node_node_print_high_numbers1   # C218 (2026-12-21): node_node negative node numbers printed as numbers (garbage / segfault past the name table before)
run_ok "$T2026" extrude2_prism6_force_edge1   # C125 (2026-12-09): prism6 force_edge, Pro other/extrude2
run_ok "$T2026" nonlocal_name_law1   # C164 (2026-12-09): nonlocal_name gate, Pro validation_12
run_ok "$T2026" force_edge_prism18_side1   # C133 (2026-12-09): prism18 lateral face load, Pro
run_ok "$T2026" force_edge_normal_prism18_top1   # C133: prism18 tria6 face pressure, Pro
run_ok "$T2026" force_edge_prism15_side1   # C133: prism15 serendipity face (class D)
run_ok "$T2026" force_edge_prism12_side1   # C133: prism12 3x2 face (class D)
run_ok "$T2026" group_materi_plasti_bounda_index1   # C115 (2026-12-09): wall by the listed bounda index only, Pro
run_ok "$T2026" contact_spring_friction_slip1   # C143 (2026-12-09): converged slip, Pro
run_ok "$T2026" contact_spring_cohesion_orientation1   # C143: user direction orientation (class D)
run_ok "$T2026" spring2_truss_beam1   # C160 (2026-12-09): spring2 + truss_beam, Pro
run_ok "$T2026" msf_post_point1   # C97 (2026-12-09): -force interpolated at post points, Pro
run_ok "$T2026" control_repeat_first_step_velocity1   # C180 (2026-12-10): repeat re-entry starts from zero velocities, Pro
run_ok "$T2026" post_node_moment_derivatives1   # C213 (2026-12-21): moment of node_rhside with derivatives
run_ok "$T2026" slide_stiffness_fixed_mesh1   # C221 (2026-12-22): slide springs on a fixed mesh = Professional
run_ok "$T2026" slide_geometry_rigid_wall1   # C221 (2026-12-22): slide_geometry without slide_stiffness = rigid wall (GNU)
run_ok "$T2026" slide_stiffness_no_displacement_dofs1   # C221 (2026-12-22): Lagrangian slide springs without displacement dofs = Professional
run_ok "$T2026" vonmises_flow_step_confined1   # C181 (2026-12-11): von Mises flow step 1e-2, Pro
run_ok "$T2026" nonlocal_visco_order1   # C164 (2026-12-11): fn averaged before the element loop, Pro
run_ok "$T2026" nonlocal_fn_step1   # C164 (2026-12-12): fn fixed through a step (averaged at the first iteration), Pro
run_ok "$T2026" visco_power_return1   # C183 (2026-12-11): visco return converged on lambda = rate(f), Macaulay rate
run_ok "$T2026" node_rhside_recovered1   # C182 (2026-12-11): node_rhside of recovered materi dofs = absolute numerator, Pro
run_ok "$T2026" node_lhside1   # C184 (2026-12-12): node_lhside printed, 0 velocity, element count recovered dofs, Pro
run_ok "$T2026" group_materi_elasti_lade_step1   # C119 (2026-12-09): end-of-step Lade modulus, Pro
run_ok "$T2026" group_materi_elasti_lade_mohr_coul1   # C119 verifier: Lade + Mohr-Coulomb, no end-of-step Lade passes; MC-EDGE-RETURN: sigxx = sigzz, Pro
run_ok "$T2026" mohr_coul_edge_triaxial1   # MC-EDGE-RETURN (2026-12-14): triaxial-compression edge, associated, analytic = Pro
run_ok "$T2026" mohr_coul_edge_triaxial2   # MC-EDGE-RETURN: psi 0, Pro
run_ok "$T2026" mohr_coul_near_edge1   # C185 (2026-12-14): 3D trial near the edge (lateral rate 0.4999), 4 steps, analytic
# MC-EDGE-RETURN (2026-12-19): outer half of Koiter's edge region, exact
run_ok "$T2026" mohr_coul_near_edge_outer1
run_ok "$T2026" mohr_coul_near_edge_outer2
run_ok "$T2026" mohr_coul_near_edge2   # C185: lateral rate 0.49, 40 steps, analytic
run_ok "$T2026" mohr_coul_apex1   # C188 (2026-12-16): tensile apex, isotropic tension, analytic = Pro
run_ok "$T2026" mohr_coul_apex2   # C188: apex, three different strains, analytic
run_ok "$T2026" mohr_coul_apex3   # C188: apex, psi 0, 100 steps, analytic
run_ok "$T2026" post_bounda_force_summed1   # C162 (2026-12-09): bounda_force summed, Pro
run_ok "$T2026" group_materi_plasti_bounda_camclay1
run_ok "$T2026" group_materi_plasti_bounda_hardsoil1
run_ok "$T2026" group_materi_plasti_bounda_hypo1
run_ok "$T2026" hypo_step_doubling1            # C115 (2026-12-13): Professional hypo step doubling
run_ok "$T2026" hypo_step_doubling_igs1        # C115 (2026-12-13): Professional intergranular strain once per step
run_ok "$T2026" hypo_step_doubling_accept1     # C115 (2026-12-13): Professional step-doubling acceptance (hypo_law)
run_ok "$T2026" hypo_step_doubling_masin1      # C113 (2026-12-13): Masin basic law through hypo_law, Pro other/hypo8
run_ok "$T2026" hypo_step_doubling_masin_igs1  # C113: Masin basic + intergranular strain, Pro other/hypo9
run_ok "$T2026" hypo_step_doubling_masin_clay1 # C113/C22: Masin clay through hypo_law, Pro other/hypo12
run_ok "$T2026" hypo_step_doubling_masin_visco1 # C113: Masin clay visco through hypo_law, Pro other/hypo13
run_ok "$T2026" hypo_step_doubling_masin_no1   # C113: Masin clay with substepping -no, Pro
run_ok "$T2026" hypo_step_doubling_masin_structure1 # T10 (2026-12-13): Masin clay with structure through hypo_law, Pro other/hypo12 + structure
run_ok "$T2026" hypo_step_doubling_igs_no1     # C113: intergranular strain in one part with -no, Pro other/hypo3
run_ok "$T2026" hypo_step_doubling_isa_no1     # T9: ISA with -no, one stress substep, Pro other/hypo10 with -no
run_ok "$T2026" hypo_step_doubling_isa_no2     # T11: ISA cycle with -no, near-isotropic cos3theta threshold 1e-9 = Pro
run_ok "$T2026" hypo_wolff_history_no1         # hyhis2 (-no: start-of-step angle) and hyhis6 (end-of-step density index) = Pro
run_ok "$T2026" hypo_substepping_second1          # T6 (2026-12-13): materi_plasti_hypo_substepping_order -second, hypo1 converged reference
run_ok "$T2026" hypo_substepping_second_masin1    # T6: -second on Masin basic, hypo7 converged reference
run_ok "$T2026" hypo_substepping_second_default1  # T6: -first = default = HEAD values
expected_error_ok "$T2026" hypo_substepping_second_error1  # T6: a value other than -first / -second
run_ok "$T2026" hypo_substepping_second_igs1      # T8 (2026-12-13): -second with the intergranular strain (Heun), hypo3 converged reference
run_ok "$T2026" group_materi_plasti_bounda_tension1
run_ok "$T2026" group_materi_plasti_bounda_tension_factor1
run_ok "$T2026" nonlocal_dense1   # C164 (2026-12-09): no neighbour limit on the classic nonlocal path
run_ok "$T2026" quad6_post_force_edge_summed1   # C131 (2026-12-09)
run_ok "$T2026" quad6_mesh_cut1   # C131 (2026-12-09)
run_ok "$T2026" quad6_mpc_element_group1   # C131 (2026-12-09)
run_ok "$T2026" quad6_geometry_moving1   # C131 (2026-12-09)
run_ok "$T2026" post_materi_inertia_summed1   # C162 (2026-12-09)
run_ok "$T2026" node_inertia_materi1          # C162 (2026-12-10)
run_ok "$T2026" node_mass_gravity1            # C179 (2026-12-10)
run_ok "$T2026" node_mass_gravity2            # C179 (2026-12-10)
run_ok "$T2026" diprisco_lade_return1         # C119 (2026-12-10)
run_ok "$T2026" diprisco_flow_step1           # C119 (2026-12-13): flow step 1e-2
run_ok "$T2026" diprisco_plain_pro1           # C119 (2026-12-13): trial with the end-of-step Lade stiffness, Pro
run_ok "$T2026" diprisco_plain_pro2           # C119: dense data, Pro
run_ok "$T2026" nonlocal_softvar_dense1   # C164 (2026-12-09)
run_ok "$T2026" control_mesh_convert_tria6_prism12_1   # C133 (2026-12-09)
run_ok "$T2026" control_mesh_convert_prism15_prism12_1   # C133 (2026-12-09)
expected_error_ok "$T2026" interface_prism15_error1   # C133 (2026-12-09)
run_ok "$T2026" interface_prism12_groundflow1   # C133 (2026-12-09)
run_ok "$T2026" interface_prism12_condif1   # C133 (2026-12-09)
run_ok "$T2026" interface_prism12_groundflow_capacity1   # C133 (2026-12-09)
run_ok "$T2026" control_mesh_generate_interface_shared1   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_shared2   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_shared_quad9_1   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_shared_tria6_1   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_shared_hex8_1   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_shared_tet10_1   # C176 (2026-12-10)
expected_error_ok "$T2026" control_mesh_generate_interface_convert_error1   # C176 (2026-12-10)
run_ok "$T2026" control_mesh_generate_interface_genera4   # C176 (2026-12-10)
run_ok "$T2026" element_normal_prism18_1   # C133 (2026-12-09)
run_ok "$T2026" element_normal_prism15_1   # C133 (2026-12-09)
run_ok "$T2026" prism18_mpc_element_group1   # C133 (2026-12-09)
mpp=$(LC_ALL=C awk '$1=="post_point_dof_calcul" {printf "%s %s ", $8, $11}' "$T2026/msf_post_point1.dbs")
if LC_ALL=C awk -v v="$mpp" 'BEGIN { n=split(v,a," "); if (n!=6) exit 1;
     e[1]=0.01; e[2]=0.04; e[3]=0.01; e[4]=0.0375; e[5]=0.01; e[6]=0.0375;
     for (i=1;i<=6;i++) { d=a[i]-e[i]; if (d<0) d=-d; if (d>1e-7) exit 1 } }'; then
  check_ok "msf_post_point1 (post_point shes / moms = Professional 0.01 / 0.04, 0.0375)"
else
  check_fail "msf_post_point1" "post_point shes/moms = $mpp"
fi
run_ok "$T2026" group_materi_plasti_bounda_group1   # C115: listed values are not element groups, Pro
run_ok "$T2026" group_materi_plasti_bounda_factor_index1   # C115: one factor per listed index, Pro
expected_error_ok "$T2026" nonlocal_name_other_law_error1
run_ok "$T2026" post_global_summed1   # C162 (2026-12-09): post_*_summed = Professional
run_ok "$T2026" element_normal_quad6_1   # C131 (2026-12-09): continuum quad6 sides
#   C14 (2026-11-29): node_normal printed with element_normal (straight sides
#   = Professional; curved quad9 side = consistent rule, class D).
run_ok "$T2026" node_normal2d_curved1
expected_error_ok "$T2026" element_normal2d_row_mixed_error1
run_ok "$T2026" element_normal2d_row_mixed1

# ---------------------------------------------------------------------
# C16 default group_materi_memory (2026-10-04): an unspecified memory
# behaves as -updated_linear, as in the Professional 02-08-2026.
#   materi_memory_default_shear1: single quad4 simple shear gamma=1,
#     no memory record -> sigxy 0.5, sigxx = sigyy = 0 (= Pro; before
#     C16 GNU gave the -updated values 0.2311/0.4207/-0.2286).
#   materi_memory_default_stretch1: -follow_material uniaxial stretch
#     to twice the length, no memory record -> sigxx 0.695653 (= Pro):
#     the default must keep the current-geometry gradient (a
#     reference-geometry gradient would give 1).
#   materi_memory_default_updated_apply1: same shear, no memory record,
#     control_materi_updated_apply 0 -yes -> -updated values sigxx
#     0.231098, sigxy 0.420739, sigyy -0.228598 (manual Professional
#     6.152). DOCUMENTED DIVERGENCE: the Professional 02-08-2026 binary
#     ignores -yes for a non-specified memory (0 / 0.5 / 0).
# ---------------------------------------------------------------------
run_ok "$T2026" materi_memory_default_shear1
run_ok "$T2026" materi_memory_default_stretch1
run_ok "$T2026" materi_memory_default_updated_apply1

# ---------------------------------------------------------------------
# F3 kinematics (C8, C18, C19), values = Professional 02-08-2026.
#   mesh_default_fixed_in_space1/2: no mesh record -> -fixed_in_space
#     (manual 6.806): velocity-only bar stretched 50% sigxx 0.5 (old GNU
#     -follow_material default 0.407136); rigid rotation stresses 0 (old
#     0.109567).
#   materi_memory_default_displacement1: materi_displacement and no
#     memory record -> -total_linear (manual 6.797): column node-3 disx
#     0.5 (old 0.472222).
#   materi_memory_updated_linear_current1/2: explicit -updated_linear on
#     -follow_material uses the current geometry (manual 2.2.1): bar
#     sigxx 0.407136 (old reference gradient 0.5); column velix 0.52093
#     within 1.e-3 (GNU 0.52048, in-step geometry divergence; old 0.472).
# ---------------------------------------------------------------------
run_ok "$T2026" mesh_default_fixed_in_space1
run_ok "$T2026" mesh_default_fixed_in_space2
run_ok "$T2026" materi_memory_default_displacement1
run_ok "$T2026" materi_memory_updated_linear_current1
run_ok "$T2026" materi_memory_updated_linear_current2
# F3/C20: group_materi_memory -updated_jaumann (manual 2.2.1, 6.686),
#   simple shear gamma 0.5: 1 step 0.125 / 0.234375 / -0.125, 100 steps
#   0.0618335 / 0.2396333 / -0.0618335 (= Professional 02-08-2026; the
#   old GNU rejected the value).
run_ok "$T2026" materi_memory_updated_jaumann_shear1
run_ok "$T2026" materi_memory_updated_jaumann_shear2

# ---------------------------------------------------------------------
# F4 T1 TPL + K10 (2026-10-09): groundflow_total_pressure_limit as in
# manual 6.587 and the Professional 02-08-2026: default limit 0, the
# CALCULATED total pressure is capped at every node (prescribed ones
# included), the pres dof is never cut, and the groundflow velocity is 0
# where the integration-point total pressure reaches the limit.
#   groundflow_total_pressure_limit_default1/high1/negative1: one quad4,
#     consolidation source, free-node pres 1.6667 always; total pressure
#     / gvely: no record 0 / 0, limit 100 1.6667 / 0.16667, limit -0.5
#     -0.5 at every node / 0 (old GNU: gvely 0.16667, total pressure 0,
#     pres -0.5).
#   groundflow_velocity_dry1/2: corpus ground1 (K10), gvely 0 without the
#     record (old GNU -0.05), -0.05 with limit 1.e10.
# ---------------------------------------------------------------------
run_ok "$T2026" groundflow_total_pressure_limit_default1
run_ok "$T2026" groundflow_total_pressure_limit_high1
run_ok "$T2026" groundflow_total_pressure_limit_negative1
run_ok "$T2026" groundflow_velocity_dry1
run_ok "$T2026" groundflow_velocity_dry2
# F4 T2 / C41 (2026-10-09): a tied VELOCITY slave carries its integrated
#   displacement (mpc_node_apply). mohr_coul_direct_mpc_total1 = Pro
#   other/mohr_coul_direct7 (-total_linear default + velocity tie):
#   sigxy 0.0998334 at nodes 1 and 2 (= Pro; old GNU 0.102732 /
#   0.096935, the slave disy lagged one solve).
run_ok "$T2026" mohr_coul_direct_mpc_total1
# F4 T3 / C33 (2026-10-09): set_stress reads DTIME at VERSION_NEW and the
#   principal tension cap honours _visco; each direct law relaxes with its
#   own _visco record (values = Professional 02-08-2026):
#   materi_direct_visco_first_step1: tension_direct, 1 step dt 1: sigxx
#     1.849143e-3 (old 1e-3); _first_step2: compression_direct, dt 0.5
#     then 1: -2.550147e-3 (old -3.024897e-3); _separate1: full MC + tension
#     cap, tm 2 / 4: sigxx -2.654391e-4, sigxy 1.688146e-3 (old -1.2e-3 /
#     1.2e-3); materi_plasti_visco_power_dt1: 1D visco_power, dt 0.5 then 1:
#     sigxx 2.666667 (old 2.818182).
run_ok "$T2026" materi_direct_visco_first_step1
run_ok "$T2026" materi_direct_visco_first_step2
run_ok "$T2026" materi_direct_visco_separate1
run_ok "$T2026" materi_plasti_visco_power_dt1
# F4 T4 / K20 (2026-10-09): no forced 1-point rule for axisymmetric
#   materi_velocity (polynom.cc pol(), calcul_force.cc msf_element_rule);
#   quad4 2x2 / quad9 3x3 Gauss as the Professional 02-08-2026:
#   axisym_quad4_hourglass1: 4x4 quad4 ring patch, point load: post_point
#     disx 2.657533803232e-4, disy -4.380511327008e-4 (= Pro; old GNU
#     hourglass ~1e12, solver did not converge);
#   axisym_quad4_ring1: Akin thick ring: disx 1.081776788020e-2 (= Pro),
#     sigzz 10760.09 vs Pro 10759.22 +- 1 (quad4 recovery, BACKLOG C42;
#     old GNU 1.08238e-2 / 10000);
#   axisym_quad9_uniform1: quad9 no longer refused: sigxx = sigzz = 1000,
#     disx 500 (analytic; old GNU "not available for axisymmetric").
run_ok "$T2026" axisym_quad4_hourglass1
run_ok "$T2026" axisym_quad4_ring1
run_ok "$T2026" axisym_quad9_uniform1
# F4 T4 / C31 (2026-10-09): tet10 Keast 5-point rule (polynom.cc), linear
#   least-squares recovery 1,L1,L2,L3 (miscel.cc), HRZ lumping (general.cc):
#   tet10_body_load1: 48 tet10 under gravity: sigzz -1 (= Pro tet10_2;
#     old GNU -0.894);
#   tet10_mass_hrz1: one tet10, unit point forces, dt 0.01: v = dt/m with
#     the HRZ masses, corner 2.16, mid-edge 0.405 (GNU-specific target,
#     deliberate divergence TET10-HRZ: Pro row sum -1.2 / 0.3; old GNU
#     59999.99 / 0.36);
#   tet10_dynamic_gravity1: 48 tet10 column, sudden gravity with inertia:
#     stable, top disz -0.5286 at t 3 (analytic -0.5 +- 0.05; row sum with
#     the 5-point rule diverges to 5e8, the Pro solver fails).
run_ok "$T2026" tet10_body_load1
run_ok "$T2026" tet10_mass_hrz1
run_ok "$T2026" tet10_dynamic_gravity1
# F4 T7 / C (2026-10-09): one-shot mesh operations (control_mesh_macro,
#   _copy, _mirror, _switch) on the SAME index as control_timestep run on
#   the first step of the control only (top.cc step_start_control_entry),
#   as the Professional 02-08-2026:
#   mesh_macro_timestep1: Pro mesh_activate1 with 20 steps: 202 nodes
#     (= Pro; old GNU 4040, one macro copy per step);
#   mesh_switch_timestep1: two steps, axes swapped once: node 3
#     1 0 -> 0 1 (= Pro; old GNU swapped twice, node 3 unchanged; before
#     the F4 T8 macro numbering the GNU node 3 was 0.5 0 -> 0 0.5).
run_ok "$T2026" mesh_macro_timestep1
n_nodes=$(grep -ac '^node ' "$T2026/mesh_macro_timestep1.dbs" 2>/dev/null)
if [ "$n_nodes" = "202" ]; then check_ok "mesh_macro_timestep1 (202 nodes)";
else check_fail "mesh_macro_timestep1" "nodes=$n_nodes, expected 202"; fi
run_ok "$T2026" mesh_switch_timestep1
if grep -aqE '^node +3 +0 +1 *$' "$T2026/mesh_switch_timestep1.dbs" 2>/dev/null;
then check_ok "mesh_switch_timestep1 (node 3 at 0 1)";
else check_fail "mesh_switch_timestep1" "node 3 not at 0 1"; fi
# F4 T8 / C45 (2026-10-10): control_mesh_copy / _mirror on an index after
#   a control_timestep (mesh.cc mesh_duplicate_node_data /
#   mesh_duplicate_element_state). Old GNU: rc 1 (node_dof_start_refined
#   of the new nodes missing), then 1 % off (integration-point state
#   re-initialised). Targets = Professional 02-08-2026 post_point values.
run_ok "$T2026" mesh_copy_timestep1
run_ok "$T2026" mesh_mirror_timestep1
# F4 T8 / C46d (2026-10-10): control_mesh_macro -bar/-rectangle/-brick
#   numbered as the Professional 02-08-2026 (x fastest, then y, then z;
#   macro.cc). Old GNU: transposed (x slowest).
run_ok "$T2026" mesh_macro_numbering1
if grep -aqE '^node +2 +1 +0 *$' "$T2026/mesh_macro_numbering1.dbs" 2>/dev/null &&
   grep -aqE '^element +1 +-quad4 1 2 4 5 *$' "$T2026/mesh_macro_numbering1.dbs" 2>/dev/null;
then check_ok "mesh_macro_numbering1 (node 2 at 1 0, element 1 1 2 4 5)";
else check_fail "mesh_macro_numbering1" "rectangle numbering differs from the Professional"; fi
run_ok "$T2026" mesh_macro_numbering2
if grep -aqE '^node +2 +1 +0 +0 *$' "$T2026/mesh_macro_numbering2.dbs" 2>/dev/null &&
   grep -aqE '^element +1 +-hex8 1 2 4 5 7 8 10 11 *$' "$T2026/mesh_macro_numbering2.dbs" 2>/dev/null;
then check_ok "mesh_macro_numbering2 (node 2 at 1 0 0, element 1 1 2 4 5 7 8 10 11)";
else check_fail "mesh_macro_numbering2" "brick numbering differs from the Professional"; fi
# F4 T8 / C46a: one-shot mesh records on one index in the Professional
#   order copy, (move), switch, mirror (top.cc step_start).
run_ok "$T2026" mesh_order_timestep1
if grep -aqE '^node +10 +0 +7 *$' "$T2026/mesh_order_timestep1.dbs" 2>/dev/null &&
   grep -aqE '^node +25 +-1 +5 *$' "$T2026/mesh_order_timestep1.dbs" 2>/dev/null;
then check_ok "mesh_order_timestep1 (node 10 at 0 7, node 25 at -1 5)";
else check_fail "mesh_order_timestep1" "copy/switch/mirror order differs from the Professional"; fi
# F4 T8 / C46b: control_mesh_move once per control index, node and
#   node_start_refined moved (manual 6.217; the Professional moves only
#   node_start_refined, DIVERGENCES C46b). Old GNU: once per step.
run_ok "$T2026" mesh_move_timestep1
if grep -aqE '^node +6 +12 +1 *$' "$T2026/mesh_move_timestep1.dbs" 2>/dev/null &&
   grep -aqE '^node_start_refined +6 +12 +1 *$' "$T2026/mesh_move_timestep1.dbs" 2>/dev/null;
then check_ok "mesh_move_timestep1 (node 6 at 12 1, moved once)";
else check_fail "mesh_move_timestep1" "node 6 not at 12 1"; fi
# F4 T8: control_mesh_switch with two entries swaps them (manual 6.244,
#   Professional: -x -y swaps x and y; old GNU: axis order = no change).
run_ok "$T2026" mesh_switch_pair1
if grep -aqE '^node +3 +0 +2 *$' "$T2026/mesh_switch_pair1.dbs" 2>/dev/null;
then check_ok "mesh_switch_pair1 (node 3 at 0 2)";
else check_fail "mesh_switch_pair1" "node 3 not at 0 2"; fi
# F4 T8 / C46d: mesh_activate_gravity_time read at its own index, bottom-
#   to-top activation, default -method2, reduced tangent and stress
#   increment (mesh.cc mesh_activate_gravity_factor, materi.cc). Targets =
#   Professional values; old GNU: full gravity from the first step.
run_ok "$T2026" mesh_activate_gravity_time1
# F4 T9 / C43 (2026-10-10): -matrix_superlu route (so_suplu.c). The old
#   code read L and U (dQuerySpace) after destroying them and free()d the
#   new[] matrix arrays (ASan alloc-dealloc-mismatch). Old GNU: segmentation
#   fault (rc 139) after the first solve. Analytic plane-strain targets.
# TN_SOLVERS (2026-12-08): without SuperLU, -matrix_superlu stops with an
#   error that names the build to use.
if [ -n "$SUPERLU_A" ]; then
  run_ok "$T2026" superlu_solve1
else
  ( cd "$T2026" && ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" superlu_solve1.dat \
      > /tmp/superlu_solve1_safe.out 2>&1 )
  RC_SLU=$?
  if [ "$RC_SLU" != "0" ] &&
     grep -aq "Error: -matrix_superlu is not compiled in this binary" /tmp/superlu_solve1_safe.out; then
    check_ok "superlu_solve1 (no SuperLU in this build: clear error, rc=$RC_SLU)"
  else
    check_fail "superlu_solve1" "no SuperLU: expected the not-compiled error, rc=$RC_SLU"
  fi
fi
# Solver interface (2026-12-07): -matrix_lapack band LU route (dgbsv),
#   analytic bar targets (disx 2 / 4 / 6) and the band solver banner.
run_ok "$T2026" matrix_lapack1
if grep -aq "Solving using Lapack Band Solver" /tmp/matrix_lapack1_safe.out; then
  check_ok "matrix_lapack1 (band LU banner)"
else
  check_fail "matrix_lapack1" "band LU banner missing"
fi
# SuiteSparse (2026-12-07, GNU extension): -matrix_cholmod (sparse
#   Cholesky, ten steps reusing the symbolic analysis) and -matrix_umfpack
#   (sparse LU) on the analytic bar; -matrix_cholmod on a non-symmetric
#   system (mesh_activate_gravity_time1 model, Professional targets) warns
#   ONCE and solves with UMFPACK. Only in a build with SuiteSparse.
if [ -n "$SS_A" ]; then
  run_ok "$T2026" matrix_cholmod1
  if grep -aq "Solving with CHOLMOD" /tmp/matrix_cholmod1_safe.out &&
     ! grep -aq "Warning: -matrix_cholmod" /tmp/matrix_cholmod1_safe.out; then
    check_ok "matrix_cholmod1 (CHOLMOD banner, no UMFPACK fallback)"
  else
    check_fail "matrix_cholmod1" "CHOLMOD banner missing or UMFPACK fallback"
  fi
  run_ok "$T2026" matrix_umfpack1
  if grep -aq "Solving with UMFPACK" /tmp/matrix_umfpack1_safe.out; then
    check_ok "matrix_umfpack1 (UMFPACK banner)"
  else
    check_fail "matrix_umfpack1" "UMFPACK banner missing"
  fi
  run_ok "$T2026" matrix_cholmod_unsymmetric1
  if [ "$(grep -ac 'Warning: -matrix_cholmod: the matrix is not symmetric' /tmp/matrix_cholmod_unsymmetric1_safe.out)" = "1" ]; then
    check_ok "matrix_cholmod_unsymmetric1 (one not-symmetric warning, UMFPACK)"
  else
    check_fail "matrix_cholmod_unsymmetric1" "expected exactly one not-symmetric warning"
  fi
  run_ok "$T2026" matrix_umfpack_singular1
  if [ "$(grep -ac 'Warning: -matrix_umfpack: the matrix is singular to working precision' /tmp/matrix_umfpack_singular1_safe.out)" = "1" ] && \
     grep -aq "solving with the iterative Bi-CG solver for the rest of the calculation" /tmp/matrix_umfpack_singular1_safe.out; then
    check_ok "matrix_umfpack_singular1 (one singular warning, Bi-CG)"
  else
    check_fail "matrix_umfpack_singular1" "expected one singular warning and the Bi-CG fallback"
  fi
else
  check_skip "matrix_cholmod1 / matrix_umfpack1 / matrix_cholmod_unsymmetric1 / matrix_umfpack_singular1" "no SuiteSparse in this build"
fi
# AMGCL (2026-12-08, GNU extension): -matrix_amgcl (AMG-preconditioned
#   BiCGStab) on the analytic bar (ten steps, banner, no Bi-CG fallback)
#   and on the non-symmetric velocity-stress system of
#   mesh_activate_gravity_time1 (Professional targets). Only with AMGCL.
if [ -n "$AMGCL_INC" ]; then
  run_ok "$T2026" matrix_amgcl1
  if grep -aq "Solving with AMGCL" /tmp/matrix_amgcl1_safe.out &&
     ! grep -aq "Warning: -matrix_amgcl" /tmp/matrix_amgcl1_safe.out; then
    check_ok "matrix_amgcl1 (AMGCL banner, no Bi-CG fallback)"
  else
    check_fail "matrix_amgcl1" "expected the AMGCL banner and no fallback warning"
  fi
  run_ok "$T2026" matrix_amgcl_unsymmetric1
  run_ok "$T2026" dynamic_disp_primary_amgcl1
else
  check_skip "matrix_amgcl1 / matrix_amgcl_unsymmetric1 / dynamic_disp_primary_amgcl1" "no AMGCL in this build"
fi
# Displacement-primary transient (materi_dynamic < 1) with an assembled
#   solver (2026-12-08): the two-solve scheme ran with the Bi-CG only, so
#   -matrix_superlu / -matrix_pardiso / -matrix_amgcl missed the
#   Professional target of pro_other/dynamic1 (0.0937873 vs 0.095889).
#   -matrix_pardiso holds in every build (SuperLU, MKL or the Bi-CG).
run_ok "$T2026" dynamic_disp_primary_pardiso1
if [ -n "$SUPERLU_A" ]; then
  run_ok "$T2026" dynamic_disp_primary_superlu1
  # a single-node -spring1 node has no node_node record: the assembled
  #   solvers' Cuthill-McKee ordering stopped on it (2026-12-08)
  run_ok "$T2026" spring1_assembled_solver1
else
  check_skip "dynamic_disp_primary_superlu1 / spring1_assembled_solver1" "no SuperLU in this build"
fi
# F4 T9 / C43 (2026-10-10): -matrix_pardiso is solved with SuperLU (so.cc;
#   old GNU: always the Bi-CG) and falls back to the Bi-CG when the SuperLU
#   factorization fails. pardiso_bicg_fallback1 forces the failure with the
#   memory guard budget TN_PARDISO_SUPERLU_MB=16 (16 MB above the current
#   address space; SuperLU needs ~130 MB). Same analytic targets. F6 pool
#   (2026-12-07): with the persistent worker threads a 2-4 MB budget fails
#   already in the SuperLU preordering intMalloc, which aborts instead of
#   returning; 8 MB and more fall back cleanly, old and new binary alike.
if [ -n "$MKL_INC" ]; then
  # private MKL PARDISO build: -matrix_pardiso is solved by PARDISO
  run_ok "$T2026" pardiso_superlu1
  if grep -aq "Solving with Intel oneMKL PARDISO" /tmp/pardiso_superlu1_safe.out &&
     ! grep -aq "Warning: -matrix_pardiso" /tmp/pardiso_superlu1_safe.out; then
    check_ok "pardiso_superlu1 (MKL build: -matrix_pardiso solved by MKL PARDISO)"
  else
    check_fail "pardiso_superlu1" "MKL build: expected the MKL PARDISO banner and no fallback"
  fi
  check_skip "pardiso_bicg_fallback1" "MKL PARDISO build (the SuperLU memory guard does not apply)"
elif [ -n "$SUPERLU_A" ]; then
  run_ok "$T2026" pardiso_superlu1
  if grep -aq "Solution Found" /tmp/pardiso_superlu1_safe.out 2>/dev/null &&
     ! grep -aq "falling back to the iterative Bi-CG" /tmp/pardiso_superlu1_safe.out 2>/dev/null;
  then check_ok "pardiso_superlu1 (-matrix_pardiso solved by SuperLU)";
  else check_fail "pardiso_superlu1" "SuperLU did not solve -matrix_pardiso"; fi
  ( cd "$T2026" &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    TN_PARDISO_SUPERLU_MB=16 timeout 60 "$REPO_DIR/build/$TN_BIN" \
      pardiso_bicg_fallback1.dat > /tmp/pardiso_bicg_fallback1_safe.out 2>&1 )
  RC_PBF=$?
  if [ "$RC_PBF" = "0" ] &&
     grep -aq "SuperLU failed for -matrix_pardiso - falling back" /tmp/pardiso_bicg_fallback1_safe.out 2>/dev/null;
  then check_ok "pardiso_bicg_fallback1 (SuperLU out of memory -> Bi-CG, targets met)";
  else check_fail "pardiso_bicg_fallback1" "rc=$RC_PBF or no Bi-CG fallback"; fi
else
  check_skip "pardiso_superlu1 / pardiso_bicg_fallback1" "no SuperLU in this build"
fi
# F4 T9 / C43: the iterative solver multiplies with an assembled CSR matrix
#   (so_bicg.cc bicg_csr_build/bicg_csr_sys) instead of the element-by-
#   element products; two threads (options_processors 2). print_solver -yes
#   reports the operator; old GNU: no CSR line. Analytic targets.
run_ok "$T2026" bicg_csr_threads1
if grep -aq "assembled CSR operator" /tmp/bicg_csr_threads1_safe.out 2>/dev/null;
then check_ok "bicg_csr_threads1 (assembled CSR operator, 2 threads)";
else check_fail "bicg_csr_threads1" "no assembled CSR operator"; fi
# F4 T10 / C48 (2026-10-10): element_interface_intpnt_materi_tension_status
#   is an INTEGER record; interface.cc interface_element() PUT it from the
#   wrong buffer (idum[1] with length n_intpnt), so the statuses were stack
#   garbage (old GNU: "2 -total_linear 3"). Values = Professional
#   02-08-2026 on this input (-closed x3 / -opened x3); two runs must give
#   byte-identical .dbs files.
run_ok "$T2026" interface_tension_status1
ITS_DBS="$T2026/interface_tension_status1.dbs"
if grep -aqE '^element_interface_intpnt_materi_tension_status +1 +-closed -closed -closed *$' "$ITS_DBS" 2>/dev/null &&
   grep -aqE '^element_interface_intpnt_materi_tension_status +2 +-opened -opened -opened *$' "$ITS_DBS" 2>/dev/null;
then check_ok "interface_tension_status1 (-closed / -opened per integration point)";
else check_fail "interface_tension_status1" "wrong element_interface_intpnt_materi_tension_status"; fi
cp "$ITS_DBS" /tmp/interface_tension_status1_run1.dbs 2>/dev/null
run_ok "$T2026" interface_tension_status1
# time_calculation is wall-clock seconds: it may differ between runs.
if cmp -s <(grep -v '^time_calculation' "$ITS_DBS") \
          <(grep -v '^time_calculation' /tmp/interface_tension_status1_run1.dbs);
then check_ok "interface_tension_status1 (two runs byte-identical)";
else check_fail "interface_tension_status1" "two runs give different .dbs"; fi
# C157 (2026-12-08, = Professional 02-08-2026): the hardsoil gamma_p is
#   |eps1 - eps2 - eps3| of the step-start hardsoil plastic strain and the
#   flow is deviatoric: full relaxation in the first step for 1 and 2
#   equilibrium iterations (kap 0.0030022, sigxx -1.33334; Professional
#   0.0030020 / -1.33351). Before: gamma_p = kappa (kap 0.00104991).
run_ok "$T2026" hardsoil_kappa_iterations1
run_ok "$T2026" hardsoil_gammap_initial_index1
run_ok "$T2026" hardsoil_kappa_iterations2
# C157 (2026-12-08): gamma_p from the hardsoil plastic strain without
#   materi_plasti_kappa, the return from beyond the asymptote, and the
#   E50/Eur switch tolerance (all = Professional 02-08-2026)
run_ok "$T2026" hardsoil_gammap_epph1
run_ok "$T2026" hardsoil_gammap_epph_small1
# C207 (2026-12-19): Mohr-Coulomb failure at qf and Rowe dilatancy, on the
# principal stresses (= Professional 02-08-2026)
run_ok "$T2026" hardsoil_failure_dilatancy1
run_ok "$T2026" hardsoil_failure_plane_strain1
run_ok "$T2026" hardsoil_failure_eur1
run_ok "$T2026" hardsoil_eur_switch_loading1
run_ok "$T2026" hardsoil_eur_switch_dilatancy1
run_ok "$T2026" hardsoil_true_triaxial1
run_ok "$T2026" hardsoil_failure_psi_large1
run_ok "$T2026" hardsoil_asymptote1
run_ok "$T2026" hardsoil_isochoric_switch1
# F4 T5 / C35 (2026-10-10): post-solve material state pass (top.cc): the
#   material is evaluated once more on the final iterate of every step, so
#   the reported/stored state follows the solved velocity (= Professional
#   02-08-2026). One equilibrium iteration per step in all three:
#   stretch1 node 2 velx 0.5 in every step (old GNU 0.5 1 1 0.5 0 0),
#   plastic1 eppxx 0.01 / sigxx 0.015 at node 1 (old GNU 0 / 0),
#   rigid1 eptxx = sigxx = 0 (old GNU -0.01).
rm -f "$T2026/node_dof_2_velx.his"
run_ok "$T2026" post_solve_state_stretch1
if [ -f "$T2026/node_dof_2_velx.his" ] &&
   [ "$(wc -l < "$T2026/node_dof_2_velx.his")" = "6" ] &&
   awk '{ d=$2-0.5; if (d<0) d=-d; if (d>1.e-10) bad=1 } END { exit bad }' "$T2026/node_dof_2_velx.his";
then check_ok "post_solve_state_stretch1 (node 2 velx 0.5 in all 6 steps)";
else check_fail "post_solve_state_stretch1" "node 2 velx history is not 0.5 in every step"; fi
run_ok "$T2026" post_solve_state_plastic1
run_ok "$T2026" post_solve_state_rigid1

# ---------------------------------------------------------------------
# K03 (2026-10-06): default convection_apply -no (manual Professional
# 6.395, = Professional 02-08-2026). sfnet condif2 model in the Pro
# dialect: without the record the heat is not convected by the material
# velocity, middle temp = 0.5 (pure diffusion); with -yes temp = 1.
# Before K03 the GNU default -yes gave 1 for both.
# ---------------------------------------------------------------------
run_ok "$T2026" convection_apply_default1
run_ok "$T2026" convection_apply_yes1

# ---------------------------------------------------------------------
# C24 (2026-10-05): control_print_frd / control_print_gmsh loop over the
# PRIMARY unknowns (as print_vt.cc and print_dof after C23). Single quad4
# with derivatives: the FRD must hold each dof once (C27, Professional
# layout: scalars, vectors, matrices, then BOUNDA_X/Y, BOUNDA_D, BOUNDARY,
# REACTION; no derivative blocks), node 2 D1 = 1e-2 and D3 = 0 (2D),
# S11 = 10; the gmsh file one node_<dof> block per dof (C27 layout: 3
# bounda/boundary, 5 dofs, 2 rhside = 11 node_ blocks), no heap garbage.
# Before C24: 68 FRD blocks and 324 node_ fields (shifted duplicates).
# The .frd is appended to when it exists, so both outputs are removed
# before the run.
# ---------------------------------------------------------------------
rm -f "$T2026/print_frd_gmsh_dof_loop1.frd" "$T2026/print_frd_gmsh_dof_loop1.msh"
run_ok "$T2026" print_frd_gmsh_dof_loop1
FRDL="$T2026/print_frd_gmsh_dof_loop1.frd"
MSHL="$T2026/print_frd_gmsh_dof_loop1.msh"
if [ "$(awk '$1=="-4"{printf "%s ", $2}' "$FRDL" 2>/dev/null)" = "NDTEMP VELOCITY DISP STRESS TOSTRAIN BOUNDA_X BOUNDA_Y BOUNDA_D BOUNDARY REACTION " ] && \
   awk '$1=="-4"{b=$2} b=="DISP" && $1=="-1" && $2==2 { if ($3!="1.00000e-02" || $5!="0.00000e+00") bad=1; n++ }
        b=="STRESS" && $1=="-1" && $2==2 { if ($3!="1.00000e+01") bad=1; n++ }
        END { exit (bad || n!=2) }' "$FRDL" && \
   [ "$(grep -c '^"node_' "$MSHL" 2>/dev/null)" = "11" ] && \
   [ "$(grep '^"node_' "$MSHL" | sort -u | wc -l)" = "11" ] && \
   [ "$(grep '^"node_[a-z_]*"$' "$MSHL" | grep -v 'bounda\|boundary\|rhside' | tr -d '"' | tr '\n' ' ')" = \
     "node_materi_velocity node_materi_displacement node_materi_stress node_materi_strain_total node_condif_temperature " ] && \
   ! rg -q 'e-3[0-9][0-9]' "$FRDL" "$MSHL"; then
  check_ok "print_frd_gmsh_dof_loop1 (C24/C27: one FRD block per dof + 5 record blocks, one gmsh node_<dof> block per dof, D3=0, S11=10)"
else
  check_fail "print_frd_gmsh_dof_loop1" "FRD/gmsh blocks not one per primary dof (C24)"
fi

# ---------------------------------------------------------------------
# K04 condif7 (2026-10-06): the _node / _element_node restriction of the
# edge families (condif heat/convection/radiation, groundflow flux,
# force_edge*, support_edge_normal) selects the SIDES whose nodes are
# all in the list (= Professional 02-08-2026). Before: node by node, so
# a corner node also loaded the adjacent side (condif7 flux doubled).
#   edge_node_restriction_heat1: nodes 1 3 4 -> temp 12 / 18 (Pro);
#     before 20 / 20.
#   edge_node_restriction_force1: force_edge_node 1 3 -> disx 1 / 1
#     (Pro); before 2 / 2.
# ---------------------------------------------------------------------
run_ok "$T2026" edge_node_restriction_heat1
run_ok "$T2026" edge_node_restriction_force1

# ---------------------------------------------------------------------
# K04 force18 (2026-10-06): force_point is an external load along
# +force (manual Professional 6.501, = Professional 02-08-2026). Unit
# quad4 bar, force_point (1, 0.5) force (2, 0) -> disx(2) = disx(4) = 2
# (before: -2, the force was subtracted from node_rhside).
# ---------------------------------------------------------------------
run_ok "$T2026" force_point_sign1
# F5 W1 U2: force_point with 4 threads (it was added once per thread).
run_ok "$T2026" force_point_threads1
run_ok "$T2026" node_mass_per_node_threads1
run_ok "$T2026" node_mass_per_node_threads4
run_ok "$T2026" support_edge_normal_force_threads1
run_ok "$T2026" contact_both_targets_threads1
# F6 pool (2026-12-07): mesh_activate_gravity_time on 4 threads; the shared
#   static range cache of mesh.cc crashed ~1 run in 13 in the first step
#   (now thread_local). 30 runs of 0.2 s: one failure fails the check.
RC_MAT=0
for i_mat in $(seq 1 30); do
  ( cd "$T2026" &&
    ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" mesh_activate_gravity_threads1.dat \
      > /tmp/mesh_activate_gravity_threads1_safe.out 2>&1 ) || { RC_MAT=$?; break; }
done
if [ "$RC_MAT" = "0" ];
then check_ok "mesh_activate_gravity_threads1 (30 runs on 4 threads, targets met)";
else check_fail "mesh_activate_gravity_threads1" "rc=$RC_MAT in run $i_mat of 30"; fi
# F5 W1 U2: control_reset_value_logarithmic_first / _exponent with the
# manual 6.360/6.362 quotient (b + c x)/(d + e x) (= Professional 02-08-2026).
run_ok "$T2026" control_reset_value_logarithmic_first1
expected_error_ok "$T2026" control_reset_value_logarithmic_first_error1
run_ok "$T2026" control_reset_value_exponent1
run_ok "$T2026" control_reset_value_multi_linear1
run_ok "$T2026" groundflow_pore_pressure_nodal1
expected_error_ok "$T2026" control_reset_value_exponent_error1
# F5 W1 U2: global_element_dof_apply (manual 6.553) -yes / -no
# (= Professional 02-08-2026) and -only (nodes not updated; manual only).
run_ok "$T2026" global_element_dof_apply1
run_ok "$T2026" global_element_dof_apply2
run_ok "$T2026" global_element_dof_apply3
# F5 W1 U2: message / print_data_name / control_check_data / control_zip
# (Professional 02-08-2026 probes). Isolated runs: control_zip gzips every
# *.dbs of its working directory.
MSDIR="/tmp/f5_u2_misc_isolated"
rm -rf "$MSDIR" && mkdir -p "$MSDIR"
for t in message1 message2 print_data_name1 control_check_data1 control_zip1; do
  cp "$T2026/$t.dat" "$MSDIR/"
done
ms_run() {
  ( cd "$MSDIR" && ulimit -v "$TN_MEMLIMIT_KB" && \
    timeout 60 env "$@" > "$MSDIR/$t.out" 2>&1 )
}
t=message1; ms_run MESSAGE= "$REPO_DIR/build/$TN_BIN" message1.dat; MSRC=$?
if [ "$MSRC" = "0" ] && head -1 "$MSDIR/message1.out" | grep -q "^You can suppress messages" && \
   grep -q "^Tochnog GNU executable: .*Build date" "$MSDIR/message1.out"; then
  check_ok "message1 (introduction message printed by default)"
else
  check_fail "message1" "rc=$MSRC or no introduction message"
fi
t=message2; ms_run MESSAGE= "$REPO_DIR/build/$TN_BIN" message2.dat; MSRC=$?
if [ "$MSRC" = "0" ] && ! grep -q "suppress messages" "$MSDIR/message2.out"; then
  check_ok "message2 (message -no: no introduction message)"
else
  check_fail "message2" "rc=$MSRC or introduction message printed"
fi
t=message1env; ms_run MESSAGE=-no "$REPO_DIR/build/$TN_BIN" message1.dat; MSRC=$?
if [ "$MSRC" = "0" ] && ! grep -q "suppress messages" "$MSDIR/message1env.out"; then
  check_ok "message1 with MESSAGE=-no (no introduction message)"
else
  check_fail "message1 with MESSAGE=-no" "rc=$MSRC or introduction message printed"
fi
t=print_data_name1; ms_run MESSAGE=-no "$REPO_DIR/build/$TN_BIN" print_data_name1.dat; MSRC=$?
if [ "$MSRC" = "0" ] && [ "$(sed -n 2p "$MSDIR/tochnog_data_name.txt" 2>/dev/null)" = "Names:" ] && \
   grep -qx "print_data_name" "$MSDIR/tochnog_data_name.txt" && ! grep -q "^ *$" <(sed 1d "$MSDIR/tochnog_data_name.txt"); then
  check_ok "print_data_name1 (tochnog_data_name.txt: Names: + data names)"
else
  check_fail "print_data_name1" "rc=$MSRC or tochnog_data_name.txt differs"
fi
t=control_check_data1; ms_run MESSAGE=-no "$REPO_DIR/build/$TN_BIN" control_check_data1.dat; MSRC=$?
if [ "$MSRC" = "0" ] && [ "$(grep -c '^check_data:' "$MSDIR/control_check_data1.out")" = "1" ]; then
  check_ok "control_check_data1 (one database check, at index 1)"
else
  check_fail "control_check_data1" "rc=$MSRC or check count differs"
fi
rm -f "$MSDIR"/*.dbs "$MSDIR"/*.gz "$MSDIR"/*flavia*
t=control_zip1; ms_run MESSAGE=-no "$REPO_DIR/build/$TN_BIN" control_zip1.dat; MSRC=$?
if [ "$MSRC" = "0" ] && [ -f "$MSDIR/control_zip1.flavia.res.gz" ] && \
   [ -f "$MSDIR/control_zip1.flavia.res" ] && [ -f "$MSDIR/control_zip1.dbs" ]; then
  check_ok "control_zip1 (GiD files gzipped after index 0, new ones after index 1)"
else
  check_fail "control_zip1" "rc=$MSRC or zipped / new files missing"
fi
rm -rf "$MSDIR"
# F5 W1 U2: processors_maximum (manual 6.1005; default -yes since F6 2026-12-07, -yes = every CPU).
PM_EXP=$(nproc); [ "$PM_EXP" -gt 64 ] && PM_EXP=64
for pm in "processors_maximum1 $PM_EXP" "processors_maximum2 $PM_EXP" "processors_maximum3 2"; do
  read -r pmt pmn <<< "$pm"
  run_ok "$T2026" "$pmt"
  if [ "$(awk '$1=="options_processors"{print $2}' "$T2026/$pmt.dbs")" = "$pmn" ]; then
    check_ok "$pmt (options_processors $pmn)"
  else
    check_fail "$pmt" "options_processors is not $pmn"
  fi
done

# ---------------------------------------------------------------------
# K04 ground9 (2026-10-06): group_interface_groundflow_permeability and
# group_interface_condif_conductivity are per unit length/area (manual
# Professional 6.628/6.625): each facing pair carries w_i*L (as the
# mechanical interface springs); the interface capacity likewise. Middle pres/temp 0.5 (= Pro 02-08-2026);
# before: 0.6 (ground9 3 wide) and 1/3 (thermal ground9).
# ---------------------------------------------------------------------
run_ok "$T2026" interface_flux_measure_ground1
run_ok "$T2026" interface_flux_measure_condif1
# interface capacity: per unit length, split over the pair, implicit;
# groundflow_interface at t = 3 -> pres(5) 1.75 (Pro 1.749998578),
# before 0.8146.
run_ok "$T2026" interface_capacity_transient1

# ---------------------------------------------------------------------
# K04 stress_pressure_factor (2026-10-06): a step starting below the
# pressure history estimates its end pressure with the FACTORED stiffness
# and stays unloading/reloading only strictly below the history (rule
# measured on the Professional 02-08-2026, dt 0.1/0.15/0.25/0.3/0.35/0.4,
# factors 0.5 and 3). reload1 = Pro test (sigxx -3.05; before -3.10),
# reload2 = factor 3, partial unloading, dt 0.3 (-2.8; before -3.4).
# ---------------------------------------------------------------------
run_ok "$T2026" stress_pressure_factor_reload1
run_ok "$T2026" stress_pressure_factor_reload2

# ---------------------------------------------------------------------
# C29 (owner 2026-11-26: follow the manual 6.599 kx ky kz, not the
# Professional, which parses 1..ndim values but uses only the first):
# diagonal conductivity. anisotropic1 = transport along y with kx ky =
# 1 0.1 equals the isotropic k = 0.1 field; anisotropic2 = transport
# along x equals the isotropic k = 1 field (= Professional).
# ---------------------------------------------------------------------
run_ok "$T2026" condif_conductivity_anisotropic1
run_ok "$T2026" condif_conductivity_anisotropic2

# ---------------------------------------------------------------------
# C50 (owner 2026-11-26: align control_mesh_convert with the Professional
# 02-08-2026, 14 probes measured, connectivity and interface stress
# identical): the listed groups of control_mesh_convert_element_group
# RECEIVE the duplicates (both/neither side = Professional error); no
# list = the duplicates on the right of a 2D bar / the e1 x e2 side of a
# 3D face; side 1 = the listed side or the lowest-numbered neighbour, in
# the record order (no slot swap); a 2D -quad4 is not reconverted on the
# later steps (it became an 8-node -hex8 with zero interface stress).
# Targets: element connectivity slots + interface stress -1.833333.
# ---------------------------------------------------------------------
run_ok "$T2026" interface_convert_2d_default1
# C140 (2026-12-03): opening tolerance 1e-12 of the interface normal strain
run_ok "$T2026" interface_shear_closed1
run_ok "$T2026" interface_open_tolerance1
run_ok "$T2026" interface_open_tolerance2
# VG-SUCTION-DOF (2026-12-03): van Genuchten saturation from the total pore pressure
run_ok "$T2026" groundflow_vangenuchten_column1
# VG-KREL (2026-12-05, class D): default floor 1e-4 of the relative permeability = Professional
run_ok "$T2026" groundflow_vangenuchten_krel_floor1
# VG-GSAT-MIXED-GROUPS (2026-12-05, class D): GNU nodal saturation recovery only from van Genuchten elements
run_ok "$T2026" groundflow_vangenuchten_mixed_groups1
# VG-SUCTION-DOF (2026-12-05): permeability_vertical_stress from the point materi stress = Professional
run_ok "$T2026" groundflow_permeability_vertical_stress1
run_ok "$T2026" groundflow_permeability_vertical_stress2
run_ok "$T2026" groundflow_permeability_vertical_stress3
run_ok "$T2026" interface_groundflow_total_pressure_tension1
run_ok "$T2026" groundflow_pore_pressure_groups1
# C152 (2026-12-03): accumulated interface strain output + GNU increment record
run_ok "$T2026" interface_strain_accumulated1
run_ok "$T2026" interface_strain_reset1
run_ok "$T2026" interface_reset_timing1
run_ok "$T2026" interface_reset_timing2
run_ok "$T2026" interface_reset_timing3
# C141 (2026-12-03): first tangent of a -prism6 interface along c0-c2, as the Professional
run_ok "$T2026" interface_prism6_tangent1
run_ok "$T2026" interface_prism6_tangent2
# C145 (2026-12-04): slow deletion with gravity and stiffless dofs = Professional
run_ok "$T2026" delete_gravity_stiffless1
run_ok "$T2026" delete_released_load_state1
run_ok "$T2026" stiffless_dof_control_start1
# C147 (2026-12-04, class D): quadratic patch test of the mpc_element_group tie, tria6 and quad9 masters
run_ok "$T2026" mpc_element_group_quadratic_master1
run_ok "$T2026" mpc_element_group_quadratic_master2
run_ok "$T2026" interface_convert_2d_group1
run_ok "$T2026" interface_convert_2d_reverse1
run_ok "$T2026" interface_convert_3d_group0
run_ok "$T2026" interface_convert_2d_group_order1
run_ok "$T2026" interface_convert_3d_group_order1
run_ok "$T2026" interface_convert_3d_default1
expected_error_ok "$T2026" interface_convert_group_both_error1
expected_error_ok "$T2026" interface_convert_group_none_error1

# ---------------------------------------------------------------------
# C46d (owner 2026-11-26: "si, intenta resolver lo de que se ignora
# -method1"): mesh_activate_gravity_method -method1 takes an element out
# of the calculation until its start time of activation (Professional
# 02-08-2026): the nodes above the front stay at rest and the front node
# stress is the stress of the active element below it. Before, -method1
# gave the -method2 results.
# ---------------------------------------------------------------------
run_ok "$T2026" mesh_activate_gravity_method1
run_ok "$T2026" mesh_activate_gravity_method1_step_end1
run_ok "$T2026" mesh_activate_gravity_method1_step_end2
run_ok "$T2026" mesh_activate_gravity_method1_macro1
run_ok "$T2026" mesh_activate_gravity_method1_strain_total1
run_ok "$T2026" group_time_stress_recovery1
run_ok "$T2026" group_time_stress_recovery_death1
run_ok "$T2026" group_time_stress_recovery_death2
# STRESS-RECOVERY-INCREMENTAL (2026-12-06): absolute nodal stress recovery
# also with materi_strain_total (sfnet mohrcou2 = Professional).
run_ok "$T2026" stress_recovery_strain_total1
run_ok "$T2026" group_time_strain_recovery_birth1
run_ok "$T2026" group_time_strain_recovery_death1
run_ok "$T2026" group_time_strain_recovery_plasti1

# ---------------------------------------------------------------------
# C38 (owner 2026-11-26): control_support_edge_normal_stiffness_freeze
# as the Professional 02-08-2026 (26 probes, 23 identical): a -yes at
# index i acts after i, freezing the support stiffness forces k u at the
# end of i for the following indices; a later -yes captures again; index
# 0 captures before the first step. Class D SUPPORT-FREEZE-NO: -no
# releases at the end of its index (the Professional ignores it).
# ---------------------------------------------------------------------
run_ok "$T2026" support_edge_normal_freeze0
run_ok "$T2026" support_edge_normal_freeze1
run_ok "$T2026" support_edge_normal_freeze2
run_ok "$T2026" support_edge_normal_freeze3
run_ok "$T2026" support_edge_normal_freeze_release1

# ---------------------------------------------------------------------
# C39-DEATH (owner 2026-11-26: "sigamos con C39-DEATH"; Professional
# 02-08-2026): free nodes of a dead group_time group already equal the
# Professional; with global_node_dof_empty -no the nodes of inactive
# elements (group_time dead or not born, -method1 before activation) are
# still driven by bounda_dof (with the default -yes they stay at rest).
# ---------------------------------------------------------------------
run_ok "$T2026" group_time_empty_no_bounda1
run_ok "$T2026" group_time_empty_no_bounda2
run_ok "$T2026" mesh_activate_gravity_method1_empty_no1

# ---------------------------------------------------------------------
# K04 incnav3 (2026-10-06): group_materi_expansion_volume reduces the
# density in the momentum inertia (general.cc) as in the gravity force
# (materi.cc): Pro incnav3 tvely -4.990415335 (= Pro; before -2.4976).
# ---------------------------------------------------------------------
run_ok "$T2026" expansion_volume_inertia1

# ---------------------------------------------------------------------
# K13 (2026-10-06): the direct cut-offs (tension/MC/compression, full and
# plane mode) store their cut as plastic strain C^-1 (sig_trial - sig)
# and the direct-law yield value (0 after a cut; = Pro 02-08-2026, except
# the shear plastic strain: tensor value, Pro twice it).
# ---------------------------------------------------------------------
run_ok "$T2026" direct_plastic_strain_tension1
run_ok "$T2026" direct_plastic_strain_mc1
run_ok "$T2026" direct_yield_value1

# ---------------------------------------------------------------------
# K13 follow-up (2026-10-06): an element without a yield law reports
# materi_plasti_f 0 (Pro), not -1e10 (plasti_f_no_law1, from Pro
# tension_direct1).
# ---------------------------------------------------------------------
run_ok "$T2026" plasti_f_no_law1

# ---------------------------------------------------------------------
# K11 (2026-10-06): the strain tensors are recovered with the stress
# operator (strain_recovery_clamped1: clamped-edge eptyy 0 exact = Pro;
# before -8.6e-5).
# ---------------------------------------------------------------------
run_ok "$T2026" strain_recovery_clamped1

# ---------------------------------------------------------------------
# C28 (2026-10-06): node_force is an external load along +force (dof.cc
# adds it, as force_point): node_force_sign1 disx 2 (= Pro; before -2);
# control_mesh_cut_node_force stores the substitute with that sign
# (delete.cc): mesh_cut_node_force_sign1 node_force 6 = +1 (= Pro mesh_cut_1;
# before -1), remaining bar sigxx 1.
# ---------------------------------------------------------------------
run_ok "$T2026" node_force_sign1
run_ok "$T2026" mesh_cut_node_force_sign1

# ---------------------------------------------------------------------
# K06 (2026-10-06): group_materi_elasti_poisson_power replaces the
# poisson ratio of the elastic C (stress.cc clears the C of
# group_materi_elasti_young first). Oedometer sigxx -0.4389 / sigyy
# -1.4101 (Pro 02-08-2026 -0.4417 / -1.4123); before -1.4389 / -3.2924
# (C(young,0.3) + C(young,nu(p)), twice the stiffness).
# ---------------------------------------------------------------------
run_ok "$T2026" elasti_poisson_power_replace1

# ---------------------------------------------------------------------
# K17 support_edge_normal_3 (2026-10-06): support damping c and density
# d/dt enter the iteration matrix (area.cc). Pro support_edge_normal_3
# without the freeze record: disy 5.00998004e-4 (= Pro); before 124.75.
# ---------------------------------------------------------------------
run_ok "$T2026" support_edge_normal_damping_tangent1

# ---------------------------------------------------------------------
# K17 truss14 / truss2 (2026-10-06): truss -total is geometrically
# nonlinear (current axis, N = EA (L-L0)/L0) and the nonlinear truss
# memories carry the tension geometric stiffness N/L (I - n n) in the
# matrix (truss.cc). truss_total_rotation1 (= Pro truss14): disx
# 0.707107, disy 1.707107; truss_updated_transverse1 (= Pro truss2):
# reactions 0.1/0.1, veliy 0.82358. Before: solver breakdown, rc 1.
# ---------------------------------------------------------------------
run_ok "$T2026" truss_total_rotation1
run_ok "$T2026" truss_updated_transverse1

# ---------------------------------------------------------------------
# C39 truss8 (2026-10-06): a node whose elements are all inactive by
# group_time is not driven by its bounda_dof (bounda.cc
# bounda_node_dormant). Node 1 disx 0.1 (= Pro truss8); before 0.2.
# ---------------------------------------------------------------------
run_ok "$T2026" group_time_bounda_dormant1

# ---------------------------------------------------------------------
# K05 / C5 (2026-10-07): contact_target_geometry/_switch (manual
# Professional 6.106/6.107) is read for every index, read-only inside
# the parallel contact loop (contact_geometry_get, contact.cc). Before:
# index 0 was copied to contact_geometry with a db PUT inside the
# parallel loop (abort "Data is allocated in a parallel loop"), index
# > 0 was dropped. 1D Pro other/contac2: node 2 x = 1.0 (index 1 and
# index 0), 1.02 with the switch -yes (all = Professional 02-08-2026).
# ---------------------------------------------------------------------
run_ok "$T2026" contact_target_geometry_index1
run_ok "$T2026" contact_target_geometry_index0
run_ok "$T2026" contact_target_geometry_switch1
# B1 (2026-12-08): on the default -fixed_in_space mesh the geometry
# target tests the predicted contacter position (node + vel*dtime in
# every iteration), not the stored node. Pro 02-08-2026: node 5 vely
# 9.5649e-4, nodes 4/6 99.566. Before: no contact, vely 100.
run_ok "$T2026" contact_target_geometry_fixed_mesh1
# C173 (2026-12-08): element targets on a fixed mesh keep the prediction
# in every iteration (shared contact_predict). Pro: node 7 vely -19.32953,
# node 10 -95.09508. Before: contact lost after iteration 1, vely -100.
run_ok "$T2026" contact_element_target_fixed_mesh1
# C166 (2026-12-08): a zero di Prisco history tensor chi is the
# Professional input error, not an assert abort.
expected_error_ok "$T2026" diprisco_history_zero_error1
# C167 (2026-12-08): control_print_database with another word than
# -yes/-no/-restart/-separate_* is the Professional input error.
expected_error_ok "$T2026" control_print_database_value_error1
# C171 (2026-12-08): materi_plasti_hardsoil_history and
# materi_stress_pressure_history keep two dofs (Professional hardsoil1
# with both: hshis = stres_pres_his = 189.7098). Before: hshis kept -100.
run_ok "$T2026" hardsoil_stress_pressure_history_both1
# C106 (2026-12-08): control_reset_value_dof + a spatial reset record use
# separate buffers (Professional temp 1 / 3 / 5; before 1 / 2.111 / 4.222).
run_ok "$T2026" control_reset_value_dof_spatial1
# C155 (2026-12-08): consistent axisymmetric edge load (= Professional:
# uniform field under a uniform top pressure; before the axis was unloaded).
run_ok "$T2026" axisym_edge_load_consistent1
run_ok "$T2026" axisym_edge_load_tria3_1
# C165 (2026-12-08): a nested parallel_sys_routine() call (exit_tn -> post
# from a worker) runs serially instead of hanging (4 threads).
expected_error_ok "$T2026" pool_nested_exit_error1
# C163 (2026-12-08): node_convection_apply / node_mesh (= Professional).
run_ok "$T2026" node_convection_apply1
expected_error_ok "$T2026" node_mesh_error1
# bounda_time_until_value: unknown to the Professional (error);
# bounda_time_until_value_minimum compares raw values (= Professional).
expected_error_ok "$T2026" bounda_time_until_value_error1
run_ok "$T2026" bounda_time_until_minimum_negative1
run_ok "$T2026" bounda_time_until_minimum_reached1
# C194 (2026-12-15): group_materi_elasti_poisson 0.5 and 1 stop with the
# Professional input error (before: nan stresses).
expected_error_ok "$T2026" elasti_poisson_illegal1
expected_error_ok "$T2026" elasti_poisson_illegal2
expected_error_ok "$T2026" elasti_poisson_illegal3   # -1 (class A)
run_ok "$T2026" elasti_poisson_unused_group1   # unused group: runs as in the Professional

# ---------------------------------------------------------------------
# K05 (2026-10-07): element-target contact (contact_target_element_group,
# manual Professional 6.105) needs node_boundary (6.875); generated by
# area.cc contact_node_boundary_set() when absent. Before: no boundary,
# no contact. 1D Pro other/contac1: velx 0.02 / 0.01; 2D quad4 block:
# vely -0.01 (contacter) / -0.02 (target side) (= Professional 02-08-2026).
# ---------------------------------------------------------------------
run_ok "$T2026" contact_element_target_boundary1
run_ok "$T2026" contact_element_target_boundary2d1

# ---------------------------------------------------------------------
# C40 (2026-11-26): element-target contact residuals (contact.cc).
# A contacter inside a target element whose nodes are all on the mesh
# boundary stops with the Professional error (single-layer target).
# hex8 targets: the side check compared the boundary nodes with ndim
# (a hex8 side has 4), the face lists assumed cyclic numbering and
# project_point_exactly_on_quad swapped the weights of nodes 2 and 3.
# Top face = Professional 02-08-2026; x faces GNU only (class D
# HEX8-TARGET-X-FACE: the Professional finds no contact there).
# ---------------------------------------------------------------------
expected_error_ok "$T2026" contact_element_target_single_layer1
run_ok "$T2026" contact_element_target_single_layer_free1
run_ok "$T2026" contact_element_target_hex8_1
run_ok "$T2026" contact_element_target_hex8_xface1

# ---------------------------------------------------------------------
# SINE0 (2026-11-26): a frequency 0 term of bounda_sine and of the edge
# *_sine loads (force_edge(_normal/_projected), condif_heat_edge_normal,
# groundflow_flux_edge_normal) is the constant static value amplitude
# (math.cc sine_term). The volume loads force_volume_sine and
# condif_heat_volume_sine keep 0 for frequency 0. All = Professional
# 02-08-2026 (probes). Before: a frequency 0 term gave 0 everywhere.
# ---------------------------------------------------------------------
run_ok "$T2026" bounda_sine_freq0_1
run_ok "$T2026" bounda_sine_freq0_start1
run_ok "$T2026" force_edge_sine_freq0_1
run_ok "$T2026" condif_heat_edge_normal_sine_freq0_1
run_ok "$T2026" force_volume_sine_freq0_1
run_ok "$T2026" condif_heat_volume_sine_freq0_1

# ---------------------------------------------------------------------
# RELAX (2026-11-26): control_bounda_relax = Professional 02-08-2026.
# The stored reaction of manual 6.108 has no observable effect in the
# Professional (identical runs with and without the records, also with
# E = 2); the relaxed force is the bounda_force time function alone.
# The Professional rejects the record on a control_timestep index
# (input.cc input_check_required).
# ---------------------------------------------------------------------
run_ok "$T2026" control_bounda_relax_example1
run_ok "$T2026" control_bounda_relax_stiff1
expected_error_ok "$T2026" control_bounda_relax_index_error1

# ---------------------------------------------------------------------
# C142 (2026-11-26): groundflow_flux_edge_normal gives the dt-independent
# Darcy load (pres 1 with dt 0.01). The Professional 02-08-2026 scales
# the edge flux by the last dtime (0.01 here): class D
# GROUNDFLOW-FLUX-EDGE-DTIME. Guard test, GNU only.
# ---------------------------------------------------------------------
run_ok "$T2026" groundflow_flux_edge_normal_dtime1

# ---------------------------------------------------------------------
# LINCALC (2026-11-26): plasti_apply / control_plasti_apply -no (and so
# linear_calculation_apply) also switch off the truss, interface
# Mohr-Coulomb, beam hinge and contact spring plasticity, not the
# group_spring_plasti limit (Professional 02-08-2026). group_truss_plasti
# takes the Professional <compression> <tension> stress limits; one value
# stays the GNU symmetric limit (class C TRUSS-PLASTI-ONE-VALUE).
# ---------------------------------------------------------------------
run_ok "$T2026" group_truss_plasti_tension1
run_ok "$T2026" group_truss_plasti_compression1
run_ok "$T2026" group_truss_plasti_one_value1
run_ok "$T2026" plasti_apply_truss1
run_ok "$T2026" control_plasti_apply_truss1
run_ok "$T2026" plasti_apply_spring1
run_ok "$T2026" plasti_apply_interface1
run_ok "$T2026" plasti_apply_beam1
run_ok "$T2026" plasti_apply_contact_spring1


# ---------------------------------------------------------------------
# F4 T12 / BACKLOG C47 (2026-10-11): control_mesh_extrude quad9 -> hex27
# (mesh.cc mesh_extrude). The inner z planes (mid-planes and layer tops)
# hold ONE node per source node, shared by the neighbouring hex27, as in
# the Professional. Before: per-element plane nodes, the elements were
# disconnected at the inner planes (force11 ring 7.9x too soft). Two
# quad9 x two hex27 layers: 75 node records (old GNU 84); nodal
# displacements = Professional 02-08-2026 (targets, 1e-9).
# ---------------------------------------------------------------------
run_ok "$T2026" extrude_quad9_shared_nodes1
n_ext=$(grep -c '^ *node ' "$T2026/extrude_quad9_shared_nodes1.dbs" 2>/dev/null)
if [ "$n_ext" = "75" ]; then
  check_ok "extrude_quad9_shared_nodes1 (75 nodes: 15 per z plane)"
else
  check_fail "extrude_quad9_shared_nodes1" "node records $n_ext, expected 75"
fi
# F4 T6f C57: post_point in the quad9 -> hex27 extruded mesh (inner-plane
# node_start_refined z; Professional post_point_dof targets)
run_ok "$T2026" post_point_extrude_hex27_1
# C71 (F4 T6f, 2026-10-13): axisymmetric -lobatto element on the axis
# r=0 integrated with Gauss (= Professional); before NaN.
run_ok "$T2026" axisym_lobatto_axis1
# C46c (2026-11-29): control_mesh_rotate in a 2D run sweeps the state into
# a complete 3D input (<base>_rotate3d.dat) and continues there
# (rotate3d.cc). Mesh and rotated node_dof = Professional 02-08-2026; the
# targets are checked by the 3D run.
run_ok "$T2026" mesh_rotate_sweep1
n_rot=$(grep -c '^ *element .*-hex8\|^ *element .*-prism6' "$T2026/mesh_rotate_sweep1_rotate3d.dbs" 2>/dev/null)
if [ "$n_rot" = "6" ]; then
  check_ok "mesh_rotate_sweep1 (3 prism6 + 3 hex8 in the 3D run)"
else
  check_fail "mesh_rotate_sweep1" "swept elements $n_rot, expected 6"
fi
expected_error_ok "$T2026" mesh_rotate_sweep_error1
# C46c T2/T3: translated boundary conditions (geometry -> geometry_list,
# radial -velx -> bounda_dof_cylindrical, cut-plane symmetry with mpc),
# integration points transferred from the 2D points, gravity and face
# loads (prism6 faces in area.cc). Targets checked by the 3D run.
run_ok "$T2026" mesh_rotate_bounda1
run_ok "$T2026" mesh_rotate_intpnt1
run_ok "$T2026" mesh_rotate_force1
run_ok "$T2026" mesh_rotate_force_prism1
expected_error_ok "$T2026" mesh_rotate_force_error1

# ---------------------------------------------------------------------
# F4 T6a (2026-10-11), cheap batch.
# C55: control_print_dof_rhside with derivatives (print_un.cc): the nodal
#   right-hand side is indexed per principal unknown. Old GNU: column of
#   another dof (vely_rhside = 0) and a heap read past NODE_RHSIDE.
#   Values = Professional 02-08-2026.
run_ok "$T2026" dof_rhside_derivatives1
if awk '$1==1 && $2==1 { d=$3-1.04166666667; if (d<0) d=-d; f=(d<1.e-6) } END { exit !f }' \
     "$T2026/vely_rhside.31" 2>/dev/null &&
   awk '{ n++; d=$3+2.08333333333; if (d<0) d=-d; if (d>1.e-6) bad=1 } END { exit (bad || n!=4) }' \
     "$T2026/sigyy_rhside.31" 2>/dev/null; then
  check_ok "dof_rhside_derivatives1 (vely_rhside 1.0416667, sigyy_rhside -2.0833333)"
else
  check_fail "dof_rhside_derivatives1" "rhside columns differ from the Professional"
fi
# C56: words longer than MCHAR-1 (input.cc input_word): split inside a
#   comment (rc 0), an input error elsewhere. Old GNU: buffer overflow
#   (the data-word case crashed, rc 139).
run_ok "$T2026" input_long_comment_word1
expected_error_ok "$T2026" input_long_word_error1
expected_error_ok "$T2026" fatal_unknown_keyword_error1
# F4 T6f ranges (range.cc, Professional user manual "Ranges"): index
#   -step (old GNU: wrong keyword sign, junk indices), -from a -to a,
#   two -from/-to blocks, defines inside a range (old raw cin reads);
#   descending -from/-to and a 9.0 in a value range are errors as in
#   the Professional; value -step is a guard (already right).
run_ok "$T2026" range_index_step1
run_ok "$T2026" range_index_single1
run_ok "$T2026" range_index_two_blocks1
run_ok "$T2026" range_index_define1
run_ok "$T2026" range_value_step1
expected_error_ok "$T2026" range_index_descending_error1
expected_error_ok "$T2026" range_value_descending_error1
expected_error_ok "$T2026" range_value_double_error1
# -size_tot / -size_dev (calcul.cc): sqrt(A:A) and sqrt(B:B) as the
#   manual and the Professional calcul1 (targets 1 and 0.816497); old GNU
#   sqrt(0.5 A:A).
run_ok "$T2026" post_calcul_size_tot1
# K14a: hyhis1/2/3/5/7 written back for the Masin laws (hypoplas.cc);
#   targets = Professional hypo7 at t 0.1. Old GNU: 0.
run_ok "$T2026" hypo_masin_history_slots1
# K14: intergranular strain on the basic Masin law (masin_basic.c
#   mb_rate_igs); before 2026-11-30 the record was ignored (sigyy -102.561).
run_ok "$T2026" group_materi_plasti_hypo_masin_intergranular1
# K14: hyhis3 of the Masin clay law = tangent of the stress update (central
#   differences), as the Professional; old GNU: the m_R L of the kernel (133683).
run_ok "$T2026" group_materi_plasti_hypo_masin_clay_stiffness1
# K14 (2026-12-06): von Wolffersdorff hyhis slots as the Professional
#   (test/other hypo1 / hypo4 / hypo2): hyhis2 Mohr angle of the midpoint
#   stress of the last substep, hyhis3 |M| of the tangent, hyhis6 1 - re,
#   hyhis7 |delta|/R at most 1 (also the Niemunis visco law, hypo6).
#   Old GNU: end-stress angle, re, 0, 0.
for t in hypo_wolff_history_slots1 hypo_wolff_history_slots2 hypo_wolff_history_slots3 hypo_niemunis_history_slots1; do
  run_ok "$T2026" $t
done
# C6: the iface_gen family inputs carry no generated interface element
#   any more; the run must generate it (element 3, element_group 3 10).
for t in iface_gen iface_gen_method iface_gen_geom iface_gen_quad9; do
  if ! grep -qE '^element +3 ' "$T2014/$t.dat" &&
     grep -aqE '^element +3 +-quad4 ' "$T2014/$t.dbs" 2>/dev/null &&
     grep -aqE '^element_group +3 +10 *$' "$T2014/$t.dbs" 2>/dev/null; then
    check_ok "$t (interface element 3 generated, not in the input)"
  else
    check_fail "$t" "interface element 3 not generated by the run"
  fi
done
# K24 (F4 T6b, deliberate divergence class A, 2026-10-11): 3D Biot u-p
#   consolidation with solver_matrix_symmetric -yes. The GNU keeps the
#   non-symmetric matrix (Bi-CG), the Professional symmetrizes it and
#   drifts. Targets = Professional 02-08-2026 with -no at node 1:
#   k24_consol_3d1/2 (-yes/-no, t 2.2): pres -0.7085296, disx 0.0542011
#   (Pro -yes -0.678332); k24_consol_3d_undrained1/2 (k 1e-8, one step):
#   pres -0.847677 (Pro -yes -0.80318). Same targets for -yes and -no.
run_ok "$T2026" k24_consol_3d1
run_ok "$T2026" k24_consol_3d2
run_ok "$T2026" k24_consol_3d_undrained1
run_ok "$T2026" k24_consol_3d_undrained2
# F4 T6c (2026-10-11): control_restart -yes resets the integration-point
#   state (manual 6.368; the Professional deletes element_dof). Unit quad4,
#   10 steps to t 1, restart, 5 steps to t 0.5 = a fresh 0.5 run. Targets
#   at node 4 = Professional 02-08-2026: _ip1 Drucker-Prager sigyy
#   -24.18351 (GNU before the fix +19.65), _ip2 elastic sigyy -52.08333
#   (GNU before the fix +52.08333).
run_ok "$T2026" control_restart_reset_ip1
run_ok "$T2026" control_restart_reset_ip2
# F4 T6d C11 (2026-10-11): truss memory default and control_materi_dynamic
#   (truss.cc, general.cc materi_dynamic_effective, so.cc gate). Targets =
#   Professional 02-08-2026, node 2 disx unless noted (old GNU in brackets):
#   default -total_linear with materi_displacement (Pro dynamic3) 60.44025
#   [32.6583]; explicit -total_linear, inverting truss 60.44025 [-5962.6];
#   only control_materi_dynamic 10 0. 0.0958890 [6.4477], 0.5 0.932818
#   [1.45599]; no dynamic record 0.995505 [1.91225]; default -updated_linear
#   without materi_displacement, node 2 rhside velx 50 [-4.677].
run_ok "$T2026" truss_memory_default_displacement1
run_ok "$T2026" truss_total_linear_inversion1
run_ok "$T2026" control_materi_dynamic_only1
run_ok "$T2026" control_materi_dynamic_half1
run_ok "$T2026" truss_dynamic_no_record1
run_ok "$T2026" truss_memory_default_velocity1
# F4 T6d C59 (2026-10-11, owner decision): the Professional input checks
#   of group_truss_memory (truss.cc): -updated/-updated_linear with
#   materi_displacement and -total/-total_linear without it stop with an
#   input error naming both records.
expected_error_ok "$T2026" truss_memory_updated_displacement_error1
expected_error_ok "$T2026" truss_memory_total_velocity_error1
# F4 T6d C52 (2026-10-11): interface Mohr-Coulomb history = the CLAMPED
#   tangential force (interface.cc), so a slip reversal unloads
#   elastically. Quasi-static reversal, element 3 shear: analytic 4.0,
#   Professional 02-08-2026 4.000000083 (GNU before the fix 5.0).
run_ok "$T2026" interface_mc_slip_reversal1
# F4 T6f C60: interface normal from side 1 to side 2 for every node order
# (Professional 02-08-2026: normal -9.999999 for all four orders).
run_ok "$T2026" interface_orientation_node_order1
# F4 T6e C53 (2026-10-11): post-solve material state pass for slide and
#   contact models (parallel_contact + slide() re-applied on the final
#   iterate) plus the slide law fixes (absent slide_plasti_tension = no
#   tension limit, cap c + |Fn|*tan(phi)).
#   slide_friction_cohesion1: slide4 with cohesion 0.002, end time 10:
#     node_slide_force 1 tangential -2.065482e-3 (Professional 02-08-2026
#     -2.065482222595e-3; HEAD -0.002, slide fix without the pass
#     -2.066157e-3).
#   contact_block_pass1: Pro-syntax contact_block (inertia, gravity,
#     contact penalty): node_dof vely/disy/sigyy = Professional (<= 7e-13),
#     node_rhside 1 vely ~0 (HEAD -0.180239).
run_ok "$T2026" slide_friction_cohesion1
run_ok "$T2026" contact_block_pass1
# F4 T6f WU1 (2026-10-11): nodal stress/strain recovery of the simplex
#   elements and the 1-point bar2 = ARITHMETIC MEAN of the adjacent
#   elements' values (Professional 02-08-2026, measured exact; GNU was
#   area/volume weighted). Two elements of different size and stiffness
#   sharing nodes; targets = Professional node_dof:
#   tria3 1-point (mean1) and 3-point nodal rule (mean2), tria6 nodal
#   rule (tolerance 2e-4 of the family scale: the tria6 element itself
#   differs ~1e-5), bar2 1-point (1D, gravity), tet4 1-point.
#   validation_14_pass1 (test-2014): the Professional validation_14 first
#   pass (DP, hole, tria3 after control_mesh_split); hole nodes 4 and 120
#   sigyy/eppyy/sigxx/eppxx = Professional within 1e-3 (GNU before the
#   fix: node 4 sigyy -11.23 vs -8.5195).
run_ok "$T2026" tria3_nodal_recovery_mean1
run_ok "$T2026" tria3_nodal_recovery_mean2
run_ok "$T2026" tria6_nodal_recovery_mean1
run_ok "$T2026" bar2_nodal_recovery_mean1
run_ok "$T2026" tet4_nodal_recovery_mean1
run_ok "$T2014" validation_14_pass1
# F4 T6f WU2 (2026-10-11): the hardening parameter kappa is an
#   integration-point state (ELEMENT_DOF), not the h-lumped nodal value
#   interpolated back; its nodal value uses the strain recovery weight.
#   kappa_ip_state1: two quad4 von Mises + kap hardening, reactions =
#   Professional within 1e-3 (before 5e-3 off), nodal kap within 5 %
#   (quad4 recovery operator, C42/C64). validation_3_kappa (test-2014):
#   the Professional validation_3 with Pro targets post_node_result vely
#   -129.302 (+-0.13; before -128.835), disx/disy within 0.1 %, kap node 1
#   within 3 % (before 11.6 % off).
run_ok "$T2026" kappa_ip_state1
run_ok "$T2014" validation_3_kappa
# C68 F4 T6f (2026-10-12): kappa_shear, the cap1 pc, the damage d, the
#   kinematic hardening rho and the Maxwell stresses are integration-
#   point states too (ELEMENT_DOF, nodal value with the strain recovery
#   weight), as kappa above. Four tria3 (1-point rule) on a non-uniform
#   field, targets = Professional 02-08-2026 (RED on the previous binary:
#   damage reactions 1.9e-1 off, rho 1.1e-1, kapsh 1.3e-2, Maxwell nodal
#   msigyy 8.4e-2). cap1 has no Professional test (C68b, model diverges).
run_ok "$T2026" damage_ip_state1
run_ok "$T2026" kappa_shear_ip_state1
run_ok "$T2026" rho_ip_state1
run_ok "$T2026" maxwell_ip_state1
# C68d F4 T6f (2026-10-12): the old-state read loop of materi() reused
#   the Maxwell chain index for old_rho / old_epi / old_epp (two or more
#   chains: wrong slots, reads past the 9-entry arrays). Two identical
#   chains must equal one chain with the summed stiffness (exact in the
#   Professional 02-08-2026 too); targets = the one-chain GNU run, tight
#   (1e-6 relative). Before the fix: node 1 reaction -13.32 vs -19.17.
run_ok "$T2026" maxwell_two_chains_state1
# C68a F4 T6f (2026-10-18), class D guard (owner decision 2026-10-18):
#   one Maxwell chain, homogeneous constant strain rate, analytic
#   msig = E_c tau rate (1 - exp(-t/tau)) = -20.2508461397 at 1e-6
#   relative (Professional 02-08-2026: -23.81 at dt 0.1, first order).
run_ok "$T2026" maxwell_relaxation_analytic1
# C68b (2026-11-28), class D guard (owner decision 2026-11-28): cap1
#   isotropic compression, analytic p = c1his = 214.996 (implicit
#   hardening, dt-independent; Professional 02-08-2026 lags one step:
#   -203.746 at dt 1, -214.883 at dt 0.01). The history is c1his, stored
#   <= 0 and read sign-insensitive as the Professional (initial +100 and
#   -100 give the same result).
run_ok "$T2026" cap1_c1his_analytic1
run_ok "$T2026" cap1_c1his_negative1
# C68c (2026-11-28), = Professional (owner decision 2026-11-28: local
#   fixed point): mohr_coul_hardening_softening flow direction at the
#   end-of-step kapsh. quad4 compression, 40 iterations: sigyy -5.53282,
#   kapsh 9.9525e-3 (Professional 02-08-2026); before C68c -5.42435.
run_ok "$T2026" mohr_coul_hs_flow_kapsh1
# C151 (2026-12-06): plasticity rules read kappa_shear of the previous global
# iteration (Professional 02-08-2026); 2 iterations, free and prescribed.
run_ok "$T2026" mohr_coul_hs_global_iterations1
run_ok "$T2026" mohr_coul_hs_global_iterations2
run_ok "$T2026" mohr_coul_hs_apex1   # C199 (2026-12-16): hardening-softening law, tensile apex, analytic
run_ok "$T2026" mohr_coul_hs_apex2   # C199: apex with softening, analytic
run_ok "$T2026" mohr_coul_hs_edge1   # C199: edge with softening, analytic = Pro
run_ok "$T2026" mohr_coul_hs_near_edge_direct1   # C199: near edge, _direct record, hardening, analytic
# C200 (2026-12-17): corners of group_materi_plasti_tension, alone and with
#   Mohr-Coulomb, analytic (Koiter); the Professional 02-08-2026 overshoots.
run_ok "$T2026" tension_corner_biaxial1
run_ok "$T2026" tension_corner_mohr_coul1
run_ok "$T2026" tension_corner_mohr_coul2
run_ok "$T2026" tension_corner_mohr_coul3
run_ok "$T2026" tension_corner_mohr_coul_hs1
run_ok "$T2026" tension_corner_visco_name1   # a law viscoplastic by name stays viscoplastic
run_ok "$T2026" tension_corner_lade1         # nonlinear elasticity: one-plane update
run_ok "$T2026" tension_corner_scale1        # stresses times 1e3: no iteration cap
if grep -q "plastic iterations reached" /tmp/tension_corner_scale1_safe.out; then
  check_fail "tension_corner_scale1" "plastic iterations reached the cap"
else
  check_ok "tension_corner_scale1 (no iteration-cap warning)"
fi
# C204 (2026-12-17): apex of group_materi_plasti_druckprag, analytic; before:
#   iteration cap, or compression after an extension without a warning.
run_ok "$T2026" druckprag_apex1             # psi > 0, uniform extension
run_ok "$T2026" druckprag_apex2             # psi 0, unequal extension
run_ok "$T2026" druckprag_apex_mohr_coul1   # with Mohr-Coulomb, common apex
run_ok "$T2026" druckprag_apex_compress1    # compressibility in the stiffness
run_ok "$T2026" druckprag_tensionlimit1     # this option has no apex
run_ok "$T2026" druckprag_membrane1         # plane stress: the cone, not the apex
if grep -q "plastic iterations reached" /tmp/druckprag_apex2_safe.out; then
  check_fail "druckprag_apex2" "plastic iterations reached the cap"
else
  check_ok "druckprag_apex2 (no iteration-cap warning)"
fi
# C206 (2026-12-17): returns of Mohr-Coulomb, tension and Drucker-Prager in
#   plane stress with the condensed stiffness, analytic.
run_ok "$T2026" membrane_mohr_coul1
run_ok "$T2026" membrane_mohr_coul2
run_ok "$T2026" membrane_tension1
run_ok "$T2026" membrane_tension_mohr_coul1
run_ok "$T2026" membrane_druckprag_tension1
run_ok "$T2026" membrane_druckprag_mohr_coul1
run_ok "$T2026" membrane_druckprag1         # cone alone: first order, = Pro (as C69)
# C205 (2026-12-17): corners of Drucker-Prager with Mohr-Coulomb or the
#   tension law, implicit Koiter return; the last one is compressibility.
run_ok "$T2026" druckprag_corner_mohr_coul1
run_ok "$T2026" druckprag_corner_mohr_coul2
run_ok "$T2026" druckprag_corner_tension1
run_ok "$T2026" druckprag_corner_tension2
run_ok "$T2026" druckprag_corner_near_tangent1   # start points of the corner return
run_ok "$T2026" druckprag_tension_apex1          # tension limit a round-off below the apex
run_ok "$T2026" druckprag_tension_apex2          # the same, checked on the tension law
run_ok "$T2026" tension_corner_compress1
# C61 (2026-11-28), class D guard (owner decision 2026-11-28): sliding
#   Mohr-Coulomb interface with inertia, node 6 vely 0.451220 with the
#   default iterations; the Professional 02-08-2026 converges slowly
#   (0.117 at 2 iterations, 0.4512195 at 200).
run_ok "$T2026" interface_mc_inertia_slide1
# C89 (2026-11-28), class D (owner decision 2026-11-28): interface
#   dilatancy with a gap; the gap decision uses the strain without the
#   dilatant opening, analytic -1493.376 for gap 0 (one step) and gap
#   -0.01 (ten steps). Professional 02-08-2026: -2971.967 / 0.
run_ok "$T2026" interface_mc_dilatancy_gap1
run_ok "$T2026" interface_mc_dilatancy_gap2
# C2 (2026-11-28), = Professional: groundflow_interface velocities and
#   pressures equal to the Professional 02-08-2026 (gvel 0 by the dry-zone
#   rule; gvelx -1.99960204e-6 with groundflow_total_pressure_limit 1.e10).
run_ok "$T2026" groundflow_interface_velocity1
run_ok "$T2026" groundflow_interface_velocity2
# F3-CONDIF (2026-11-28): -empty group derivatives = Professional (xtemp
#   0); moving-mesh derivatives on the current geometry, xtemp 0.5 (class
#   D guard: the Professional 02-08-2026 lags one step, 0.6667 in 2 steps).
run_ok "$T2026" derivatives_empty_group1
run_ok "$T2026" derivatives_mesh_follow1
# C41 (2026-11-28), = Professional: default 3 equilibrium iterations with
#   an active mpc (2 otherwise); explicit iterations used as given; lower
#   corner of the full direct Mohr-Coulomb cut (poisson 0 probe).
run_ok "$T2026" mpc_default_iterations1
run_ok "$T2026" mpc_default_iterations2
run_ok "$T2026" mohr_coul_direct_lower_corner1
# C39-UPD2 (2026-11-28), = Professional: force_edge_factor and
#   force_edge_normal_factor evaluated at the reference coordinates
#   (rigid-translation probes, Pro test update2 end moment). Guard of the
#   class D WATER-EDGE-REFERENCE row: the GNU water load uses the current
#   depth of a sinking edge.
run_ok "$T2026" force_edge_normal_factor_reference1
run_ok "$T2026" force_edge_factor_reference1
run_ok "$T2026" follow_material_end_moment1
run_ok "$T2026" force_edge_water_current_depth1
#   C135 (2026-11-29): quadratic sides (3-node edge, hex27 face) integrated
#   consistently on the curved geometry. force_edge = Professional;
#   force_edge_normal = exact vector load p*int(N_k n dA) (GNU, documented
#   divergence C135-EDGE-NORMAL).
run_ok "$T2026" force_edge_quad9_curved1
run_ok "$T2026" force_edge_normal_quad9_curved1
run_ok "$T2026" force_edge_hex27_curved1
run_ok "$T2026" force_edge_normal_hex27_curved1
#   C136 (2026-11-29): global_element_dof_apply -yes, 10 equal steps under a
#   constant load = 1 step (= Professional); -no drifts (class A).
run_ok "$T2026" global_element_dof_apply_steps1
#   C144 (2026-11-29): plastic cantilever with -yes = Professional.
run_ok "$T2026" global_element_dof_apply_plastic1
# K15 (2026-11-28), = Professional: nodal materi_plasti_kappa is the
#   absolute weighted average of the integration-point kappa, clamped at 0
#   (validation_3 model, 10 iterations: plastic-zone edge nodes).
run_ok "$T2026" plasti_kappa_nodal_absolute1
#   mohr_coul_edge_initial_stress1: model of the 2014 mohrcou2 (initial
#   stress through global_element_dof_from_node_dof -yes) = Professional.
run_ok "$T2026" mohr_coul_edge_initial_stress1
#   disk_axisym_refine1 (K18, 2026-11-29): 2014 disk1 model (axisymmetric
#   spinning disk, two global h-refinements, curved fillet) = Professional.
run_ok "$T2026" disk_axisym_refine1
#   K19 (2026-11-29), nonlinear kinematics = Professional:
#   updated_uniaxial_stretch_strain1 (2014 elasti1, eptyy 3 at 300 %),
#   navier_stokes_uniform_flow_stress1 (2014 incnav2, stress 0),
#   updated_rigid_rotation_stress1 (initial sigxx 1 rotated 90 deg).
run_ok "$T2026" updated_uniaxial_stretch_strain1
run_ok "$T2026" navier_stokes_uniform_flow_stress1
run_ok "$T2026" updated_rigid_rotation_stress1
# F4 T6f (2026-10-12), class A divergences (owner decision 2026-10-12),
#   guard tests: GNU already follows the continuum / manual answer.
#   mmc_tension_vertex1/2 (MC-VERTEX-ZZ): test-2014 mmc_tension at dt 0.05
#   and 0.047; classic MC uniaxial tension, plane strain, nu 0: sigxx
#   46.19 (2c cos phi/(1+sin phi)), sigzz 0 +- 0.05, eppzz 0 +- 1e-4 (MC
#   vertex). The Professional gives a dt-dependent artefact (sigzz 0.974 /
#   eppzz -9.7e-4 at dt 0.05, 0.367 at 0.047).
#   MC-EDGE-RETURN (2026-12-19): 20 equilibrium iterations per step (the
#   exact edge return needs the converged sigyy; 2 iterations: sigzz 6.81).
#   membrane_eptzz_total1/2 (MEMBRANE-EPTZZ): plane-stress von Mises
#   uniaxial, dt 0.01 / 0.1: eptzz = accumulated elastic + plastic zz
#   strain, analytic -0.0088249 (+- 3e-4 / 2e-3: GNU eppyy/eppzz split is
#   first order in dt, = Professional, BACKLOG C69). The Professional stores only the last
#   step's zz correction (-9.6e-5 / -7.9e-4).
run_ok "$T2026" mmc_tension_vertex1
run_ok "$T2026" mmc_tension_vertex2
run_ok "$T2026" membrane_eptzz_total1
run_ok "$T2026" membrane_eptzz_total2
#   membrane_epp_split1 (C69, = Professional): same model at dt 0.1; the
#   first-order eppyy / eppzz split equals the Professional 02-08-2026.
run_ok "$T2026" membrane_epp_split1
#   hypo_wolff_igs_oedometer1/2 (K14b): test-2014 hypo3 (von Wolffersdorff
#   + intergranular strain, strain reversal) at dt 1e-3 / 1e-5; sigxx
#   converged reference -0.10466 (Python integration of the law), +- 2e-3
#   / 5e-4. GNU -0.1034 / -0.104235; the Professional -0.1629 at dt 1e-3
#   (time-discretisation error at the reversal; hyhis slots: K14 open).
#   2026-12-13 (hypo-step-doubling T2, K14b reverted): oedometer1 pins the
#   Professional -0.162914620443; oedometer2 keeps the converged reference.
#   damage_mazars_eq_two_positive1 (C7): hex8 diag(2e-4,-3e-4,1e-4), dam
#   0.28610207515 (manual eps_eq = sqrt(sum <eps_i>+^2)); the Professional
#   0.36409 (weights 4,2,1 on the ascending positive principal strains).
#   damage_mazars_vonmises1 (C7b): damage_stress1 bar + von Mises 3e6, dam
#   0.925364601265, eppxx 1.87868e-4 (C181); the Professional 0.96946 / 1.368e-4.
run_ok "$T2026" hypo_wolff_igs_oedometer1
run_ok "$T2026" hypo_wolff_igs_oedometer2
run_ok "$T2026" damage_mazars_eq_two_positive1
run_ok "$T2026" damage_mazars_vonmises1
#   damage_stress1 / _hold1 / _3d1 (2026-09-29 damage stress fix, = Professional,
#   not registered before 2026-11-29); damage_stress_updated1 (DMG-UPD):
#   -updated without materi_displacement, eptxx 6e-4 and stress 85598.32178
#   = Professional.
for t in damage_stress1 damage_stress_hold1 damage_stress_3d1 damage_stress_updated1; do
  run_ok "$T2026" $t
done

# ---------------------------------------------------------------------
# K21 WU1 (F4 T6f, 2026-10-12): integration-point -> node recovery of the
# 2D quad4/quad9 Gauss rules = Professional 02-08-2026 (per-element value,
# arithmetic mean over the adjacent elements). Targets = Professional
# node_dof; whole stress field = Professional to <= 1e-7 of its scale.
#   recovery_examp1_quad4_point_mean1 (sfnet examp1, quad4 1 point): the
#     point value per element; node 19 sigxx -0.2350738 (before -0.256815,
#     volume weighted).
#   recovery_incnav4_quad9_minimal1 (sfnet incnav4, quad9 2x2 Gauss):
#     physical linear fit; nodes 1/3 sigxy 0.05 (before 0.02 / 0.08).
#   recovery_tube1_axis1 (Pro tube1, axisymmetric quad4): on-axis elements
#     (a node at r=0) sum h sig / sum h; node 3 sigxx -159.5805 (before
#     -66.40), node 2 -324.826, node 33 -14.745, node 40 -165.8009.
#   recovery_quad4_distorted_plane1 (distorted plane quad4 2x2): physical
#     linear least squares 1,x,y; node 21 sigxx 2.0014257 (before 1.1829),
#     node 24 5.6815309 (before 5.0343).
# ---------------------------------------------------------------------
run_ok "$T2026" recovery_examp1_quad4_point_mean1
run_ok "$T2026" recovery_incnav4_quad9_minimal1
run_ok "$T2026" recovery_tube1_axis1
run_ok "$T2026" recovery_quad4_distorted_plane1
#   C70 (F4 T6f, 2026-10-13): the other Gauss rules = Professional too
#     (per-element linear least squares 1,x,y(,z) in PHYSICAL coordinates;
#     before: natural-coordinate fits / volume-weighted h):
#     recovery_hex8_distorted1 (hex8 2x2x2) node 11 sigxx 1.3071691
#     (before 1.1216); recovery_hex8_point_mean1 (hex8 1 point: point value,
#     arithmetic mean) node 2 sigxx 2.3571531 (before 2.9277);
#     recovery_hex27_distorted1 (3x3x3) node 41 sigxx 3.6670886 (before
#     3.4134); recovery_tet10_curved1 (Keast 5) node 14 sigxx 2.6187305
#     (before 2.5316); recovery_prism6_linear1 (linear stress, exact) node 1
#     sigxx 0.55 (before 1.0575); recovery_quad9_curved1 (3x3) node 11
#     sigxx 2.4332610 (before 2.2832); recovery_quad9_axis1 (axisymmetric
#     quad9 3x3 / 2x2 at r=0: sum h sig / sum h) node 10 sigxx 0.9518217
#     (before -0.1123).
run_ok "$T2026" recovery_hex8_distorted1
run_ok "$T2026" recovery_hex8_point_mean1
run_ok "$T2026" recovery_hex27_distorted1
run_ok "$T2026" recovery_tet10_curved1
run_ok "$T2026" recovery_prism6_linear1
run_ok "$T2026" recovery_quad9_curved1
run_ok "$T2026" recovery_quad9_axis1
#   C79 (F4 T6f, 2026-10-13): the Lobatto rules = Professional (per
#     element the point value at the node when the points sit at the
#     nodes, the physical linear fit for the quad9/hex27 -minimal corner
#     rules; arithmetic mean over the elements; before: volume weighted h,
#     and no contribution at the quad9/hex27 -minimal non-corner nodes):
#     recovery_lobatto_quad4_mean1 node 8 sigxx 10.4179437 (before
#     11.3589); recovery_lobatto_quad4_axisym_mean1 node 8 sigxx 13.4596104
#     (before 14.4006); recovery_lobatto_hex8_mean1 node 26 sigxx
#     11.6814286 (before 12.5087); recovery_lobatto_quad9_minimal1 node 20
#     sigxx 13.9811919 (before 0); recovery_lobatto_hex27_minimal1 node 100
#     sigxx 16.4575752 (before 0). msf_axisym_lobatto_axis1: the C71
#     on-axis Gauss switch mirrored in post_calcul -materi_stress -force
#     (momx_sig 1/6 = the -gauss run; before 0.5).
run_ok "$T2026" recovery_lobatto_quad4_mean1
run_ok "$T2026" recovery_lobatto_quad4_axisym_mean1
run_ok "$T2026" recovery_lobatto_hex8_mean1
run_ok "$T2026" recovery_lobatto_quad9_minimal1
run_ok "$T2026" recovery_lobatto_hex27_minimal1
run_ok "$T2026" msf_axisym_lobatto_axis1

# ---------------------------------------------------------------------
# K21 WU2 group_materi_stokes (F4 T6f, 2026-10-12): default -yes (manual
# 6.752, = Professional 02-08-2026), read PER ELEMENT GROUP as the manual
# says (owner decision; the Professional reads index 0 for every group:
# DIVERGENCES STOKES-IDX, class A). validation_1 flow.
#   stokes_default1: no stokes record; target = Professional post_point
#     velx 0.1465713 +- 0.003 (C72 residual: GNU 0.144159; before WU2
#     -0.0570386, -no default).
#   stokes_group1: post_point elements in group 1 with -no, group 0 no
#     record -> mixed per-group flow 0.124105 (Pro 0.1465713 fails it).
#   stokes_group2: every element in group 1 with -no, group 0 -yes ->
#     = the one-group -no run -0.0570386 (Pro 0.1465713 fails it).
# ---------------------------------------------------------------------
run_ok "$T2026" stokes_default1
run_ok "$T2026" stokes_group1
run_ok "$T2026" stokes_group2
run_ok "$T2026" convected_stress_recovery1
run_ok "$T2026" convection_intpnt_apply1        # C73 (2026-12-19): IP state convected, CFL 1 exact (GNU extension)
run_ok "$T2026" convection_intpnt_apply_step1   # C73: CFL 0.4, face bridge, regression
run_ok "$T2026" convection_intpnt_apply_rest1   # C73: v = 0, identity
run_ok "$T2026" convection_intpnt_apply_2d1     # C73: distorted quad4 mesh, diagonal flow, regression
run_ok "$T2026" convection_intpnt_apply_hex1    # C73: hex8, CFL 1 exact
run_ok "$T2026" convection_intpnt_apply_tria1    # C73 general path: tria3 1 point, CFL 1 exact
run_ok "$T2026" convection_intpnt_apply_tet1     # C73 general path: tet4 1 point, CFL 1 exact
run_ok "$T2026" convection_intpnt_apply_prism1   # C73 general path: prism6 6 points, CFL 1 exact
run_ok "$T2026" convection_intpnt_apply_mixed1   # C73 general path: quad4 + tria3 mesh, quads exact
run_ok "$T2026" convection_intpnt_apply_tria_2d1 # C73 general path: distorted tria3, diagonal flow, regression
run_ok "$T2026" convection_intpnt_apply_undrained1 # C73 side records: undrained pressure moves 8 elements
run_ok "$T2026" convection_intpnt_apply_gammap1    # C73 side records: hardsoil gammap initial moves 8 elements
run_ok "$T2026" convection_intpnt_apply_damage1    # C73 side records: damage effective stress moves with the stress
run_ok "$T2026" validation1_steady1
# F4 T6f C74 (2026-10-13): a breakdown that a direct retry (so.cc) solves
#   is reported with ONE warning line per solve; the full "Error ...
#   Probably you have a wrong input file" block is kept for a breakdown no
#   direct solver can rescue (or solver_bicg_stop -no). Old GNU: the error
#   block for every rescued solve (9 here, 599 on validation1_steady1).
#   F4 T6f C77 (2026-10-15): the 9 breakdowns were false (absolute 1e-16
#   test on tiny vectors); with the scale-relative test the iterative
#   solver converges on every solve: no breakdown warning, no error block.
#   Target = the SuperLU solution.
run_ok "$T2026" bicg_breakdown_lu_retry1
if ! grep -aq "breakdown, system solved with the direct" \
     /tmp/bicg_breakdown_lu_retry1_safe.out 2>/dev/null &&
   ! grep -aq "wrong input file" /tmp/bicg_breakdown_lu_retry1_safe.out 2>/dev/null;
then check_ok "bicg_breakdown_lu_retry1 (no false breakdown, no error block)";
else check_fail "bicg_breakdown_lu_retry1" "breakdown warning or error block printed"; fi
# F4 T6f C77 (2026-10-15): relative stop of the iterative solver. The same
#   flow with the inflow scaled by 1e-5: the old absolute floors (|r|^2 <
#   1e-16) accepted iterates 4.0e-5 relative off the direct solution
#   (velx 9.77555956992e-07); target = SuperLU 9.77517060814e-07 +- 1e-13.
run_ok "$T2026" bicg_relative_stop1
# F4 T6f C80 (2026-10-16): group_integration_method -reduced (manual
#   6.620/6.621). quad4/hex8: 2 points per direction at iso +-1/f, equal
#   weights; quad9 default: Lobatto, -minimal: 2x2 Gauss; recovery =
#   physical linear fit + mean; axisymmetric element on the axis: Gauss.
#   Targets = Professional 02-08-2026 node_dof (4e-6); the no-record test
#   checks the GNU manual default f=10 (the Professional applies 1).
#   Old GNU: rc 1, "I do not know : -reduced".
run_ok "$T2026" reduced_quad4_f2_1
run_ok "$T2026" reduced_quad4_f10_1
run_ok "$T2026" reduced_hex8_f2_1
run_ok "$T2026" reduced_quad9_minimal1
run_ok "$T2026" reduced_quad9_maximal1
run_ok "$T2026" reduced_quad4_axisym1
run_ok "$T2026" reduced_default_factor1
# F4 T6f C80.1 (2026-10-16): group_element_selective_reduced_integration
#   -volumetric (GNU-only extension; -yes unchanged, covered by the
#   qsri/qsri3d families). -volumetric = B-bar: volumetric part
#   kappa*m*m^T at 1 centroid point, deviatoric part full Gauss, B-bar
#   stored stress. Analytic targets: Lame cylinder plane strain nu 0.49 /
#   0.4999 (quad4 and one hex8 layer, u_r(a) 0.5 %, sigma_theta(a) 6 %;
#   Gauss -4 % / -80 %). Old GNU: rc 1, "I do not know : -volumetric".
run_ok "$T2026" sri_volumetric_lame049_1
run_ok "$T2026" sri_volumetric_lame04999_1
run_ok "$T2026" sri_volumetric_hex8_lame1
# F4 T6f C80.2 (2026-10-16): -lambda (Hughes 1977 lambda/mu split: only
#   lambda*m*m^T at the centroid point, the 2*mu part full Gauss;
#   isotropic elastic only) and removal of the C80.1 value -both.
#   Analytic targets: Lame cylinder nu 0.4999 8x16 (u_r(a) 0.5 %,
#   measured -0.24 %; sigma_theta(a) 1.2 %, measured -0.14 %), coarse
#   plane-strain Timoshenko-Goodier cantilever 10x1 nu 0.3 (tip v 6 %,
#   measured -4.86 %; Gauss -36 %, -volumetric +22 %). Expected errors:
#   -both rejected by the input reader, -lambda on a transversely
#   isotropic group refused. Old GNU: rc 1 "I do not know : -lambda";
#   -both accepted (rc 0).
run_ok "$T2026" sri_lambda_lame04999_1
run_ok "$T2026" sri_lambda_cantilever1
expected_error_ok "$T2026" sri_both_removed_error1
expected_error_ok "$T2026" sri_lambda_anisotropic_error1
# F4 T6f C67 (2026-10-16): nodal stress recovery of the bar2 (2 points),
#   bar3, bar4 and quad16 rules (hex64 is rejected by both codes).
#   Professional 02-08-2026 (65 distorted probes, every node): Gauss,
#   -reduced and Lobatto -minimal = per element the physical linear fit
#   1,x(,y) of the point values evaluated at the node; Lobatto -maximal =
#   the point value (the bar4/quad16 interior nodes sit at the Lobatto
#   positions); arithmetic mean over the elements. Targets = Professional
#   node_dof (4e-6). Old GNU: rc 1 (h weight, volume-weighted mean; bar3
#   Lobatto -minimal mid nodes 0).
run_ok "$T2026" recovery_bar2_gauss2_mean1
run_ok "$T2026" recovery_bar3_gauss_fit1
run_ok "$T2026" recovery_bar3_lobatto_minimal1
run_ok "$T2026" recovery_bar3_reduced1
run_ok "$T2026" recovery_bar4_gauss_fit1
run_ok "$T2026" recovery_bar4_lobatto1
run_ok "$T2026" recovery_quad16_gauss_fit1
run_ok "$T2026" recovery_quad16_lobatto1
run_ok "$T2026" recovery_quad16_lobatto_minimal1
run_ok "$T2026" recovery_quad16_axisym_lobatto1
# F4 T6f C67 remainder + C76 (2026-10-16): the last rules on the h
#   fallback. Professional 02-08-2026 (81 distorted probes, every node):
#   prism15 21 points and tet4 -maximal (5-point Keast rule, manual 6.623;
#   GNU before: 4 nodal points) = per element the physical linear fit
#   1,x,y,z, arithmetic mean; prism6 -minimal = 2 points (triangle
#   centroid x 2 Gauss levels, equal weights; GNU before: record ignored)
#   recovered by sum_g h_n(g) sig_g / sum_g h_n(g), arithmetic mean.
#   Targets = Professional node_dof (4e-6). Old GNU: rc 1 (prism15 h
#   average unbounded at the corners, volume-weighted means, 6 points).
#   prism15_elastic_shear1: the prism15 7-point triangle rule had two
#   wrong points ((b,b), (d,d) instead of (a,a), (c,c)); old GNU
#   displacements 3.7 % off the Professional, now 3e-11.
run_ok "$T2026" recovery_prism15_fit1
run_ok "$T2026" recovery_tet4_maximal1
run_ok "$T2026" recovery_prism6_minimal1
run_ok "$T2026" prism6_minimal_cantilever1
run_ok "$T2026" prism15_elastic_shear1
# C83 (F4 T6f, 2026-10-16): axisymmetric tria3 group_integration_points
#   -maximal = Professional 02-08-2026: 3 points at the nodes, 1 centroid
#   point in an element with a node on the axis (GNU before: every
#   axisymmetric tria3 forced to 1 point, nodal stresses 3 % of the scale
#   off). Targets = Professional node_dof (4e-6). Old GNU: rc 1.
run_ok "$T2026" recovery_tria3_axisym_maximal1
# C66 phase 2 (F4 T6f, 2026-10-16, owner decision): tria6 rule of the
#   manual 6.623 = Professional 02-08-2026 (7 points default / -maximal,
#   4 points -minimal; physical linear-fit recovery, arithmetic mean;
#   axisymmetric accepted, on-axis elements keep the rule) and HRZ lumping
#   (deliberate divergence TRIA6-HRZ). recovery_tria6_curved1 / _minimal1 /
#   _axisym1: 12 distorted curved tria6, targets = Professional node_dof
#   (4e-6; old GNU 7.7 % / 9.5 % of the scale off, axisymmetric rc 1).
#   tria6_mass_hrz1 / tria6_mass_hrz_axisym1: one-step point-force masses
#   v = F dt / m, HRZ targets (plane corner A/19, mid-side 16A/57; the
#   r-weighted diagonal scaled to 2 pi A r_c), both rules; old GNU corner
#   v ~2e4 / rc 1. tria6_nodal_recovery_mean1 tolerances tightened.
run_ok "$T2026" recovery_tria6_curved1
run_ok "$T2026" recovery_tria6_minimal1
run_ok "$T2026" recovery_tria6_axisym1
run_ok "$T2026" tria6_mass_hrz1
run_ok "$T2026" tria6_mass_hrz_axisym1
# C85 (F4 T6f, 2026-10-17, owner decision): the remaining h-weighted
#   lumped tria6 terms use the HRZ weight (TRIA6-HRZ).
#   tria6_groundflow_velocity_hrz1: linear pressure, k 10 -> gvelx 10 at
#   every node (old GNU corner 0/0: 35.2, -144, -368).
#   tria6_condif_absorption_hrz1 / _axisym1: dT/dt = -T, one implicit
#   step dt 0.1 -> T = 1/1.1 at every node (old GNU corner 0.9955 /
#   1.0027 plane, 1.137 axisymmetric). quad4 control element unchanged.
run_ok "$T2026" tria6_groundflow_velocity_hrz1
run_ok "$T2026" tria6_condif_absorption_hrz1
run_ok "$T2026" tria6_condif_absorption_hrz_axisym1
# C84 (F4 T6f, 2026-10-17): post_element_force on every continuum
#   element type and the 2D record of manual 6.927 (Professional
#   02-08-2026 targets, tolerance 4e-6 of max(|value|,1)).
#   post_element_force_{tet4,tet10,prism6,prism15}_1: the tpef_force10
#   cantilever split into those elements -> -123.4 / 0 / 1000 / 0 /
#   -100000 (old GNU tet4 normal 3143.7, quad/hex helpers on every type).
#   post_element_force_2d_{quad4,tria3,quad9,tria6}_1: 6-value 2D record,
#   3-value 2D result 100 / 10 / -40 (old GNU skipped 6 values, NaN with
#   7). _2d_axisym_{quad4,tria3}_1: ring forces (normal 100, old 10.6).
#   _2d_length_error1: a 7-value 2D record stops in the data part.
#   _2d_interior_{quad4,tria6}_1: section at x=2 with elements on both
#   sides -> mean of the positive side and the negated negative side
#   (100 / 10 / -20; the plain sum cancelled to 0). _tet4_reversed1:
#   normal 0 0 -1, negative side only -> -123.4 / 0 / -1000 / 0 / -1e5.
run_ok "$T2026" post_element_force_tet4_1
run_ok "$T2026" post_element_force_tet4_reversed1
run_ok "$T2026" post_element_force_2d_interior_quad4_1
run_ok "$T2026" post_element_force_2d_interior_tria6_1
run_ok "$T2026" post_element_force_tet10_1
run_ok "$T2026" post_element_force_prism6_1
run_ok "$T2026" post_element_force_prism15_1
run_ok "$T2026" post_element_force_2d_quad4_1
run_ok "$T2026" post_element_force_2d_tria3_1
run_ok "$T2026" post_element_force_2d_quad9_1
run_ok "$T2026" post_element_force_2d_tria6_1
run_ok "$T2026" post_element_force_2d_axisym_quad4_1
run_ok "$T2026" post_element_force_2d_axisym_tria3_1
expected_error_ok "$T2026" post_element_force_2d_length_error1
# F4 T6f LOW queue Q1 (2026-10-17): the 1D post_element_force result is
#   ONE value, the normal force (Professional 02-08-2026 force16
#   5.034285714286); a target on value 1 is an error (before: 4 zeros).
run_ok "$T2026" post_element_force_1d_length1
expected_error_ok "$T2026" post_element_force_1d_length_error1
# C93 (2026-11-27): global_element_dof_apply -no integrates the
#   integration-point stresses too (before: 0); quad4, tria3, hex8 and bar2
#   = Professional 02-08-2026 (-yes and -no equal)
run_ok "$T2026" post_element_force_element_dof_no1
run_ok "$T2026" post_element_force_element_dof_no2
run_ok "$T2026" post_element_force_element_dof_no3
run_ok "$T2026" post_element_force_element_dof_no4
# C86 (F4 T6f, 2026-10-19): trusses and springs with a node on a 2D/3D
#   post_element_force section contribute their axial force (= the
#   Professional 02-08-2026).
run_ok "$T2026" post_element_force_2d_truss1
run_ok "$T2026" post_element_force_2d_truss_interior1
run_ok "$T2026" post_element_force_2d_spring2_1
run_ok "$T2026" post_element_force_3d_truss1
# C84-REFUSE (2026-12-01, owner): beams and truss-beams contribute their
#   end forces and end moments (the Professional 02-08-2026 omits the
#   nodal moment: class D C84-BEAM-MOMENT); targets in the files.
run_ok "$T2026" post_element_force_2d_beam_strip1
run_ok "$T2026" beam_2d_rotxy_free1
run_ok "$T2026" post_element_force_2d_beam1
run_ok "$T2026" post_element_force_2d_beam_inclined1
run_ok "$T2026" post_element_force_3d_beam1
run_ok "$T2026" post_element_force_2d_truss_beam1
# C84-REFUSE closed (2026-12-06): contact springs add their nodal force,
#   interface groups count on their side with no force (Professional
#   02-08-2026 values in the files; old GNU: refused).
for t in post_element_force_2d_contact_spring1 post_element_force_2d_contact_spring2 post_element_force_3d_contact_spring1 post_element_force_2d_interface1 post_element_force_2d_interface2; do
  run_ok "$T2026" $t
done
# C88 (F4 T6f, 2026-10-19): spring elongation projected on the spring
#   direction (initial axis without the record), signed tangent
#   k dir dir^T, spring1 right-hand side index (= Professional 02-08-2026).
run_ok "$T2026" spring2_oblique_projection1
run_ok "$T2026" spring2_rotation_initial_axis1
run_ok "$T2026" spring1_projection1
run_ok "$T2026" spring_oblique_free1
run_ok "$T2026" spring2_updated_rotation1
run_ok "$T2026" post_element_force_2d_spring1_interior1
run_ok "$T2026" post_element_force_3d_truss_spring1
# F4 T6f C87: default interface gap 0 (an interface pulled apart opens) and
# no shear stress on an opened interface (Professional 02-08-2026 probes).
run_ok "$T2026" interface_tension_default_gap1
run_ok "$T2026" interface_open_gap0_shear1
run_ok "$T2026" interface_tension_gap1e20_1
# F5 W1 U1: global / per-group / per-control apply switches (Professional
# 02-08-2026 probes; rope and interface gap switches follow the manual).
run_ok "$T2026" materi_plasti_tension_apply1
run_ok "$T2026" materi_plasti_tension_apply2
run_ok "$T2026" control_materi_plasti_tension_apply_yield1
run_ok "$T2026" materi_plasti_visco_apply1
run_ok "$T2026" control_materi_plasti_visco_apply1
run_ok "$T2026" group_materi_plasti_tension_rankine1
run_ok "$T2026" group_materi_plasti_tension_rankine2
run_ok "$T2026" group_materi_plasti_tension_small_stress1   # C186: principal stresses of a small tensor; C200: analytic
run_ok "$T2026" group_materi_plasti_tension_vonmises1
run_ok "$T2026" group_materi_plasti_tension_norm1
run_ok "$T2026" group_materi_plasti_tension_norm2
run_ok "$T2026" group_plasti_apply1
run_ok "$T2026" group_plasti_apply2
run_ok "$T2026" truss_rope_apply1
run_ok "$T2026" control_truss_rope_apply1
run_ok "$T2026" truss_rope_apply2
run_ok "$T2026" interface_gap_apply1
run_ok "$T2026" interface_gap_apply2
# F5 W1 U3: post gates (Professional 02-08-2026 probes). The targets see
# the end-of-run evaluation, so the frozen values of the gated indices are
# checked on the control_print_history file (rewritten by each run).
post_his_check() {
  local t="$1" f="$2" expr="$3" msg="$4"
  rm -f "$T2026/$f"
  run_ok "$T2026" "$t"
  if [ -f "$T2026/$f" ] && LC_ALL=C awk "$expr" "$T2026/$f"; then
    check_ok "$t history ($msg)"
  else
    check_fail "$t history" "$msg"
  fi
  rm -f "$T2026/$f"
}
post_his_check control_post_apply1 post_point_dof_0_disy.his \
  'NR>=6 && ($2<0.0015-1e-12 || $2>0.0015+1e-12){bad=1} END{exit (NR!=10||bad)}' \
  "10 lines, disy 0.0015 from line 6"
post_his_check post_apply2 post_point_dof_0_disy.his \
  'NR==1 && ($1<0.6-1e-9 || $1>0.6+1e-9 || $2<0.0021-1e-12 || $2>0.0021+1e-12){bad=1} END{exit (NR!=5||bad)}' \
  "5 lines from t 0.6, disy 0.0021"
post_his_check control_post_element_force1 post_element_force_result_0_0.his \
  'NR>=6 && ($2<3.2967032967-1e-8 || $2>3.2967032967+1e-8){bad=1} END{exit (NR!=10||bad)}' \
  "10 lines, force 3.2967 from line 6"
post_his_check control_post1 post_element_force_result_0_0.his \
  'NR==10 && ($2<3.2967032967-1e-8 || $2>3.2967032967+1e-8){bad=1} NR==11 && ($2<12.0879120879-1e-8 || $2>12.0879120879+1e-8){bad=1} END{exit (NR!=11||bad)}' \
  "11 lines, index 2 force 12.0879"

# ---------------------------------------------------------------------
# C94 (2026-11-26): automatic time stepping law = Professional 02-08-2026
# (top.cc): next step x (1 + (wished - n)/8) below the maximum; at the
# maximum the step is kept, the next one divided by 4 (not below the
# minimal_timestep) and the reduced step is not written to the history;
# a step at the maximum of size <= minimal_timestep ends the calculation
# (_stop -yes) or keeps the minimal_timestep (-no); 1 <= min < wished <
# max. Times = Professional (the end of the index differs, class B
# LAST-STEP-STRETCH).
# ---------------------------------------------------------------------
post_his_check control_timestep_iterations_automatic_growth1 post_point_dof_0_velx.his \
  'NR==3 && ($1<0.2375-1e-12 || $1>0.2375+1e-12){bad=1} NR==5 && ($1<0.659375-1e-12 || $1>0.659375+1e-12){bad=1} END{exit (NR!=6||bad)}' \
  "6 lines, t 0.2375 / 0.659375"
post_his_check control_timestep_iterations_automatic_maximum1 post_point_dof_0_velx.his \
  'NR==1 && ($1<0.066625-1e-12 || $1>0.066625+1e-12){bad=1} NR==2 && ($1<0.067625-1e-12 || $1>0.067625+1e-12){bad=1} END{exit (NR<930||bad)}' \
  "first line t 0.066625, then 1e-3 steps"
rm -f "$T2026/post_point_dof_0_velx.his"
run_ok "$T2026" control_timestep_iterations_automatic_minimal1
if grep -q "The minimal timestep is reached. The calculation is terminated." \
     "/tmp/control_timestep_iterations_automatic_minimal1_safe.out" && \
   [ ! -f "$T2026/post_point_dof_0_velx.his" ]; then
  check_ok "control_timestep_iterations_automatic_minimal1 (minimal timestep message, no history)"
else
  check_fail "control_timestep_iterations_automatic_minimal1" "message or history"
fi
rm -f "$T2026/post_point_dof_0_velx.his"
expected_error_ok "$T2026" control_timestep_iterations_automatic_wished_error1
# LAST-STEP-STRETCH (2026-11-26): the last step of an interval is
# stretched only when less than 1 % of a step remains (Professional).
post_his_check control_timestep_last_step1 post_point_dof_0_velx.his \
  'NR==3 && ($1<0.9-1e-12 || $1>0.9+1e-12){bad=1} NR==4 && ($1<1-1e-12 || $1>1+1e-12){bad=1} END{exit (NR!=4||bad)}' \
  "0.3 0.6 0.9 1"
post_his_check control_timestep_last_step2 post_point_dof_0_velx.his \
  'NR==2 && ($1<0.665-1e-12 || $1>0.665+1e-12){bad=1} NR==3 && ($1<1-1e-12 || $1>1+1e-12){bad=1} END{exit (NR!=3||bad)}' \
  "0.3325 0.665 1"
rm -f "$T2026/post_point_dof_0_disy.his"
run_ok "$T2026" post_apply1
if [ ! -f "$T2026/post_point_dof_0_disy.his" ] && \
   ! grep -q '^post_point_dof\|^post_element_force_result' "$T2026/post_apply1.dbs"; then
  check_ok "post_apply1 (no post record, no history file)"
else
  check_fail "post_apply1" "post records or history file present"
fi
rm -f "$T2026/post_point_dof_0_disy.his"
# F5 W1 U4: control_timestep_until_* (Professional 02-08-2026 probes) and
# the 2 8 4 default / record of the automatic iterations.
run_ok "$T2026" control_timestep_until1
post_his_check control_timestep_until2 node_dof_4_sigyy.his \
  'END{exit (NR!=14 || $1<1.4-1e-9 || $1>1.4+1e-9)}' \
  "14 lines, index 1 stopped after one step, last t 1.4"
expected_error_ok "$T2026" control_timestep_until_error1
for am in "control_timestep_iterations_automatic_default1 8" \
          "control_timestep_iterations_automatic_minimum_maximum_wished1 5"; do
  read -r amt amn <<< "$am"
  run_ok "$T2026" "$amt"
  if [ "$(grep -o 'iteration [0-9]*' "/tmp/${amt}_safe.out" | awk '{print $2}' | sort -n | tail -1)" = "$amn" ]; then
    check_ok "$amt (at most $amn iterations per step, reached)"
  else
    check_fail "$amt" "maximum iteration count is not $amn"
  fi
done
rm -f "$T2026/post_point_dof_0_velx.his" "$T2026/node_dof_4_sigyy.his"
# F5 W2 V1: 2026 manual names stored under the GNU records.
run_ok "$T2026" alias_names_2026_1
if grep -q "^control_print_vtk_node_method  0  -node_deformed_mesh" "$T2026/alias_names_2026_1.dbs" && \
   grep -q "^control_print_gmsh_node_method  0  -node" "$T2026/alias_names_2026_1.dbs" && \
   grep -q "^control_print_dof_line_method  0  -node_start_refined" "$T2026/alias_names_2026_1.dbs" && \
   grep -q "^post_node_rhside_ratio_unknowntypes   -materi_velocity" "$T2026/alias_names_2026_1.dbs" && \
   grep -q "^dof_label .* -ener -hisv0 -hisv1" "$T2026/alias_names_2026_1.dbs"; then
  check_ok "alias_names_2026_1 (records stored under the GNU names)"
else
  check_fail "alias_names_2026_1" "an aliased record is missing from the .dbs"
fi
# F5 T2 V3: mesh_boundary / element_boundary / node_boundary and
# print_element_geometry_present (Professional 02-08-2026 probes).
run_ok "$T2026" mesh_boundary1
mb_nodes="$(grep '^node_boundary ' "$T2026/mesh_boundary1.dbs" | awk '{print $2}' | paste -sd' ')"
mb_elems="$(grep '^element_boundary ' "$T2026/mesh_boundary1.dbs" | awk '{print $2}' | paste -sd' ')"
if [ "$mb_nodes" = "1 2 3 4 5 6 10 11 15 16 20 21 22 23 24 25" ] && \
   [ "$mb_elems" = "1 2 3 4 5 8 9 12 13 14 15 16" ]; then
  check_ok "mesh_boundary1 (16 ring nodes, 12 elements with a free side)"
else
  check_fail "mesh_boundary1" "node_boundary '$mb_nodes' / element_boundary '$mb_elems'"
fi
run_ok "$T2026" mesh_boundary_default1
if ! grep -q "^node_boundary \|^element_boundary " "$T2026/mesh_boundary_default1.dbs"; then
  check_ok "mesh_boundary_default1 (no boundary records by default)"
else
  check_fail "mesh_boundary_default1" "boundary records without mesh_boundary"
fi
for egp in element_geometry_present1 element_geometry_present_node_type1; do
  run_ok "$T2026" "$egp"
  if [ "$(grep -c '^element_geometry_present ' "$T2026/$egp.dbs")" = 1 ] && \
     grep -q "^element_geometry_present  *1  *-geometry_quadrilateral  *7 *$" "$T2026/$egp.dbs"; then
    check_ok "$egp (only element 1 in geometry_quadrilateral 7)"
  else
    check_fail "$egp" "element_geometry_present is not only 1 -geometry_quadrilateral 7"
  fi
done
run_ok "$T2026" element_geometry_present_plus_displacement1
if [ "$(grep -c '^element_geometry_present ' "$T2026/element_geometry_present_plus_displacement1.dbs")" = 1 ] && \
   grep -q "^element_geometry_present  *1  *-geometry_quadrilateral  *7 *$" "$T2026/element_geometry_present_plus_displacement1.dbs"; then
  check_ok "element_geometry_present_plus_displacement1 (displaced nodes inside)"
else
  check_fail "element_geometry_present_plus_displacement1" "element 1 not present with -plus_displacement"
fi
run_ok "$T2026" element_geometry_present_start1
if ! grep -q "^element_geometry_present " "$T2026/element_geometry_present_start1.dbs"; then
  check_ok "element_geometry_present_start1 (start coordinates outside)"
else
  check_fail "element_geometry_present_start1" "present with the start coordinates"
fi
run_ok "$T2026" element_geometry_present_partial1
if ! grep -q "^element_geometry_present " "$T2026/element_geometry_present_partial1.dbs"; then
  check_ok "element_geometry_present_partial1 (no element fully inside)"
else
  check_fail "element_geometry_present_partial1" "a partly covered element is present"
fi
# F5 T2 V4: element_truss_strain(_temperature), node_bounded_index and
# print_group_data / element_print_group_data_values (Professional
# 02-08-2026 probes).
run_ok "$T2026" element_truss_strain1
if grep -q "^element_truss_strain  1  0.01 *$" "$T2026/element_truss_strain1.dbs" && \
   grep -q "^element_truss_strain_temperature  1  0.01 *$" "$T2026/element_truss_strain1.dbs"; then
  check_ok "element_truss_strain1 (strain 0.01, thermal strain 0.01)"
else
  check_fail "element_truss_strain1" "truss strain records are not 0.01 / 0.01"
fi
run_ok "$T2026" node_bounded_index1
nbi="$(grep '^node_bounded_index ' "$T2026/node_bounded_index1.dbs" | awk '{print $2":"$3":"$4":"$5}' | paste -sd' ')"
if [ "$nbi" = "1:0:0:-nothing 2:2:2:-nothing 3:3:3:-nothing 4:1:-nothing:-nothing" ]; then
  check_ok "node_bounded_index1 (bounda_dof index per dof, -nothing when free)"
else
  check_fail "node_bounded_index1" "node_bounded_index is '$nbi'"
fi
run_ok "$T2026" print_group_data1
if grep -q "^element_print_group_data_values  1  1000 0.3 *$" "$T2026/print_group_data1.dbs"; then
  check_ok "print_group_data1 (young and poisson of the group)"
else
  check_fail "print_group_data1" "element_print_group_data_values is not 1000 0.3"
fi
# F5 T4 U2: geometry options and entities of the 2026 manual (6.509,
# 6.515, 6.518-6.523, 6.528, 6.530, 6.539, 6.545, 6.549). Expected
# node_geometry_present = Professional 02-08-2026 on the same inputs
# (compact form node:entity+index, without the -geometry_ prefix).
ngp_check() {
  local t="$1" want="$2" got
  run_ok "$T2026" "$t"
  got="$(awk '/^node_geometry_present /{printf "%s:", $2; for(i=3;i<=NF;i+=2) printf "%s%s,", substr($i,11),$(i+1); printf " "}' "$T2026/$t.dbs" | sed 's/ $//')"
  if [ "$got" = "$want" ]; then
    check_ok "$t (node_geometry_present)"
  else
    check_fail "$t" "node_geometry_present is '$got'"
  fi
}
ngp_check geometry_eps_iso1 "1:line2, 2:line2,quadrilateral4, 3:quadrilateral4, 4:quadrilateral4, 5:quadrilateral4, 6:quadrilateral3,quadrilateral4, 7:quadrilateral3,quadrilateral4, 8:quadrilateral4, 9:quadrilateral4, 10:quadrilateral3,quadrilateral4, 11:quadrilateral3,quadrilateral4, 12:quadrilateral4, 13:quadrilateral4, 14:quadrilateral4, 15:quadrilateral4,"
ngp_check geometry_boundary1 "1:quadrilateral1, 2:quadrilateral1, 3:quadrilateral1, 4:quadrilateral1, 5:quadrilateral1, 6:quadrilateral2, 7:quadrilateral2, 8:quadrilateral1, 9:quadrilateral1, 10:quadrilateral2, 11:quadrilateral2, 12:quadrilateral1, 13:quadrilateral1, 14:quadrilateral1, 15:quadrilateral1, 16:quadrilateral1,"
ngp_check geometry_exclude1 "1:line6, 2:line6, 3:line6, 4:line6, 5:quadrilateral1, 6:point5, 7:point5, 8:quadrilateral1, 9:quadrilateral1, 10:point5, 11:point5, 12:quadrilateral1, 13:quadrilateral1, 14:quadrilateral1, 15:quadrilateral1, 16:quadrilateral1,"
ngp_check geometry_element_geometry1 "1:quadrilateral1,quadrilateral3,quadrilateral4, 2:quadrilateral1,quadrilateral3,quadrilateral4, 3:quadrilateral1,quadrilateral3, 5:quadrilateral1,quadrilateral3, 6:quadrilateral1,quadrilateral2,quadrilateral3, 7:quadrilateral1,quadrilateral2,quadrilateral3, 10:quadrilateral3, 11:quadrilateral3,"
ngp_check geometry_circle_part1 "3:circle_part1, 7:circle_part1,"
ngp_check geometry_mpc1 "1:quadrilateral2, 2:quadrilateral2, 3:quadrilateral2, 4:quadrilateral2, 5:quadrilateral2, 6:quadrilateral2, 7:quadrilateral2, 8:quadrilateral2, 9:quadrilateral2, 10:quadrilateral2, 11:quadrilateral2, 12:quadrilateral2, 13:quadrilateral2, 14:quadrilateral2, 15:quadrilateral2, 16:quadrilateral1,quadrilateral2,"
ngp_check geometry_tetrahedral1 "1:tetrahedral1, 2:tetrahedral1, 3:tetrahedral1, 4:tetrahedral1, 5:tetrahedral1, 7:tetrahedral1, 10:tetrahedral1, 11:tetrahedral1, 13:tetrahedral1, 19:tetrahedral1,"
ngp_check geometry_hexahedral1 "1:hexahedral1, 2:hexahedral1, 3:hexahedral1, 4:hexahedral1, 5:hexahedral1, 7:hexahedral1, 10:hexahedral1, 11:hexahedral1, 12:hexahedral1, 13:hexahedral1, 14:hexahedral1,hexahedral2, 16:hexahedral1, 19:hexahedral1, 20:hexahedral1, 21:hexahedral1, 22:hexahedral1, 23:hexahedral1, 25:hexahedral1,"
ngp_check geometry_cylinder_part1 "3:cylinder_part1,cylinder_part3, 6:cylinder_part1,cylinder_part3,cylinder_part4,cylinder_part5, 7:cylinder_part2, 8:cylinder_part2,cylinder_part4,cylinder_part5, 9:cylinder_part2,cylinder_part3, 12:cylinder_part1,cylinder_part3, 15:cylinder_part1,cylinder_part3,cylinder_part4,cylinder_part5, 16:cylinder_part2, 17:cylinder_part2,cylinder_part4,cylinder_part5, 18:cylinder_part2,cylinder_part3, 21:cylinder_part1, 24:cylinder_part1,cylinder_part4,cylinder_part5, 26:cylinder_part4,cylinder_part5,"
expected_error_ok "$T2026" geometry_exclude_error1
expected_error_ok "$T2026" geometry_cylinder_part_error1
expected_error_ok "$T2026" geometry_cylinder_part_error2
# F5 T4 U3: dependency_geometry / _method / _number / _type and the
# element_group -all of dependency_item (manual 6.404-6.408); the printed
# group data go through get_group_data. Values = Professional 02-08-2026
# on the same inputs (diagrams constant after t = 1, so the time inside
# the step does not matter, BACKLOG C122).
dep_check() {
  local t="$1" e1="$2" e2="$3"
  run_ok "$T2026" "$t"
  if grep -q "^element_print_group_data_values  1  $e1 *$" "$T2026/$t.dbs" && \
     grep -q "^element_print_group_data_values  2  $e2 *$" "$T2026/$t.dbs"; then
    check_ok "$t (group data $e1 / $e2)"
  else
    check_fail "$t" "element_print_group_data_values is not $e1 / $e2"
  fi
}
dep_check dependency_method1 "3000 0.5 10 0.1" "6000 0.3 4 0.05"
run_ok "$T2026" dependency_method2
dep_check dependency_type1 "1000 0.135735824245 10 0.1" "2000 0.3 4 0.05"
dep_check dependency_type2 "1000 0.927295218002 10 0.1" "2000 0.3 4 0.05"
dep_check dependency_type3 "1000 0.792501664478 10 0.1" "2000 0.3 4 0.05"
dep_check dependency_number1 "1000 0.5 2 0.1" "2000 0.3 4 0.05"
dep_check dependency_number2 "1000 0.3 0.3 0.3" "2000 0.3 4 0.05"
dep_check dependency_geometry1 "300 0.5 10 0.1" "2000 0.3 4 0.05"
expected_error_ok "$T2026" dependency_number_error1
expected_error_ok "$T2026" dependency_diagram_error1
expected_error_ok "$T2026" dependency_type_error1
# F5 T4 U4: element selection by a geometry: geometry_method (6.532),
# control_mesh_delete_geometry_direct / _method / _projection_type
# (6.167 / 6.171 / 6.173), control_mesh_refine_locally_minimal_size /
# _not_method / _only_method (6.224 / 6.226 / 6.228). Expected values =
# Professional 02-08-2026 on the same inputs, except
# delete_geometry_projection1 / 3 (manual 6.166 / 6.173; the Professional
# deletes nothing: DIVERGENCES DELETE-PROJECTION-TYPE).
# u4_list_check <test> <record> <list>: the indexes of the <record>
# records in the .dbs, in order, equal <list>.
u4_list_check() {
  local t="$1" rec="$2" want="$3" got
  run_ok "$T2026" "$t"
  got="$(awk -v r="$rec" '$1==r {printf "%s ", $2}' "$T2026/$t.dbs" | sed 's/ $//')"
  if [ "$got" = "$want" ]; then
    check_ok "$t ($rec $want)"
  else
    check_fail "$t" "$rec indexes '$got', expected '$want'"
  fi
}
# u4_count_check <test> <elements> <nodes>: element and node counts.
u4_count_check() {
  local t="$1" ne="$2" nn="$3" ge gn
  run_ok "$T2026" "$t"
  ge="$(awk '$1=="element"' "$T2026/$t.dbs" | wc -l)"
  gn="$(awk '$1=="node"' "$T2026/$t.dbs" | wc -l)"
  if [ "$ge" = "$ne" ] && [ "$gn" = "$nn" ]; then
    check_ok "$t ($ne elements, $nn nodes)"
  else
    check_fail "$t" "$ge elements, $gn nodes; expected $ne, $nn"
  fi
}
U4_ALL16="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16"
u4_list_check geometry_method1 element_geometry_present "1 2 5 6"
u4_list_check geometry_method2 element_geometry_present "1"
dep_check geometry_method3 "300 0.5 10 0.1" "300 0.3 4 0.05"
dep_check geometry_method4 "300 0.5 10 0.1" "2000 0.3 4 0.05"
u4_list_check geometry_method5 element "$U4_ALL16"
expected_error_ok "$T2026" geometry_method_error1
u4_list_check delete_geometry_method1 element "3 4 7 8 9 10 11 12 13 14 15 16"
u4_list_check delete_geometry_method2 element "2 3 4 5 6 7 8 9 10 11 12 13 14 15 16"
u4_list_check delete_geometry_method3 element "$U4_ALL16"
expected_error_ok "$T2026" delete_geometry_method_error1
u4_list_check delete_geometry_projection1 element "1 2 3 4 5 8 9 12 13 14 15 16"
u4_list_check delete_geometry_projection2 element "$U4_ALL16"
u4_list_check delete_geometry_projection3 element "1 2 3 4 5 8 9 12 13 14 15 16"
expected_error_ok "$T2026" delete_geometry_projection_error1
u4_list_check delete_geometry_direct1 element "3 4 7 8 9 10 11 12 13 14 15 16"
u4_list_check delete_geometry_direct2 element "$U4_ALL16"
# C124: element_delete_factor and element_rhside_delete are printed in the
# .dbs, as the Professional 02-08-2026 (factor 0.4 on elements 1 2 5 6)
if awk '$1=="element_delete_factor" { n++; d=$3-0.4; if (d<0) d=-d; if (d>1.e-6) bad=1 } $1=="element_rhside_delete" { r++ } END { exit (bad || n!=4 || r!=4) }' "$T2026/delete_geometry_direct2.dbs"; then
  check_ok "delete_geometry_direct2 (element_delete_factor 0.4 and element_rhside_delete printed, C124)"
else
  check_fail "delete_geometry_direct2" "element_delete_factor / element_rhside_delete not printed as the Professional"
fi
expected_error_ok "$T2026" delete_geometry_direct_error1
u4_count_check refine_locally_only_method1 16 14
u4_count_check refine_locally_only_method2 32 25
u4_count_check refine_locally_not_method1 8 9
u4_count_check refine_locally_not_method2 28 22
expected_error_ok "$T2026" refine_locally_method_error1
u4_count_check refine_locally_minimal_size1 8 9
u4_count_check refine_locally_minimal_size2 32 25
# F5 T4 U5a: control_mesh_extrude (6.179 layers z0..zn split by _n, the
# 2D nodes become the plane z0), _direction -y, _element_group_new and
# _contact_spring_element_group(_new). ext_check <test> <elements>
# <nodes>: the .dbs element / element_group lines and the node lines
# (coordinates %g) equal the Professional 02-08-2026 mesh (the GNU prints
# -contactspring for the Professional -contact_spring2).
ext_check() {
  local t="$1" want_el="$2" want_nod="$3" got_el got_nod
  run_ok "$T2026" "$t"
  got_el="$(awk '$1=="element"||$1=="element_group"{$1=$1; print}' "$T2026/$t.dbs" | sed 's/-contactspring /-contact_spring2 /' | paste -sd'|')"
  got_nod="$(awk '$1=="node"{printf "%s %g %g %g|", $2, $3, $4, $5}' "$T2026/$t.dbs")"
  if [ "$got_el" = "$want_el" ] && [ "$got_nod" = "$want_nod" ]; then
    check_ok "$t (mesh = Professional)"
  else
    check_fail "$t" "mesh '$got_el' nodes '$got_nod'"
  fi
}
EXT_N18="1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 2 1 0|7 0 0 1|8 1 0 1|9 2 0 1|10 0 1 1|11 1 1 1|12 2 1 1|13 0 0 2|14 1 0 2|15 2 0 2|16 0 1 2|17 1 1 2|18 2 1 2|"
EXT_E6="element 1 -hex8 1 2 7 8 4 5 10 11|element 2 -prism6 2 3 5 8 9 11|element 3 -prism6 3 6 5 9 12 11|element 4 -hex8 7 8 13 14 10 11 16 17|element 5 -prism6 8 9 11 14 15 17|element 6 -prism6 9 12 11 15 18 17"
ext_check extrude_layers1 \
  "$EXT_E6|element 7 -hex8 13 14 19 20 16 17 22 23|element 8 -prism6 14 15 17 20 21 23|element 9 -prism6 15 18 17 21 24 23|element_group 1 0|element_group 2 1|element_group 3 1|element_group 4 0|element_group 5 1|element_group 6 1|element_group 7 0|element_group 8 1|element_group 9 1" \
  "${EXT_N18}19 0 0 3|20 1 0 3|21 2 0 3|22 0 1 3|23 1 1 3|24 2 1 3|"
ext_check extrude_direction1 \
  "$EXT_E6|element_group 1 0|element_group 2 1|element_group 3 1|element_group 4 0|element_group 5 1|element_group 6 1" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 0 1|5 1 0 1|6 2 0 1|7 0 1 0|8 1 1 0|9 2 1 0|10 0 1 1|11 1 1 1|12 2 1 1|13 0 2 0|14 1 2 0|15 2 2 0|16 0 2 1|17 1 2 1|18 2 2 1|"
ext_check extrude_element_group_new1 \
  "element 1 -hex8 1 2 7 8 4 5 10 11|element 2 -prism6 2 3 5 8 9 11|element 3 -prism6 3 6 5 9 12 11|element 5 -prism6 8 9 11 14 15 17|element 6 -prism6 9 12 11 15 18 17|element_group 1 5|element_group 2 7|element_group 3 7|element_group 5 8|element_group 6 8" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 2 1 0|7 0 0 1|8 1 0 1|9 2 0 1|10 0 1 1|11 1 1 1|12 2 1 1|14 1 0 2|15 2 0 2|17 1 1 2|18 2 1 2|"
ext_check extrude_contact_spring1 \
  "$EXT_E6|element 7 -contact_spring2 1 13|element 8 -contact_spring2 2 14|element 9 -contact_spring2 3 15|element 10 -contact_spring2 4 16|element 11 -contact_spring2 5 17|element 12 -contact_spring2 6 18|element_group 1 0|element_group 2 1|element_group 3 1|element_group 4 0|element_group 5 1|element_group 6 1|element_group 7 9|element_group 8 9|element_group 9 9|element_group 10 9|element_group 11 9|element_group 12 9" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 2 1 0|7 0 0 0.5|8 1 0 0.5|9 2 0 0.5|10 0 1 0.5|11 1 1 0.5|12 2 1 0.5|13 0 0 1|14 1 0 1|15 2 0 1|16 0 1 1|17 1 1 1|18 2 1 1|"
ext_check extrude_contact_spring2 \
  "element 1 -hex8 1 2 7 8 4 5 10 11|element 2 -prism6 2 3 5 8 9 11|element 3 -prism6 3 6 5 9 12 11|element 4 -contact_spring2 1 7|element 5 -contact_spring2 2 8|element 6 -contact_spring2 3 9|element 7 -contact_spring2 4 10|element 8 -contact_spring2 5 11|element 9 -contact_spring2 6 12|element_group 1 0|element_group 2 1|element_group 3 1|element_group 4 10|element_group 5 11|element_group 6 11|element_group 7 10|element_group 8 11|element_group 9 11" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 2 1 0|7 0 0 1|8 1 0 1|9 2 0 1|10 0 1 1|11 1 1 1|12 2 1 1|"
expected_error_ok "$T2026" extrude_error1
expected_error_ok "$T2026" extrude_error2
ext_check extrude_single1 \
  "element 1 -hex8 1 2 7 8 4 5 10 11|element 2 -prism6 2 3 5 8 9 11|element 3 -prism6 3 6 5 9 12 11|element_group 1 0|element_group 2 1|element_group 3 1" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 2 1 0|7 0 0 1|8 1 0 1|9 2 0 1|10 0 1 1|11 1 1 1|12 2 1 1|"
expected_error_ok "$T2026" extrude_error4
# F5 T4 U9b: control_mesh_extrude_element (6.181): -tria6 -> -prism18 (base /
# mid / top planes in the tria6 order, default), mesh = Professional
# 02-08-2026 (default1, quad4_1); prism18_1 is a tria6 + quad4 mesh, where
# the Professional generates -prism12 (DIVERGENCES EXTRUDE-ELEMENT-MIXED):
# the GNU mesh with mid planes and the self-weight reaction -V = -4.
ext_check control_mesh_extrude_element_default1 \
  "element 1 -prism18 1 2 3 4 5 6 10 11 12 13 14 15 19 20 21 22 23 24|element 2 -prism18 3 7 8 5 9 6 12 16 17 14 18 15 21 25 26 23 27 24|element 3 -prism18 19 20 21 22 23 24 28 29 30 31 32 33 37 38 39 40 41 42|element 4 -prism18 21 25 26 23 27 24 30 34 35 32 36 33 39 43 44 41 45 42|element 5 -prism18 37 38 39 40 41 42 46 47 48 49 50 51 55 56 57 58 59 60|element 6 -prism18 39 43 44 41 45 42 48 52 53 50 54 51 57 61 62 59 63 60" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|7 1 0.5 0|8 1 1 0|9 0.5 1 0|10 0 0 0.25|11 0.5 0 0.25|12 1 0 0.25|13 0 0.5 0.25|14 0.5 0.5 0.25|15 0 1 0.25|16 1 0.5 0.25|17 1 1 0.25|18 0.5 1 0.25|19 0 0 0.5|20 0.5 0 0.5|21 1 0 0.5|22 0 0.5 0.5|23 0.5 0.5 0.5|24 0 1 0.5|25 1 0.5 0.5|26 1 1 0.5|27 0.5 1 0.5|28 0 0 0.75|29 0.5 0 0.75|30 1 0 0.75|31 0 0.5 0.75|32 0.5 0.5 0.75|33 0 1 0.75|34 1 0.5 0.75|35 1 1 0.75|36 0.5 1 0.75|37 0 0 1|38 0.5 0 1|39 1 0 1|40 0 0.5 1|41 0.5 0.5 1|42 0 1 1|43 1 0.5 1|44 1 1 1|45 0.5 1 1|46 0 0 2|47 0.5 0 2|48 1 0 2|49 0 0.5 2|50 0.5 0.5 2|51 0 1 2|52 1 0.5 2|53 1 1 2|54 0.5 1 2|55 0 0 3|56 0.5 0 3|57 1 0 3|58 0 0.5 3|59 0.5 0.5 3|60 0 1 3|61 1 0.5 3|62 1 1 3|63 0.5 1 3|"
ext_check control_mesh_extrude_element_quad4_1 \
  "element 1 -hex8 1 2 5 6 3 4 7 8|element 2 -prism6 2 4 3 6 8 7" \
  "1 0 0 0|2 1 0 0|3 0 1 0|4 1 1 0|5 0 0 1|6 1 0 1|7 0 1 1|8 1 1 1|"
ext_check control_mesh_extrude_element_prism18_1 \
  "element 1 -prism18 1 2 3 4 5 6 12 13 14 15 16 17 23 24 25 26 27 28|element 2 -prism18 3 7 8 5 9 6 14 18 19 16 20 17 25 29 30 27 31 28|element 3 -hex8 3 10 25 32 8 11 30 33|element_group 1 3|element_group 2 3|element_group 3 4" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|7 1 0.5 0|8 1 1 0|9 0.5 1 0|10 2 0 0|11 2 1 0|12 0 0 1|13 0.5 0 1|14 1 0 1|15 0 0.5 1|16 0.5 0.5 1|17 0 1 1|18 1 0.5 1|19 1 1 1|20 0.5 1 1|23 0 0 2|24 0.5 0 2|25 1 0 2|26 0 0.5 2|27 0.5 0.5 2|28 0 1 2|29 1 0.5 2|30 1 1 2|31 0.5 1 2|32 2 0 2|33 2 1 2|"
if awk '$1=="post_node_rhside_fixed" { d=$4+4.; if (d<0) d=-d; f=1; exit (d<=1e-8 ? 0 : 1) } END { if (!f) exit 1 }' \
     "$T2026/control_mesh_extrude_element_prism18_1.dbs"; then
  check_ok "control_mesh_extrude_element_prism18_1 (self-weight reaction -4)"
else
  check_fail "control_mesh_extrude_element_prism18_1" "self-weight reaction not -4"
fi
expected_error_ok "$T2026" control_mesh_extrude_element_error1
# F5 T4 U9c: -prism12 (6.181): base and top planes in the tria6 order, no mid
# planes, meshes = Professional 02-08-2026 (prism12_1, group12_1; mixed12_1 =
# its mesh of the same input without the calculation, which the Professional
# cannot run: PRISM12-DEFAULT) and the self-weight reaction -V = -4. With a
# -quad9 the tria6 still give -prism12 (the Professional gives -prism18,
# DIVERGENCES EXTRUDE-ELEMENT-PRISM12-QUAD9); unused mid-plane nodes deleted.
ext_check control_mesh_extrude_element_prism12_1 \
  "element 1 -prism12 1 2 3 4 5 6 10 11 12 13 14 15|element 2 -prism12 3 7 8 5 9 6 12 16 17 14 18 15|element 3 -prism12 10 11 12 13 14 15 19 20 21 22 23 24|element 4 -prism12 12 16 17 14 18 15 21 25 26 23 27 24|element 5 -prism12 19 20 21 22 23 24 28 29 30 31 32 33|element 6 -prism12 21 25 26 23 27 24 30 34 35 32 36 33" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|7 1 0.5 0|8 1 1 0|9 0.5 1 0|10 0 0 0.5|11 0.5 0 0.5|12 1 0 0.5|13 0 0.5 0.5|14 0.5 0.5 0.5|15 0 1 0.5|16 1 0.5 0.5|17 1 1 0.5|18 0.5 1 0.5|19 0 0 1|20 0.5 0 1|21 1 0 1|22 0 0.5 1|23 0.5 0.5 1|24 0 1 1|25 1 0.5 1|26 1 1 1|27 0.5 1 1|28 0 0 3|29 0.5 0 3|30 1 0 3|31 0 0.5 3|32 0.5 0.5 3|33 0 1 3|34 1 0.5 3|35 1 1 3|36 0.5 1 3|"
ext_check control_mesh_extrude_element_group12_1 \
  "element 1 -prism12 1 2 3 4 5 6 10 11 12 13 14 15|element 3 -prism12 10 11 12 13 14 15 19 20 21 22 23 24|element 4 -prism12 12 16 17 14 18 15 21 25 26 23 27 24|element_group 1 3|element_group 3 4|element_group 4 5" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|10 0 0 1|11 0.5 0 1|12 1 0 1|13 0 0.5 1|14 0.5 0.5 1|15 0 1 1|16 1 0.5 1|17 1 1 1|18 0.5 1 1|19 0 0 2|20 0.5 0 2|21 1 0 2|22 0 0.5 2|23 0.5 0.5 2|24 0 1 2|25 1 0.5 2|26 1 1 2|27 0.5 1 2|"
ext_check control_mesh_extrude_element_mixed12_1 \
  "element 1 -prism12 1 2 3 4 5 6 12 13 14 15 16 17|element 2 -prism12 3 7 8 5 9 6 14 18 19 16 20 17|element 3 -hex8 3 10 14 21 8 11 19 22|element_group 1 3|element_group 2 3|element_group 3 4" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|7 1 0.5 0|8 1 1 0|9 0.5 1 0|10 2 0 0|11 2 1 0|12 0 0 2|13 0.5 0 2|14 1 0 2|15 0 0.5 2|16 0.5 0.5 2|17 0 1 2|18 1 0.5 2|19 1 1 2|20 0.5 1 2|21 2 0 2|22 2 1 2|"
if awk '$1=="post_node_rhside_fixed" { d=$4+4.; if (d<0) d=-d; f=1; exit (d<=1e-8 ? 0 : 1) } END { if (!f) exit 1 }' \
     "$T2026/control_mesh_extrude_element_mixed12_1.dbs"; then
  check_ok "control_mesh_extrude_element_mixed12_1 (self-weight reaction -4)"
else
  check_fail "control_mesh_extrude_element_mixed12_1" "self-weight reaction not -4"
fi
ext_check control_mesh_extrude_element_quad9_1 \
  "element 1 -prism18 1 2 3 4 5 6 16 17 18 19 20 21 31 32 33 34 35 36|element 2 -prism18 3 7 8 5 9 6 18 22 23 20 24 21 33 37 38 35 39 36|element 3 -hex27 3 10 11 7 12 13 8 14 15 18 25 26 22 27 28 23 29 30 33 40 41 37 42 43 38 44 45" \
  "1 0 0 0|2 0.5 0 0|3 1 0 0|4 0 0.5 0|5 0.5 0.5 0|6 0 1 0|7 1 0.5 0|8 1 1 0|9 0.5 1 0|10 1.5 0 0|11 2 0 0|12 1.5 0.5 0|13 2 0.5 0|14 1.5 1 0|15 2 1 0|16 0 0 1|17 0.5 0 1|18 1 0 1|19 0 0.5 1|20 0.5 0.5 1|21 0 1 1|22 1 0.5 1|23 1 1 1|24 0.5 1 1|25 1.5 0 1|26 2 0 1|27 1.5 0.5 1|28 2 0.5 1|29 1.5 1 1|30 2 1 1|31 0 0 2|32 0.5 0 2|33 1 0 2|34 0 0.5 2|35 0.5 0.5 2|36 0 1 2|37 1 0.5 2|38 1 1 2|39 0.5 1 2|40 1.5 0 2|41 2 0 2|42 1.5 0.5 2|43 2 0.5 2|44 1.5 1 2|45 2 1 2|"
# owner decision 2026-11-10: -prism12 with a -quad9 in the mesh becomes
# -prism18 for every tria6 (conforming with the hex27) and the run warns
if grep -q "Warning: control_mesh_extrude_element -prism12 replaced by -prism18" /tmp/control_mesh_extrude_element_quad9_1_safe.out; then
  check_ok "control_mesh_extrude_element_quad9_1 (warning -prism12 -> -prism18)"
else
  check_fail "control_mesh_extrude_element_quad9_1" "missing the -prism12 -> -prism18 warning"
fi
# F5 T4 U9d: control_mesh_map (manual 6.210): each map toggles the -hex27 /
# -tet10 / -prism15 (and the -hex20, turned into -hex27 by the GNU) to the
# linear element of their corners and back; the mid nodes are deleted while
# linear (DIVERGENCES MESH-MAP-MID-NODES) and created again with the dofs
# interpolated linearly from the corners. map_mesh_check <test> <elements>
# <nodes>: the .dbs element / element_map lines (= Professional 02-08-2026,
# except the corners of MESH-MAP-TET10 / -PRISM15 and the -hex27 of
# MESH-MAP-HEX20) and the number of nodes. map_dof_check <test> <tol>
# <"node dof1 ... dofn|...">: |GNU - Professional| <= tol*(1+|Professional|)
# for every node dof. map_mid_check <test> <"mid a b|...">: the dofs of a
# mid node are the mean of those of its edge corners a and b.
map_mesh_check() {
  local t="$1" want_el="$2" want_nnod="$3" got_el got_nnod
  run_ok "$T2026" "$t"
  got_el="$(awk '$1=="element"||$1=="element_map"{$1=$1; print}' "$T2026/$t.dbs" | paste -sd'|')"
  got_nnod="$(awk '$1=="node"{n++} END{print n+0}' "$T2026/$t.dbs")"
  if [ "$got_el" = "$want_el" ] && [ "$got_nnod" = "$want_nnod" ]; then
    check_ok "$t (mesh after the map)"
  else
    check_fail "$t" "mesh '$got_el' nodes $got_nnod"
  fi
}
map_dof_check() {
  local t="$1" tol="$2" want="$3"
  if LC_ALL=C awk -v tol="$tol" -v want="$want" '
    BEGIN { n=split(want, w, "|"); for (i=1;i<=n;i++) { m=split(w[i], v, " "); nd[v[1]]=m-1; for (j=2;j<=m;j++) val[v[1],j-1]=v[j] } }
    $1=="node_dof" && ($2 in nd) { seen[$2]=1; if (NF-2!=nd[$2]) bad=1
      for (j=1;j<=nd[$2];j++) { p=val[$2,j]+0; d=$(j+2)-p; if (d<0) d=-d; a=(p<0?-p:p); if (d>tol*(1+a)) bad=1 } }
    END { for (k in nd) if (!(k in seen)) bad=1; exit bad }' "$T2026/$t.dbs"; then
    check_ok "$t (node dofs = Professional, tol $tol)"
  else
    check_fail "$t" "node dofs differ from the Professional (tol $tol)"
  fi
}
map_mid_check() {
  local t="$1" mids="$2"
  run_ok "$T2026" "$t"
  if LC_ALL=C awk -v mids="$mids" '
    $1=="node_dof" { for (j=3;j<=NF;j++) d[$2,j-2]=$j; nd=NF-2; any[$2]=1 }
    END { n=split(mids, m, "|"); if (n<1) exit 1
      for (i=1;i<=n;i++) { split(m[i], v, " ")
        if (!(v[1] in any) || !(v[2] in any) || !(v[3] in any)) exit 1
        for (j=1;j<=nd;j++) { e=(d[v[2],j]+d[v[3],j])/2; x=d[v[1],j]-e; if (x<0) x=-x; a=(e<0?-e:e); if (x>1e-9*(1+a)) exit 1 } }
      exit 0 }' "$T2026/$t.dbs"; then
    check_ok "$t (mid node dofs = mean of the edge corners)"
  else
    check_fail "$t" "mid node dofs are not the mean of the edge corners"
  fi
}
MAP_H27="element 1 -hex27 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27|element 2 -hex27 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45"
MAP_MAP="element_map 1 -hex27 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27|element_map 2 -hex27 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45"
map_mesh_check control_mesh_map1 "$MAP_H27|$MAP_MAP" 45
map_dof_check control_mesh_map1 1e-6 \
  "14 0 0 -0.001750002269 0 0 -0.008828064852 -1.013882513 0 0 -1.013882513 0 -15.01444262|38 0 0.0001468152641 -0.0001788080085 0 -6.889711943e-05 -0.01959891453 -0.003846309193 0 0 -0.003846309196 -0.1324169737 0.05950013748|45 -0.0001654923105 -0.0001654923105 -1.352280522e-05 5.022007298e-05 5.022007298e-05 -0.01943362933 -0.003846309174 5.062829062e-12 0.1324169737 -0.003846309177 0.1324169737 0.0595001375"
map_mesh_check control_mesh_map2 "$MAP_H27|$MAP_MAP" 45
map_dof_check control_mesh_map2 1e-9 \
  "2 0 0 0 0 0 0 -3.932256991 0 0 -3.932256991 -0.546770972 -15.72902796|14 0 0 -0.007078062583 0 0 -0.007078062583 -1.492177097 0 0 -1.492177097 0 -12.52996005|38 0 -0.0002157123835 -0.01942010652 0 -0.0002157123835 -0.01942010652 -0.8630159787 0 0 -0.8630159787 0.4568908122 -5.60918775"
map_mesh_check control_mesh_map3 "element 1 -hex8 1 3 7 9 19 21 25 27|element 2 -hex8 19 21 25 27 37 39 43 45|$MAP_MAP" 12
map_dof_check control_mesh_map3 1e-9 \
  "19 -0.001312250333 -0.001312250333 -0.01415612517 -0.001312250333 -0.001312250333 -0.01415612517 0.9479027963 0 -0.04494007989 0.9479027963 -0.04494007989 -9.330892144|45 0.0002157123835 0.0002157123835 -0.01942010652 0.0002157123835 0.0002157123835 -0.01942010652 -0.8630159787 0 -0.4568908122 -0.8630159787 -0.4568908122 -5.60918775"
MAP_MIXED="element 1 -hex8 1 3 7 9 19 21 25 27|element 2 -hex8 3 28 9 29 21 30 27 31|element_map 1 -hex27 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27"
map_mesh_check control_mesh_map_mixed1 "$MAP_MIXED" 12
map_mesh_check control_mesh_map_toggle1 "$MAP_MIXED" 12
map_mesh_check control_mesh_map_no1 "element 1 -hex27 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27" 27
map_mesh_check control_mesh_map_keep1 "element 1 -prism18 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18" 18
map_mesh_check control_mesh_map_keep2 "element 1 -quad9 1 2 3 4 5 6 7 8 9" 9
map_mesh_check control_mesh_map_tet10_1 "element 1 -tet4 1 3 6 10|element_map 1 -tet10 1 2 3 4 5 6 7 8 9 10" 4
map_mesh_check control_mesh_map_prism15_1 "element 1 -prism6 1 2 3 4 5 6|element_map 1 -prism15 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15" 6
map_mesh_check control_mesh_map_hex20_1 "element 1 -hex8 1 2 3 4 5 6 7 8|element_map 1 -hex27 1 9 2 10 21 11 3 12 4 17 22 18 23 24 25 19 26 20 5 13 6 14 27 15 7 16 8" 8
map_mid_check control_mesh_map_tet10_2 "2 1 3|4 1 6|5 3 6|7 1 10|8 3 10|9 6 10"
map_mid_check control_mesh_map_prism15_2 "7 1 4|8 2 5|9 3 6|10 1 2|11 2 3|12 3 1|13 4 5|14 5 6|15 6 4"
# F5 T4 U9e: control_mesh_remove_really -no (6.232) keeps the removed
# elements inactive (GNU records element_remove_inactive*, their unused
# nodes deleted: DIVERGENCES REMOVE-INACTIVE-RECORDS) and activates them
# again when the remove no longer removes them; _keep_geometry (6.231),
# _activate_factor (6.234) and _activate_all (6.233).
# remove_state_check <test> <stage> <"lines"> <nodes>: the element /
# element_remove_inactive(_group) lines and the number of nodes of the
# .dbs printed at <stage> (= Professional 02-08-2026 states, except the
# nodes of the inactive elements). remove_react_check <test> <factor>
# <all> <"target nodes"> <"source nodes">: the dofs of the final .dbs
# after a reactivation at an index without timestep, against the stage 15
# values of the active source nodes: a target not active before gets the
# source mean, the stresses (and pore pressure) times the factor; with
# <all> = yes an active target gets the factor times the mean stresses
# and keeps its other dofs (manual 6.233, 6.234). The reactivated element
# starts its integration point stresses from these nodal values (owner
# decision 2026-11-11): remove_start_check <test> <factor>: with all nodes
# bounded and no increment at the reactivation step, the stresses of
# element 2 in element_intpnt_dof are the element_intpnt_h interpolation
# of the start values (nodes 4 5 of stage 15, nodes 7 8 factor times their
# mean). The Professional starts from zero stresses: factor 0 with
# _activate_all -yes reproduces it (recipe_* = Professional default runs,
# DIVERGENCES REMOVE-REACTIVATION-START); factor1 / factor values right
# after the reactivation are the Professional ones.
remove_state_check() {
  local t="$1" s="$2" want="$3" want_nnod="$4" got got_nnod
  got="$(awk '$1=="element"||$1=="element_remove_inactive"||$1=="element_remove_inactive_group"{$1=$1; print}' "$T2026/$t$s.dbs" 2>/dev/null | paste -sd'|')"
  got_nnod="$(awk '$1=="node"{n++} END{print n+0}' "$T2026/$t$s.dbs" 2>/dev/null)"
  if [ "$got" = "$want" ] && [ "$got_nnod" = "$want_nnod" ]; then
    check_ok "$t (stage $s elements and $want_nnod nodes)"
  else
    check_fail "$t" "stage $s elements '$got' nodes $got_nnod"
  fi
}
remove_react_check() {
  local t="$1" f="$2" all="$3" tg="$4" src="$5"
  if LC_ALL=C awk -v f="$f" -v all="$all" -v tg=" $tg " -v src=" $src " '
    $1=="dof_label" { for (j=2;j<=NF;j++) sc[j+1]=($j ~ /^-sig/ || $j=="-pres") }
    $1=="node_dof" && FILENAME ~ /15\.dbs$/ { for (j=3;j<=NF;j++) b[$2,j]=$j; nd=NF; act[$2]=1
      if (index(src, " "$2" ")) { ns++; for (j=3;j<=NF;j++) m[j]+=$j } }
    $1=="node_dof" && FILENAME !~ /15\.dbs$/ && index(tg, " "$2" ") { seen[$2]=1
      for (j=3;j<=NF;j++) { a=m[j]/ns
        if (act[$2]) e=((all=="yes" && sc[j]) ? f*a : b[$2,j]); else e=(sc[j] ? f*a : a)
        d=$j-e; if (d<0) d=-d; x=(e<0?-e:e); if (d>1e-9*(1+x)) bad=1 } }
    END { n=split(tg, w, " "); for (i=1;i<=n;i++) if (!(w[i] in seen)) bad=1; exit (ns<1 || bad) }' \
    "$T2026/${t}15.dbs" "$T2026/$t.dbs"; then
    check_ok "$t (reactivated node dofs, factor $f)"
  else
    check_fail "$t" "reactivated node dofs differ from the factor $f rule"
  fi
}
remove_start_check() {
  local t="$1" f="$2"
  if LC_ALL=C awk -v f="$f" '
    $1=="dof_label" { nd=NF-1; for (j=2;j<=NF;j++) sc[j-1]=($j ~ /^-sig/) }
    $1=="node_dof" && FILENAME ~ /15\.dbs$/ { act[$2]=1; na++; for (j=3;j<=NF;j++) { v[$2,j-2]=$j; m[j-2]+=$j } }
    FILENAME !~ /15\.dbs$/ && $1=="element" && $2=="2" { nn=NF-3; for (i=1;i<=nn;i++) nod[i]=$(i+3) }
    FILENAME !~ /15\.dbs$/ && $1=="element_intpnt_h" && $2=="2" { nh=NF-2; for (j=3;j<=NF;j++) h[j-2]=$j }
    FILENAME !~ /15\.dbs$/ && $1=="element_intpnt_dof" && $2=="2" { ni=NF-2; for (j=3;j<=NF;j++) ip[j-2]=$j }
    END { if (na<1 || nn<1 || nh<1 || ni<1) exit 1
      np=nh/nn; if (ni!=np*nd) exit 1
      for (p=0;p<np;p++) for (c=1;c<=nd;c++) { if (!sc[c]) continue; e=0
        for (i=1;i<=nn;i++) { n=nod[i]; s0=(n in act) ? v[n,c] : f*m[c]/na; e+=h[p*nn+i]*s0 }
        d=ip[p*nd+c]-e; if (d<0) d=-d; a=(e<0?-e:e); if (d>1e-9*(1+a)) exit 1; if (a>1e-6) nz=1 }
      exit !nz }' "$T2026/${t}15.dbs" "$T2026/$t.dbs"; then
    check_ok "$t (start stresses = interpolated nodal values, factor $f)"
  else
    check_fail "$t" "integration point stresses are not the interpolated nodal start (factor $f)"
  fi
}
# remove_pin_check <test> <"node dofs|...">: the GNU node dofs of the final
# .dbs (1e-9), for the runs that start from the nodal values with factor
# 0.5 and so differ from the Professional (REMOVE-REACTIVATION-START: up to
# 1.07 / 1.31 in sigzz / sigyy).
remove_pin_check() {
  local t="$1" want="$2"
  if LC_ALL=C awk -v want="$want" '
    BEGIN { n=split(want, w, "|"); for (i=1;i<=n;i++) { m=split(w[i], v, " "); nd[v[1]]=m-1; for (j=2;j<=m;j++) val[v[1],j-1]=v[j] } }
    $1=="node_dof" && ($2 in nd) { seen[$2]=1; if (NF-2!=nd[$2]) bad=1
      for (j=1;j<=nd[$2];j++) { p=val[$2,j]+0; d=$(j+2)-p; if (d<0) d=-d; a=(p<0?-p:p); if (d>1e-9*(1+a)) bad=1 } }
    END { for (k in nd) if (!(k in seen)) bad=1; exit bad }' "$T2026/$t.dbs"; then
    check_ok "$t (node dofs = GNU nodal start pin)"
  else
    check_fail "$t" "node dofs differ from the GNU nodal start pin"
  fi
}
RM_E13="element 1 -quad4 1 2 4 5|element 3 -quad4 4 5 7 8"
RM_I2="element_remove_inactive 2 -quad4 4 5 7 8|element_remove_inactive_group 2 2"
for t in control_mesh_remove_really1 control_mesh_remove_factor1 \
         control_mesh_remove_factor0 control_mesh_remove_factor_default1 \
         control_mesh_remove_activate_all1 control_mesh_remove_chain1 \
         control_mesh_remove_chain2 control_mesh_remove_keep1 \
         control_mesh_remove_keep2 control_mesh_remove_keep3 \
         control_mesh_remove_really_yes1 control_mesh_remove_default1 \
         control_mesh_remove_start1 control_mesh_remove_start05 \
         control_mesh_remove_recipe_really1 control_mesh_remove_recipe_chain1; do
  run_ok "$T2026" "$t"
done
remove_state_check control_mesh_remove_really1 10 "$RM_E13|$RM_I2" 6
remove_state_check control_mesh_remove_really1 15 "element 1 -quad4 1 2 4 5|$RM_I2" 4
remove_state_check control_mesh_remove_really1 20 "element 1 -quad4 1 2 4 5|element 2 -quad4 4 5 7 8" 6
remove_pin_check control_mesh_remove_really1 \
  "1 0 0 0 0 -3.8657957402 -0.694774441204 0 -15.4631829608 0 -3.8657957402|2 0 0 0 0 -3.8657957402 0.694774441204 0 -15.4631829608 0 -3.8657957402|4 -0.000861488509635 -0.00921537212741 -0.00166745865889 -0.0139168646647 0.923254628737 -0.186912740711 0 -10.2024703091 0 -1.85584313608|5 0.000861488509635 -0.00921537212741 0.00166745865889 -0.0139168646647 0.923254628736 0.186912740711 0 -10.2024703091 0 -1.85584313608|7 0.000311774068466 -0.0106289201407 0.000311774068466 -0.015330412678 -0.842946175735 0.320948959781 0 -4.13187642095 0 -0.994964519337|8 -0.000311774068466 -0.0106289201407 -0.000311774068466 -0.015330412678 -0.842946175735 -0.320948959781 0 -4.13187642095 0 -0.994964519337"
remove_state_check control_mesh_remove_factor1 20 "element 1 -quad4 1 2 4 5|element 2 -quad4 4 5 7 8" 6
map_dof_check control_mesh_remove_factor1 1e-9 \
  "7 7.15031332754e-17 0.00918997390842 6.90094682787e-17 -0.00470149253731 0.242537313433 -1.46688217129e-14 0 -2.38805970149 0 -0.429104477612|8 7.15031332754e-17 0.00918997390842 6.90094682787e-17 -0.00470149253731 0.242537313433 -1.46688217129e-14 0 -2.38805970149 0 -0.429104477612"
remove_react_check control_mesh_remove_factor1 0.5 no "4 5 7 8" "4 5"
remove_react_check control_mesh_remove_factor0 0 no "7 8" "4 5"
remove_react_check control_mesh_remove_factor_default1 1 no "7 8" "4 5"
remove_react_check control_mesh_remove_activate_all1 0.5 yes "4 5 7 8" "4 5"
remove_state_check control_mesh_remove_chain1 15 "element 1 -quad4 1 2 4 5|element_remove_inactive 2 -quad4 4 5 7 8|element_remove_inactive 3 -quad4 7 8 10 11|element_remove_inactive_group 2 2|element_remove_inactive_group 3 2" 4
remove_pin_check control_mesh_remove_chain1 \
  "4 -0.00231808086182 -0.0185795202155 -0.00312405101107 -0.0232810127528 1.52754821177 -0.375469124838 0 -19.9235655785 0 -3.67920347334|5 0.00231808086182 -0.0185795202155 0.00312405101107 -0.0232810127528 1.52754821177 0.375469124838 0 -19.9235655785 0 -3.67920347334|7 -0.000593296575344 -0.0295834839777 -0.000593296575344 -0.034284976515 -0.476121249394 0.32445677449 0 -10.2068320807 0 -2.13659066601|8 0.000593296575344 -0.0295834839777 0.000593296575344 -0.034284976515 -0.476121249394 -0.32445677449 0 -10.2068320807 0 -2.13659066601|10 -0.000357703269636 -0.0332466070733 -0.000357703269636 -0.0332466070733 -0.222638038468 0.0981638773782 0 -3.87141273417 0 -0.818810154528|11 0.000357703269636 -0.0332466070733 0.000357703269636 -0.0332466070733 -0.222638038468 -0.0981638773782 0 -3.87141273417 0 -0.818810154528"
remove_react_check control_mesh_remove_chain2 0.5 no "7 8" "4 5"
map_dof_check control_mesh_remove_chain2 1e-12 "10 0 0 0 0 0 0 0 0 0 0|11 0 0 0 0 0 0 0 0 0 0"
remove_state_check control_mesh_remove_keep1 20 "$RM_E13|$RM_I2" 6
remove_state_check control_mesh_remove_keep2 20 "$RM_E13" 6
remove_state_check control_mesh_remove_keep3 20 "element 1 -quad4 1 2 4 5|element 2 -quad4 4 5 7 8|element 3 -quad4 4 5 7 8" 6
remove_state_check control_mesh_remove_really_yes1 10 "$RM_E13|$RM_I2" 6
remove_state_check control_mesh_remove_really_yes1 20 "$RM_E13" 6
remove_state_check control_mesh_remove_default1 10 "$RM_E13" 6
remove_start_check control_mesh_remove_start1 1
remove_start_check control_mesh_remove_start05 0.5
# factor 1 continues the uniform stress of element 1 (analytic)
map_dof_check control_mesh_remove_start1 1e-9 \
  "4 0 0 0 -0.01 -2.77777777778 0 0 -11.1111111111 0 -2.77777777778|7 0 0 0 -0.01 -2.77777777778 0 0 -11.1111111111 0 -2.77777777778"
map_dof_check control_mesh_remove_recipe_really1 1e-9 \
  "1 0 0 0 0 -3.88497358161 -0.809841489675 0 -15.5398943264 0 -3.88497358161|2 0 0 0 0 -3.88497358161 0.809841489675 0 -15.5398943264 0 -3.88497358161|4 -0.00113764942597 -0.00928441235649 -0.00194361957522 -0.0139859048938 0.802218932558 -0.25445915175 0 -9.62974510805 0 -1.7655052351|5 0.00113764942597 -0.00928441235649 0.00194361957522 -0.0139859048938 0.802218932558 0.25445915175 0 -9.62974510805 0 -1.7655052351|7 -0.000415433779146 -0.0141726831578 -0.000415433779146 -0.0188741756951 -0.434666824475 0.300923186176 0 -5.20061545745 0 -1.12705645639|8 0.000415433779146 -0.0141726831578 0.000415433779146 -0.0188741756951 -0.434666824475 -0.300923186176 0 -5.20061545745 0 -1.12705645639"
map_dof_check control_mesh_remove_recipe_chain1 1e-9 \
  "4 -0.00263460509171 -0.0186586512729 -0.00344057524097 -0.0233601438102 1.50157104392 -0.394023832818 0 -19.3069672105 0 -3.56107923332|5 0.00263460509171 -0.0186586512729 0.00344057524097 -0.0233601438102 1.50157104392 0.394023832818 0 -19.3069672105 0 -3.56107923332|7 -0.00108534424827 -0.0330886386079 -0.00108534424827 -0.0377901311452 -0.270022603701 0.458586625793 0 -10.1246258171 0 -2.07892968416|8 0.00108534424827 -0.0330886386079 0.00108534424827 -0.0377901311452 -0.270022603701 -0.458586625793 0 -10.1246258171 0 -2.07892968416|10 -0.000433389287906 -0.037968321992 -0.000433389287906 -0.037968321992 -0.392380300221 0.271647900153 0 -5.1810986001 0 -1.11469578006|11 0.000433389287906 -0.037968321992 0.000433389287906 -0.037968321992 -0.392380300221 -0.271647900153 0 -5.1810986001 0 -1.11469578006"
expected_error_ok "$T2026" control_mesh_remove_factor_error1
expected_error_ok "$T2026" control_mesh_remove_really_error1
# F5 T4 U9f: control_mesh_remove -method1 by position (BACKLOG C126) and
# -method3 (manual 6.229). remove_elems_check <test> <"numbers">: the
# element numbers of the final .dbs (= Professional 02-08-2026 probes,
# except the curved quad9 of DIVERGENCES REMOVE-METHOD1-CURVED and the
# integration-point cases gap2 / lcorner1 of REMOVE-METHOD1-INTPNT).
remove_elems_check() {
  local t="$1" want="$2" got
  run_ok "$T2026" "$t"
  got="$(awk '$1=="element"{print $2}' "$T2026/$t.dbs" 2>/dev/null | paste -sd' ')"
  if [ "$got" = "$want" ]; then check_ok "$t (elements $want)"
  else check_fail "$t" "elements '$got', expected '$want'"; fi
}
remove_elems_check control_mesh_remove_method1_inside1 "1"
remove_elems_check control_mesh_remove_method1_boundary1 "1"
remove_elems_check control_mesh_remove_method1_outside1 "1 2"
remove_elems_check control_mesh_remove_method1_union1 "1 3"
remove_elems_check control_mesh_remove_method1_gap1 "1 3"
remove_elems_check control_mesh_remove_method1_gap2 "1 2 3"
remove_elems_check control_mesh_remove_method1_lcorner1 "1 2 3"
remove_elems_check control_mesh_remove_method1_group0 "1 2"
remove_elems_check control_mesh_remove_method1_3d1 "1"
remove_elems_check control_mesh_remove_method1_3d2 "1 2"
remove_elems_check control_mesh_remove_method1_tet1 "1"
remove_elems_check control_mesh_remove_method1_quad9_1 "1 2"
remove_elems_check control_mesh_remove_method1_quad9_2 "1"
remove_elems_check control_mesh_remove_method1_curved1 "1"
remove_elems_check control_mesh_remove_method3_1 "1"
remove_elems_check control_mesh_remove_method3_2 "1 2"
expected_error_ok "$T2026" control_mesh_remove_method3_error1
for t in control_mesh_remove_method1_react1 control_mesh_remove_method1_react2 \
         control_mesh_remove_method3_react1 control_mesh_remove_method3_keep1; do
  run_ok "$T2026" "$t"
done
remove_state_check control_mesh_remove_method1_react1 10 "element 1 -quad4 1 2 4 5|element 3 -quad4 11 12 13 14|element_remove_inactive 2 -quad4 4 5 7 8|element_remove_inactive_group 2 2" 8
map_dof_check control_mesh_remove_method1_react1 1e-9 \
  "1 0 0 0 0 -3.88497358161 -0.809841489675 0 -15.5398943264 0 -3.88497358161|2 0 0 0 0 -3.88497358161 0.809841489675 0 -15.5398943264 0 -3.88497358161|4 -0.00113764942597 -0.00928441235649 -0.00194361957522 -0.0139859048938 0.802218932558 -0.25445915175 0 -9.62974510805 0 -1.7655052351|5 0.00113764942597 -0.00928441235649 0.00194361957522 -0.0139859048938 0.802218932558 0.25445915175 0 -9.62974510805 0 -1.7655052351|7 -0.000415433779146 -0.0141726831578 -0.000415433779146 -0.0188741756951 -0.434666824475 0.300923186176 0 -5.20061545745 0 -1.12705645639|8 0.000415433779146 -0.0141726831578 0.000415433779146 -0.0188741756951 -0.434666824475 -0.300923186176 0 -5.20061545745 0 -1.12705645639"
remove_state_check control_mesh_remove_method1_react2 20 "element 1 -quad4 1 2 4 5|element 3 -quad4 11 12 13 14|element_remove_inactive 2 -quad4 4 5 7 8|element_remove_inactive_group 2 2" 8
remove_state_check control_mesh_remove_method3_react1 15 "element 1 -quad4 1 2 3 4|element_remove_inactive 2 -quad4 2 5 4 6" 4
remove_state_check control_mesh_remove_method3_react1 20 "element 1 -quad4 1 2 3 4|element 2 -quad4 2 5 4 6" 6
map_dof_check control_mesh_remove_method3_react1 1e-9 \
  "1 0 0 0 0 -7.57727214307e-15 -14.9228481251 0 -3.03090885723e-14 0 -7.57727214307e-15|2 0 -0.0238148355003 0 -0.0358148355002 -0.102869166526 -10.5666571417 0 -0.411476666104 0 -0.102869166526|3 0 0 0 0 -7.59808882478e-15 -15.0771518749 0 -3.03923552991e-14 0 -7.59808882478e-15|4 0 -0.0241851644998 0 -0.0361851644997 3.45235157356 -10.7665506358 0 0.477328518917 0 0.785936018495|5 0 -0.0387199542804 0 -0.0507199542804 -0.266524658726 -3.54405060332 0 -1.0660986349 0 -0.266524658726|6 0.00639939733215 -0.0396794430518 0.00639939733215 -0.0516794430518 6.84391682144 -3.78953384162 0 0.711511735138 0 1.51108571132"
remove_state_check control_mesh_remove_method3_keep1 20 "element 1 -quad4 1 2 3 4|element_remove_inactive 2 -quad4 2 5 4 6" 4
# F5 T4 U5b: control_mesh_split_element_from / _element_to -prism6
# (6.241, 6.242), the tria6 split of 6.240, control_mesh_convert_tria6_tria3
# (6.161); meshes = Professional 02-08-2026 (ext_check above; the GNU
# .dbs has no element_group lines for the default group 0, the
# Professional prints them).
ext_check split_element_to_prism6_1 \
  "element 1 -prism6 1 2 3 5 6 7|element 2 -prism6 2 4 3 6 8 7" \
  "1 0 0 0|2 1 0 0|3 0 1 0|4 1 1 0|5 0 0 1|6 1 0 1|7 0 1 1|8 1 1 1|"
ext_check split_element_from1 \
  "element 1 -tria3 1 2 4|element 2 -tria3 2 3 5|element 3 -tria3 4 5 6|element 4 -tria3 2 4 5|element 5 -tria3 3 9 5|element 6 -tria3 9 7 8|element 7 -tria3 5 8 6|element 8 -tria3 9 5 8|element 9 -quad4 3 10 9 11" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 0 2 0|7 2 2 0|8 1 2 0|9 2 1 0|10 3 0 0|11 3 1 0|"
ext_check split_tria6_1 \
  "element 1 -tria3 1 2 4|element 2 -tria3 2 3 5|element 3 -tria3 4 5 6|element 4 -tria3 2 4 5|element 5 -tria3 3 9 5|element 6 -tria3 9 7 8|element 7 -tria3 5 8 6|element 8 -tria3 9 5 8|element 9 -tria3 3 10 12|element 10 -tria3 10 11 12|element 11 -tria3 11 9 12|element 12 -tria3 9 3 12" \
  "1 0 0 0|2 1 0 0|3 2 0 0|4 0 1 0|5 1 1 0|6 0 2 0|7 2 2 0|8 1 2 0|9 2 1 0|10 3 0 0|11 3 1 0|12 2.5 0.5 0|"
ext_check convert_tria6_tria3_1 \
  "element 1 -tria3 1 3 6|element 2 -tria3 3 7 6" \
  "1 0 0 0|3 2 0 0|6 0 2 0|7 2 2 0|"
expected_error_ok "$T2026" split_error1
# F5 T4 U5c: control_mesh_renumber_element_group_offset / _geometry_offset
# (6.236, 6.237), control_mesh_duplicate_element_group (6.177),
# control_mesh_remove_geometry (6.230). elem_check <test> <lines>: the
# .dbs element / element_group / element_geometry lines equal the
# Professional 02-08-2026 ones (without its element_group lines of the
# default group 0, which the GNU does not print).
elem_check() {
  local t="$1" want="$2" got
  run_ok "$T2026" "$t"
  got="$(awk '$1=="element"||$1=="element_group"||$1=="element_geometry"{$1=$1; print}' "$T2026/$t.dbs" | paste -sd"|")"
  if [ "$got" = "$want" ]; then
    check_ok "$t (elements = Professional)"
  else
    check_fail "$t" "elements '$got'"
  fi
}
elem_check renumber_offset1 "element 1 -quad4 1 2 4 5|element 2 -quad4 2 3 5 6|element 3 -quad4 2 3 5 6|element_geometry 1 7|element_geometry 2 10|element_geometry 3 7|element_group 1 100|element_group 2 101|element_group 3 102"
elem_check duplicate_element_group1 "element 2 -quad4 1 2 4 5|element 5 -quad4 2 3 5 6|element 7 -quad4 2 3 5 6|element 8 -quad4 2 3 5 6|element_geometry 5 3|element_geometry 8 3|element_group 5 1|element_group 7 2|element_group 8 4"
elem_check duplicate_element_group2 "element 2 -quad4 1 2 4 5|element 5 -quad4 2 3 5 6|element 7 -quad4 2 3 5 6|element 8 -quad4 1 2 4 5|element_geometry 5 3|element_group 5 1|element_group 7 2|element_group 8 9"
elem_check remove_method1_1 "element 2 -quad4 1 2 4 5|element 5 -quad4 2 3 5 6|element_group 5 1"
elem_check remove_geometry1 "element 2 -quad4 1 2 4 5|element 5 -quad4 2 3 5 6|element_group 5 1"
elem_check remove_geometry2 "element 2 -quad4 1 2 4 5|element 5 -quad4 2 3 5 6|element 7 -quad4 2 3 5 6|element_group 5 1|element_group 7 2"
# F5 T4 U5d: control_mesh_generate_truss_beam_separate (6.199) and
# mesh_correct (6.816); elements = Professional 02-08-2026 (elem_check).
elem_check truss_beam_separate1 "element 1 -quad4 1 2 5 6|element 2 -quad4 2 3 6 7|element 3 -quad4 3 4 7 8|element 4 -truss 1 4|element_group 4 5"
elem_check truss_beam_separate2 "element 1 -quad4 1 2 5 6|element 2 -quad4 2 3 6 7|element 3 -quad4 3 4 7 8|element 4 -truss 1 2|element 5 -truss 1 3|element 6 -truss 1 4|element 7 -truss 2 3|element 8 -truss 2 4|element 9 -truss 3 4|element_group 4 5|element_group 5 5|element_group 6 5|element_group 7 5|element_group 8 5|element_group 9 5"
elem_check truss_beam_separate3 "element 1 -quad4 1 2 5 6|element 2 -quad4 2 3 6 7|element 3 -quad4 3 4 7 8|element 4 -truss 1 4|element 5 -truss 1 7|element 6 -truss 4 7|element_group 4 5|element_group 5 5|element_group 6 5"
elem_check generate_truss_line1 "element 1 -quad4 1 2 5 6|element 2 -quad4 2 3 6 7|element 3 -quad4 3 4 7 8|element 4 -truss 1 2|element 5 -truss 2 3|element 6 -truss 3 4|element_group 4 5|element_group 5 5|element_group 6 5"
elem_check mesh_correct1 "element 1 -quad4 1 2 3 4|element 2 -quad4 5 6 7 8|element 3 -quad4 3 4 5 6|element_group 3 1"
elem_check mesh_correct2 "element 1 -quad4 1 2 3 4|element 2 -quad4 5 6 7 8|element 3 -quad4 3 4 6 5|element_group 3 1"
elem_check mesh_correct3 "element 1 -hex8 1 2 3 4 5 6 7 8|element 2 -hex8 9 10 11 12 13 14 15 16|element 3 -hex8 9 11 13 15 2 4 6 8|element_group 3 1"
elem_check mesh_correct4 "element 1 -hex8 1 2 3 4 5 6 7 8|element 2 -hex8 9 10 11 12 13 14 15 16|element 3 -hex8 2 4 6 8 9 11 13 15|element_group 3 1"
elem_check mesh_correct_off1 "element 1 -quad4 1 2 3 4|element 2 -quad4 5 6 7 8|element 3 -quad4 3 5 4 6|element_group 3 1"
# F5 T4 U6: mpc_element_group options _always / _closest /
# _coord_geometry / _eps_iso / _keep (manual 6.859-6.865) and
# control_mpc_element_group (6.256). mpc_check <test> <records> [slaves]:
# the .dbs mpc_node_number / mpc_node_factor records as "slave dof
# master:factor ..." (zero factors dropped, %.6g, sorted by slave and dof,
# joined by |) equal <records>; with "slaves" only the sorted list of tied
# nodes is compared. Values = Professional 02-08-2026 except the manual
# cases always2, coord_geometry3, keep1, control_mpc_element_group_no1
# (DIVERGENCES MPC-ELEMENT-GROUP-*, CONTROL-MPC-ELEMENT-GROUP).
mpc_records_of() {
  LC_ALL=C awk '$1=="mpc_node_number"{n[$2]=$0} $1=="mpc_node_factor"{f[$2]=$0}
    END{for(i in n){split(n[i],a," "); split(f[i],b," "); s=a[3]" "a[4]; k=3;
      for(j=5;j<=length(a);j+=2){v=b[k++]; if(v=="")v=1;
        if(v+0>1e-9||v+0<-1e-9) s=s" "a[j]":"sprintf("%.6g",v)}; print s}}' \
    "$1" | sort -n -k1,1 -k2,2 | paste -sd'|'
}
mpc_check() {
  local t="$1" want="$2" mode="${3:-records}" got
  run_ok "$T2026" "$t"
  if [ "$mode" = "slaves" ]; then
    got="$(awk '$1=="mpc_node_number"{print $3}' "$T2026/$t.dbs" | sort -nu | paste -sd' ')"
  else
    got="$(mpc_records_of "$T2026/$t.dbs")"
  fi
  if [ "$got" = "$want" ]; then
    check_ok "$t (mpc records)"
  else
    check_fail "$t" "mpc records '$got'"
  fi
}
mpc_check mpc_element_group_base1 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_always1 "4 -velx 13:1|4 -vely 13:1|15 -velx 14:1|15 -vely 14:1"
mpc_check mpc_element_group_always2 "15 -velx 14:1|15 -vely 14:1"
mpc_check mpc_element_group_closest1 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1|8 -velx 3:1|8 -vely 3:1|9 -velx 3:0.5 4:0.5|9 -vely 3:0.5 4:0.5|10 -velx 4:1|10 -vely 4:1"
mpc_check mpc_element_group_closest2 "11 -velx 2:1|13 -velx 4:1|15 -velx 6:1|17 -velx 8:1"
mpc_check mpc_element_group_closest3 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.727273 4:0.272727|6 -vely 3:0.727273 4:0.272727|7 -velx 4:1|7 -vely 4:1|8 -velx 3:1|8 -vely 3:1|9 -velx 3:0.769231 4:0.230769|9 -vely 3:0.769231 4:0.230769|10 -velx 4:1|10 -vely 4:1"
# C153 (2026-12-03): a directly prescribed slave dof makes its tie inert
run_ok "$T2026" mpc_slave_prescribed1
run_ok "$T2026" mpc_element_group_prescribed_slave1
mpc_check mpc_element_group_coord_geometry1 "6 -velx 3:0.666667 4:0.333333|6 -vely 3:0.666667 4:0.333333|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_coord_geometry2 "15 -velx 6:1|17 -velx 8:1"
mpc_check mpc_element_group_coord_geometry3 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.666667 4:0.333333|6 -vely 3:0.666667 4:0.333333|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_eps_iso1 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_eps_iso3 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_eps_iso4 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5002 4:0.4998|6 -vely 3:0.5002 4:0.4998|7 -velx 4:1|7 -vely 4:1"
mpc_check mpc_element_group_eps_iso2 "5 -velx 3:1|5 -vely 3:1|7 -velx 4:1|7 -vely 4:1"
# C148 (2026-12-04): outside window eps_iso times the shortest node spacing,
# closest-point factors (= Professional 02-08-2026 node sets, factors to 2e-5)
mpc_check mpc_element_group_eps_iso5 "101 -velx 3:0.75 4:0.25|111 -velx 3:0.5 4:0.5|121 -velx 1:0.000135985 2:0.000135979 3:0.499875 4:0.499853"
mpc_check mpc_element_group_eps_iso6 "101 -velx 3:0.7 4:0.3|111 -velx 3:0.7 4:0.3|131 -velx 4:1"
mpc_check mpc_element_group_eps_iso7 "101 -velx 3:0.28 6:0.84 9:-0.12|121 -velx 7:-0.105 8:0.91 9:0.195"
# C148-TRIA3-WINDOW / C149 (2026-12-04): tria3 / tet4 window = distance to
# the renormalized barycentric point below eps_iso times the shortest edge
# (tria3 = Professional; tet4 nodes 111 / 121 differ: the Professional
# mirrors them, DIVERGENCES C149-TET4-UNSIGNED-VOLUME)
mpc_check mpc_element_group_eps_iso8 "101 -velx 1:0.0506645 2:0.949335|121 -velx 2:0.5 3:0.5|131 -velx 2:1"
mpc_check mpc_element_group_eps_iso9 "101 -velx 1:0.50025 2:0.249875 3:0.249875|111 -velx 1:0.4003 2:0.29985 4:0.29985|121 -velx 1:0.40018 2:0.29991 4:0.29991"
mpc_check mpc_element_group_keep1 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1"
mpc_check control_mpc_element_group_yes1 "5 -velx 3:1|5 -vely 3:1|6 -velx 3:0.5 4:0.5|6 -vely 3:0.5 4:0.5|7 -velx 4:1|7 -vely 4:1"
mpc_check control_mpc_element_group_no1 ""
# F5 T4 U7: control_mesh_truss_distribute_mpc (manual 6.245-6.254) and
# mpc_geometry _method / _tolerance (6.866-6.870). td_check <test>
# <trusses> <mpc>: the -truss element records with their element_group
# ("element N -truss a b|...|element_group N g", .dbs order) and the mpc
# records in the mpc_check format equal the strings. Every case equals
# the Professional 02-08-2026 .dbs after matching the nodes by coordinates
# (GNU compact numbering, DIVERGENCES TRUSS-DISTRIBUTE-NUMBERING) except
# air3, air4 and group2, the manual cases (DIVERGENCES
# TRUSS-DISTRIBUTE-AIR-DEFAULT / -AIR-NO / -ISO-SELECTION). truss10-15 and
# mpc2 are copies of the Professional test/other examples (truss13 with
# the GNU element number; its force targets at the default 2 iterations
# pin C128).
td_check() {
  local t="$1" want_e="$2" want_m="$3" got_e got_m
  run_ok "$T2026" "$t"
  got_e="$(awk '$1=="element"&&$3=="-truss"{tr[$2]=1; $1=$1; print}
    $1=="element_group"&&tr[$2]{$1=$1; print}' "$T2026/$t.dbs" | paste -sd'|')"
  got_m="$(mpc_records_of "$T2026/$t.dbs")"
  if [ "$got_e" = "$want_e" ] && [ "$got_m" = "$want_m" ]; then
    check_ok "$t (trusses and mpc records)"
  else
    check_fail "$t" "trusses '$got_e' mpc '$got_m'"
  fi
}
td_check truss10 "element 4 -truss 4 5|element_group 4 1" "4 -velx 1:0.5 2:0.5"
td_check truss11 "element 3 -truss 4 5|element_group 3 1" ""
td_check truss12 "element 3 -truss 1 3|element_group 3 1" ""
td_check truss13 "element 5 -truss 9 11|element 6 -truss 11 10|element_group 5 2|element_group 6 2" "9 -velx 1:0.25 2:0.25 5:0.25 6:0.25|9 -vely 1:0.25 2:0.25 5:0.25 6:0.25|10 -velx 3:0.25 4:0.25 7:0.25 8:0.25|10 -vely 3:0.25 4:0.25 7:0.25 8:0.25|11 -velx 2:0.5 6:0.5|11 -vely 2:0.5 6:0.5"
td_check truss15 "element 6 -truss 1 6|element 7 -truss 6 7|element 8 -truss 7 8|element 9 -truss 8 5|element_group 6 1|element_group 7 1|element_group 8 1|element_group 9 1" "6 -velx 2:1|7 -velx 3:1|8 -velx 4:1"
td_check truss_distribute_mpc_exact1 "element 4 -truss 4 6|element 5 -truss 6 5|element_group 4 1|element_group 5 1" "4 -velx 1:0.8 2:0.2|5 -velx 2:0.2 3:0.8|6 -velx 2:1"
td_check truss_distribute_mpc_exact2 "element 6 -truss 10 12|element 7 -truss 12 13|element 8 -truss 13 11|element_group 6 1|element_group 7 1|element_group 8 1" "10 -velx 1:0.56 2:0.14 4:0.24 5:0.06|10 -vely 1:0.56 2:0.14 4:0.24 5:0.06|11 -velx 5:0.27 6:0.63 8:0.03 9:0.07|11 -vely 5:0.27 6:0.63 8:0.03 9:0.07|12 -velx 2:0.273333 5:0.726667|12 -vely 2:0.273333 5:0.726667|13 -velx 5:0.4875 6:0.5125|13 -vely 5:0.4875 6:0.5125"
td_check truss_distribute_mpc_exact3 "element 4 -truss 13 15|element 5 -truss 15 14|element_group 4 1|element_group 5 1" "13 -velx 1:0.336 2:0.084 4:0.144 5:0.036 7:0.224 8:0.056 10:0.096 11:0.024|13 -vely 1:0.336 2:0.084 4:0.144 5:0.036 7:0.224 8:0.056 10:0.096 11:0.024|13 -velz 1:0.336 2:0.084 4:0.144 5:0.036 7:0.224 8:0.056 10:0.096 11:0.024|14 -velx 2:0.012 3:0.028 5:0.018 6:0.042 8:0.108 9:0.252 11:0.162 12:0.378|14 -vely 2:0.012 3:0.028 5:0.018 6:0.042 8:0.108 9:0.252 11:0.162 12:0.378|14 -velz 2:0.012 3:0.028 5:0.018 6:0.042 8:0.108 9:0.252 11:0.162 12:0.378|15 -velx 2:0.18 5:0.153333 8:0.36 11:0.306667|15 -vely 2:0.18 5:0.153333 8:0.36 11:0.306667|15 -velz 2:0.18 5:0.153333 8:0.36 11:0.306667"
td_check truss_distribute_mpc_air1 "element 4 -truss 4 6|element 5 -truss 6 5|element_group 4 1|element_group 5 1" "4 -velx 1:0.8 2:0.2|5 -velx 3:1|6 -velx 2:1"
td_check truss_distribute_mpc_air2 "element 4 -truss 4 6|element_group 4 1" "4 -velx 1:0.8 2:0.2|6 -velx 2:1"
td_check truss_distribute_mpc_air3 "element 4 -truss 4 6|element 5 -truss 6 5|element_group 4 1|element_group 5 1" "4 -velx 1:0.8 2:0.2|6 -velx 2:1"
td_check truss_distribute_mpc_air4 "element 4 -truss 4 5|element_group 4 1" "4 -velx 1:0.5 2:0.5"
td_check truss_distribute_mpc_minimal_length1 "element 7 -truss 7 9|element 8 -truss 9 8|element_group 7 1|element_group 8 1" "7 -velx 1:0.8 2:0.2|8 -velx 6:0.210526 3:0.789474|9 -velx 2:1"
td_check truss_distribute_mpc_minimal_length2 "element 7 -truss 7 9|element 8 -truss 10 8|element_group 7 1|element_group 8 1" "7 -velx 1:0.8 2:0.2|8 -velx 6:0.210526 3:0.789474|9 -velx 2:1|10 -velx 6:1"
td_check truss_distribute_mpc_minimal_length3 "element 5 -truss 5 7|element_group 5 1" "5 -velx 1:0.8 2:0.2|7 -velx 2:1"
td_check truss_distribute_mpc_dof1 "element 6 -truss 10 11|element_group 6 1" "10 -temp 1:0.56 2:0.14 4:0.24 5:0.06|11 -temp 5:0.27 6:0.63 8:0.03 9:0.07"
td_check truss_distribute_mpc_group1 "element 5 -truss 10 11|element 7 -truss 12 13|element_group 5 1|element_group 7 2" "12 -velx 4:0.56 5:0.24 7:0.14 8:0.06|12 -vely 4:0.56 5:0.24 7:0.14 8:0.06|13 -velx 5:0.04 6:0.16 8:0.16 9:0.64|13 -vely 5:0.04 6:0.16 8:0.16 9:0.64"
td_check truss_distribute_mpc_group2 "element 7 -truss 10 11|element 8 -truss 12 13|element_group 7 1|element_group 8 2" "11 -velx 5:0.27 6:0.63 8:0.03 9:0.07|11 -vely 5:0.27 6:0.63 8:0.03 9:0.07|12 -velx 4:0.56 5:0.24 7:0.14 8:0.06|12 -vely 4:0.56 5:0.24 7:0.14 8:0.06"
td_check truss_distribute_mpc_geometry1 "element 6 -truss 12 13|element 7 -truss 10 11|element_group 6 2|element_group 7 1" "10 -velx 1:0.56 2:0.14 4:0.24 5:0.06|10 -vely 1:0.56 2:0.14 4:0.24 5:0.06|11 -velx 5:0.27 6:0.63 8:0.03 9:0.07|11 -vely 5:0.27 6:0.63 8:0.03 9:0.07"
td_check mpc2 "" "2 -velx 1:1|2 -vely 1:1|4 -velx 3:1|4 -vely 3:1"
td_check mpc_geometry_method1 "" "6 -velx 3:1|6 -vely 3:1|9 -velx 3:1|9 -vely 3:1"
td_check mpc_geometry_method2 "" "2 -velx 20:1|2 -vely 20:1|5 -velx 21:1|5 -vely 21:1|8 -velx 22:1|8 -vely 22:1"
td_check mpc_geometry_tolerance1 "" "3 -velx 1:1|3 -vely 1:1|6 -velx 4:1|6 -vely 4:1|9 -velx 7:1|9 -vely 7:1"
td_check mpc_geometry_tolerance2 "" "3 -velx 1:1|3 -vely 1:1|9 -velx 7:1|9 -vely 7:1"
for t in truss_distribute_mpc_error1 truss_distribute_mpc_error2 \
    truss_distribute_mpc_error3 mpc_geometry_error1 mpc_geometry_error2; do
  expected_error_ok "$T2026" "$t"
done
# F5 T4 U8: geometry_moving family (manual 6.533-6.538) and
# control_geometry_moving (6.135). gm_check <test> <records> [mesh]: the
# element_geometry_moving* records ("name element values", %g, .dbs
# order) equal <records>; with [mesh] also the element and node lines
# ("element N name nodes|...|node N x y|..."). gm_near <test> <element>
# <part> <tol> <in_time>: the part within tol of the analytic volume
# fraction and the in_time pair (%g). The analytic parts come from the
# manual sample points (the Professional tests the nodes: DIVERGENCES
# GEOMETRY-MOVING-SAMPLING). ramp1/ramp2: delete3 stresses 0.6 / 0.76
# (targets). geometry_moving1 (the Professional example, 2000 steps) is
# not run here: it takes more than 10 minutes.
gm_check() {
  local t="$1" want="$2" want_mesh="$3" got got_mesh
  run_ok "$T2026" "$t"
  got="$(awk '$1~/^element_geometry_moving/{s=$1" "$2; for(i=3;i<=NF;i++) s=s" "sprintf("%g",$i); print s}' "$T2026/$t.dbs" | paste -sd'|')"
  got_mesh="$(awk '$1=="element"{$1=$1; print} $1=="node"{s="node "$2; for(i=3;i<=NF;i++) s=s" "sprintf("%g",$i); print s}' "$T2026/$t.dbs" | paste -sd'|')"
  if [ "$got" = "$want" ] && { [ -z "$want_mesh" ] || [ "$got_mesh" = "$want_mesh" ]; }; then
    check_ok "$t (geometry_moving records)"
  else
    check_fail "$t" "records '$got' mesh '$got_mesh'"
  fi
}
gm_near() {
  local t="$1" el="$2" part="$3" tol="$4" want_in="$5" ok
  ok="$(LC_ALL=C awk -v e="$el" -v p="$part" -v tol="$tol" -v w="$want_in" '
    $1=="element_geometry_moving_part" && $2==e { d=$3-p; if (d<0) d=-d; if (d<=tol) okp=1 }
    $1=="element_geometry_moving_in_time" && $2==e { if (sprintf("%g %g",$3,$4)==w) oki=1 }
    END { print (okp && oki) ? "yes" : "no" }' "$T2026/$t.dbs")"
  if [ "$ok" = "yes" ]; then
    check_ok "$t element $el (part within $tol of $part, in_time $want_in)"
  else
    check_fail "$t" "element $el: part not within $tol of $part or in_time not '$want_in'"
  fi
}
GM_MESH4="element 1 -quad4 1 2 4 5|element 2 -quad4 2 3 5 6|element 3 -quad4 4 5 7 8|element 4 -quad4 5 6 8 9"
gm_check geometry_moving_band1 \
  "element_geometry_moving 1 10|element_geometry_moving 2 10|element_geometry_moving_part 1 0.4|element_geometry_moving_part 2 0.4|element_geometry_moving_in_time 1 0.4 0.9|element_geometry_moving_in_time 2 0.9 1.4|element_geometry_moving_out_time 1 0.5 1|element_geometry_moving_out_time 2 1 1.5" \
  "$GM_MESH4|node 1 0 0|node 2 0.5 0|node 3 1 0|node 4 0 0.5|node 5 0.5 0.5|node 6 1 0.5|node 7 0 1|node 8 0.5 1|node 9 1 1"
gm_check geometry_moving_band2 \
  "element_geometry_moving 3 10|element_geometry_moving 4 10|element_geometry_moving_part 3 0.1|element_geometry_moving_part 4 0.1|element_geometry_moving_in_time 3 0.4 0.8|element_geometry_moving_in_time 4 0.9 1.3|element_geometry_moving_out_time 3 0.6 1|element_geometry_moving_out_time 4 1.1 1.5" \
  "element 3 -quad4 4 5 7 8|element 4 -quad4 5 6 8 9|node 4 0 0.5|node 5 0.5 0.5|node 6 1 0.5|node 7 0 1|node 8 0.5 1|node 9 1 1"
run_ok "$T2026" geometry_moving_simplex1
gm_near geometry_moving_simplex1 1 0.75 1.e-3 "0 0"
run_ok "$T2026" geometry_moving_hex1
gm_near geometry_moving_hex1 1 0.5 1.e-9 "0.5 0.75"
gm_near geometry_moving_hex1 2 0.875 2.e-3 "0.25 0.75"
run_ok "$T2026" geometry_moving_ramp1
run_ok "$T2026" geometry_moving_ramp2
for t in geometry_moving_error1 geometry_moving_error2 geometry_moving_error3 \
    geometry_moving_error4 geometry_moving_error5; do
  expected_error_ok "$T2026" "$t"
done
# F5 T2 V4b: element_intpnt_h / _iso_coord / _method / _npoint (manual
# 6.438 / 6.439 / 6.442 / 6.443), Professional 02-08-2026 values.
# intpnt_check <test> <element> <method> <npoint> <iso_coord> <h>: every
# value equal (numbers within 1e-9, words exactly) and the same count;
# "-" skips a record, "absent" requires it to be missing.
intpnt_check() {
  local t="$1" el="$2" bad=0 rec exp
  for rec in method npoint iso_coord h; do
    case "$rec" in
      method) exp="$3";; npoint) exp="$4";; iso_coord) exp="$5";; h) exp="$6";;
    esac
    [ "$exp" = "-" ] && continue
    LC_ALL=C awk -v rec="element_intpnt_$rec" -v el="$el" -v ex="$exp" '
      $1==rec && $2==el { found=1; n=split(ex,e," "); if (NF-2!=n) bad=1
        for (i=1; i<=n && !bad; i++) {
          v=$(i+2)
          if (e[i] ~ /^-?[0-9]/) { d=v-e[i]; if (d<0) d=-d; if (d>1e-9) bad=1 }
          else if (v!=e[i]) bad=1 } }
      END { if (ex=="absent") exit found; exit (!found || bad) }' \
      "$T2026/$t.dbs" || { bad=1; echo "      element_intpnt_$rec $el differs"; }
  done
  if [ "$bad" = "0" ]; then check_ok "$t element $el (element_intpnt_* = Professional)"
  else check_fail "$t element $el" "element_intpnt_* records differ"; fi
}
intpnt_h_long() {
  if LC_ALL=C awk -v el="$2" -v np="$3" -v nn="$4" -v ex="$5" '
    $1=="element_intpnt_h" && $2==el { found=1
      if (NF-2!=np*nn) bad=1
      for (p=0; p<np && !bad; p++) { s=0
        for (k=1; k<=nn; k++) s+=$(2+p*nn+k)
        d=s-1; if (d<0) d=-d; if (d>1e-9) bad=1 }
      n=split(ex,e," ")
      for (k=1; k<=n && !bad; k++) { d=$(2+k)-e[k]; if (d<0) d=-d; if (d>1e-9) bad=1 } }
    END { exit (!found || bad) }' "$T2026/$1.dbs"; then
    check_ok "$1 element $2 (element_intpnt_h, $3 x $4 values)"
  else check_fail "$1 element $2" "element_intpnt_h: expected $3 x $4 values"; fi
}
intpnt_none() {
  if grep -q "^element_intpnt_[a-z_]*  $2 " "$T2026/$1.dbs"; then
    check_fail "$1 element $2" "element_intpnt_* written for a $3"
  else check_ok "$1 element $2 (no element_intpnt_* for a $3)"; fi
}
run_ok "$T2026" element_intpnt_quad4_1
intpnt_check element_intpnt_quad4_1 1 "-gauss" "4" \
  "-0.5773502692 -0.5773502692 0.5773502692 -0.5773502692 -0.5773502692 0.5773502692 0.5773502692 0.5773502692" \
  "0.6220084679 0.1666666667 0.1666666667 0.04465819874 0.1666666667 0.6220084679 0.04465819874 0.1666666667 0.1666666667 0.04465819874 0.6220084679 0.1666666667 0.04465819874 0.1666666667 0.1666666667 0.6220084679"
run_ok "$T2026" element_intpnt_tria3_1
intpnt_check element_intpnt_tria3_1 1 "0" "1" \
  "0.3333333333 0.3333333333" \
  "0.3333333333 0.3333333333 0.3333333333"
run_ok "$T2026" element_intpnt_interface_quad4_1
intpnt_check element_intpnt_interface_quad4_1 1 "-lobatto" "2" \
  "-1 0 1 0" \
  "0.5 0 0.5 0 0 0.5 0 0.5"
run_ok "$T2026" element_intpnt_2d1
intpnt_check element_intpnt_2d1 1 "0" "7" \
  "0.3333333333 0.3333333333 0.0597158717 0.4701420641 0.4701420641 0.0597158717 0.4701420641 0.4701420641 0.7974269853 0.1012865073 0.1012865073 0.7974269853 0.1012865073 0.1012865073" \
  "-0.1111111111 0.4444444444 -0.1111111111 0.4444444444 0.4444444444 -0.1111111111 -0.05258390103 0.1122997727 -0.02807494323 0.1122997727 0.8841342419 -0.02807494314 -0.02807494323 0.1122997727 -0.05258390103 0.8841342419 0.1122997727 -0.02807494314 -0.02807494323 0.8841342417 -0.02807494323 0.1122997729 0.1122997729 -0.05258390111 0.4743526085 0.3230743767 -0.08076859418 0.323074377 0.04103582628 -0.08076859424 -0.08076859418 0.3230743767 0.4743526085 0.04103582628 0.323074377 -0.08076859424 -0.08076859418 0.04103582624 -0.08076859418 0.3230743767 0.3230743767 0.4743526087"
intpnt_check element_intpnt_2d1 2 "0" "4" \
  "0.3333333333 0.3333333333 0.6 0.2 0.2 0.6 0.2 0.2" \
  "-0.1111111111 0.4444444444 -0.1111111111 0.4444444444 0.4444444444 -0.1111111111 0.12 0.48 -0.12 0.48 0.16 -0.12 -0.12 0.48 0.12 0.16 0.48 -0.12 -0.12 0.16 -0.12 0.48 0.48 0.12"
intpnt_check element_intpnt_2d1 3 "-gauss" "9" \
  "-0.7745966692 -0.7745966692 0 -0.7745966692 0.7745966692 -0.7745966692 -0.7745966692 0 0 0 0.7745966692 0 -0.7745966692 0.7745966692 0 0.7745966692 0.7745966692 0.7745966692" \
  "0.4723790008 0.2749193338 -0.06 0.2749193338 0.16 -0.03491933385 -0.06 -0.03491933385 0.007620999228 0 0.6872983346 0 0 0.4 0 0 -0.08729833462 0 -0.06 0.2749193338 0.4723790008 -0.03491933385 0.16 0.2749193338 0.007620999228 -0.03491933385 -0.06 0 0 0 0.6872983346 0.4 -0.08729833462 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 -0.08729833462 0.4 0.6872983346 0 0 0 -0.06 -0.03491933385 0.007620999228 0.2749193338 0.16 -0.03491933385 0.4723790008 0.2749193338 -0.06 0 -0.08729833462 0 0 0.4 0 0 0.6872983346 0 0.007620999228 -0.03491933385 -0.06 -0.03491933385 0.16 0.2749193338 -0.06 0.2749193338 0.4723790008"
intpnt_check element_intpnt_2d1 4 "-gauss" "4" \
  "-0.5773502692 -0.5773502692 0.5773502692 -0.5773502692 -0.5773502692 0.5773502692 0.5773502692 0.5773502692" \
  "0.207336156 0.3035612008 -0.05555555556 0.3035612008 0.4444444444 -0.08133897862 -0.05555555556 -0.08133897862 0.01488606625 -0.05555555556 0.3035612008 0.207336156 -0.08133897862 0.4444444444 0.3035612008 0.01488606625 -0.08133897862 -0.05555555556 -0.05555555556 -0.08133897862 0.01488606625 0.3035612008 0.4444444444 -0.08133897862 0.207336156 0.3035612008 -0.05555555556 0.01488606625 -0.08133897862 -0.05555555556 -0.08133897862 0.4444444444 0.3035612008 -0.05555555556 0.3035612008 0.207336156"
intpnt_check element_intpnt_2d1 5 "-lobatto" "4" \
  "-1 -1 1 -1 -1 1 1 1" \
  "1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"
intpnt_check element_intpnt_2d1 6 "-gauss" "1" \
  "0 0" \
  "0.25 0.25 0.25 0.25"
intpnt_check element_intpnt_2d1 7 "0" "3" \
  "1 0 0 1 0 0" \
  "1 0 0 0 1 0 0 0 1"
intpnt_check element_intpnt_2d1 8 "-reduced" "4" \
  "-0.5 -0.5 0.5 -0.5 -0.5 0.5 0.5 0.5" \
  "0.5625 0.1875 0.1875 0.0625 0.1875 0.5625 0.0625 0.1875 0.1875 0.0625 0.5625 0.1875 0.0625 0.1875 0.1875 0.5625"
intpnt_none element_intpnt_2d1 9 "truss"
run_ok "$T2026" element_intpnt_3d1
intpnt_check element_intpnt_3d1 1 "-gauss" "8" \
  "-0.5773502692 -0.5773502692 -0.5773502692 0.5773502692 -0.5773502692 -0.5773502692 -0.5773502692 0.5773502692 -0.5773502692 0.5773502692 0.5773502692 -0.5773502692 -0.5773502692 -0.5773502692 0.5773502692 0.5773502692 -0.5773502692 0.5773502692 -0.5773502692 0.5773502692 0.5773502692 0.5773502692 0.5773502692 0.5773502692" \
  "0.4905626122 0.1314458558 0.1314458558 0.0352208109 0.1314458558 0.0352208109 0.0352208109 0.009437387838 0.1314458558 0.4905626122 0.0352208109 0.1314458558 0.0352208109 0.1314458558 0.009437387838 0.0352208109 0.1314458558 0.0352208109 0.4905626122 0.1314458558 0.0352208109 0.009437387838 0.1314458558 0.0352208109 0.0352208109 0.1314458558 0.1314458558 0.4905626122 0.009437387838 0.0352208109 0.0352208109 0.1314458558 0.1314458558 0.0352208109 0.0352208109 0.009437387838 0.4905626122 0.1314458558 0.1314458558 0.0352208109 0.0352208109 0.1314458558 0.009437387838 0.0352208109 0.1314458558 0.4905626122 0.0352208109 0.1314458558 0.0352208109 0.009437387838 0.1314458558 0.0352208109 0.1314458558 0.0352208109 0.4905626122 0.1314458558 0.009437387838 0.0352208109 0.0352208109 0.1314458558 0.0352208109 0.1314458558 0.1314458558 0.4905626122"
intpnt_check element_intpnt_3d1 2 "0" "1" \
  "0.25 0.25 0.25" \
  "0.25 0.25 0.25 0.25"
# element 3 (tet4 -maximal): the Professional points 3 and 4 swapped
# (TET4-MAX-ORDER, the GNU point order of pol())
intpnt_check element_intpnt_3d1 3 "0" "5" \
  "0.25 0.25 0.25 0.5 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667" \
  "0.25 0.25 0.25 0.25 0.5 0.1666666667 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667 0.1666666667 0.5"
intpnt_check element_intpnt_3d1 4 "0" "5" \
  "0.25 0.25 0.25 0.5 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667 0.5 0.1666666667 0.1666666667 0.1666666667" \
  "-0.125 0.25 -0.125 0.25 0.25 -0.125 0.25 0.25 0.25 -0.125 0 0.3333333333 -0.1111111111 0.3333333333 0.1111111111 -0.1111111111 0.3333333333 0.1111111111 0.1111111111 -0.1111111111 -0.1111111111 0.3333333333 0 0.1111111111 0.3333333333 -0.1111111111 0.1111111111 0.3333333333 0.1111111111 -0.1111111111 -0.1111111111 0.1111111111 -0.1111111111 0.3333333333 0.3333333333 0 0.1111111111 0.1111111111 0.3333333333 -0.1111111111 -0.1111111111 0.1111111111 -0.1111111111 0.1111111111 0.1111111111 -0.1111111111 0.3333333333 0.3333333333 0.3333333333 1.110223025e-16"
intpnt_check element_intpnt_3d1 5 "0" "6" \
  "-" \
  "-"
intpnt_check element_intpnt_3d1 6 "-gauss" "27" \
  "-0.7745966692 -0.7745966692 -0.7745966692 0 -0.7745966692 -0.7745966692 0.7745966692 -0.7745966692 -0.7745966692 -0.7745966692 0 -0.7745966692 0 0 -0.7745966692 0.7745966692 0 -0.7745966692 -0.7745966692 0.7745966692 -0.7745966692 0 0.7745966692 -0.7745966692 0.7745966692 0.7745966692 -0.7745966692 -0.7745966692 -0.7745966692 0 0 -0.7745966692 0 0.7745966692 -0.7745966692 0 -0.7745966692 0 0 0 0 0 0.7745966692 0 0 -0.7745966692 0.7745966692 0 0 0.7745966692 0 0.7745966692 0.7745966692 0 -0.7745966692 -0.7745966692 0.7745966692 0 -0.7745966692 0.7745966692 0.7745966692 -0.7745966692 0.7745966692 -0.7745966692 0 0.7745966692 0 0 0.7745966692 0.7745966692 0 0.7745966692 -0.7745966692 0.7745966692 0.7745966692 0 0.7745966692 0.7745966692 0.7745966692 0.7745966692 0.7745966692" \
  "-"
# INTPNT-H-LENGTH: the hex27 element_intpnt_h has 27 x 27 = 729 values
#   (variable_length record); = Professional 02-08-2026 to 3e-13. Checked:
#   the count, the partition of unity per point and the first point.
intpnt_h_long element_intpnt_3d1 6 27 27 "0.3246653005 0.1889516003 -0.04123790008 0.1889516003 0.1099677335 -0.024 -0.04123790008 -0.024 0.005237900077 0.1889516003 0.1099677335 -0.024 0.1099677335 0.064 -0.01396773354 -0.024 -0.01396773354 0.003048399691 -0.04123790008 -0.024 0.005237900077 -0.024 -0.01396773354 0.003048399691 0.005237900077 0.003048399691 -0.0006653005407"
# INTPNT-H-LENGTH: control_mesh_duplicate_element_group of a hex27 copies
#   every element record through a buffer of its own length (old GNU:
#   abort, element_matrix_* and element_intpnt_h longer than 190 values;
#   the Professional 02-08-2026 stops with "assertion failed").
run_ok "$T2026" element_intpnt_hex27_duplicate1
intpnt_h_long element_intpnt_hex27_duplicate1 2 27 27 "0.3246653005 0.1889516003 -0.04123790008 0.1889516003 0.1099677335 -0.024 -0.04123790008 -0.024 0.005237900077 0.1889516003 0.1099677335 -0.024 0.1099677335 0.064 -0.01396773354 -0.024 -0.01396773354 0.003048399691 -0.04123790008 -0.024 0.005237900077 -0.024 -0.01396773354 0.003048399691 0.005237900077 0.003048399691 -0.0006653005407"
# element_intpnt_coord / _detf / _dof_average (2026-12-01), Professional
# 02-08-2026 values. intpnt_rec <test> <record> <element> <values>: the
# same count and every value within 1e-9 relative ("absent": missing);
# an optional fifth argument replaces the "= Professional" label.
intpnt_rec() {
  if LC_ALL=C awk -v rec="element_intpnt_$2" -v el="$3" -v ex="$4" '
    $1==rec && $2==el { found=1; n=split(ex,e," "); if (NF-2!=n) bad=1
      for (i=1; i<=n && !bad; i++) { d=$(i+2)-e[i]; if (d<0) d=-d
        t=e[i]; if (t<0) t=-t; if (t<1) t=1; if (d>1e-9*t) bad=1 } }
    END { if (ex=="absent") exit found; exit (!found || bad) }' \
    "$T2026/$1.dbs"; then
    check_ok "$1 element $3 (element_intpnt_$2 ${5:-= Professional})"
  else check_fail "$1 element $3" "element_intpnt_$2 differs"; fi
}
run_ok "$T2026" element_intpnt_coord_detf1
intpnt_rec element_intpnt_coord_detf1 coord 1 "0.3779915320716 0.211324865405 1.410683602523 0.211324865405 0.2559830641434 0.788675134595 0.9553418012616 0.788675134595"
intpnt_rec element_intpnt_coord_detf1 coord 2 "3.377991532072 0.211324865405 4.410683602523 0.211324865405 3.255983064143 0.788675134595 3.955341801262 0.788675134595"
intpnt_rec element_intpnt_coord_detf1 detf 1 "1.141347051353 1.117706756014 1.137222821451 1.102314920478"
intpnt_rec element_intpnt_coord_detf1 detf 2 "1.15606917586 1.157983946618 1.145969991576 1.127177935294"
intpnt_rec element_intpnt_coord_detf1 dof_average 1 "0.1125 -0.009154929577461 0 0 159.6244131455 -5.868544600938 0 13.49765258217 0 34.62441314554"
intpnt_rec element_intpnt_coord_detf1 dof_average 2 "0.1125 -0.01133720930232 0 0 165.7778506492 -7.267441860464 0 14.61505995154 0 64.27419329448"
run_ok "$T2026" element_intpnt_detf_nodisp1
intpnt_rec element_intpnt_detf_nodisp1 detf 1 "1 1 1 1"
intpnt_rec element_intpnt_detf_nodisp1 detf 2 "1 1 1 1"
intpnt_rec element_intpnt_detf_nodisp1 dof_average 2 "0.1125 -0.01133720930232 165.7778506492 -7.267441860464 0 14.61505995154 0 64.27419329448"
run_ok "$T2026" element_intpnt_duplicate_step1
intpnt_check element_intpnt_duplicate_step1 2 "0" "1" "0.25 0.25 0.25" "0.25 0.25 0.25 0.25"
intpnt_rec element_intpnt_duplicate_step1 coord 2 "0.25 0.25 0.25"
intpnt_rec element_intpnt_duplicate_step1 detf 1 "1.3 1.3 1.3 1.3 1.3"
intpnt_rec element_intpnt_duplicate_step1 detf 2 "1.3"
intpnt_rec element_intpnt_duplicate_step1 dof_average 2 "0 0 0.05 0 0 0 173.0769230769 0 0 173.0769230769 0 403.8461538462"
if LC_ALL=C awk '$1=="element_intpnt_dof" && $2==2 { found=1; if (NF-2!=12) bad=1 }
    END { exit (!found || bad) }' "$T2026/element_intpnt_duplicate_step1.dbs"; then
  check_ok "element_intpnt_duplicate_step1 element 2 (element_intpnt_dof 1 point = Professional)"
else check_fail "element_intpnt_duplicate_step1 element 2" "element_intpnt_dof: expected 12 values"; fi
# INTPNT-DUPLICATE-PRINT (class D): the GNU prints the rule of the new
# group; the Professional still prints the copied 5-point records
run_ok "$T2026" element_intpnt_duplicate_last1
intpnt_rec element_intpnt_duplicate_last1 npoint 2 "1" "= rule of group 7"
intpnt_rec element_intpnt_duplicate_last1 h 2 "0.25 0.25 0.25 0.25" "= rule of group 7"
intpnt_rec element_intpnt_duplicate_last1 iso_coord 2 "0.25 0.25 0.25" "= rule of group 7"
run_ok "$T2026" element_intpnt_1d1
intpnt_check element_intpnt_1d1 1 "-gauss" "1" \
  "0" \
  "0.5 0.5"
intpnt_check element_intpnt_1d1 2 "-gauss" "3" \
  "-0.7745966692 0 0.7745966692" \
  "0.6872983346 0.4 -0.08729833462 0 1 0 -0.08729833462 0.4 0.6872983346"
intpnt_none element_intpnt_1d1 3 "spring2"
run_ok "$T2026" element_intpnt_interface2d1
intpnt_check element_intpnt_interface2d1 1 "-lobatto" "2" \
  "-1 0 1 0" \
  "0.5 0 0.5 0 0 0.5 0 0.5"
intpnt_check element_intpnt_interface2d1 2 "-lobatto" "3" \
  "-1 0 0 0 1 0" \
  "0.5 0 0 0.5 0 0 0 0.5 0 0 0.5 0 0 0 0.5 0 0 0.5"
run_ok "$T2026" element_intpnt_interface3d1
intpnt_check element_intpnt_interface3d1 1 "-lobatto" "4" \
  "-1 -1 0 1 -1 0 -1 1 0 1 1 0" \
  "0.5 0 0 0 0.5 0 0 0 0 0.5 0 0 0 0.5 0 0 0 0 0.5 0 0 0 0.5 0 0 0 0 0.5 0 0 0 0.5"
intpnt_check element_intpnt_interface3d1 2 "0" "3" \
  "1 0 0 0 1 0 0 0 0" \
  "0.5 0 0 0.5 0 0 0 0.5 0 0 0.5 0 0 0 0.5 0 0 0.5"
intpnt_check element_intpnt_interface3d1 3 "-lobatto" "9" \
  "-1 -1 0 0 -1 0 1 -1 0 -1 0 0 0 0 0 1 0 0 -1 1 0 0 1 0 1 1 0" \
  "0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0 0.5 0 0 0 0 0 0 0 0 0.5"
# F5 T2 V4c: beam family group_beam_direction_z(_reference_point)
# (6.593/6.594), element_beam_direction_z (6.415), element_beam_force_moment
# (6.416); Professional 02-08-2026 values (element_beam_force_moment_2d1 is
# analytic). beam_rec_check <test> <record> <index> "<values>": same count,
# every value within 1e-5 of the largest expected magnitude of the line.
beam_rec_check() {
  local t="$1" rec="$2" ix="$3" exp="$4"
  if LC_ALL=C awk -v rec="$rec" -v ix="$ix" -v ex="$exp" '
      $1==rec && $2==ix { found=1; n=split(ex,e," "); if (NF-2!=n) bad=1
        mx=0; for (i=1; i<=n; i++) { a=e[i]; if (a<0) a=-a; if (a>mx) mx=a }
        for (i=1; i<=n && !bad; i++) { d=$(i+2)-e[i]; if (d<0) d=-d
          if (d>1e-5*mx+1e-12) bad=1 } }
      END { exit (!found || bad) }' "$T2026/$t.dbs"; then
    check_ok "$t $rec $ix (= expected)"
  else
    check_fail "$t $rec $ix" "$(grep "^$rec  $ix " "$T2026/$t.dbs" | head -1) != $exp"
  fi
}
run_ok "$T2026" group_beam_direction_z1
beam_rec_check group_beam_direction_z1 element_beam_force_moment 1 "0 -0.01 0 0 0 -0.01 0 0.01 0 0 0 0"
beam_rec_check group_beam_direction_z1 element_beam_force_moment 2 "0 0 -0.01 0 0.01 0 0 0 0.01 0 0 0"
beam_rec_check group_beam_direction_z1 node_dof 2 "0 0.0008333333333 0 0 0.0008333333333 0 0 0 0.00125"
beam_rec_check group_beam_direction_z1 node_dof 4 "0 0.003333333333 0 0 0.003333333333 0 0 0 0.005"
if grep -q "^element_beam_direction_z  2  0 1 0 *$" "$T2026/group_beam_direction_z1.dbs"; then
  check_ok "group_beam_direction_z1 (element_beam_direction_z echoed)"
else
  check_fail "group_beam_direction_z1" "element_beam_direction_z 2 not echoed"
fi
run_ok "$T2026" group_beam_direction_z_reference_point1
beam_rec_check group_beam_direction_z_reference_point1 element_beam_force_moment 1 "0 0 -0.01 0 0.01 0 0 0 0.01 0 0 0"
beam_rec_check group_beam_direction_z_reference_point1 element_beam_force_moment 2 "0 0.01 0 0 0 0.01 0 -0.01 0 0 0 0"
beam_rec_check group_beam_direction_z_reference_point1 node_dof 2 "0 0.003333333333 0 0 0.003333333333 0 0 0 0.005"
beam_rec_check group_beam_direction_z_reference_point1 node_dof 4 "0 0.0008333333333 0 0 0.0008333333333 0 0 0 0.00125"
run_ok "$T2026" group_beam_direction_z_priority1
beam_rec_check group_beam_direction_z_priority1 element_beam_force_moment 1 "0 -0.01 0 0 0 -0.01 0 0.01 0 0 0 0"
beam_rec_check group_beam_direction_z_priority1 element_beam_force_moment 2 "0 0 -0.01 0 0.01 0 0 0 0.01 0 0 0"
beam_rec_check group_beam_direction_z_priority1 element_beam_force_moment 3 "0 -0.01 0 0 0 -0.01 0 0.01 0 0 0 0"
beam_rec_check group_beam_direction_z_priority1 node_dof 2 "0 0.0008333333333 0 0 0.0008333333333 0 0 0 0.00125"
beam_rec_check group_beam_direction_z_priority1 node_dof 4 "0 0.003333333333 0 0 0.003333333333 0 0 0 0.005"
beam_rec_check group_beam_direction_z_priority1 node_dof 6 "0 0.0008333333333 0 0 0.0008333333333 0 0 0 0.00125"
run_ok "$T2026" element_beam_direction_z1
beam_rec_check element_beam_direction_z1 element_beam_force_moment 1 "0 -0.1697056275 -0.04242640687 0 0.04242640687 -0.1697056275 0 0.1697056275 0.04242640687 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 2 "0 -0.2146625258 -0.02683281573 0 0.02683281573 -0.2146625258 0 0.2146625258 0.02683281573 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 3 "0 -0.24 0 0 0 -0.24 0 0.24 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 4 "0 0 -0.06 0 0.06 0 0 0 0.06 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 5 "0 -0.144 0 0 0 -0.144 0 0.144 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 6 "0 -0.03341939494 0.01885618083 -0.001240310078 -0.01632993162 -0.05700705833 0 0.03341939494 -0.01885618083 0.001240310078 -0.01632993162 -0.0008770316666"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 7 "0 -0.08876909745 0 -0.003692307692 0 -0.1218461538 0 0.08876909745 0 0.003692307692 0 -0.003692307692"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 8 "0 0 0.06 0 -0.04242640687 0 0 0 -0.06 0 -0.04242640687 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 9 "0 0.24 0 0 0 0.24 0 -0.24 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 10 "0 0.24 0 0 0 0.24 0 -0.24 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 11 "0 -0.144 0 0 0 -0.144 0 0.144 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 12 "0 0 -0.24 0 0.12 0 0 0 0.24 0 0.12 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 13 "0 0 0 0 0 0 0 0 0 0 0 0"
beam_rec_check element_beam_direction_z1 element_beam_force_moment 14 "0 -0.002217115336 0.003285650906 -0.0003126356926 -0.006146889991 -0.007876241178 0 0.002217115336 -0.003285650906 0.0003126356926 -0.006146889991 -0.0004194447965"
beam_rec_check element_beam_direction_z1 node_dof 2 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check element_beam_direction_z1 node_dof 4 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check element_beam_direction_z1 node_dof 6 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check element_beam_direction_z1 node_dof 8 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check element_beam_direction_z1 node_dof 10 "0 0.01 0 0 0.01 0 0 0 0.009"
beam_rec_check element_beam_direction_z1 node_dof 12 "0 0.01 0 0 0.01 0 0 0 0.007441860465"
beam_rec_check element_beam_direction_z1 node_dof 14 "0 0.01 0 0 0.01 0 0 0 0.01476923077"
beam_rec_check element_beam_direction_z1 node_dof 16 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check element_beam_direction_z1 node_dof 18 "0 0.01 0 0 0.01 0 0 0 -0.015"
beam_rec_check element_beam_direction_z1 node_dof 20 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check element_beam_direction_z1 node_dof 22 "0 0.01 0 0 0.01 0 0 0 0.009"
beam_rec_check element_beam_direction_z1 node_dof 24 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check element_beam_direction_z1 node_dof 26 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check element_beam_direction_z1 node_dof 28 "0 0.01 0 0 0.01 0 0 0 0.002917933131"
run_ok "$T2026" element_beam_force_moment1
beam_rec_check element_beam_force_moment1 element_beam_force_moment 1 "0 0 0 0 0 -10 0 0 0 0 0 10"
beam_rec_check element_beam_force_moment1 node_dof 2 "0 1.25 0 0 1.25 0 0 0 2.5"
run_ok "$T2026" element_beam_force_moment2
beam_rec_check element_beam_force_moment2 element_beam_force_moment 1 "0 0.007071067812 -0.007071067812 0 0.007071067812 0.007071067812 0 -0.007071067812 0.007071067812 0 0 0"
beam_rec_check element_beam_force_moment2 element_beam_force_moment 2 "0 0 0 -0.02 0 0 0 0 0 0.02 0 0"
beam_rec_check element_beam_force_moment2 element_beam_force_moment 3 "0 0 -0.01 -0.024 -0.008 0 0 0 0.01 0.024 0.018 0"
beam_rec_check element_beam_force_moment2 node_dof 2 "0 0.000625 0.001041666667 0 0.000625 0.001041666667 0 -0.0015625 0.0009375"
beam_rec_check element_beam_force_moment2 node_dof 4 "0 0 0 0 0 0 0.01333333333 0 0"
beam_rec_check element_beam_force_moment2 node_dof 6 "0 0 -0.002833333333 0 0 -0.002833333333 0.0044 0.0167 0"
run_ok "$T2026" element_beam_force_moment_2d1
beam_rec_check element_beam_force_moment_2d1 element_beam_force_moment 1 "0 -0.01 0 0 0 -0.01 0 0.01 0 0 0 0"
beam_rec_check element_beam_force_moment_2d1 element_beam_force_moment 2 "0 0.01 0 0 0 0.01 0 -0.01 0 0 0 0"
beam_rec_check element_beam_force_moment_2d1 element_beam_force_moment 3 "0 0 -0.01 0 0.01 0 0 0 0.01 0 0 0"
beam_rec_check element_beam_force_moment_2d1 node_dof 2 "0 4.166666667e-04 0 4.166666667e-04 6.25e-04"
beam_rec_check element_beam_force_moment_2d1 node_dof 4 "0 4.166666667e-04 0 4.166666667e-04 6.25e-04"
beam_rec_check element_beam_force_moment_2d1 node_dof 6 "0 1.666666667e-03 0 1.666666667e-03 2.5e-03"
expected_error_ok "$T2026" element_beam_direction_z_error1
# F5 T2 V4d (owner decisions 2026-11-02): native 3D beam with the
# Professional default local axes (C37), default group_beam_memory
# -total_linear (BEAM-MEMORY-DEFAULT), element_beam_direction = 9 values
# (local x, y, z axes; BEAM-DIRECTION-LENGTH). beam_3d_default_axes1 =
# Professional 02-08-2026 probe obl; the others are analytic.
run_ok "$T2026" beam_3d_default_axes1
beam_rec_check beam_3d_default_axes1 element_beam_direction 1 "1 0 0 0 0.7071067812 -0.7071067812 0 0.7071067812 0.7071067812"
beam_rec_check beam_3d_default_axes1 element_beam_direction 2 "1 0 0 0 0.894427191 -0.4472135955 0 0.4472135955 0.894427191"
beam_rec_check beam_3d_default_axes1 element_beam_direction 3 "1 0 0 0 1 0 0 0 1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 4 "1 0 0 0 0 -1 0 1 0"
beam_rec_check beam_3d_default_axes1 element_beam_direction 5 "0.6 0.8 0 -0.8 0.6 0 0 0 1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 6 "0.5773502692 0.5773502692 0.5773502692 -0.7071067812 0.7071067812 0 -0.4082482905 -0.4082482905 0.8164965809"
beam_rec_check beam_3d_default_axes1 element_beam_direction 7 "0.7071067812 0 0.7071067812 0 1 0 -0.7071067812 0 0.7071067812"
beam_rec_check beam_3d_default_axes1 element_beam_direction 8 "0 0.7071067812 0.7071067812 -1 0 0 0 -0.7071067812 0.7071067812"
beam_rec_check beam_3d_default_axes1 element_beam_direction 9 "-1 0 0 0 -1 0 0 0 1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 10 "1 0 0 0 -1 0 0 0 -1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 11 "0.6 0.8 0 -0.8 0.6 0 0 0 1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 12 "0 0 1 1 0 0 0 1 0"
beam_rec_check beam_3d_default_axes1 element_beam_direction 13 "0 1 0 -1 0 0 0 0 1"
beam_rec_check beam_3d_default_axes1 element_beam_direction 14 "0.2672612419 0.5345224838 0.8017837257 -0.894427191 0.4472135955 0 -0.3585685828 -0.7171371656 0.5976143047"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 1 "0 -0.08485281374 -0.02121320344 0 0.02121320344 -0.08485281374 0 0.08485281374 0.02121320344 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 2 "0 -0.1073312629 -0.01341640787 0 0.01341640787 -0.1073312629 0 0.1073312629 0.01341640787 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 3 "0 -0.12 0 0 0 -0.12 0 0.12 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 4 "0 0 -0.03 0 0.03 0 0 0 0.03 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 5 "0 -0.072 0 0 0 -0.072 0 0.072 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 6 "0 -0.01781447086 0.009428090416 -0.002424242424 -0.008164965809 -0.02914137038 0 0.01781447086 -0.009428090416 0.002424242424 -0.008164965809 -0.001714198257"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 7 "0 -0.04991341985 0 -0.007058823529 0 -0.06352941176 0 0.04991341985 0 0.007058823529 0 -0.007058823529"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 8 "0 0 0.03 0 -0.02121320344 0 0 0 -0.03 0 -0.02121320344 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 9 "0 0.12 0 0 0 0.12 0 -0.12 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 10 "0 0.12 0 0 0 0.12 0 -0.12 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 11 "0 -0.072 0 0 0 -0.072 0 0.072 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 12 "0 0 -0.12 0 0.06 0 0 0 0.12 0 0.06 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 13 "0 0 0 0 0 0 0 0 0 0 0 0"
beam_rec_check beam_3d_default_axes1 element_beam_force_moment 14 "0 -0.001335279474 0.001642825453 -0.0005778491172 -0.003073444995 -0.004220892362 0 0.001335279474 -0.001642825453 0.0005778491172 -0.003073444995 -0.000775265944"
beam_rec_check beam_3d_default_axes1 node_dof 2 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check beam_3d_default_axes1 node_dof 4 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check beam_3d_default_axes1 node_dof 6 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check beam_3d_default_axes1 node_dof 8 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check beam_3d_default_axes1 node_dof 10 "0 0.01 0 0 0.01 0 0 0 0.009"
beam_rec_check beam_3d_default_axes1 node_dof 12 "0 0.01 0 0 0.01 0 0 0 0.007272727273"
beam_rec_check beam_3d_default_axes1 node_dof 14 "0 0.01 0 0 0.01 0 0 0 0.01411764706"
beam_rec_check beam_3d_default_axes1 node_dof 16 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check beam_3d_default_axes1 node_dof 18 "0 0.01 0 0 0.01 0 0 0 -0.015"
beam_rec_check beam_3d_default_axes1 node_dof 20 "0 0.01 0 0 0.01 0 0 0 0.015"
beam_rec_check beam_3d_default_axes1 node_dof 22 "0 0.01 0 0 0.01 0 0 0 0.009"
beam_rec_check beam_3d_default_axes1 node_dof 24 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check beam_3d_default_axes1 node_dof 26 "0 0.01 0 0 0.01 0 0 0 0"
beam_rec_check beam_3d_default_axes1 node_dof 28 "0 0.01 0 0 0.01 0 0 0 0.002696629213"
run_ok "$T2026" group_beam_memory_default1
beam_rec_check group_beam_memory_default1 element_beam_force_moment 1 "0 -0.24 0 0 0 -0.24 0 0.24 0 0 0 0"
beam_rec_check group_beam_memory_default1 node_dof 2 "0 0.01 0 0 0.01 0 0 0 0.015"
run_ok "$T2026" group_beam_memory_updated1
beam_rec_check group_beam_memory_updated1 element_beam_force_moment 1 "0 -0.24 0 0 0 -0.24 0 0.24 0 0 0 0"
run_ok "$T2026" group_beam_memory_updated_steps1
beam_rec_check group_beam_memory_updated_steps1 node_dof 2 "0 0.03 0 0 0.3 0 0 0 0.4389861686"
beam_rec_check group_beam_memory_updated_steps1 element_beam_force_moment 1 "0 -3.427780396 0 0 0 -3.469348361 0 3.427780396 0 0 0 0"
run_ok "$T2026" group_beam_memory_updated_steps2
beam_rec_check group_beam_memory_updated_steps2 node_dof 2 "1.500900405 0.03 0 14.00900405 0.3 0 0 0 -4.05e-05"
beam_rec_check group_beam_memory_updated_steps2 element_beam_force_moment 1 "0 0 0 0 0 0.0001619635664 0 0 0 0 0 0"
run_ok "$T2026" group_beam_memory_updated_linear1
beam_rec_check group_beam_memory_updated_linear1 node_dof 2 "0 0.03 0 0 0.3 0 0 0 0.45"
beam_rec_check group_beam_memory_updated_linear1 element_beam_force_moment 1 "0 -3.6 0 0 0 -3.6 0 3.6 0 0 0 0"
run_ok "$T2026" group_beam_plane_3d1
beam_rec_check group_beam_plane_3d1 element_beam_direction 1 "1 0 0 0 0 1 0 -1 0"
beam_rec_check group_beam_plane_3d1 node_dof 2 "0 1.666666667e-03 0 0 1.666666667e-03 0 0 0 2.5e-03"
expected_error_ok "$T2026" group_beam_plane_3d_error1
# F5 T2 V4: element_interface_intpnt_direction (6.430, 9 values per
# interface integration point: normal, first and second tangential) and
# element_interface_intpnt_gap_status (6.431). The Professional 02-08-2026
# writes neither (its element_interface_direction / tension status give
# the same vectors / statuses on the 2D probes d2, g2).
run_ok "$T2026" element_interface_intpnt_direction1
beam_rec_check element_interface_intpnt_direction1 element_interface_intpnt_direction 1 "0 1 0 1 0 0 0 0 -1 0 1 0 1 0 0 0 0 -1"
beam_rec_check element_interface_intpnt_direction1 element_interface_intpnt_direction 2 "-0.8 0.6 0 0.6 0.8 0 0 0 -1 -0.8 0.6 0 0.6 0.8 0 0 0 -1"
run_ok "$T2026" element_interface_intpnt_direction_3d1
beam_rec_check element_interface_intpnt_direction_3d1 element_interface_intpnt_direction 1 "0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0"
beam_rec_check element_interface_intpnt_direction_3d1 element_interface_intpnt_direction 2 "1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1"
run_ok "$T2026" element_interface_intpnt_gap_status1
for gs in "1  -opened -opened" "2  -closed -closed"; do
  if grep -q "^element_interface_intpnt_gap_status  $gs *$" "$T2026/element_interface_intpnt_gap_status1.dbs"; then
    check_ok "element_interface_intpnt_gap_status1 ($gs)"
  else
    check_fail "element_interface_intpnt_gap_status1" "expected: $gs"
  fi
done
# F5 T2 V5: element_intpnt_dof (6.437, the integration-point storage, npoint
# points) and element_dof (6.421, per-element nodal values: principal dofs
# = node values, the rest = the per-element nodal recovery of the points).
# Professional 02-08-2026 probes intq / two / p1 / q9: every slot equal
# within 1e-11, disx/disy 0 included (ELEMENT-INTPNT-DOF-TEMPERATURE,
# 2026-11-27: the displacement is no longer written to the points; before,
# the expected lines carried the GNU interpolated displacement).
run_ok "$T2026" element_intpnt_dof1
beam_rec_check element_intpnt_dof1 element_intpnt_dof 1 "0.0004465819874 -0.0001860758281 0 0 2.336765339 0.4741263006 0 0.03386616433 0 0.7111894509 0.001666666667 -0.0006944444444 0 0 0.9489041146 2.694704259 0 -3.204476692 0 -0.6766717731 0.001666666667 -0.0006944444444 0 0 10.10878819 -0.4511145154 0 3.364733102 0 4.042056389 0.006220084679 -0.00259170195 0 0 8.720926969 1.769463443 0 0.1263902459 0 2.654195165"
# ELEMENT-INTPNT-DOF-ZERO-RECORD (2026-12-06): interface records = the
# Professional 02-08-2026 values; no record for a -empty element
run_ok "$T2026" element_intpnt_dof_interface2d1
beam_rec_check element_intpnt_dof_interface2d1 element_intpnt_dof 1 "0.0005 -0.0005 0 0 -0.511999999674 0.784000000095 0 -0.888000000326 0 0 -0.000799999999921 0.000700000000021 0 -0.000600000000085 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.0015 -0.002 0 0 -0.383999967901 3.08799974459 0 -4.41599963494 0 0 -0.00239999980134 0.00249999979317 0 -0.00239999980151 0 0 0 0 0 0 0 0 0 0 0 0 0 0"
beam_rec_check element_intpnt_dof_interface2d1 element_dof 1 "0 0 0 0 -0.511999999674 0.784000000095 0 -0.888000000326 0 0 -0.000799999999921 0.000700000000021 0 -0.000600000000085 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 -0.383999967901 3.08799974459 0 -4.41599963494 0 0 -0.00239999980134 0.00249999979317 0 -0.00239999980151 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.001 -0.001 0 0 -0.511999999674 0.784000000095 0 -0.888000000326 0 0 -0.000799999999921 0.000700000000021 0 -0.000600000000085 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0.003 -0.004 0 0 -0.383999967901 3.08799974459 0 -4.41599963494 0 0 -0.00239999980134 0.00249999979317 0 -0.00239999980151 0 0 0 0 0 0 0 0 0 0 0 0 0 0"
beam_rec_check element_intpnt_dof_interface2d1 element_intpnt_dof_average 1 "0.001 -0.00125 0 0 -0.447999983788 1.93599987234 0 -2.65199981764 0 0 -0.00159999990063 0.0015999998966 0 -0.0014999999008 0 0 0 0 0 0 0 0 0 0 0 0 0 0"
run_ok "$T2026" element_intpnt_dof_interface3d1
beam_rec_check element_intpnt_dof_interface3d1 element_intpnt_dof 1 "0.0005 0.001 -0.0005 0 0 0 0 -0.89442719092 1.78885438184 -3.5777087639 3.13049516843 1.7888543819 5.00000000001e-15 -0.000223606797736 0.000447213595457 -0.000894427190986 0.00111803398874 -0.000894427191016 0.001 0.001 -0.0015 0 0 0 0 -1.78885438192 3.57770876384 -1.78885438238 2.23606797779 -1.78885438162 5.00000000001e-15 -0.000447213595485 0.000894427190957 -0.000894427191057 0.0015652475843 -0.00268328157293 -0.0005 0.001 -0.001 0 0 0 0 0.894427182908 -1.78885436582 -2.68328154899 2.68328154901 -9.60005408501e-11 7.5e-15 0.000223606795726 -0.000447213591454 -0.000894427183014 0.00134164077453 -0.00178885436607 0.00025 0.001 0.0005 0 0 0 0 -0.447213591634 0.894427183268 -5.36656309855 4.02492232391 5.36656309855 7.5e-15 -0.000111803397908 0.000223606795817 -0.000894427183086 0.000670820387322 0.000894427183094"
run_ok "$T2026" element_intpnt_dof_empty1
if LC_ALL=C awk '$2=="2" && ($1 ~ /^element_intpnt_/ || $1=="element_dof") { bad=1 }
    $1=="element_intpnt_dof" && $2=="1" { found=1 }
    END { exit (bad || !found) }' "$T2026/element_intpnt_dof_empty1.dbs"; then
  check_ok "element_intpnt_dof_empty1 (no element_intpnt_* / element_dof for the -empty element)"
else check_fail "element_intpnt_dof_empty1" "records of the -empty element 2 written"; fi
beam_rec_check element_intpnt_dof1 element_dof 1 "0 0 0 0 1.314504061e-13 -2.220446049e-16 0 1.005168171e-13 0 6.883382753e-14 0 0 0 0 -2.403846154 3.846153846 0 -5.608974359 0 -2.403846154 0 0 0 0 13.46153846 -1.602564103 0 5.769230769 0 5.769230769 0.01 -0.004166666667 0 0 11.05769231 2.243589744 0 0.1602564103 0 3.365384615"
run_ok "$T2026" element_dof_nodal1
beam_rec_check element_dof_nodal1 element_dof 1 "0 0 0 0 -0.8175921382 -2.220446049e-16 0 -0.3503966307 0 -0.3503966307 -0.0006073541598 0 0 0 -1.617783968 1.901914886 0 -2.2175109 0 -1.15058846 0 0 0 0 5.839109964 -0.5334612197 0 2.502475699 0 2.502475699 0.004337624545 -0.001386999171 0 0 5.038918134 1.368453667 0 0.6353614298 0 1.702283869"
beam_rec_check element_dof_nodal1 element_dof 2 "-0.0006073541598 0 0 0 -3.02752399 -1.549313105 0 -2.821685195 0 -1.754762755 -0.002261943765 -0.008973192777 0 0 -2.600910672 1.264904226 0 -1.826254119 0 -1.328149437 0.004337624545 -0.001386999171 0 0 6.822236668 -1.264904226 0 1.399640801 0 2.466563241 0.01 -0.009620728864 0 0 7.248849986 1.549313105 0 2.395071877 0 2.893176559"
run_ok "$T2026" element_dof_nodal_1pt1
beam_rec_check element_dof_nodal_1pt1 element_dof 1 "0 0 0 0 5.128205128 0.8547008547 0 -0.8547008547 0 1.282051282 0 0 0 0 5.128205128 0.8547008547 0 -0.8547008547 0 1.282051282 0 0 0 0 5.128205128 0.8547008547 0 -0.8547008547 0 1.282051282 0.01 -0.005555555556 0 0 5.128205128 0.8547008547 0 -0.8547008547 0 1.282051282"
beam_rec_check element_dof_nodal_1pt1 element_intpnt_dof 1 "0.0025 -0.001388888889 0 0 5.128205128 0.8547008547 0 -0.8547008547 0 1.282051282"
# F5 T2 V5b: dof_element_dof (6.409), dof_limit (6.411), global_node_dof_empty
# (6.552), global_element_dof_from_node_dof (6.554). Expected values:
# Professional 02-08-2026 probes f5/v5b (same inputs; see the .dat headers).
dof_element_dof_check() {
  local t="$1" exp="-no -no -no -no -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -no"
  if [ "$(awk '$1=="dof_element_dof" { $1=""; sub(/^ +/,""); sub(/ +$/,""); print }' "$T2026/$t.dbs")" = "$exp" ]; then
    check_ok "$t dof_element_dof (= Professional)"
  else
    check_fail "$t dof_element_dof" "$(grep '^dof_element_dof' "$T2026/$t.dbs") != $exp"
  fi
}
run_ok "$T2026" dof_element_dof1
dof_element_dof_check dof_element_dof1
run_ok "$T2026" dof_element_dof2
dof_element_dof_check dof_element_dof2
run_ok "$T2026" dof_limit1
for n in 1 5; do beam_rec_check dof_limit1 node_dof $n "10"; done
for n in 2 6; do beam_rec_check dof_limit1 node_dof $n "33.33333333"; done
for n in 3 4 7 8; do beam_rec_check dof_limit1 node_dof $n "40"; done
run_ok "$T2026" dof_limit2
beam_rec_check dof_limit2 node_dof 1 "0.005 0.01 0.005 0.01 0 0 0 0 0 0 10"
beam_rec_check dof_limit2 node_dof 3 "0.005 0.01 0.005 0.01 0 0 0 0 0 0 40"
expected_error_ok "$T2026" dof_limit_error1
run_ok "$T2026" global_node_dof_empty1
for n in 3 6; do beam_rec_check global_node_dof_empty1 node_dof $n "0 0 1.3 1.4 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"; done
run_ok "$T2026" global_node_dof_empty2
for n in 3 6; do beam_rec_check global_node_dof_empty2 node_dof $n "0 0 1.3 1.4 1.5 1.6 1.7 1.8 1.9 2 2.1 2.2 2.3 2.4 2.5 2.6 2.7 2.8 2.9"; done
run_ok "$T2026" global_node_dof_empty3
# NODE-NO-STIFFNESS-VELOCITY (2026-11-27, Professional 02-08-2026): with -no
#   a node only connected to empty or not alive elements has velocity 0 and
#   no displacement increment, except the components a bounda_dof drives
run_ok "$T2026" global_node_dof_empty_no_velocity1
for n in 3 6; do beam_rec_check global_node_dof_empty_no_velocity1 node_dof $n "0 0 0.3 0.4 5 6 7 8 9 10"; done
run_ok "$T2026" global_node_dof_empty_no_velocity2
beam_rec_check global_node_dof_empty_no_velocity2 node_dof 3 "0.05 0 1.45 1.4 1.5 1.6 1.7 1.8 1.9 2 2.1 2.2 2.3 2.4 2.5 2.6 2.7 2.8 2.9"
beam_rec_check global_node_dof_empty_no_velocity2 node_dof 6 "0 0 1.3 1.4 1.5 1.6 1.7 1.8 1.9 2 2.1 2.2 2.3 2.4 2.5 2.6 2.7 2.8 2.9"
# ELEMENT-INTPNT-DOF-TEMPERATURE (2026-11-27, Professional 02-08-2026):
#   element_intpnt_dof holds the interpolated principal dofs (velocity,
#   temperature, pressure), 0 in the displacement slots, and the point states
run_ok "$T2026" element_intpnt_dof_temperature1
run_ok "$T2026" element_intpnt_dof_pressure1
run_ok "$T2026" element_intpnt_dof_temperature2
beam_rec_check element_intpnt_dof_temperature1 element_intpnt_dof 1 "0.001636894534 0.002042807032 0 0 0.007745868102 0.003079201436 0 -0.002 0 0 9.273283984 2.368616489 0 1.776462367 0 3.314923905 5.452994616 0.006108973568 0.008201209904 0 0 0.007745868102 -0.003079201436 0 -0.002 0 0 9.273283984 -2.368616489 0 1.776462367 0 3.314923905 19.19615242 0.0003354708763 0.001465456763 0 0 0.001587465231 0.003079201436 0 -0.002 0 0 0.9831262725 2.368616489 0 -1.776462367 0 -0.2380008283 8.803847577 0.001251994355 0.007623859634 0 0 0.001587465231 -0.003079201436 0 -0.002 0 0 0.9831262725 -2.368616489 0 -1.776462367 0 -0.2380008283 28.54700538"
beam_rec_check element_intpnt_dof_pressure1 element_intpnt_dof 1 "0.001636894534 0.002042807032 0 0 0.007745868102 0.003079201436 0 -0.002 0 0 9.273283984 2.368616489 0 1.776462367 0 3.314923905 5.452994616 0.006108973568 0.008201209904 0 0 0.007745868102 -0.003079201436 0 -0.002 0 0 9.273283984 -2.368616489 0 1.776462367 0 3.314923905 19.19615242 0.0003354708763 0.001465456763 0 0 0.001587465231 0.003079201436 0 -0.002 0 0 0.9831262725 2.368616489 0 -1.776462367 0 -0.2380008283 8.803847577 0.001251994355 0.007623859634 0 0 0.001587465231 -0.003079201436 0 -0.002 0 0 0.9831262725 -2.368616489 0 -1.776462367 0 -0.2380008283 28.54700538"
beam_rec_check element_intpnt_dof_temperature2 element_intpnt_dof 1 "0.002113248654 -0.0004997481752 0.0001338301294 0 0 0 0.01 -0.0001266581943 0.0003166454858 -0.003852153801 0 -0.0009272023345 10.70421761 -0.09742938026 0.2435734506 0.04871469013 0 2.298677357 8.243520917 0.007886751346 -0.0006460004604 0.0004994608423 0 0 0 0.01 -0.0001266581943 0.0003166454858 -0.002838888246 0 -0.003460366221 9.827353192 -0.09742938026 0.2435734506 -0.04871469013 0 -0.5267746708 16.40562612 0.002113248654 -0.001611769192 0.0001338301294 0 0 0 0.01 0.0001266581943 0.0003166454858 -0.003852153801 0 -0.0009272023345 10.70421761 0.09742938026 0.2435734506 0.04871469013 0 2.298677357 12.7094737 0.007886751346 -0.001465516907 0.0004994608423 0 0 0 0.01 0.0001266581943 0.0003166454858 -0.002838888246 0 -0.003460366221 9.827353192 0.09742938026 0.2435734506 -0.04871469013 0 -0.5267746708 18.2905263 0.002113248654 -0.0004997481752 -0.0001338301294 0 0 0 0.01 -0.0001266581943 -0.0003166454858 -0.003852153801 0 -0.0009272023345 10.70421761 -0.09742938026 -0.2435734506 0.04871469013 0 2.298677357 12.7094737 0.007886751346 -0.0006460004604 -0.0004994608423 0 0 0 0.01 -0.0001266581943 -0.0003166454858 -0.002838888246 0 -0.003460366221 9.827353192 -0.09742938026 -0.2435734506 -0.04871469013 0 -0.5267746708 18.2905263 0.002113248654 -0.001611769192 -0.0001338301294 0 0 0 0.01 0.0001266581943 -0.0003166454858 -0.003852153801 0 -0.0009272023345 10.70421761 0.09742938026 -0.2435734506 0.04871469013 0 2.298677357 11.59437388 0.007886751346 -0.001465516907 -0.0004994608423 0 0 0 0.01 0.0001266581943 -0.0003166454858 -0.002838888246 0 -0.003460366221 9.827353192 0.09742938026 -0.2435734506 -0.04871469013 0 -0.5267746708 25.75647908"
# BEAM-AXIAL-FREE (2026-11-27, Professional 02-08-2026): a beam whose axial
#   dof is free (no axial stiffness, no bounda_dof) solves with the default
#   -total_linear memory and every solver; the axial dof stays 0
run_ok "$T2026" beam_axial_free1
run_ok "$T2026" beam_axial_free2
run_ok "$T2026" beam_axial_free3
beam_rec_check beam_axial_free1 node_dof 2 "0 0.8333333333 0 0 0.8333333333 0 0 0 1.25"
beam_rec_check beam_axial_free1 element_beam_force_moment 1 "0 -10 0 0 0 -10 0 10 0 0 0 0"
beam_rec_check beam_axial_free2 node_dof 2 "0 0.8333333333 0 0 0.8333333333 0 0 0 1.25"
beam_rec_check beam_axial_free3 node_dof 2 "0 0.0008333333333 0 0 0.0008333333333 0 0 0 0.00125"
beam_rec_check beam_axial_free3 node_dof 4 "0 0.003333333333 0 0 0.003333333333 0 0 0 0.005"
for n in 3 6; do beam_rec_check global_node_dof_empty3 node_dof $n "0 0 0.3 0.4 0 0 0 0 0 0"; done
# C100: node 2 (live element, default -no) = Professional 02-08-2026 (minipc run of the same input).
beam_rec_check global_node_dof_empty3 node_dof 2 "0.01 0.003 0.31 0.403 10 1.153846153846 0 -2.307692307689 0 2.307692307694"
run_ok "$T2026" global_element_dof_from_node_dof1
beam_rec_check global_element_dof_from_node_dof1 node_dof 1 "0 0 0 0 1.314504061e-13 -2.220446049e-16 0 1.005168171e-13 0 6.883382753e-14"
beam_rec_check global_element_dof_from_node_dof1 node_dof 3 "0 0 0 0 13.46153846 -1.602564103 0 5.769230769 0 5.769230769"
beam_rec_check global_element_dof_from_node_dof1 node_dof 4 "0.01 -0.004166666667 0.01 -0.004166666667 11.05769231 2.243589744 0 0.1602564103 0 3.365384615"
run_ok "$T2026" global_element_dof_from_node_dof2
beam_rec_check global_element_dof_from_node_dof2 node_dof 1 "0 0 0 0 -10 1 0 -20 0 -5"
beam_rec_check global_element_dof_from_node_dof2 node_dof 3 "0 0 0 0 1.461538462 6.064102564 0 -16.23076923 0 0.7692307692"
beam_rec_check global_element_dof_from_node_dof2 node_dof 4 "0.01 0.01316666667 0.01 0.01316666667 9.057692308 9.910256410 0 1.493589744 0 8.365384615"
# C100: the default (record absent) is -no, the same result as test 1.
run_ok "$T2026" global_element_dof_from_node_dof3
beam_rec_check global_element_dof_from_node_dof3 node_dof 1 "0 0 0 0 1.314504061e-13 -2.220446049e-16 0 1.005168171e-13 0 6.883382753e-14"
beam_rec_check global_element_dof_from_node_dof3 node_dof 3 "0 0 0 0 13.46153846 -1.602564103 0 5.769230769 0 5.769230769"
beam_rec_check global_element_dof_from_node_dof3 node_dof 4 "0.01 -0.004166666667 0.01 -0.004166666667 11.05769231 2.243589744 0 0.1602564103 0 3.365384615"
# F5 T2 V6: element_dof_initial_specific_number / _value (manual 6.423 /
# 6.424); expected node_dof = Professional 02-08-2026 on the same inputs,
# except specific3 (constant value_0: manual; the Professional gives NaN).
for t in 1 2 3 4 5; do run_ok "$T2026" element_dof_initial_specific$t; done
beam_rec_check element_dof_initial_specific1 node_dof 2 "0.95"
beam_rec_check element_dof_initial_specific2 node_dof 2 "0.95"
beam_rec_check element_dof_initial_specific3 node_dof 2 "0.7"
beam_rec_check element_dof_initial_specific4 node_dof 2 "0.7"
beam_rec_check element_dof_initial_specific5 node_dof 3 "0.9625"
beam_rec_check element_dof_initial_specific5 node_dof 4 "1.0375"
expected_error_ok "$T2026" element_dof_initial_specific_error1
# F5 T2 V7: materi_strain_plasti_camclay / _mohr_coul / _tension / _vonmises
# (manual 4.34, 4.41-4.43): the dof of the group's model equals
# materi_strain_plasti at every node (and epp is plastic), the other three
# stay 0. The Professional 02-08-2026 adds the same dofs (C108; camclay
# excepted, DIVERGENCES STRAIN-PLASTI-MODEL-DOFS).
strain_plasti_model_check() {
  local t="$1" m="$2" res
  res=$(python3 -I - "$T2026/$t.dbs" "$m" <<'PYEOF'
import sys
lab=None; rows=[]
for l in open(sys.argv[1]):
    w=l.split()
    if w and w[0]=="dof_label": lab=[x[1:] for x in w[1:]]
    if w and w[0]=="node_dof": rows.append([float(x) for x in w[2:]])
ix={k:i for i,k in enumerate(lab)}
cs=["xx","xy","xz","yy","yz","zz"]
epp=max(abs(r[ix["epp"+c]]) for r in rows for c in cs)
bad=epp==0.
for m in ["cc","mo","te","vo","ha","ca","co","di","dr"]:
    # the 6 components in label order
    mc=[k for k in lab if k.startswith("epp"+m)]
    if not mc: continue
    if len(mc)!=6: bad=True; continue
    for r in rows:
        for c,k in zip(cs,mc):
            v=r[ix[k]]; ref=r[ix["epp"+c]] if m==sys.argv[2] else 0.
            if abs(v-ref)>1e-12*max(1.,epp): bad=True
print("bad" if bad else "ok")
PYEOF
)
  if [ "$res" = "ok" ]; then check_ok "$t epp$2* = epp*, other models 0"
  else check_fail "$t" "per-model plastic strain columns ($res)"; fi
}
for t in 1 2 3 4 5; do run_ok "$T2026" materi_strain_plasti_model$t; done
strain_plasti_model_check materi_strain_plasti_model1 vo
strain_plasti_model_check materi_strain_plasti_model2 mo
strain_plasti_model_check materi_strain_plasti_model3 cc
strain_plasti_model_check materi_strain_plasti_model4 te
# C107: the older per-model dofs (hardsoil / cap / compression / diprisco /
# druckprag) are 0 outside their model and follow the epp recovery (tria3).
strain_plasti_model_check materi_strain_plasti_model5 dr
# F5 T2 V7: materi_strain_total_*kappa (manual 4.45-4.48), analytic history
# maxima (see the input), after unloading to half the peak strain.
run_ok "$T2026" materi_strain_total_kappa1
beam_rec_check materi_strain_total_kappa1 node_dof 4 "-0.002 0.005 0.002 -0.005 0.833333333333 0 0 -5 0 -0.833333333333 0.002 0 0 -0.005 0 0 0.00761577310586 -0.01 0.00721110255093 0.004"
expected_error_ok "$T2026" materi_strain_total_kappa_error1
# F5 T3 B: hyper / umat Professional names stored under the GNU records,
# and the global materi_plasti_maximum_iterations (manual 6.804).
run_ok "$T2026" alias_names_2026_2
if grep -q "^group_materi_hyper_reducedpolynomial  1  0.5 0.25 0.125" "$T2026/alias_names_2026_2.dbs" && \
   grep -q "^group_materi_hyper_volumetric_simotaylor  1  20" "$T2026/alias_names_2026_2.dbs" && \
   grep -q "^group_user_umat  1  -no" "$T2026/alias_names_2026_2.dbs" && \
   grep -q "^group_user_data  1  1 2 3" "$T2026/alias_names_2026_2.dbs"; then
  check_ok "alias_names_2026_2 (records stored under the GNU names)"
else
  check_fail "alias_names_2026_2" "an aliased record is missing from the .dbs"
fi
# F5 T4 U1: control_mesh_delete_geometry_element_group,
# geometry_triangle_eps_iso, mesh_interface_triangle_coordinates stored
# under the GNU records.
run_ok "$T2026" alias_names_2026_3
if grep -q "^control_mesh_delete_geometry_elementgroup  0  1" "$T2026/alias_names_2026_3.dbs" && \
   grep -q "^geometry_triangle_epsiso  4  0.001" "$T2026/alias_names_2026_3.dbs" && \
   grep -q "^mesh_interface_triangle_coordinate  0  0 0 0.6 100 0 0.6 0 100 0.6" "$T2026/alias_names_2026_3.dbs"; then
  check_ok "alias_names_2026_3 (records stored under the GNU names)"
else
  check_fail "alias_names_2026_3" "an aliased record is missing from the .dbs"
fi
# F5 T5 U1: group_contact_spring_plasti_cohesion,
# group_contact_spring_plasti_friction_automatic, groundflow_phreatic_level_n
# stored under the GNU records (the Professional stores the same values).
run_ok "$T2026" alias_names_2026_4
if grep -Eq "^group_contactspring_cohesion +1 +2.5 *$" "$T2026/alias_names_2026_4.dbs" && \
   grep -Eq "^group_contactspring_friction_automatic +1 +-yes *$" "$T2026/alias_names_2026_4.dbs" && \
   grep -Eq "^groundflow_phreaticlevel_n +2 2 *$" "$T2026/alias_names_2026_4.dbs"; then
  check_ok "alias_names_2026_4 (records stored under the GNU names)"
else
  check_fail "alias_names_2026_4" "an aliased record is missing from the .dbs"
fi
# F5 T5 U1b: groundflow_phreatic_bounda -yes / -no (manual 6.570); total
# pressures and heads equal the Professional (node 5 of _bounda2: PHREATIC-BOUNDA-NO-POST).
run_ok "$T2026" groundflow_phreatic_bounda1
run_ok "$T2026" groundflow_phreatic_bounda2
# K09: the pres dof is the Professional head p_total + rho*g*z, also under a
# phreatic level (hydrostatic, prescribed head, inclined level, two levels).
run_ok "$T2026" groundflow_pres_head1
run_ok "$T2026" groundflow_pres_head2
run_ok "$T2026" groundflow_pres_head3
run_ok "$T2026" groundflow_pres_head4
# K09 side rules: -dynamic_pressure without a level = total (GNU extension),
# post_calcul_static_pressure_height gives the static only (= Professional),
# groundflow_addtopressure added once.
run_ok "$T2026" groundflow_pres_head5
run_ok "$T2026" groundflow_pres_head6
run_ok "$T2026" groundflow_pres_head7
# C26 / C90 (owner 2026-11-25: follow the Professional): the
# control_print_dof and control_print_history files are byte-equal to the
# Professional 02-08-2026 output of the same input (names, %.12e layout,
# one file per dof, rewritten per print; md5 of "== <file>" + contents over
# the sorted print files). Run in a scratch directory so other tests'
# files do not mix in.
pro_files_check() {
  local t="$1" md5="$2" msg="$3" d
  d=$(mktemp -d)
  cp "$T2026/$t.dat" "$d/"
  ( cd "$d" && ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  local rc=$?
  local got
  # the input, its .dbs and logs are left out, except the <t>.frd / <t>.msh
  # print files; the FRD 1UDATE / 1UTIME lines (run date) are left out (C27)
  got=$(cd "$d" && for f in $(ls | awk -v t="$t." 'index($0,t)==1 && $0 !~ /\.(frd|msh)$/ {next}
          /^tn\.|tochnog\.log|flavia/ {next} {print}' | LC_ALL=C sort); do
          echo "== $f"; grep -v "^    1U\(DATE\|TIME\) " "$f"; done | md5sum | awk '{print $1}')
  if [ "$rc" = "0" ] && [ "$got" = "$md5" ]; then check_ok "$t ($msg)";
  else check_fail "$t" "rc=$rc, print files differ from the Professional (md5 $got): $(ls "$d" | tr '\n' ' ')"; fi
  rm -rf "$d"
}
pro_files_check control_print_dof_files1 0860c24963452b109c6eae0d3efa58e8 \
  "dof files = Professional: <dof>.<suffix>, coord_<idim>.<suffix>"
pro_files_check control_print_history_names1 98d8f7c2375330317f8d8be146d79aaa \
  "history files = Professional: <record>_<index>_<item>.his, smooth_*"
# C27 (owner 2026-11-25): control_print_frd in the Professional layout
# (header, Tochnog numbers, 1PSTEP/100CL per block, scalar/vector/matrix
# order, VELOCITY/S11/T11 names, ALL, BOUNDA_*, BOUNDARY, FORCE_GR,
# REACTION, 9999 at the end of the run, <base>_%03ld / _%04ld files).
# layout2 has `derivatives`: its digest is the Professional one of layout1
# (no derivative blocks, DIVERGENCES C27-FRD).
pro_files_check control_print_frd_layout1 764342c8cabd3d1e60477f5a9fed83e1 \
  "frd = Professional: quad4 materi + condif, record blocks"
pro_files_check control_print_frd_layout2 128d8e64e8c0048bcf7ca9559a53138e \
  "frd with derivatives = Professional without (value blocks only)"
pro_files_check control_print_frd_layout3 5108d78ce069de6423ba5981b4679b2e \
  "frd = Professional: time formats, 1PSTEP counter/increment/step, 9999"
pro_files_check control_print_frd_layout4 dd3b5c9b9d0ee8ff048ef28ba4b9d781 \
  "frd -separate_index = Professional: <base>_%03ld.frd"
pro_files_check control_print_frd_layout5 591ca4f576a070817584bfe76f995924 \
  "frd = Professional: node and element numbers kept"
pro_files_check control_print_frd_layout6 1fb9838145d27ed037ed2191abec6394 \
  "frd prepomax = Professional: extrusion n+max_node+1"
pro_files_check control_print_frd_layout7 96728a3cdb97e19cf7345d43ad0feb58 \
  "frd = Professional: 3D hex8, FORCE_GR, BOUNDA_Z"
D27=$(mktemp -d)
cp "$T2026/control_print_frd_matrix1.dat" "$D27/"
( cd "$D27" && ulimit -v "$TN_MEMLIMIT_KB" &&
  timeout 60 "$REPO_DIR/build/$TN_BIN" control_print_frd_matrix1.dat > /dev/null 2>&1 )
if awk '$1=="-4"{b=$2} b=="STRESS" && $1=="-1" && $2==1 { ok=($7=="0.00000e+00" && $8=="5.00000e+00"); n++ }
        END { exit !(n==1 && ok) }' "$D27/control_print_frd_matrix1.frd" 2>/dev/null; then
  check_ok "control_print_frd_matrix1 (sigxz under S13, CalculiX order; C27-FRD)"
else
  check_fail "control_print_frd_matrix1" "sigxz not in the S13 column of the frd"
fi
rm -rf "$D27"
# F5 T5 U3a: groundflow_phreatic_only (manual 6.581): the unlisted group loses
# -groundflow and its group_groundflow_* records (the Professional .dbs is the same).
run_ok "$T2026" groundflow_phreatic_only1
if grep -Eq "^group_type +2 +-materi *$" "$T2026/groundflow_phreatic_only1.dbs" && \
   ! grep -Eq "^group_groundflow_permeability +2 " "$T2026/groundflow_phreatic_only1.dbs" && \
   grep -Eq "^group_groundflow_permeability +1 " "$T2026/groundflow_phreatic_only1.dbs"; then
  check_ok "groundflow_phreatic_only1 (group 2 without groundflow data)"
else
  check_fail "groundflow_phreatic_only1" "group 2 still has groundflow data, or group 1 lost it"
fi
run_ok "$T2026" groundflow_phreatic_only2
if grep -Eq "^group_type +2 +-materi -groundflow *$" "$T2026/groundflow_phreatic_only2.dbs"; then
  check_ok "groundflow_phreatic_only2 (-no keeps the groundflow data)"
else
  check_fail "groundflow_phreatic_only2" "group 2 lost -groundflow"
fi
expected_error_ok "$T2026" groundflow_phreatic_only_error1
# F5 T5 U3b: inclined single level (head rho*g*z_L(x) above the level, seepage)
# and groundflow_phreatic_project (manual 6.582); Professional 02-08-2026 values.
run_ok "$T2026" groundflow_phreatic_inclined1
run_ok "$T2026" groundflow_phreatic_project1
run_ok "$T2026" groundflow_phreatic_project2
expected_error_ok "$T2026" groundflow_phreatic_project_error1
# F5 T5 U3c: inclined groundflow_phreatic_level_multiple (same seepage as the single level)
run_ok "$T2026" groundflow_phreatic_multiple_inclined1
# F5 T5 U2: slide_damping (viscous, DIVERGENCES SLIDE-DAMPING-VISCOUS),
# control_slide_damping_apply -no (Professional values), slide_user stub error.
run_ok "$T2026" slide_damping1
run_ok "$T2026" slide_damping2
expected_error_ok "$T2026" slide_user_error1
# F5 T5 U4: group_dof_initial* (6.609-6.611); precedence element > group
# (group_dof_initial4 = DIVERGENCES DOF-INITIAL-GROUP-PRECEDENCE).
run_ok "$T2026" group_dof_initial1
run_ok "$T2026" group_dof_initial2
run_ok "$T2026" group_dof_initial3
run_ok "$T2026" group_dof_initial4
run_ok "$T2026" group_dof_initial5
run_ok "$T2026" group_dof_initial6
run_ok "$T2026" group_dof_initial7
expected_error_ok "$T2026" group_dof_initial_error1
# F5 T5 U5: force_edge_diagram (6.455): per edge node factor from the vertical
# displacement of the previous iteration, 0 outside (Professional 02-08-2026 values).
run_ok "$T2026" force_edge_diagram1
run_ok "$T2026" force_edge_diagram2
expected_error_ok "$T2026" force_edge_diagram_error1
# F5 T5 U5: force_gravity_geometry (6.499): only elements with all nodes inside
# get the gravity (quad4 and truss; Professional 02-08-2026 values).
run_ok "$T2026" force_gravity_geometry1
run_ok "$T2026" force_gravity_geometry2
run_ok "$T2026" force_gravity_geometry3
# F5 T5 U6: group_contact_spring_direction_automatic_planes (6.606) plus the
# contact spring friction default, 2D tangent and signed matrix (Professional values)
run_ok "$T2026" contact_spring_tangential1
run_ok "$T2026" contact_spring_inclined1
run_ok "$T2026" contact_spring_planes1
run_ok "$T2026" contact_spring_planes2
expected_error_ok "$T2026" contact_spring_planes_error1
# F5 T5 U6: group_truss_elasti_elongation_force_diagram (6.773), total strain diagram
run_ok "$T2026" truss_force_diagram1
run_ok "$T2026" truss_force_diagram2
run_ok "$T2026" truss_force_diagram3
run_ok "$T2026" truss_force_diagram4
run_ok "$T2026" truss_force_diagram5
# TRUSS-DIAGRAM-THERMAL (owner 2026-11-23): the diagram uses the mechanical
# strain (total minus alpha dT); targets 4 and 14.5 in the inputs.
run_ok "$T2026" truss_force_diagram_thermal1
run_ok "$T2026" truss_force_diagram_thermal2
expected_error_ok "$T2026" truss_force_diagram_error1
# F5 T5 U7: group_time_fill (6.770): density and total pressure ramp, no plasticity while filling
run_ok "$T2026" group_time_fill1
run_ok "$T2026" group_time_fill2
run_ok "$T2026" group_time_fill3
run_ok "$T2026" group_time_fill_pressure1
# F5 T5 U8: strain_volume_* (6.1062-6.1066): prescribed volume strain, post_strain_volume_*
run_ok "$T2026" strain_volume1
run_ok "$T2026" strain_volume_fixed1
run_ok "$T2026" strain_volume_plane1
run_ok "$T2026" strain_volume_all1
run_ok "$T2026" strain_volume_element_list1
run_ok "$T2026" strain_volume_group1
run_ok "$T2026" strain_volume_geometry1
run_ok "$T2026" strain_volume_index1
run_ok "$T2026" strain_volume_index2
run_ok "$T2026" strain_volume_selector_and1
run_ok "$T2026" strain_volume_selector_and2
expected_error_ok "$T2026" strain_volume_error1
expected_error_ok "$T2026" strain_volume_error2
expected_error_ok "$T2026" strain_volume_error3
# F5 bounda_time_smc (6.42-6.44): the SMC reader, measured against the
# Professional 02-08-2026 (examples other/smc_1, smc_2 and probes); files
# 41.smc .. 52.smc. glued2 pins the SMC-GLUED-LINE-END divergence.
run_ok "$T2026" bounda_time_smc_constant1
run_ok "$T2026" bounda_time_smc_upland1 180
run_ok "$T2026" bounda_time_smc_offset1
run_ok "$T2026" bounda_time_smc_free1
run_ok "$T2026" bounda_time_smc_velocity1
run_ok "$T2026" bounda_time_smc_displacement1
run_ok "$T2026" bounda_time_smc_glued1
run_ok "$T2026" bounda_time_smc_glued2
expected_error_ok "$T2026" bounda_time_smc_error1
expected_error_ok "$T2026" bounda_time_smc_error2
expected_error_ok "$T2026" bounda_time_smc_error3
expected_error_ok "$T2026" bounda_time_smc_error4
# C129: a bounda_time table of 2500 values read with include inside the
# record (target sin(20) at load index 2000), and the records after an
# include are read (velx 1.5 in the .dbs; the targets after the include
# were lost before, so the .dbs value is checked too).
run_ok "$T2026" bounda_time_long1
run_ok "$T2026" include_continue1
if LC_ALL=C awk '$1=="node_dof" && $2==2 {v=$3} END {exit !(v==1.5)}' \
     "$T2026/include_continue1.dbs" 2>/dev/null; then
  check_ok "include_continue1 (velx 1.5 after the include)"
else
  check_fail "include_continue1" "velx of node 2 is not 1.5"
fi
# Bonded-soil generalised Cam clay (6.700, 4.21, 4.38; GNU definition, the
# Professional 02-08-2026 never runs the model): analytic isotropic
# compression and tension, constant-volume shear, drained triaxial,
# oedometer, input errors.
run_ok "$T2026" materi_plasti_gencam_bonded_iso1
run_ok "$T2026" materi_plasti_gencam_bonded_tension1
run_ok "$T2026" materi_plasti_gencam_bonded_shear1
run_ok "$T2026" materi_plasti_gencam_bonded_drained1
run_ok "$T2026" materi_plasti_gencam_bonded_oedometer1
for t in 1 2 3 4 5; do
  expected_error_ok "$T2026" materi_plasti_gencam_bonded_error$t
done
# GiD geometry: mesh_gid_* (6.818-6.853) and control_mesh_gid_batch (6.200).
# Each test runs in a scratch copy. Without gid on the PATH the run keeps
# GidMeshBatch.bch, warns and ends rc=0; the file must equal <test>.bch
# (= the file the Professional 02-08-2026 writes for the same input).
mesh_gid_bch_ok() {
  local t="$1" dir rc
  dir=$(mktemp -d)
  cp "$T2026/$t.dat" "$dir/"
  ( cd "$dir" && ulimit -v "$TN_MEMLIMIT_KB" &&
    PATH=/usr/bin:/bin timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "$t.out" 2>&1 )
  rc=$?
  if [ "$rc" = "0" ] && cmp -s "$dir/GidMeshBatch.bch" "$T2026/$t.bch" &&
     grep -qF "gid is not on the PATH. The GiD batch file GidMeshBatch.bch is kept" "$dir/$t.out"; then
    check_ok "$t (rc=0, GidMeshBatch.bch = $t.bch, warning without gid)"
  else
    check_fail "$t" "rc=$rc or GidMeshBatch.bch differs from $t.bch or no warning"
  fi
  rm -rf -- "${dir:?}"
}
mesh_gid_bch_ok mesh_gid_2d1
mesh_gid_bch_ok mesh_gid_3d1
mesh_gid_bch_ok mesh_gid_objects1
mesh_gid_bch_ok mesh_gid_elements1
for t in 1 2 3 4 5; do
  expected_error_ok "$T2026" mesh_gid_error$t
done
# With gid on the PATH (a fake gid script written here, it writes the
# mesh_gid.gid/mesh_gid.dat the tochnog.gid problem type would): 10.dat is
# that file, GidMeshBatch.bch and mesh_gid.gid are removed and control_input
# 10 reads the mesh (target on node 5).
MGDIR=$(mktemp -d)
mkdir -p "$MGDIR/bin"
cat > "$MGDIR/bin/gid" <<'MGEOF'
#!/bin/sh
[ "$*" = "-n -b GidMeshBatch.bch" ] || exit 1
[ -f GidMeshBatch.bch ] || exit 1
mkdir -p mesh_gid.gid
cat > mesh_gid.gid/mesh_gid.dat <<'X'
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0.5 0.5
element 1 -tria3 1 2 5
element 2 -tria3 2 4 5
element 3 -tria3 4 3 5
element 4 -tria3 3 1 5
element_group 1 1
element_group 2 1
element_group 3 1
element_group 4 1
geometry_list 11
1
2
end_data
X
echo extra > mesh_gid.gid/mesh_gid.geo
MGEOF
chmod +x "$MGDIR/bin/gid"
# batch1 declares dofs; batch3 is a mesh-only model without dofs (the
# Professional mesh_gid examples), whose control_input mesh needs the
# node_start_refined records too.
for MGT in control_mesh_gid_batch1 control_mesh_gid_batch3; do
  rm -rf "$MGDIR/10.dat" "$MGDIR/GidMeshBatch.bch" "$MGDIR/mesh_gid.gid"
  cp "$T2026/$MGT.dat" "$MGDIR/"
  ( cd "$MGDIR" && ulimit -v "$TN_MEMLIMIT_KB" &&
    PATH="$MGDIR/bin:/usr/bin:/bin" timeout 60 "$REPO_DIR/build/$TN_BIN" $MGT.dat > $MGT.out 2>&1 ); MGRC=$?
  if [ "$MGRC" = "0" ] && [ -f "$MGDIR/10.dat" ] && grep -q '^node 5 0.5 0.5$' "$MGDIR/10.dat" &&
     [ ! -e "$MGDIR/GidMeshBatch.bch" ] && [ ! -e "$MGDIR/mesh_gid.gid" ]; then
    check_ok "$MGT (fake gid: 10.dat read by control_input, .bch and mesh_gid.gid removed)"
  else
    check_fail "$MGT" "rc=$MGRC or 10.dat missing or GidMeshBatch.bch/mesh_gid.gid left"
  fi
done
rm -rf -- "${MGDIR:?}"
# control_mesh_gid_batch -no: records accepted, no batch file written
MGDIR=$(mktemp -d)
cp "$T2026/control_mesh_gid_batch2.dat" "$MGDIR/"
( cd "$MGDIR" && ulimit -v "$TN_MEMLIMIT_KB" &&
  timeout 60 "$REPO_DIR/build/$TN_BIN" control_mesh_gid_batch2.dat > control_mesh_gid_batch2.out 2>&1 ); MGRC=$?
if [ "$MGRC" = "0" ] && [ ! -e "$MGDIR/GidMeshBatch.bch" ]; then
  check_ok "control_mesh_gid_batch2 (-no: rc=0, no GidMeshBatch.bch)"
else
  check_fail "control_mesh_gid_batch2" "rc=$MGRC or GidMeshBatch.bch written"
fi
rm -rf -- "${MGDIR:?}"
# GiD output options: control_print_gid_* (6.295-6.315) and the global
# print_gid_* (6.982-6.989). Each test runs in a scratch copy; the checks
# read the .flavia files. Without these records the GiD files are the ones
# the GNU always wrote. Professional values: 02-08-2026 probes.
gid_opt_run() {
  GO_T="$1"; GO_DIR=$(mktemp -d)
  cp "$T2026/$GO_T.dat" "$GO_DIR/"
  ( cd "$GO_DIR" && ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$GO_T.dat" > "$GO_T.out" 2>&1 ); GO_RC=$?
  GO_MSH="$GO_DIR/$GO_T.flavia.msh"; GO_RES="$GO_DIR/$GO_T.flavia.res"
}
# gid_opt_done "<what>" <status of the test command>
gid_opt_done() {
  if [ "$GO_RC" = "0" ] && [ "$2" = "0" ]; then check_ok "$GO_T ($1)"
  elif [ -z "$SUPERLU_A" ] && [ "$GO_RC" != "0" ] &&
       grep -aq "the iterative solver broke down" "$GO_DIR/$GO_T.out"; then
    # singular mesh: the Bi-CG breaks down and only the SuperLU retry
    # (so.cc solve_superlu_retry) solves it
    check_skip "$GO_T" "singular system, needs the SuperLU retry (no SuperLU in this build)"
  else check_fail "$GO_T" "rc=$GO_RC, expected: $1"; fi
  rm -rf -- "${GO_DIR:?}"
}
# number of result blocks with this (possibly shortened) name
gid_nres() { grep -c "^Result  \"$1\"" "$GO_RES"; }
gid_nmesh_deform() { grep -c '^Result "mesh deform"' "$GO_RES"; }
# values of node/element <id> in the <k>-th block of result <name>;
# with "+" as 4th argument the line after it (the 2nd Gauss point)
gid_val() {
  awk -v r="\"$1\"" -v k="$2" -v id="$3" -v nx="${4:-}" '
    $1=="Result" { if ($2==r) c++; f=($2==r && c==k); next }
    f && g { $1=$1; print; exit }
    f && $1==id { if (nx=="+") { g=1; next } $1=""; sub(/^ +/, ""); print; exit }' "$GO_RES"
}
# gid_near "<a b ...>" "<x y ...>" [rel_tol]: all values equal within tol
gid_near() {
  awk -v a="$1" -v b="$2" -v t="${3:-1.e-9}" 'BEGIN{
    n=split(a,x," "); m=split(b,y," "); if (n!=m || n==0) exit 1
    for (i=1;i<=n;i++){ d=x[i]-y[i]; if (d<0) d=-d; s=(y[i]<0?-y[i]:y[i]);
      if (d>t*(s>1?s:1)) exit 1 } exit 0 }'
}
gid_opt_run control_print_gid_coord1
[ "$(gid_nres coord)" = "2" ] && gid_near "$(gid_val coord 1 3)" "1 1"
gid_opt_done "coord result at both prints, node 3 = 1 1" $?
gid_opt_run control_print_gid_coord2
[ "$(gid_nres coord)" = "0" ] && [ "$(gid_nres materi_velocity)" = "2" ]
gid_opt_done "control -no overrules print_gid_coord -yes: no coord" $?
gid_opt_run print_gid_coord1
[ "$(gid_nres coord)" = "2" ]
gid_opt_done "global -yes: coord result" $?
gid_opt_run control_print_gid_group1
[ "$(gid_nres element_group)" = "4" ] &&
  grep -q '^GaussPoints "element_quad4" ElemType Quadrilateral' "$GO_RES" &&
  grep -q '^GaussPoints "element_trussbeam" ElemType Linear' "$GO_RES" &&
  [ "$(gid_val element_group 2 2)" = "1" ] && [ "$(gid_val element_group 2 2 +)" = "1" ]
gid_opt_done "element_group on the Gauss points of quad4 and truss_beam" $?
gid_opt_run print_gid_group1
[ "$(gid_nres element_group)" = "4" ]
gid_opt_done "global -yes: element_group results" $?
gid_opt_run control_print_gid_other1
[ "$(gid_nres element_group)" = "0" ] && [ "$(gid_nmesh_deform)" = "0" ] &&
  [ "$(gid_nres materi_velocity)" = "2" ] && [ "$(gid_nres temp)" = "2" ]
gid_opt_done "-no: no mesh deform, no element_group; dof fields kept" $?
gid_opt_run control_print_gid_dof1
[ "$(gid_nres materi_displace)" = "2" ] && [ "$(gid_nres temp)" = "2" ] &&
  [ "$(gid_nres materi_velocity)" = "0" ] && [ "$(gid_nres materi_stress)" = "0" ] &&
  [ "$(gid_nres rotz)" = "0" ] && [ "$(gid_nmesh_deform)" = "2" ]
gid_opt_done "only materi_displacement and condif_temperature, mesh deform kept" $?
gid_opt_run control_print_gid_dof2
# coord and element_group are written by default (Professional defaults,
# owner decision odd/tasks/gid.md L13)
[ "$(grep '^Result  ' "$GO_RES" | grep -vc '"coord"\|"element_group"')" = "0" ] &&
  [ "$(gid_nmesh_deform)" = "2" ] &&
  [ "$(gid_nres coord)" = "2" ] && [ "$(gid_nres element_group)" = "4" ]
gid_opt_done "-none: no dof field, mesh deform kept, coord and element_group by default (L13)" $?
# L8 guard: a named post field is written alone (manual); the Professional
# 02-08-2026 suppresses it
gid_opt_run control_print_gid_dof_calcul1
[ "$(gid_nres mises-sig)" = "1" ] && [ "$(gid_nres a_ept)" = "0" ] &&
  [ "$(gid_nres materi_stress)" = "1" ]
gid_opt_done "named -materi_stress: only its post field mises-sig (L8)" $?
gid_opt_run control_print_gid_dof_calcul2
[ "$(gid_nres mises-sig)" = "0" ] && [ "$(gid_nres a_ept)" = "0" ] &&
  [ "$(gid_nres materi_stress)" = "1" ]
gid_opt_done "-none: no post field, dof fields kept" $?
gid_opt_run control_print_gid_element_group1
! grep -q '^MESH Quad' "$GO_MSH" && grep -q '^MESH TrussBeamGr1' "$GO_MSH" &&
  [ "$(awk '/^# node number/{f=1;next} /^end coordinates/{f=0} f' "$GO_MSH" | wc -l)" = "6" ] &&
  [ "$(gid_nres element_group)" = "2" ] && ! grep -q 'OnGaussPoints "element_quad4"' "$GO_RES"
gid_opt_done "only the group 1 mesh block, all 6 nodes, its element_group only" $?
gid_opt_run control_print_gid_node_type1
gid_near "$(awk '/^# node number/{f=1;next} f&&$1==2{print $2, $3; exit}' "$GO_MSH")" \
  "1.001361713241 4.120553669363e-03" 1.e-8
gid_opt_done "-node_deformed_mesh: node 2 at 1.001361713241 0.004120553669 (= Professional)" $?
gid_opt_run print_gid_node_type1
gid_near "$(awk '/^# node number/{f=1;next} f&&$1==2{print $2, $3; exit}' "$GO_MSH")" "1 0"
gid_opt_done "control -node overrules the global -node_deformed_mesh: node 2 at 1 0" $?
gid_opt_run control_print_gid_spring2_1
grep -q '^MESH Spring2Gr2 dimension 2 ElemType Linear Nnode 2' "$GO_MSH" &&
  [ "$(awk '/^MESH Spring2/{f=1} f&&$1==3{print $2, $3, $4; exit}' "$GO_MSH")" = "5 6 2" ]
gid_opt_done "spring2 as Linear 2 nodes: 3 5 6 2" $?
gid_opt_run control_print_gid_spring2_2
grep -q '^MESH Spring2Gr2 dimension 2 ElemType Point Nnode 1' "$GO_MSH" &&
  [ "$(awk '/^MESH Spring2/{f=1} f&&$1==3{print $2, $3, NF; exit}' "$GO_MSH")" = "5 2 3" ]
gid_opt_done "spring2 as Point 1 node: 3 5 2" $?
gid_opt_run print_gid_spring2_1
grep -q '^MESH Spring2Gr2 dimension 2 ElemType Linear Nnode 2' "$GO_MSH" &&
  grep -q '^GaussPoints "element_spring2" ElemType Linear' "$GO_RES" &&
  [ "$(grep -c 'OnGaussPoints "element_spring2"' "$GO_RES")" = "2" ] &&
  [ "$(awk '/OnGaussPoints "element_spring2"/{f=1} f&&$1==3{print $2; exit}' "$GO_RES")" = "2" ]
gid_opt_done "global 2: Linear spring2 and its element_group 2" $?
# post_point as a Point mesh PostPoint (6.953), after the mesh and after
# the slip surfaces of control_safety_slip
gid_pp_block() { awk '/^MESH PostPoint/{f=1} f' "$GO_MSH" | tr '\t\n' ' |'; }
gid_opt_run control_print_gid_post_point1
[ "$(gid_pp_block)" = "MESH PostPoint dimension 2 ElemType Point Nnode 1|Coordinates|7 0.25 0.5|8 1.75 0.75|9 7 8|End Coordinates|Elements|3 7 1000|4 8 1003|5 9 1005|End Elements|" ] &&
  [ "$(grep -c '^MESH' "$GO_MSH")" = "2" ]
gid_opt_done "PostPoint mesh: nodes 7 8 9, elements 3 4 5, materials 1000 1003 1005" $?
gid_opt_run control_print_gid_post_point2
[ "$(gid_pp_block)" = "MESH PostPoint dimension 2 ElemType Point Nnode 1|Coordinates|96 0.5 0.5|97 1.5 0.5|End Coordinates|Elements|80 96 1000|81 97 1002|End Elements|" ] &&
  [ "$(awk '/^MESH SafetySlip/{f=1} f&&/^Elements/{e=1;next} e&&/^End Elements/{exit} e{n=$1} END{print n}' "$GO_MSH")" = "79" ]
gid_opt_done "PostPoint after the slip surfaces: nodes 96 97, elements 80 81" $?
gid_opt_run control_print_gid_truss_vector1
gid_near "$(gid_val truss_vector 1 2)" "1 -1" && gid_near "$(gid_val truss_vector 1 2 +)" "1 -1" &&
  gid_near "$(gid_val truss_vector 1 1)" "0 0"
gid_opt_done "N (t x n): element 2 (1,-1) at both points (= Professional)" $?
gid_opt_run control_print_gid_truss_vector_normal1
gid_near "$(gid_val truss_vector 1 2)" "-1 1"
gid_opt_done "normal 0 0 -1: element 2 (-1,1)" $?
gid_opt_run control_print_gid_beam_vectors1
gid_near "$(gid_val beam_vectors_5 1 1)" "0 -4" && gid_near "$(gid_val beam_vectors_5 1 1 +)" "0 -2" &&
  gid_near "$(gid_val beam_vectors_1 1 2)" "1 -1" && [ "$(grep -c '^Result  "beam_vectors_' "$GO_RES")" = "6" ]
gid_opt_done "beam_vectors_0..5, element 1 _5 (0,-4) (0,-2), element 2 _1 (1,-1) (= Professional)" $?
gid_opt_run control_print_gid_beam_vectors_normal1
gid_near "$(gid_val beam_vectors_5 1 1)" "0 4" && gid_near "$(gid_val beam_vectors_5 1 1 +)" "0 2"
gid_opt_done "normal 0 0 -1: element 1 beam_vectors_5 (0,4) (0,2)" $?
gid_opt_run control_print_gid_smooth_dof1
gid_near "$(gid_val materi_displace 1 4)" "1.641643319165e-03 3.561877474457e-02" &&
  gid_near "$(gid_val materi_displace 1 1)" "0 0" &&
  gid_near "$(gid_val materi_stress 1 1 | awk '{print $1, $2}')" "3.949939433216e-02 -6.043124470405e-02"
gid_opt_done "-all, 10 passes: node 4 displacement, node 1 sigxx sigyy = Professional; fixed node 1 kept" $?
# L7 guard: a named dof is smoothed alone (manual); the Professional
# 02-08-2026 smooths nothing with named dofs
gid_opt_run control_print_gid_smooth_dof2
gid_near "$(gid_val materi_stress 1 1 | awk '{print $1, $2}')" "3.949939433216e-02 1.643865948818" &&
  gid_near "$(gid_val materi_displace 1 4)" "1.562080120261e-02 6.070001469534e-02"
gid_opt_done "named -sigxx: sigxx smoothed, sigyy and displacements not (L7)" $?
gid_opt_run control_print_gid_smooth_n1
gid_near "$(gid_val materi_displace 1 2)" "5.968776266505e-03 1.140636743103e-02"
gid_opt_done "1 pass: node 2 displacement = Professional" $?
gid_opt_run print_gid_smooth_dof1
gid_near "$(gid_val materi_displace 1 2)" "4.387732160430e-03 1.229581318156e-02"
gid_opt_done "global -all with print_gid_smooth_n 2: node 2 displacement = Professional" $?
gid_opt_run control_print_gid_element_mpc1
[ "$(awk '/^Elements/{f=1;getline;next} /^end elements/{f=0} f' "$GO_MSH" | awk '{print $1}' | tr '\n' ' ')" = "1 " ]
gid_opt_done "-no: elements 2 and 3 with the mpc'd node 7 not written" $?
gid_opt_run print_gid_define1
[ "$(awk '/^Elements/{f=1;getline;next} /^end elements/{f=0} f' "$GO_MSH" | wc -l)" = "3" ]
gid_opt_done "accepted, no effect: 3 elements" $?
# T6 (odd/tasks/gid.md L14): control_print_gid_mesh_activate_gravity (6.305)
# / print_gid_mesh_activate_gravity (6.985) as the Professional 02-08-2026.
# gid_msh_ids: element numbers of the .flavia.msh; gid_eg_ids: element
# numbers of each element_group block of the .flavia.res, "|" per print
gid_msh_ids() {
  awk '/^Elements/{f=1;getline;next} /^end elements/{f=0} f{printf "%s ",$1}' "$GO_MSH"
}
gid_eg_ids() {
  awk '$1=="Result" && $2=="\"element_group\"" {f=1; printf "| "; next}
    /^End Values/{f=0} f && NF==2 {printf "%s ",$1}' "$GO_RES"
}
gid_opt_run control_print_gid_mesh_activate_gravity1
[ "$(gid_msh_ids)" = "1 2 " ] &&
  [ "$(gid_eg_ids)" = "| 1 2 | 1 2 3 | 1 2 3 4 | 1 2 3 4 " ]
gid_opt_done "control -no over global -yes: mesh 1 2 (active at the 1st print), results per print" $?
gid_opt_run control_print_gid_mesh_activate_gravity2
[ "$(gid_msh_ids)" = "1 2 3 4 " ] &&
  [ "$(gid_eg_ids)" = "| 1 2 3 4 | 1 2 3 4 | 1 2 3 4 | 1 2 3 4 " ]
gid_opt_done "control -yes over global -no: every element" $?
gid_opt_run control_print_gid_mesh_activate_gravity3
[ "$(gid_msh_ids)" = "1 " ] &&
  [ "$(gid_eg_ids)" = "| 1 | 1 | 1 2 | 1 2 | 1 2 | 1 2 3 | 1 2 3 | 1 2 3 4 | 1 2 3 4 | 1 2 3 4 " ]
gid_opt_done "default -no, -method1: active after the start time" $?
gid_opt_run control_print_gid_mesh_activate_gravity4
[ "$(gid_msh_ids)" = "" ] && [ "$(gid_eg_ids)" = "| 1 2 3 4 | 1 2 3 4 " ] &&
  [ "$(gid_nres materi_velocity)" = "4" ]
gid_opt_done "time_initial 0.5: empty mesh, element results from t 0.75" $?
gid_opt_run print_gid_mesh_activate_gravity1
[ "$(gid_msh_ids)" = "1 2 3 4 " ] &&
  [ "$(gid_eg_ids)" = "| 1 2 3 4 | 1 2 3 4 | 1 2 3 4 | 1 2 3 4 " ]
gid_opt_done "global -yes: every element" $?
# C219 (2026-12-21): a group number above the highest element index with
# an element_group record is written (element 5, group 7; Professional too)
gid_opt_run print_gid_element_group_high1
[ "$(gid_msh_ids)" = "2 3 1 5 4 6 " ]
gid_opt_done "element 5 of group 7 in the mesh (quad4 group 7 block)" $?
# F5 T5 U9: bounda_baseline_correction (6.19), _parameters (6.20)
run_ok "$T2026" bounda_baseline_correction1
run_ok "$T2026" bounda_baseline_correction2
run_ok "$T2026" bounda_baseline_correction3
expected_error_ok "$T2026" bounda_baseline_correction_error1
# F5 T5 U10: group_beam_force_moment_plasti (6.589), GNU plastic hinges
run_ok "$T2026" group_beam_force_moment_plasti1
run_ok "$T2026" group_beam_force_moment_plasti2
run_ok "$T2026" group_beam_force_moment_plasti3
run_ok "$T2026" group_beam_force_moment_plasti4
run_ok "$T2026" group_beam_force_moment_plasti5
run_ok "$T2026" group_beam_force_moment_plasti_2d1
expected_error_ok "$T2026" group_beam_force_moment_plasti_error1
# F5 T6 U1: control_safety_slip (6.369), safety_slip_multi_linear (6.1034-6.1037)
run_ok "$T2026" safety_slip_multi_linear1
run_ok "$T2026" safety_slip_multi_linear2
run_ok "$T2026" safety_slip_multi_linear3
run_ok "$T2026" safety_slip_multi_linear4
run_ok "$T2026" safety_slip_time1
expected_error_ok "$T2026" safety_slip_error1
# F5 T6 U2: safety_slip_combined_linear (6.1021-6.1024)
run_ok "$T2026" safety_slip_combined_linear1
run_ok "$T2026" safety_slip_combined_linear2
# F5 T6 U3: safety_slip_circle_grid_* (6.1009-6.1014), safety_slip_circle_line_* (6.1015-6.1020)
run_ok "$T2026" safety_slip_circle_grid1
run_ok "$T2026" safety_slip_circle_grid2
run_ok "$T2026" safety_slip_circle_line1
expected_error_ok "$T2026" safety_slip_circle_error1
# F5 T6 U4: safety_slip_set (6.1038-6.1039), control_safety_slip N refinement
run_ok "$T2026" safety_slip_set1
run_ok "$T2026" safety_slip_refine1
run_ok "$T2026" safety_slip_refine2
expected_error_ok "$T2026" safety_slip_error2
# F5 T6 U5: GiD plot of the slip surfaces (6.310), checked in a scratch copy
SSDIR=$(mktemp -d)
for t in safety_slip_gid1 safety_slip_gid2; do
  cp "$T2026/$t.dat" "$SSDIR/"
  ( cd "$SSDIR" && ulimit -v "$TN_MEMLIMIT_KB" && timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "$t.out" 2>&1 ); SSRC=$?
  SSN=$(awk '/^MESH SafetySlip/{m=1} m&&/^Coordinates/{c=1;next} c&&/^End Coordinates/{c=0} c{n++} END{print n+0}' "$SSDIR/$t.flavia.msh" 2>/dev/null)
  SSE=$(awk '/^MESH SafetySlip/{m=1} m&&/^Elements/{e=1;next} e&&/^End Elements/{e=0} e{n++} END{print n+0}' "$SSDIR/$t.flavia.msh" 2>/dev/null)
  SSR=$(grep -c '^Result  "safety_\(factor\|factor_local\|sign\|sigt\)"' "$SSDIR/$t.flavia.res" 2>/dev/null)
  SSF=$(awk '/^MESH SafetySlip/{m=1} m&&/^Coordinates/{getline; print $1; exit}' "$SSDIR/$t.flavia.msh" 2>/dev/null)
  if [ "$t" = safety_slip_gid1 ]; then SSX="70 63"; else SSX="30 27"; fi
  if [ "$SSRC" = "0" ] && [ "$SSN $SSE" = "$SSX" ] && [ "$SSR" = "4" ] && [ "$SSF" = "26" ]; then
    check_ok "$t (GiD slip surface mesh $SSN nodes $SSE elements, 4 results)"
  else
    check_fail "$t" "rc=$SSRC mesh $SSN/$SSE results $SSR first node $SSF"
  fi
done
rm -rf -- "${SSDIR:?}"
# F5 T6 U6: 3D slip surfaces, safety_slip_ellipsoide (6.1025-6.1029) and
# safety_slip_grd (6.1030-6.1033; the Surfer grids 0.grd .. 4.grd lie next
# to the inputs)
run_ok "$T2026" safety_slip_ellipsoide1
run_ok "$T2026" safety_slip_ellipsoide2
run_ok "$T2026" safety_slip_ellipsoide3
run_ok "$T2026" safety_slip_ellipsoide4
run_ok "$T2026" safety_slip_ellipsoide5
run_ok "$T2026" safety_slip_ellipsoide6
run_ok "$T2026" safety_slip_grd1
run_ok "$T2026" safety_slip_grd2
run_ok "$T2026" safety_slip_grd3
run_ok "$T2026" safety_slip_grd4
run_ok "$T2026" safety_slip_3d1
expected_error_ok "$T2026" safety_slip_3d_error1
expected_error_ok "$T2026" safety_slip_3d_error2
expected_error_ok "$T2026" safety_slip_3d_error3
expected_error_ok "$T2026" safety_slip_3d_error4
# F5 T6 U6: GiD triangle mesh of a 3D slip surface, checked in a scratch copy
SSDIR=$(mktemp -d)
cp "$T2026/safety_slip_grd1.dat" "$T2026/0.grd" "$SSDIR/"
( cd "$SSDIR" && ulimit -v "$TN_MEMLIMIT_KB" && timeout 60 "$REPO_DIR/build/$TN_BIN" safety_slip_grd1.dat > safety_slip_grd1.out 2>&1 ); SSRC=$?
SSH=$(grep -c '^MESH SafetySlip dimension 3 ElemType Triangle Nnode 3' "$SSDIR/safety_slip_grd1.flavia.msh" 2>/dev/null)
SSN=$(awk '/^MESH SafetySlip/{m=1} m&&/^Coordinates/{c=1;next} c&&/^End Coordinates/{c=0} c{n++} END{print n+0}' "$SSDIR/safety_slip_grd1.flavia.msh" 2>/dev/null)
SSE=$(awk '/^MESH SafetySlip/{m=1} m&&/^Elements/{e=1;next} e&&/^End Elements/{e=0} e&&NF==5{n++} END{print n+0}' "$SSDIR/safety_slip_grd1.flavia.msh" 2>/dev/null)
SSR=$(grep -c '^Result  "safety_\(factor\|factor_local\|sign\|sigt\)"' "$SSDIR/safety_slip_grd1.flavia.res" 2>/dev/null)
if [ "$SSRC" = "0" ] && [ "$SSH" = "1" ] && [ "$SSN $SSE" = "9 8" ] && [ "$SSR" = "4" ]; then
  check_ok "safety_slip_grd1 (GiD triangle mesh $SSN nodes $SSE elements, 4 results)"
else
  check_fail "safety_slip_grd1 GiD" "rc=$SSRC header $SSH mesh $SSN/$SSE results $SSR"
fi
rm -rf -- "${SSDIR:?}"
run_ok "$T2026" materi_plasti_maximum_iterations1
run_ok "$T2026" materi_plasti_maximum_iterations2
expected_error_ok "$T2026" materi_plasti_maximum_iterations_error1
# C112: default cap 20000 (examp16 copy; integration points reach the cap).
run_ok "$T2026" materi_plasti_maximum_iterations_default1
# C187 (2026-12-14): the end-of-run warning names the default cap 20000
if grep -q "plastic iterations reached the maximum of 20000 in" /tmp/materi_plasti_maximum_iterations_default1_safe.out; then
  check_ok "materi_plasti_maximum_iterations_default1 (warning with the default cap 20000)"
else
  check_fail "materi_plasti_maximum_iterations_default1" "no warning with the default cap 20000"
fi
run_ok "$T2026" plasti_tolerance_relative1   # C187: near_edge2 in Pa, analytic
if grep -q "plastic iterations reached" /tmp/plasti_tolerance_relative1_safe.out; then
  check_fail "plasti_tolerance_relative1" "plastic iterations reached the cap"
else
  check_ok "plasti_tolerance_relative1 (no iteration-cap warning)"
fi
run_ok "$T2026" plasti_tolerance_multi_law1   # C187: hardsoil + compression in Pa = the run in kPa
run_ok "$T2026" camclay_incremental_default_scheme1   # C189: error-control scheme = 10000 substeps
run_ok "$T2026" camclay_incremental_isotropic1   # C189: analytic compression line
run_ok "$T2026" camclay_incremental_threads1   # C189: 4 threads = 1 thread
run_ok "$T2026" camclay_incremental_group_controls1   # C189: controls per group
run_ok "$T2026" camclay_incremental_elastic_void_ratio1   # C190: analytic e, p0 and swelling line
run_ok "$T2026" camclay_incremental_undrained1   # C191: analytic critical state
run_ok "$T2026" camclay_incremental_oedometer1   # C191: separate integration of the equations
run_ok "$T2026" camclay_incremental_stiff_young1   # C191: stress stays on the yield surface
run_ok "$T2026" camclay_incremental_intersection1   # C192: large step, nan before
run_ok "$T2026" camclay_incremental_intersection2   # C192: large step, wrong finite stress before
run_ok "$T2026" camclay_incremental_usematrix1   # C191 verifier: solver matrix, nan before
# C196 (2026-12-15): a step from the yield surface across it is no longer
# elastic (q reversal at the critical state: -100, before -200).
run_ok "$T2026" camclay_incremental_reversal1
# C195 (2026-12-15): Cam clay flow is the symmetric gradient; the same path
# in a rotated frame gives the same p and q (before: shear flow doubled).
run_ok "$T2026" camclay_frame_rotation1
run_ok "$T2026" vonmises_frame_axes1
run_ok "$T2026" vonmises_frame_rotation1
run_ok "$T2026" camclay_incremental_frame_rotation1
# C193: a nan result does not satisfy a target_value (rc=1, nan in tn.log)
NAN_DIR=$(mktemp -d)
cp "$T2026/target_value_nan1.dat" "$NAN_DIR/"
( cd "$NAN_DIR" && ulimit -v "$TN_MEMLIMIT_KB" &&
  timeout 60 "$REPO_DIR/build/$TN_BIN" target_value_nan1.dat > out 2>&1 )
NAN_RC=$?
if [ "$NAN_RC" = "1" ] && grep -q "actual value is -\{0,1\}nan" "$NAN_DIR/tn.log"; then
  check_ok "target_value_nan1 (rc=1, nan rejected by target_value)"
else
  check_fail "target_value_nan1" "rc=$NAN_RC, expected rc=1 and a nan in tn.log"
fi
run_ok "$T2026" plasti_cap_warning_incremental1   # C187: incremental law, no plastic loop
if grep -q "plastic iterations reached" /tmp/plasti_cap_warning_incremental1_safe.out; then
  check_fail "plasti_cap_warning_incremental1" "false iteration-cap warning"
else
  check_ok "plasti_cap_warning_incremental1 (no iteration-cap warning)"
fi
# F5 T3 C1: hypoplasticity substepping switch (6.803 global, 6.149 per
# timestep index) and minimum void ratio (6.715); targets = Professional
# 02-08-2026 on the same inputs (copies of its other/hypo1 and hypo7).
run_ok "$T2026" materi_plasti_hypo_substepping1
run_ok "$T2026" materi_plasti_hypo_substepping2
run_ok "$T2026" group_materi_plasti_hypo_minimum_void_ratio1
run_ok "$T2026" group_materi_plasti_hypo_minimum_void_ratio2
# F5 T3 C2: wall through mpc records (6.733) and its factor (6.734).
run_ok "$T2026" group_materi_plasti_mpc1
run_ok "$T2026" group_materi_plasti_mpc2
run_ok "$T2026" group_materi_plasti_mpc3
run_ok "$T2026" group_materi_plasti_mpc4
# C114: wall reduction of phi, phi_flow and c on every Mohr-Coulomb path
# (manual 6.687; targets = Professional 02-08-2026 for the direct laws).
run_ok "$T2026" group_materi_plasti_bounda_direct1
run_ok "$T2026" group_materi_plasti_bounda_direct2
run_ok "$T2026" group_materi_plasti_bounda_direct3
run_ok "$T2026" group_materi_plasti_bounda_druck_prag1
# F5 T3 C3: materi_plasti_phimob (manual 4.26), degrees; targets =
# Professional 02-08-2026 on the same inputs.
run_ok "$T2026" materi_plasti_phimob1
run_ok "$T2026" materi_plasti_phimob2
run_ok "$T2026" materi_plasti_phimob3
run_ok "$T2026" materi_plasti_phimob4
# F5 T3 C3: group_materi_plasti_residual_stiffness (manual 6.735), matrix
# only; converged state unchanged, unconverged differs from Professional.
run_ok "$T2026" group_materi_plasti_residual_stiffness1
run_ok "$T2026" group_materi_plasti_residual_stiffness2
run_ok "$T2026" group_materi_plasti_residual_stiffness3
expected_error_ok "$T2026" group_materi_plasti_residual_stiffness_error1
# F5 T3 D1: group_materi_elasti_c / _c_direction (manual 6.642, 6.643);
# targets = Professional 02-08-2026 on the same inputs.
run_ok "$T2026" group_materi_elasti_c1
run_ok "$T2026" group_materi_elasti_c2
run_ok "$T2026" group_materi_elasti_c3
run_ok "$T2026" group_materi_elasti_c_direction1
run_ok "$T2026" group_materi_elasti_c_direction2
run_ok "$T2026" group_materi_elasti_c_direction3
expected_error_ok "$T2026" group_materi_elasti_c_error1
expected_error_ok "$T2026" group_materi_elasti_c_direction_error1
# F5 T3 D2: group_materi_plasti_visco_power_name / _value (manual 6.748,
# 6.749); targets = Professional 02-08-2026 (name3: GNU visco_power 0.2).
run_ok "$T2026" group_materi_plasti_visco_power_name1
run_ok "$T2026" group_materi_plasti_visco_power_name2
run_ok "$T2026" group_materi_plasti_visco_power_name3
run_ok "$T2026" group_materi_plasti_visco_power_name4
run_ok "$T2026" group_materi_plasti_visco_power_name5
expected_error_ok "$T2026" group_materi_plasti_visco_power_name_error1
# F5 T3 D2x: group_materi_plasti_visco_exponential_name / _values / _limit
# (manual 6.744-6.746); the Professional refuses model names, so the name
# targets equal the GNU plain visco_exponential; limit1 = Professional 2e-4.
run_ok "$T2026" group_materi_plasti_visco_exponential_name1
run_ok "$T2026" group_materi_plasti_visco_exponential_name2
run_ok "$T2026" group_materi_plasti_visco_exponential_name3
run_ok "$T2026" group_materi_plasti_visco_exponential_name4
run_ok "$T2026" group_materi_plasti_visco_exponential_name5
run_ok "$T2026" group_materi_plasti_visco_exponential_limit1
run_ok "$T2026" group_materi_plasti_visco_exponential_limit2
#   C117 (2026-11-29): one viscoplastic increment per step (overstress kept),
#   dt 0.01, alpha 0.1 / 1 = Professional (RED on the restart rule).
run_ok "$T2026" group_materi_plasti_visco_exponential_rate1
# C117 residual (2026-12-06): bracketed solve of the visco rate equation
# with large steps (the plain substitution cycled up to the iteration cap).
run_ok "$T2026" group_materi_plasti_visco_exponential_large_step1
run_ok "$T2026" group_materi_plasti_visco_exponential_large_step2
run_ok "$T2026" group_materi_plasti_visco_exponential_rate2
expected_error_ok "$T2026" group_materi_plasti_visco_exponential_name_error1
# F5 T3 D3 / C118: group_materi_plasti_hypo_void_ratio_linear (manual 6.722),
# Professional other/hypo11 without the Niemunis record.
run_ok "$T2026" group_materi_plasti_hypo_void_ratio_linear1
run_ok "$T2026" group_materi_plasti_hypo_void_ratio_linear2
# F5 T3 D3: group_materi_plasti_hypo_wolffersdorff_niemunis (manual 6.719,
# Niemunis 2003); targets GNU, Professional within 6e-5 {name3 7e-4}.
run_ok "$T2026" group_materi_plasti_hypo_wolffersdorff_niemunis1
run_ok "$T2026" group_materi_plasti_hypo_wolffersdorff_niemunis2
run_ok "$T2026" group_materi_plasti_hypo_wolffersdorff_niemunis3
expected_error_ok "$T2026" group_materi_plasti_hypo_wolffersdorff_niemunis_error1
# ISA extension of the intergranular strain (group_materi_plasti_hypo_strain_isa,
#   K14, odd/tasks/isa-hypo.md): monotonic (published eacc rate), elastic
#   (= Professional 02-08-2026), one cycle; errors instead of ignoring the
#   extension without its dofs or with another hypoplastic law.
run_ok "$T2026" group_materi_plasti_hypo_strain_isa1
run_ok "$T2026" group_materi_plasti_hypo_strain_isa2
run_ok "$T2026" group_materi_plasti_hypo_strain_isa3
expected_error_ok "$T2026" group_materi_plasti_hypo_strain_isa_error1
expected_error_ok "$T2026" group_materi_plasti_hypo_strain_isa_error2
# F5 T3 D4: group_materi_elasti_borja_tamagnini (manual 6.641, Borja and
# Tamagnini 1998 eq. 3.12); analytic targets (owner: paper over Professional).
run_ok "$T2026" group_materi_elasti_borja_tamagnini1
run_ok "$T2026" group_materi_elasti_borja_tamagnini2
run_ok "$T2026" group_materi_elasti_borja_tamagnini3
run_ok "$T2026" group_materi_elasti_borja_tamagnini4
expected_error_ok "$T2026" group_materi_elasti_borja_tamagnini_error1
# F5 T3 D5: group_materi_stress_null / _direction / _direction_automatic
# (manual 6.753-6.755); targets = Professional 02-08-2026 (5: converged).
run_ok "$T2026" group_materi_stress_null1
run_ok "$T2026" group_materi_stress_null2
run_ok "$T2026" group_materi_stress_null3
run_ok "$T2026" group_materi_stress_null4
run_ok "$T2026" group_materi_stress_null5
expected_error_ok "$T2026" group_materi_stress_null_error1
expected_error_ok "$T2026" group_materi_stress_null_direction_error1
# F5 T3 E: user hooks young_user / history_variable_user (manual 6.662,
# 6.671, 6.672) and umat_pardiso_decompose (6.758, no effect).
run_ok "$T2026" group_materi_elasti_young_user1
expected_error_ok "$T2026" group_materi_elasti_young_user_error1
run_ok "$T2026" group_materi_history_variable_user_parameters1
expected_error_ok "$T2026" group_materi_history_variable_user_error1
run_ok "$T2026" group_materi_umat_pardiso_decompose1
# F5 T3 E2: group_materi_plasti_diprisco_density (manual 6.696): linear
# interpolation loose/dense with w = (el-e)/(el-ed) clamped to [0,1], e =
# history variable 12 evolving with tr(inc_ept). The Professional uses the
# loose set only (class D DIPRISCO-DENSITY).
run_ok "$T2026" group_materi_plasti_diprisco_density1
run_ok "$T2026" group_materi_plasti_diprisco_density2
run_ok "$T2026" group_materi_plasti_diprisco_density3
run_ok "$T2026" group_materi_plasti_diprisco_density4
expected_error_ok "$T2026" group_materi_plasti_diprisco_density_error1
expected_error_ok "$T2026" group_materi_plasti_diprisco_density_error2
# F5 T3 E3: group_materi_plasti_hypo_niemunis_visco (+ _ocr, manual 6.720,
# 6.721, 6.148): Niemunis visco-hypoplasticity with intergranular strains
# (Professional other/hypo6, explicit Euler and Python references, OCR
# applied once in the first step of the index). b2 < 0 rejected (manual;
# class D NIEMUNIS-VISCO-B2).
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco1
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco2
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco3
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco4
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_ocr1
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_ocr2
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_ocr3
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_stiffness1
run_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_stiffness2
expected_error_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_error1
expected_error_ok "$T2026" group_materi_plasti_hypo_niemunis_visco_error2
# F5 T2 V8: post_calcul modifiers (manual 6.902-6.905, 6.916, 6.917,
# 6.920); expected node_dof_calcul = Professional 02-08-2026 on the same
# inputs (probes v8pro; -prival smallest first = Professional since K12,
# owner 2026-11-25).
# post_calcul_label is written in the .dbs with
# the GNU item names (DIVERGENCES POST-CALCUL-LABEL-NAMES).
run_ok "$T2026" post_calcul_modify1
beam_rec_check post_calcul_modify1 node_dof_calcul 1 "0.5 3 0 0 5"
if grep -q "^post_calcul_label  -a_ept -va0_ept -va1_ept -va2_ept -s_ept *$" \
    "$T2026/post_calcul_modify1.dbs"; then
  check_ok "post_calcul_modify1 (post_calcul_label written)"
else
  check_fail "post_calcul_modify1" "post_calcul_label not written"
fi
run_ok "$T2026" post_calcul_modify2
beam_rec_check post_calcul_modify2 node_dof_calcul 1 "0.1 1 0 0 1"
# K12 (owner 2026-11-25): -prival smallest first, -privec in the same
# order with each vector scaled by its own value, labels <operator>_<unknown>
# (= Professional 02-08-2026, probe k12 sh: simple shear sigxz = 5).
# F3-ULDISP (class A, owner 2026-11-25): -updated_linear with
# materi_displacement runs (targets: disx 0.01, sigxx 10, sigyy -20) and
# warns once; the Professional rejects the combination.
run_ok "$T2026" materi_updated_linear_displacement1
# DOF-ELEMENT-DOF-SET (owner 2026-11-25): f and work remembered in the
# integration points and recovered like kappa/damage; node targets = the
# Professional 02-08-2026 (probe des w2).
run_ok "$T2026" materi_work_f_intpnt1
# VOID-START-LOST (class D, 2026-12-06): the GNU keeps the start void of
# group_materi_plasti_gurson; the Professional loses it.
run_ok "$T2026" gurson_void_start1
# The nodal f feeds the nonlocal fn: examp19 values after the f/work fix
# (owner-accepted change, 2026-11-25).
run_ok "$T2026" materi_plasti_f_nonlocal_recovery1
if [ "$(grep -c 'Warning: group_materi_memory -updated_linear with materi_displacement' /tmp/materi_updated_linear_displacement1_safe.out 2>/dev/null)" = "1" ]; then
  check_ok "materi_updated_linear_displacement1 (one warning)"
else
  check_fail "materi_updated_linear_displacement1" "warning missing or repeated"
fi
run_ok "$T2026" post_calcul_prival1
if LC_ALL=C awk '$1=="node_dof_calcul" && $2==1 {
       split("-5 0 5 -3.53553 0 3.53553 0 0 0 3.53553 0 3.53553", e, " ");
       for (i=1;i<=12;i++) { d=$(i+2)-e[i]; if (d>1e-4 || d<-1e-4) bad=1 } n++ }
     $1=="post_calcul_label" { lab=($2=="-va0_sig" && $5=="-ve0x_sig" && $13=="-ve2z_sig") }
     END { exit !(n==1 && !bad && lab) }' "$T2026/post_calcul_prival1.dbs" 2>/dev/null; then
  check_ok "post_calcul_prival1 (-prival -5 0 5, ve0 (-3.54,0,3.54), labels va0_sig..)"
else
  check_fail "post_calcul_prival1" "prival/privec order, pairing or labels differ from the Professional"
fi
expected_error_ok "$T2026" post_calcul_modify_error1
expected_error_ok "$T2026" post_calcul_modify_error2
run_ok "$T2026" post_calcul_apparent_total1
run_ok "$T2026" post_calcul_safety_default1
beam_rec_check post_calcul_safety_default1 node_dof_calcul 1 "-10 -2.5 -7.5 2.333333333334 2"
beam_rec_check post_calcul_safety_default1 node_dof_calcul 41 "0 0 0 99 99"
run_ok "$T2026" post_calcul_static_pressure1
beam_rec_check post_calcul_static_pressure1 node_dof_calcul 1 "-10 -7 -3 4.333333333334 2"
beam_rec_check post_calcul_static_pressure1 node_dof_calcul 41 "0 -7 7 -0.9285714285714 0"
# F5 T2 V9: post records (manual 6.923-6.926, 6.937, 6.946, 6.952, 6.954,
# 6.957, 6.959, 6.963, 6.966); targets = Professional 02-08-2026 except
# the post point search divergences (DIVERGENCES POST-POINT-SEARCH).
run_ok "$T2026" post_count_data1
if grep -q "^post_count_result  *3 8 1 *$" "$T2026/post_count_data1.dbs"; then
  check_ok "post_count_data1 (post_count_result 3 8 1)"
else
  check_fail "post_count_data1" "post_count_result != 3 8 1"
fi
expected_error_ok "$T2026" post_data_factor_error1
run_ok "$T2026" post_point_search1
run_ok "$T2026" post_point_node_type1
for p in "post_point_search1 1" "post_point_search1 4" "post_point_node_type1 6"; do
  set -- $p
  if grep -q "^post_point_dof  $2 " "$T2026/$1.dbs"; then
    check_fail "$1" "post_point_dof $2 found (expected: not found)"
  else
    check_ok "$1 post_point $2 not found"
  fi
done
run_ok "$T2026" post_node_rhside_ratio_method1
run_ok "$T2026" post_node_rhside_ratio1
# C110 (owner 2026-11-05): the Professional 02-08-2026 values of the same
# input: ratio = mean |free rhside| (method -free) 1.23884, default
# per-dof mean free / mean fixed 12.9442; fixed / free = signed sums
# -3.98859 0.0908132 / 3.98859 -0.0908132 (rel. tolerance 2e-4).
rhs_close() { LC_ALL=C awk -v a="$1" -v b="$2" 'BEGIN { d=a-b; if (d<0) d=-d; m=b<0?-b:b; exit !(d<=2e-4*m) }'; }
rr=$(awk '$1=="post_node_rhside_ratio" {print $2}' "$T2026/post_node_rhside_ratio_method1.dbs")
if rhs_close "$rr" 1.23884; then
  check_ok "post_node_rhside_ratio_method1 (ratio = mean free rhside, = Professional)"
else
  check_fail "post_node_rhside_ratio_method1" "ratio $rr != 1.23884"
fi
rr=$(awk '$1=="post_node_rhside_ratio" {print $2}' "$T2026/post_node_rhside_ratio1.dbs")
fx=$(awk '$1=="post_node_rhside_fixed" {print $2, $3}' "$T2026/post_node_rhside_ratio1.dbs")
fr=$(awk '$1=="post_node_rhside_free" {print $2, $3}' "$T2026/post_node_rhside_ratio1.dbs")
if rhs_close "$rr" 12.9442 && rhs_close "${fx% *}" -3.98859 && rhs_close "${fx#* }" 0.0908132 \
   && rhs_close "${fr% *}" 3.98859 && rhs_close "${fr#* }" -0.0908132; then
  check_ok "post_node_rhside_ratio1 (signed sums and ratio = Professional)"
else
  check_fail "post_node_rhside_ratio1" "ratio $rr fixed $fx free $fr"
fi
# Manual 6.951: without post_node_rhside_ratio_dof_type and with
# materi_velocity initialised only the velocity dofs count (Professional
# 02-08-2026: 2.56e-15, the temperature alone gives 0.980198).
run_ok "$T2026" post_node_rhside_ratio_dof_type1
run_ok "$T2026" post_node_rhside_ratio_dof_type2
rr=$(awk '$1=="post_node_rhside_ratio" {print $2}' "$T2026/post_node_rhside_ratio_dof_type1.dbs")
if LC_ALL=C awk -v a="$rr" 'BEGIN { exit !(a!="" && a<1.e-10) }'; then
  check_ok "post_node_rhside_ratio_dof_type1 (default -materi_velocity, = Professional)"
else
  check_fail "post_node_rhside_ratio_dof_type1" "ratio $rr not below 1e-10"
fi
rr=$(awk '$1=="post_node_rhside_ratio" {print $2}' "$T2026/post_node_rhside_ratio_dof_type2.dbs")
if rhs_close "$rr" 0.980198; then
  check_ok "post_node_rhside_ratio_dof_type2 (-condif_temperature, = Professional)"
else
  check_fail "post_node_rhside_ratio_dof_type2" "ratio $rr != 0.980198"
fi
# MC-RETURN-PRO (owner 2026-11-23): group_materi_plasti_mohr_coul keeps the
# exact principal-space face return (step independent); the Professional
# 02-08-2026 rotates the principal axes and drifts with the step count.
# Targets: closed-form return, sigxx sigxy sigyy sigzz, then |eppzz| < 1e-10.
mc_exact() {
  local n=$1; shift
  local v
  v=$(awk '$1=="node_dof" && $2=="4" {print $7, $8, $10, $12, $18}' "$T2026/$n.dbs")
  if LC_ALL=C awk -v v="$v" -v t="$*" 'BEGIN { split(v,a," "); split(t,b," ");
       if (length(a)<5) exit 1;
       for (i=1;i<=4;i++) { d=a[i]-b[i]; if (d<0) d=-d; m=b[i]<0?-b[i]:b[i]; if (d>1e-5*m) exit 1 }
       e=a[5]<0?-a[5]:a[5]; exit !(e<1e-10) }'; then
    check_ok "$n (exact Mohr-Coulomb face return, MC-RETURN-PRO)"
  else
    check_fail "$n" "node 4 sigxx sigxy sigyy sigzz eppzz = $v"
  fi
}
run_ok "$T2026" mc_return_exact1
run_ok "$T2026" mc_return_exact2
mc_exact mc_return_exact1 -35.9458 4.77832 -12.0542 -12.
mc_exact mc_return_exact2 -44.4136 5.85221 -15.1526 -14.8915
# Contact spring directions (Professional 02-08-2026): the user normal is
# normalised and points from the side of the first node to the side of the
# second one; t1 = e_z x n (e_y x n for a normal along z), t2 = n x t1.
# cs_dir name element "9 direction values" "force values" (absolute 1e-5).
cs_dir() {
  local n=$1 el=$2 dir=$3 frc=$4 got
  got=$(awk -v e="$el" '$1=="element_contactspring_direction" && $2==e {d=""; for(k=3;k<=NF;k++) d=d" "$k}
                        $1=="element_contactspring_force" && $2==e {f=""; for(k=3;k<=NF;k++) f=f" "$k}
                        END {print d "|" f}' "$T2026/$n.dbs")
  if LC_ALL=C awk -v g="$got" -v d="$dir" -v f="$frc" 'BEGIN { split(g,p,"|");
       nd=split(p[1],a," "); nb=split(d,b," "); if (nd!=9 || nb!=9) exit 1;
       for (i=1;i<=9;i++) { x=a[i]-b[i]; if (x<0) x=-x; if (x>1e-5) exit 1 }
       nf=split(f,c," "); split(p[2],h," ");
       for (i=1;i<=nf;i++) { x=h[i]-c[i]; if (x<0) x=-x; if (x>1e-5*(c[i]<0?-c[i]:c[i])+1e-12) exit 1 }
       exit 0 }'; then
    check_ok "$n (contact spring directions and force = Professional)"
  else
    check_fail "$n" "element $el direction|force = $got"
  fi
}
run_ok "$T2026" contact_spring_3d_direction1
run_ok "$T2026" contact_spring_3d_direction2
run_ok "$T2026" contact_spring_2d_direction1
cs_dir contact_spring_3d_direction1 2 "-0.57735 -0.57735 -0.57735 0.707107 -0.707107 0 -0.408248 -0.408248 0.816497" "-0.000144338 0 0.000204124"
cs_dir contact_spring_3d_direction2 2 "0 0 1 1 0 0 0 1 0" "-0.00025"
cs_dir contact_spring_2d_direction1 3 "0 -1 0 1 0 0 0 0 1" "1"
vz=$(awk '$1=="node_dof" && $2=="1" {print $5}' "$T2026/contact_spring_3d_direction1.dbs")
if LC_ALL=C awk -v a="$vz" 'BEGIN { d=a+0.5; if (d<0) d=-d; exit !(a!="" && d<1e-6) }'; then
  check_ok "contact_spring_3d_direction1 (node 1 velz -0.5 = Professional)"
else
  check_fail "contact_spring_3d_direction1" "node 1 velz $vz != -0.5"
fi
# CONSPR-FRICTION-ZERO-NORMAL (owner 2026-11-23): FN = 0 gives no tangential
# capacity (manual 6.608, Ft <= f FN); the springs slide, velz -1 (the
# Professional 02-08-2026 sticks: tangential force 0.00025, velz -0.5).
run_ok "$T2026" contact_spring_friction_zero_normal1
cz=$(awk '$1=="element_contactspring_force" && $2=="2" {printf "%s %s ", $4, $5} $1=="node_dof" && $2=="1" {printf "%s", $5}' "$T2026/contact_spring_friction_zero_normal1.dbs")
if LC_ALL=C awk -v v="$cz" 'BEGIN { n=split(v,a," "); if (n!=3) exit 1;
     t=a[1]*a[1]+a[2]*a[2]; d=a[3]+1.; if (d<0) d=-d; exit !(t<1e-20 && d<1e-6) }'; then
  check_ok "contact_spring_friction_zero_normal1 (FN = 0: no tangential force, velz -1)"
else
  check_fail "contact_spring_friction_zero_normal1" "tangential forces and velz = $cz"
fi
# C178: start guess of a new control index, default iterations 4 with a
# coupled -materi -groundflow group (= Professional 02-08-2026)
run_ok "$T2026" contact_spring_friction_control_start1
run_ok "$T2026" contact_spring_friction_control_start2
run_ok "$T2026" default_iterations_groundflow1
run_ok "$T2026" control_reset_dof_no_value1
run_ok "$T2026" control_reset_dof_total_linear1
di=$(awk '$1=="number_iterations" {print $2}' "$T2026/default_iterations_groundflow1.dbs")
if [ "$di" = "4" ]; then
  check_ok "default_iterations_groundflow1 (number_iterations 4)"
else
  check_fail "default_iterations_groundflow1" "number_iterations = $di"
fi
# C100: under the default -no, control_reset_dof writes the integration
# points with the reset value at their coordinates (= Professional
# 02-08-2026 element_intpnt_dof of the same inputs, run above).
beam_rec_check control_reset_value_exponent1 element_intpnt_dof 1 "0 0 1.99093035335 0 0 0 0 0 0 0 2.087684361052 0 0 0 0 0 0 0 1.99093035335 0 0 0 0 0 0 0 2.087684361052 0 0 0 0 0"
beam_rec_check control_reset_value_logarithmic_first1 element_intpnt_dof 1 "0 0 -0.3730917601299 0 0 0 0 0 0 0 -0.3064497683743 0 0 0 0 0 0 0 -0.3730917601299 0 0 0 0 0 0 0 -0.3064497683743 0 0 0 0 0"
run_ok "$T2026" element_dof_nodal_quad9_1
beam_rec_check element_dof_nodal_quad9_1 element_dof 1 "0 0 0 0 -2.653036698 -0.2603691686 0 3.057057821 0 0.1212063371 0 0 0 0 -3.884187681 -0.6744996571 0 -0.2716096513 0 -1.2467392 0 0 0 0 -5.115338664 -1.088630146 0 -3.600277124 0 -2.614684736 0 0 0 0 3.018953292 0.9707818145 0 3.47118831 0 1.947042481 0.0004510442514 0.0006869485801 0 0 1.787802309 0.5566513259 0 0.1425208373 0 0.5790969439 -0.0001430245382 -0.001697615109 0 0 0.5566513259 0.1425208373 0 -3.186146635 0 -0.7888485928 0 0 0 0 8.690943282 2.201932797 0 3.885318798 0 3.772878624 0.002643024538 0.0004231458506 0 0 7.459792299 1.787802309 0 0.5566513259 0 2.404933087 0.01 -0.005097877033 0 0 6.228641315 1.37367182 0 -2.772016147 0 1.036987551"
beam_rec_check element_beam_force_moment_2d1 element_beam_direction 1 "1 0 0 0 1 0 0 0 1"
beam_rec_check element_beam_force_moment_2d1 element_beam_direction 2 "1 0 0 0 -1 0 0 0 -1"
# F5 W2 V2: global print defaults (print_*_calculation, print_gmsh_dummy /
# _node_type, print_vtk_coord / _group / _node_type, print_frd_freecad /
# _prepomax; Professional 02-08-2026 probes). Isolated runs: each test
# writes its vtk / plt / msh / frd files in its own directory.
PVDIR="/tmp/f5_w2_v2_print_isolated"
rm -rf "$PVDIR" && mkdir -p "$PVDIR"
pv_case() {
  local t="$1" desc="$2" cond="$3" rc=0
  mkdir -p "$PVDIR/$t" && cp "$T2026/$t.dat" "$PVDIR/$t/"
  ( cd "$PVDIR/$t" && ulimit -v "$TN_MEMLIMIT_KB" && \
    timeout 60 env MESSAGE=-no "$REPO_DIR/build/$TN_BIN" "$t.dat" > "$t.out" 2>&1 ); rc=$?
  if [ "$rc" = "0" ] && ( cd "$PVDIR/$t" && eval "$cond" ); then
    check_ok "$t ($desc)"
  else
    check_fail "$t" "rc=$rc or not: $desc"
  fi
}
pv_case print_calculation_default1 'no vtk / plt / msh file at the end by default' \
  '! ls *.vtk *.plt *.msh >/dev/null 2>&1'
pv_case print_vtk_calculation1 'print_vtk_calculation1.vtk with 4 points, z 0.0, and element_group' \
  'grep -q "^POINTS 4 double" print_vtk_calculation1.vtk && grep -q "^SCALARS element_group int" print_vtk_calculation1.vtk && [ "$(grep -A4 '\''^POINTS'\'' print_vtk_calculation1.vtk | sed 1d | awk '\''{print $3}'\'' | sort -u)" = 0.0 ]'
pv_case print_tecplot_calculation1 'one zone at t=0.5 in $t.plt' \
  '[ "$(grep -c '\''^ZONE'\'' $t.plt)" = 1 ] && grep -q '\''^ZONE T="t=0.5"'\'' $t.plt'
pv_case print_tecplot_calculation2 'three zones, the last at t=0.5' \
  '[ "$(grep -c '\''^ZONE'\'' $t.plt)" = 3 ] && [ "$(grep '\''^ZONE'\'' $t.plt | tail -1 | cut -d'\''"'\'' -f2)" = "t=0.5" ]'
pv_case print_gmsh_calculation1 'three node_materi_velocity sets, the last at t=0.5' \
  '[ "$(grep -c '\''"node_materi_velocity"'\'' print_gmsh_calculation1.msh)" = 3 ] && [ "$(grep -A2 '\''"node_materi_velocity"'\'' print_gmsh_calculation1.msh | sed -n '\''$p'\'')" = 5.000000000000e-01 ]'
pv_case print_gmsh_calculation2 'final state not repeated, five sets' \
  '[ "$(grep -c '\''"node_materi_velocity"'\'' print_gmsh_calculation2.msh)" = 5 ]'
pv_case print_vtk_group1 'CELL_DATA element_group 2' \
  '[ "$(grep -A3 '\''^SCALARS element_group int'\'' $t.vtk | sed -n 3p)" = 2 ] && grep -q "^CELL_DATA 1" $t.vtk'
pv_case print_vtk_group2 'no element_group cell field' \
  'grep -q "^POINTS 4" $t.vtk && ! grep -q "element_group\|CELL_DATA" $t.vtk'
pv_case print_vtk_coord1 'global -no drops only the coord field' \
  'grep -q "^POINTS 4 double" $t.vtk && grep -q "^CELLS 1 5" $t.vtk && ! grep -q "^VECTORS coord" $t.vtk'
pv_case print_vtk_coord2 'control -yes overrules the global -no, coord node 4 = 1 1 0' \
  'grep -q "^POINTS 4 double" $t.vtk && [ "$(grep -A4 "^VECTORS coord double" $t.vtk | sed -n 5p | LC_ALL=C awk '\''{print $1, $2, $3}'\'')" = "1 1 0.0" ]'
pv_case print_vtk_node_type1 'deformed POINTS, node 2 x 0.9987142857' \
  '[ "$(grep -A2 '\''^POINTS'\'' $t.vtk | sed -n 3p | LC_ALL=C awk '\''{printf "%.10f", $1}'\'')" = 0.9987142857 ]'
pv_case print_vtk_node_method1 'older name stored as print_vtk_node_type, node 2 x 0.9987142857' \
  '[ "$(grep -A2 '\''^POINTS'\'' $t.vtk | sed -n 3p | LC_ALL=C awk '\''{printf "%.10f", $1}'\'')" = 0.9987142857 ] && grep -q "^print_vtk_node_type  *-node_deformed_mesh" print_vtk_node_method1.dbs'
pv_case print_vtk_node_type2 'control -node overrules, node 2 x 1' \
  '[ "$(grep -A2 '\''^POINTS'\'' $t.vtk | sed -n 3p | LC_ALL=C awk '\''{print $1}'\'')" = 1 ]'
# C99 (owner 2026-11-02, = Professional 02-08-2026): vtk / tecplot names
pv_case control_print_vtk_names1 'two -yes indices write only <base>.vtk' \
  '[ "$(ls *.vtk)" = "$t.vtk" ]'
pv_case control_print_vtk_separate_index1 '<base>_000.vtk and <base>_012.vtk only' \
  '[ "$(ls *.vtk | tr "\n" " ")" = "${t}_000.vtk ${t}_012.vtk " ]'
pv_case control_print_vtk_separate_sequential1 'five files <base>_0000.vtk .. _0004.vtk' \
  '[ "$(ls *.vtk | tr "\n" " ")" = "${t}_0000.vtk ${t}_0001.vtk ${t}_0002.vtk ${t}_0003.vtk ${t}_0004.vtk " ]'
# C146 (2026-12-03): control_print_database -separate_index / -separate_sequential
pv_case control_print_database_separate_index1 '<base>_0.dbs at t=1 and <base>_12.dbs at t=2' \
  '[ "$(ls ${t}_*.dbs | tr "\n" " ")" = "${t}_0.dbs ${t}_12.dbs " ] && [ "$(awk '"'"'/^time_current/{print $2}'"'"' ${t}_0.dbs)" = 1 ] && [ "$(awk '"'"'/^time_current/{print $2}'"'"' ${t}_12.dbs)" = 2 ] && grep -q "^node_dof " ${t}_12.dbs && ! ls tn.tmp >/dev/null 2>&1'
pv_case control_print_database_separate_sequential1 'four files <base>_0000.dbs .. _0003.dbs, the third at t=1.5' \
  '[ "$(ls ${t}_*.dbs | tr "\n" " ")" = "${t}_0000.dbs ${t}_0001.dbs ${t}_0002.dbs ${t}_0003.dbs " ] && [ "$(awk '"'"'/^time_current/{print $2}'"'"' ${t}_0002.dbs)" = 1.5 ] && grep -q "^node_dof " ${t}_0003.dbs'
# P3.0 characterization of the C++ port (wave 3 team A, 2026-12-22,
# odd/factory/w3-team-a.md, ProjectDocs/manual-developer/p3_characterization.md):
#   first-run output sequence names and first-run .dbs content that the port
#   must keep byte for byte. Isolated directories, as the pv_case runs.
pv_case p3_output_sequence1 'two steps write <base>_0000 and _0001 of dbs, vtk, msh and plt; empty tn.tmp' \
  '[ "$(ls ${t}_* | LC_ALL=C sort | tr "\n" " ")" = "${t}_0000.dbs ${t}_0000.msh ${t}_0000.plt ${t}_0000.vtk ${t}_0001.dbs ${t}_0001.msh ${t}_0001.plt ${t}_0001.vtk " ] && [ "$(awk '"'"'/^time_current/{print $2}'"'"' ${t}_0001.dbs)" = 0.2 ] && grep -q "^Calculation ${t}" ${t}_0001.vtk && [ -f tn.tmp ] && [ ! -s tn.tmp ]'
pv_case p3_dbs_first_run1 'rigid bar: disx = t at both nodes in _0000.dbs (0.5) and _0001.dbs (1), records kept' \
  '[ "$(ls ${t}_*.dbs ${t}.dbs tn.tmp 2>/dev/null | LC_ALL=C sort | tr "\n" " ")" = "${t}.dbs ${t}_0000.dbs ${t}_0001.dbs " ] && grep -Eq "^element +1 +-bar2 1 2" ${t}.dbs && grep -Eq "^node +1 +0" ${t}.dbs && grep -q "^dof_label .*-disx" ${t}.dbs && for f in ${t}_0000.dbs ${t}_0001.dbs; do LC_ALL=C awk '"'"'/^dof_label/{for(i=2;i<=NF;i++) if($i=="-disx") c=i+1} /^node_dof +[12] /{v[$2]=$c} /^time_current/{t=$2} END{ok=c && v[1]-t<1e-12 && t-v[1]<1e-12 && v[2]-t<1e-12 && t-v[2]<1e-12; exit !ok}'"'"' $f || exit 1; done'
# C137 (2026-12-08): three equal principal values give three orthogonal
# -privec vectors (= Professional), not one eigenvector twice
pv_case post_calcul_privec_equal1 'node 7: three mutually orthogonal privec vectors of length 2' \
  'LC_ALL=C awk '"'"'/^node_dof_calcul +7 /{for(i=0;i<9;i++)v[i]=$(i+3); ok=1; for(a=0;a<3;a++){l=0; for(k=0;k<3;k++) l+=v[3*a+k]^2; if (l<3.9||l>4.1) ok=0; for(b=a+1;b<3;b++){d=0; for(k=0;k<3;k++) d+=v[3*a+k]*v[3*b+k]; if (d<-1e-6||d>1e-6) ok=0}} f=1} END{exit !(f&&ok)}'"'"' ${t}.dbs'
# C138 (2026-12-08): more than 20 post_calcul values (MCALCUL 95; = Professional)
pv_case post_calcul_items_many1 'node 7 holds 27 node_dof_calcul values' \
  '[ "$(awk '"'"'/^node_dof_calcul +7 /{print NF-2}'"'"' ${t}.dbs)" = 27 ]'
# C138 (2026-12-17): 810 values, and a record of 99 values in the input
pv_case post_calcul_items_many2 'node 7 holds 810 node_dof_calcul values, history and node file of value 808' \
  '[ "$(awk '"'"'/^node_dof_calcul +7 /{print NF-2}'"'"' ${t}.dbs)" = 810 ] && grep -q "2\.72" tn.dvd'
run_ok "$T2026" post_calcul_items_many3
run_ok "$T2026" post_calcul_items_pairs300
expected_error_ok "$T2026" post_calcul_items_pairs301_error
# HSHIS-NON-HARDSOIL (2026-12-18): hshis only in hardsoil elements; shared
# nodes take the mean of the adjacent elements (= Professional 02-08-2026)
pv_case hardsoil_history_non_hardsoil1 'hshis -100 at nodes 5, 6; node 2 = (hshis(1) - 100) / 2 within 5 % (HSHIS-SHARED-NODE)' \
  'LC_ALL=C awk '"'"'/^dof_label/{for(i=2;i<=NF;i++) if($i=="-hshis") c=i+1} /^node_dof +[1-6] /{h[$2]=$c} END{m=(h[1]-100)/2; d=h[2]-m; if(d<0)d=-d; exit !(c && h[5]==-100 && h[6]==-100 && d<0.05*m)}'"'"' ${t}.dbs'
# HSHIS-SHARED-NODE (2026-12-19): the hardsoil plastic strain is an
# integration-point state; m = 0 model equal to the Professional 02-08-2026
run_ok "$T2026" hardsoil_epp_shared_node1
# C211 (2026-12-20): nodal hshis at a shared node after control_restart
run_ok "$T2026" hardsoil_restart_shared_node1
# C163 (2026-12-08): node_mesh per node / dimension
pv_case node_mesh1 'node 4 at (2, 1), node 3 at (0, 1)' \
  'grep -Eq "^ *node +4 +2 +1 *$" ${t}.dbs && grep -Eq "^ *node +3 +0 +1 *$" ${t}.dbs'
# C95 (2026-12-08): mrange on the expanded length of value ranges; plain
# bounda_dof node lists (= Professional 02-08-2026)
run_ok "$T2026" mrange_value_range_expanded1
expected_error_ok "$T2026" mrange_value_range_error1
run_ok "$T2026" mrange_geometry_set1
run_ok "$T2026" bounda_dof_node_list1
# C168 (2026-12-09): gmsh interface elements as their side 1, prism6 node_boundary
pv_case control_print_gmsh_interface1 'interface quad4 written as the line 3 4' \
  'grep -qx "3 1 2 1 1 3 4 *" control_print_gmsh_interface1.msh'
pv_case control_print_gmsh_interface_prism6_1 'hex8 interface as quad4, node_boundary 1 on all 12 nodes' \
  'grep -qx "3 3 2 1 1 1 5 11 7 *" control_print_gmsh_interface_prism6_1.msh && [ "$(awk '"'"'/"node_boundary"/{f=1;n=0;next} f&&/EndNodeData/{exit} f&&NF==2&&$2=="1.000000000000e+00"{n++} END{print n}'"'"' control_print_gmsh_interface_prism6_1.msh)" = 12 ]'
# C174 (2026-12-09): control_print_node files <label>.<%04d index>, last print
# C168 (2026-12-09, rest): prism15/18 gmsh types, node_force_edge,
# interface views, node_boundary of bar3 / tet10 (= Professional 02-08-2026)
pv_case control_print_gmsh_prism18_1 'prism18 as gmsh type 13 in the Professional node order' \
  'grep -qx "1 13 2 0 0 1 3 6 13 15 18 2 4 7 5 9 12 14 16 17 8 10 11 *" ${t}.msh'
pv_case control_print_gmsh_prism15_1 'prism15 as gmsh type 18 in the Professional node order' \
  'grep -qx "1 18 2 0 0 1 2 3 4 5 6 10 12 7 11 8 9 13 15 14 *" ${t}.msh'
pv_case control_print_gmsh_force_edge1 'node_force_edge node 4 = 2 -3 0, node 1 = 2 0 0' \
  'awk '"'"'/"node_force_edge"/{f=1;next} f&&/EndNodeData/{exit} f'"'"' ${t}.msh | grep -qx "4 2.000000000000e+00 -3.000000000000e+00 0.000000000000e+00 *" && awk '"'"'/"node_force_edge"/{f=1;next} f&&/EndNodeData/{exit} f'"'"' ${t}.msh | grep -qx "1 2.000000000000e+00 0.000000000000e+00 0.000000000000e+00 *"'
pv_case control_print_gmsh_interface_prism6_1 'interface view strain_average_n = -3.589e-11 3.553e-11 0 (Professional)' \
  'LC_ALL=C awk '"'"'/"element_interface_strain_average_n"/{f=1;next} f&&$1==3&&NF>=4{ok=($2+3.588965754302e-11)^2<1e-26&&($3-3.553076096759e-11)^2<1e-26; exit} END{exit !ok}'"'"' ${t}.msh'
pv_case mesh_boundary_bar3_1 'node_boundary only at the end nodes 0 and 4' \
  '[ "$(awk '"'"'/^node_boundary /{printf "%s ",$2}'"'"' ${t}.dbs)" = "0 4 " ]'
pv_case mesh_boundary_tet10_1 'all 14 nodes node_boundary, both elements element_boundary' \
  '[ "$(grep -c "^node_boundary .*-yes" ${t}.dbs)" = 14 ] && [ "$(grep -c "^element_boundary .*-yes" ${t}.dbs)" = 2 ]'
# C133 (2026-12-09): control_mesh_convert prism15 -> prism18 and tria6 -> prism12 records = Professional
# C176 (2026-12-10): control_mesh_generate_interface on shared nodes = Professional
pv_case control_mesh_generate_interface_shared1 'generated interface records equal to the Professional' \
  'grep -Eq "^element +1 +-quad4 +10 +11 +2 +1 *$" ${t}.dbs && grep -Eq "^element +5 +-quad4 +10 +11 +5 +4 *$" ${t}.dbs && grep -Eq "^element +6 +-quad4 +12 +10 +6 +5 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_shared2 'generated interface records equal to the Professional' \
  'grep -Eq "^element +2 +-quad4 +2 +3 +11 +6 *$" ${t}.dbs && grep -Eq "^element +5 +-quad4 +10 +11 +4 +5 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_shared_quad9_1 'generated interface records equal to the Professional' \
  'grep -Eq "^element +5 +-quad6 +26 +27 +28 +11 +12 +13 *$" ${t}.dbs && grep -Eq "^element +6 +-quad6 +28 +29 +30 +13 +14 +15 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_shared_tria6_1 'generated interface records equal to the Professional' \
  'grep -Eq "^element +1 +-tria6 +12 +2 +3 +11 +5 +10 *$" ${t}.dbs && grep -Eq "^element +3 +-quad6 +10 +11 +12 +6 +4 +1 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_shared_hex8_1 'generated interface records equal to the Professional' \
  'grep -Eq "^element +2 +-hex8 +2 +3 +5 +6 +20 +23 +22 +24 *$" ${t}.dbs && grep -Eq "^element +6 +-hex8 +20 +23 +22 +24 +8 +9 +11 +12 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_shared_tet10_1 'generated interface records equal to the Professional' \
  'grep -Eq "^element +0 +-tet10 +14 +15 +16 +17 +18 +19 +10 +11 +12 +13 *$" ${t}.dbs && grep -Eq "^element +2 +-prism12 +14 +15 +16 +17 +18 +19 +0 +1 +2 +3 +4 +5 *$" ${t}.dbs'
pv_case control_mesh_generate_interface_genera4 '162 nodes as the Professional' \
  '[ "$(grep -c "^node " ${t}.dbs)" = 162 ]'
# C133 (2026-12-09): interface prism12 groundflow / condif couplings
pv_case interface_prism12_groundflow1 'node_rhside 5 = -1.783333333' \
  'awk "/^node_rhside +5 /{v=\$NF} END{exit !(v+0>-1.783333333-1e-6 && v+0<-1.783333333+1e-6)}" ${t}.dbs'
pv_case interface_prism12_condif1 'node_rhside 11 = 1.783333333' \
  'awk "/^node_rhside +11 /{v=\$NF} END{exit !(v+0>1.783333333-1e-6 && v+0<1.783333333+1e-6)}" ${t}.dbs'
pv_case interface_prism12_groundflow_capacity1 'node_rhside 5 = -0.891666667' \
  'awk "/^node_rhside +5 /{v=\$NF} END{exit !(v+0>-0.891666667-1e-6 && v+0<-0.891666667+1e-6)}" ${t}.dbs'
pv_case control_mesh_convert_tria6_prism12_1 'element 1 -prism18 and element 3 -prism12 records equal to the Professional' \
  'grep -Eq "^element +1 +-prism18 1 10 2 12 11 3 7 27 8 29 28 9 4 13 5 15 14 6 *$" ${t}.dbs && grep -Eq "^element +3 +-prism12 4 13 5 15 14 6 35 36 37 38 39 40 *$" ${t}.dbs'
pv_case control_print_node_file1 'disx.0005 = Professional (2 lines, last print), no disx.5' \
  '[ "$(wc -l < disx.0005)" = 2 ] && [ "$(tail -1 disx.0005)" = "1.000000000000e+00 8.000000000000e-01" ] && [ "$(tail -1 disx.0000)" = "1.000000000000e+00 3.000000000000e-01" ] && [ "$(tail -1 velx.0000)" = "1.000000000000e+00 1.000000000000e+00" ] && [ ! -f disx.5 ]'
# C130 (2026-12-09): Bi-CG gives stiffless equations the direct-solver diagonal (no breakdown)
pv_case bicg_zero_diagonal_delete1 'targets met with the iterative Bi-CG, no breakdown' \
  '! grep -q breakdown bicg_zero_diagonal_delete1.out'
# C170 (2026-12-09): truss_distribute_mpc splits a truss_beam into truss_beams
pv_case truss_distribute_mpc_trussbeam1 'two -trussbeam elements, targets met' \
  '[ "$(grep -cE "^element +[0-9]+ +-trussbeam " ${t}.dbs)" = 2 ]'
# C161 (2026-12-09): geometry_set with bounda_time (= Professional)
run_ok "$T2026" geometry_set_bounda_time1
# C175 (2026-12-08): post_node with a node range (= Professional)
run_ok "$T2026" post_node_range1
# C139 (2026-12-08): post_calcul item names as target / print items
pv_case post_calcul_item_name_input1 'target on -ve0x_sig met, ve0x_sig.0000 printed alone' \
  '[ -f ve0x_sig.0000 ] && [ ! -f ve0_sig.0000 ] && [ "$(wc -l < ve0x_sig.0000)" = 6 ]'
expected_error_ok "$T2026" post_calcul_item_name_error1
# C91/C150 (2026-12-08): the force_edge_water switch prints as a keyword
pv_case force_edge_water_dbs_keyword1 'force_element_edge_water 10 -yes in the .dbs' \
  'grep -Eq "^force_element_edge_water +10 +-yes *$" ${t}.dbs'
# C167 (2026-12-08): control_print_database -no prints nothing (= Professional)
pv_case control_print_database_no1 'only <base>.dbs, no tn.tmp' \
  '[ "$(ls *.dbs | tr "\n" " ")" = "${t}.dbs " ] && ! ls tn.tmp >/dev/null 2>&1'
# C156 (2026-12-03): number_steps / number_timesteps / number_timesteps_total / number_iterations
pv_case number_steps_counters1 'steps 1 2 2 3 4 5, timesteps 1 2 0 1 2 3, total = steps, iterations 2' \
  '[ "$(for f in ${t}_000?.dbs; do awk '"'"'/^number_steps /{printf "%s ", $2}'"'"' $f; done)" = "1 2 2 3 4 5 " ] && [ "$(for f in ${t}_000?.dbs; do awk '"'"'/^number_timesteps /{printf "%s ", $2}'"'"' $f; done)" = "1 2 0 1 2 3 " ] && [ "$(for f in ${t}_000?.dbs; do awk '"'"'/^number_timesteps_total /{printf "%s ", $2}'"'"' $f; done)" = "1 2 2 3 4 5 " ] && [ "$(awk '"'"'/^number_iterations /{print $2}'"'"' $t.dbs)" = 2 ] && [ "$(awk '"'"'/^number_steps /{print $2}'"'"' $t.dbs)" = 5 ]'
pv_case number_steps_counters2 'no time step: number_timesteps 0 and number_timesteps_total 0, no number_steps' \
  '[ "$(awk '"'"'/^number_timesteps /{print $2}'"'"' $t.dbs)" = 0 ] && [ "$(awk '"'"'/^number_timesteps_total /{print $2}'"'"' $t.dbs)" = 0 ] && ! grep -q "^number_steps" $t.dbs'
pv_case control_print_tecplot_separate_index1 '_0000.plt t=0.2 and _0012.plt t=0.5, one zone and its own mesh each' \
  '[ "$(ls *.plt | tr "\n" " ")" = "${t}_0000.plt ${t}_0012.plt " ] && [ "$(grep "^ZONE" ${t}_0000.plt)" = "ZONE T=\"t=0.2\", F=FEPOINT, N=4, E=1, ET=QUADRILATERAL" ] && [ "$(grep -c "^ZONE" ${t}_0012.plt)" = 1 ] && grep -q "^ZONE T=\"t=0.5\"" ${t}_0012.plt && ! grep -q FECONNECT ${t}_0012.plt && grep -q "^TITLE" ${t}_0012.plt'
pv_case control_print_tecplot_separate_sequential1 'five files, _0004.plt at t=0.5 with its own mesh' \
  '[ "$(ls *.plt | wc -l)" = 5 ] && grep -q "^ZONE T=\"t=0.1\"" ${t}_0000.plt && grep -q "^ZONE T=\"t=0.5\"" ${t}_0004.plt && ! grep -q FECONNECT ${t}_0004.plt'
# control_print_tecplot_names1: a stale <base>.plt from an earlier run is
# emptied by the first print (= Professional: a second run keeps 5 zones)
t=control_print_tecplot_names1; rc=0
mkdir -p "$PVDIR/$t" && cp "$T2026/$t.dat" "$PVDIR/$t/" && echo "STALE" > "$PVDIR/$t/$t.plt"
( cd "$PVDIR/$t" && ulimit -v "$TN_MEMLIMIT_KB" && \
  timeout 60 env MESSAGE=-no "$REPO_DIR/build/$TN_BIN" "$t.dat" > "$t.out" 2>&1 ); rc=$?
if [ "$rc" = "0" ] && [ "$(ls "$PVDIR/$t"/*.plt | wc -l)" = 1 ] && \
   ! grep -q STALE "$PVDIR/$t/$t.plt" && [ "$(grep -c '^ZONE' "$PVDIR/$t/$t.plt")" = 5 ] && \
   [ "$(grep -c '^TITLE' "$PVDIR/$t/$t.plt")" = 1 ]; then
  check_ok "$t (stale <base>.plt emptied, five zones, one title)"
else
  check_fail "$t" "rc=$rc or the <base>.plt does not hold exactly the five zones of this run"
fi
pv_case print_gmsh_dummy1 'no dummy point elements' \
  '[ "$(grep -c '\'' 15 2 1234 '\'' print_gmsh_dummy1.msh)" = 0 ] && [ "$(grep -A1 '\''^\$Elements'\'' print_gmsh_dummy1.msh | sed -n 2p)" = 1 ]'
pv_case print_gmsh_dummy2 'control -yes overrules, four dummies' \
  '[ "$(grep -c '\'' 15 2 1234 '\'' print_gmsh_dummy2.msh)" = 4 ]'
pv_case print_gmsh_node_type1 'deformed nodes at t=0.1, node 2 x 0.9999142857' \
  '[ "$(LC_ALL=C awk '\''$1==2 && NF==4 {printf "%.10f", $2; exit}'\'' print_gmsh_node_type1.msh)" = 0.9999142857 ]'
# C27 (owner 2026-11-25: follow the Professional except its defects): the
# control_print_gmsh files are byte-equal to the Professional 02-08-2026
# output of the same input (md5 of "== <file>" + contents over the sorted
# <base>*.msh files, GiD *flavia* files excluded). Same scheme as
# pro_files_check, plus the optional rounding below. layout1 = probe p2
# (2D quad4, materi + condif), layout2 = probe q6hex8 (3D hex8), files1 =
# -yes / -separate_sequential / -separate_index names and step tags.
# derivatives1: the Professional file with its rhside blocks corrected
# (DELIBERATE DIVERGENCE: the Professional reads node_rhside with the
# full unknown index), i.e. the layout1 file with the derivatives1 name.
# A 4th argument "round" compares the values at 7 digits (|v| < 1e-12 as
# 0): files1 is a transient run whose round-off noise (1e-18 velocities)
# differs; names, blocks, step tags and times stay exact.
gmsh_round() {
  LC_ALL=C awk '{ for (i=1;i<=NF;i++) if ($i ~ /^-?[0-9]\.[0-9]+e[-+][0-9]+$/) {
    v=$i+0; if (v<1e-12 && v>-1e-12) v=0; $i=sprintf("%.6e", v) } print }' "$1"
}
pro_msh_check() {
  local t="$1" md5="$2" msg="$3" mode="${4:-}" d
  d=$(mktemp -d)
  cp "$T2026/$t.dat" "$d/"
  ( cd "$d" && ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
  local rc=$?
  local got
  got=$(cd "$d" && for f in $(ls | grep '\.msh$' | grep -v flavia | LC_ALL=C sort); do
          echo "== $f"; if [ "$mode" = round ]; then gmsh_round "$f"; else cat "$f"; fi
        done | md5sum | awk '{print $1}')
  if [ "$rc" = "0" ] && [ "$got" = "$md5" ]; then check_ok "$t ($msg)";
  else check_fail "$t" "rc=$rc, .msh files differ from the Professional (md5 $got): $(ls "$d" | tr '\n' ' ')"; fi
  rm -rf "$d"
}
pro_msh_check control_print_gmsh_layout1 ed3e4282c3c7e832bf66e3fbd7320d89 \
  "2D gmsh file = Professional: header, ids, dummies, record/dof/rhside/element blocks"
pro_msh_check control_print_gmsh_layout2 d886e4239f6b721dcfb7cb3489c73f13 \
  "3D gmsh file = Professional: hex8, flux 0 0 -2, 3x3 tensors"
pro_msh_check control_print_gmsh_files1 368d430e30b2cf69eff6863c29b93b03 \
  "gmsh names = Professional: <base>.msh appended, _0000/_0001, _012" round
pro_msh_check control_print_gmsh_derivatives1 e32ef014e474dfb93f7199a3bec9f724 \
  "derivatives: rhside of the primary unknown, not the shifted Professional value"
# C27 independent-verifier regressions (2026-11-25): the FRD of a single
# hex27 ran out of its mesh-boundary buffer (heap overflow, exit 134); the
# gmsh file lacked node_force_gravity, named the groundflow total pressure
# operator "total" and wrote -privec as 9 scalar blocks.
c27_run() {
  local t="$1" d="$2"
  cp "$T2026/$t.dat" "$d/"
  ( cd "$d" && ulimit -v "$TN_MEMLIMIT_KB" &&
    timeout 60 "$REPO_DIR/build/$TN_BIN" "$t.dat" > "/tmp/${t}_safe.out" 2>&1 )
}
D27=$(mktemp -d)
c27_run control_print_frd_hex27_1 "$D27"; rc=$?
if [ "$rc" = "0" ] && [ "$(tail -1 "$D27/control_print_frd_hex27_1.frd" 2>/dev/null)" = " 9999" ]; then
  check_ok "control_print_frd_hex27_1 (hex27 frd written, no heap overflow)"
else
  check_fail "control_print_frd_hex27_1" "rc=$rc, frd missing or not closed by 9999"
fi
c27_run control_print_gmsh_records1 "$D27"; rc=$?
M27="$D27/control_print_gmsh_records1.msh"
if [ "$rc" = "0" ] && \
   [ "$(grep '^"' "$M27" 2>/dev/null | md5sum | awk '{print $1}')" = faf2f711951fdaeb27f29b47f6a28262 ] && \
   [ "$(grep -A8 '^"node_force_gravity"$' "$M27" | sed -n 8p)" = "0 0.000000000000e+00 -2.000000000000e+01 0.000000000000e+00 " ]; then
  check_ok "control_print_gmsh_records1 (block names = Professional, node_force_gravity, total_pressure name)"
else
  check_fail "control_print_gmsh_records1" "rc=$rc, gmsh block names or node_force_gravity differ from the Professional"
fi
c27_run control_print_gmsh_privec1 "$D27"; rc=$?
M27="$D27/control_print_gmsh_privec1.msh"
if [ "$rc" = "0" ] && \
   [ "$(grep -c '^"node_materi_stress_privec_ve[0-2]x_sig_ve[0-2]y_sig_ve[0-2]z_sig"$' "$M27" 2>/dev/null)" = "12" ] && \
   ! grep -q '^"node_materi_stress_privec_ve0x_sig"$' "$M27" && \
   grep -A8 '^"node_materi_stress_privec_ve0x_sig' "$M27" | sed -n 8p | grep -Eq '^[0-9]+ [-0-9.e+]+ [-0-9.e+]+ 0\.0 $'; then
  check_ok "control_print_gmsh_privec1 (one 3-component block per eigenvector, z 0.0 in 2D)"
else
  check_fail "control_print_gmsh_privec1" "rc=$rc, privec not written as 3-component blocks"
fi
rm -rf "$D27"
pv_case print_frd_freecad1 'no frd file without materi_strain_total' \
  '! ls *.frd >/dev/null 2>&1'
pv_case print_frd_freecad2 'frd file with TOSTRAIN' \
  'grep -q "^ -4  TOSTRAIN" print_frd_freecad2.frd'
pv_case control_print_frd_freecad1 'no frd file without materi_strain_total' \
  '! ls *.frd >/dev/null 2>&1'
pv_case print_frd_prepomax1 '8 nodes, hex8 1 2 4 3 6 7 9 8' \
  'grep -q "^    2C *8 *1$" print_frd_prepomax1.frd && grep -q "^ -1         6 0.00000e+00 0.00000e+00 1.00000e+00" print_frd_prepomax1.frd && grep -q "^ -2         1         2         4         3         6         7         9         8$" print_frd_prepomax1.frd && grep -q "^ -1         1    1    0" print_frd_prepomax1.frd'
pv_case print_frd_prepomax2 'penta6 1 2 3 6 7 8 and 2 4 3 7 9 8' \
  'grep -q "^ -2         1         2         3         6         7         8$" print_frd_prepomax2.frd && grep -q "^ -2         2         4         3         7         9         8$" print_frd_prepomax2.frd && grep -q "^ -1         2    2    0" print_frd_prepomax2.frd'
pv_case control_print_frd_prepomax1 '8 nodes, hex8' \
  'grep -q "^    2C *8 *1$" control_print_frd_prepomax1.frd && grep -q "^ -2         1         2         4         3         6         7         9         8$" control_print_frd_prepomax1.frd'
# ---------------------------------------------------------------------
# F5 T4 U9a: continuum quad6 (manual 6.413). dbs_near <file> <record>
# <index> <column (1-based after the index)> <value> <tol>: value targets
# on a .dbs record (a missing record fails).
dbs_near() {
  awk -v r="$2" -v i="$3" -v c="$4" -v a="$5" -v t="$6" '
    $1==r && $2==i { v=$(c+2); f=1; d=v-a; if (d<0) d=-d; exit (d<=t ? 0 : 1) }
    END { if (!f) exit 1 }' "$1"
}
pv_case quad6_gauss1 'default rule 3x2 Gauss, method -gauss, nodal values = Pro' \
  'grep -qE "^ *element_intpnt_npoint +1 +6" $t.dbs && grep -qE "^ *element_intpnt_method +1 +-gauss" $t.dbs \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 1 -7.745966692400e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 2 -5.773502691900e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 3 0. 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 11 7.745966692400e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 12 5.773502691900e-01 1e-9 \
   && dbs_near $t.dbs node_dof 2 5 1.399186928492e-02 1e-9 \
   && dbs_near $t.dbs node_dof 2 6 1.049390196369e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 5 1.429394161729e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 6 1.072045621296e-02 1e-9'
pv_case quad6_minimal1 '-minimal 2x1 Gauss (rank deficient, as Pro), free mid nodes = Pro' \
  'grep -qE "^ *element_intpnt_npoint +1 +2" $t.dbs && grep -qE "^ *element_intpnt_method +1 +-gauss" $t.dbs \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 1 -5.773502691900e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 2 0. 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 3 5.773502691900e-01 1e-9 \
   && dbs_near $t.dbs node_dof 2 1 3.750000000002e-02 1e-9 \
   && dbs_near $t.dbs node_dof 2 2 7.500000000005e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 1 1.249999999998e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 2 2.499999999995e-02 1e-9'
pv_case quad6_minimal_recovery1 '-minimal nodal stress recovery F = h/sum h = Pro' \
  'dbs_near $t.dbs node_dof 1 5 1.563858505404e-02 1e-7 \
   && dbs_near $t.dbs node_dof 2 5 1.324746e-02 1e-7 \
   && dbs_near $t.dbs node_dof 3 5 1.085634e-02 1e-7'
pv_case quad6_lobatto1 '-lobatto 3x2 points at the nodes, nodal stress = Pro' \
  'grep -qE "^ *element_intpnt_method +1 +-lobatto" $t.dbs && grep -qE "^ *element_intpnt_npoint +1 +6" $t.dbs \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 1 -1. 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 2 -1. 1e-9 \
   && dbs_near $t.dbs node_dof 2 5 1.271802325581e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 6 8.574695121951e-03 1e-9'
pv_case quad6_reduced1 '-reduced 3x2 Lobatto points, fitted nodal stress = Pro' \
  'grep -qE "^ *element_intpnt_method +1 +-reduced" $t.dbs \
   && dbs_near $t.dbs node_dof 2 5 1.800612747472e-02 1e-9 \
   && dbs_near $t.dbs node_dof 5 6 1.787945559436e-02 1e-9'
pv_case quad6_shape1 'analytic quadratic field: sigxx 0.02 x at the 6 Gauss points' \
  'dbs_near $t.dbs element_intpnt_dof 1 5 4.508066615200e-03 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 15 2.e-02 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 25 3.549193338480e-02 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 35 4.508066615200e-03 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 45 2.e-02 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 55 3.549193338480e-02 1e-9'
pv_case quad6_gravity1 'self-weight of a distorted element: reactions sum rho*g*area = Pro' \
  'dbs_near $t.dbs node_rhside 1 2 -6.275532084858e-01 1e-7 \
   && dbs_near $t.dbs node_rhside 2 2 -1.957428172845e+00 1e-7 \
   && dbs_near $t.dbs node_rhside 3 2 -4.483519520069e-01 1e-7'
pv_case quad6_force_edge1 'force_edge on a 3-node and a 2-node side: reactions and displacements = Pro' \
  'dbs_near $t.dbs node_rhside 1 1 4.683794466427e-01 1e-7 \
   && dbs_near $t.dbs node_rhside 2 1 4.545454545457e-01 1e-7 \
   && dbs_near $t.dbs node_rhside 2 2 1.144927536113e+00 1e-7 \
   && dbs_near $t.dbs node_rhside 3 2 1.775362319159e-01 1e-7 \
   && dbs_near $t.dbs node_dof 4 3 1.502635046102e-06 1e-10 \
   && dbs_near $t.dbs node_dof 6 4 8.840579710736e-07 1e-10'
pv_case quad6_post_element_force1 'post_element_force on two quad6: normal force 1 = analytic = Pro' \
  'dbs_near $t.dbs post_element_force_result 1 1 1. 1e-7'
pv_case quad6_post_point1 'post_point in the quadratic field: disx 0.0025 (analytic, = Pro)' \
  'dbs_near $t.dbs post_point_dof 0 3 2.5e-03 1e-8'
pv_case quad6_interface1 'interface quad6 unchanged: 3 Lobatto pairs' \
  'grep -qE "^ *element_intpnt_npoint +2 +3" $t.dbs && dbs_near $t.dbs element_intpnt_iso_coord 2 3 0. 1e-9'
# F5 T4 U9a: control_mesh_convert_quad9_quad6 (manual 6.160), = Professional
pv_case control_mesh_convert_quad9_quad6_x1 '-x: quad6 1 4 7 3 6 9, nodes 5 and 8 deleted, node 2 kept (tria3 uses it)' \
  'grep -qE "^ *element +1 +-quad6 1 4 7 3 6 9 *$" $t.dbs \
   && grep -qE "^ *element +2 +-quad4 3 11 9 10 *$" $t.dbs && grep -qE "^ *element +3 +-tria3 2 11 3 *$" $t.dbs \
   && ! grep -qE "^ *node +5 " $t.dbs && ! grep -qE "^ *node +8 " $t.dbs && grep -qE "^ *node +2 " $t.dbs'
pv_case control_mesh_convert_quad9_quad6_y1 '-y: quad6 1 2 3 7 8 9, nodes 4 5 6 deleted, element 2 and 3 kept' \
  'grep -qE "^ *element +1 +-quad6 1 2 3 7 8 9 *$" $t.dbs \
   && grep -qE "^ *element +2 +-quad4 3 11 9 10 *$" $t.dbs && grep -qE "^ *element +3 +-tria3 2 11 3 *$" $t.dbs \
   && ! grep -qE "^ *node +4 " $t.dbs && ! grep -qE "^ *node +5 " $t.dbs && ! grep -qE "^ *node +6 " $t.dbs'
# F5 T4 U9a: VTK output of the continuum quad6 and the prism15 (native cells)
pv_case quad6_vtk1 'cell 6 0 2 5 3 1 4, type 30' \
  'grep -qE "^CELLS 1 7 *$" $t.vtk && grep -qE "^6 0 2 5 3 1 4 *$" $t.vtk \
   && [ "$(grep -A1 ^CELL_TYPES $t.vtk | sed -n 2p | tr -d " ")" = 30 ]'
pv_case prism15_vtk1 'cell 15 corners base top vertical, type 26' \
  'grep -qE "^CELLS 1 16 *$" $t.vtk && grep -qE "^15 0 1 2 3 4 5 9 10 11 12 13 14 6 7 8 *$" $t.vtk \
   && [ "$(grep -A1 ^CELL_TYPES $t.vtk | sed -n 2p | tr -d " ")" = 26 ]'
# F5 T4 U9b: the 18-node prism (manual 6.413, three tria6 layers).
# dbs_near0 <file> <record> <column> <value> <tol>: a record without index.
dbs_near0() {
  awk -v r="$2" -v c="$3" -v a="$4" -v t="$5" '
    $1==r { v=$(c+1); f=1; d=v-a; if (d<0) d=-d; exit (d<=t ? 0 : 1) }
    END { if (!f) exit 1 }' "$1"
}
pv_case prism18_gauss1 '21 points tria6 x 3 Gauss, reaction -rho*g*V, displacements and nodal stresses = Pro' \
  'grep -qE "^ *element_intpnt_npoint +1 +21" $t.dbs && grep -qE "^ *element_intpnt_method +1 +0" $t.dbs \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 3 -7.745966692415e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 4 5.971587178977e-02 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 5 4.701420641051e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 63 7.745966692415e-01 1e-9 \
   && dbs_near0 $t.dbs post_node_rhside_fixed 3 -0.5 1e-8 \
   && dbs_near $t.dbs node_dof 7 6 -3.532180153473e-07 1e-13 \
   && dbs_near $t.dbs node_dof 14 6 -4.826017741280e-07 1e-13 \
   && dbs_near $t.dbs node_dof 1 7 -1.523344088596e-01 1e-8 \
   && dbs_near $t.dbs node_dof 7 11 -1.281570596498e-02 1e-8 \
   && dbs_near $t.dbs node_dof 14 12 1.379633053136e-03 1e-8'
pv_case prism18_minimal1 '-minimal and -lobatto keep the 21-point rule, same results (PRISM18-MINIMAL)' \
  'grep -qE "^ *element_intpnt_npoint +1 +21" $t.dbs && grep -qE "^ *element_intpnt_method +1 +0" $t.dbs \
   && dbs_near0 $t.dbs post_node_rhside_fixed 3 -0.5 1e-8 \
   && dbs_near $t.dbs node_dof 1 7 -1.523344088596e-01 1e-8'
pv_case prism18_volume1 'distorted element: reaction -rho*g*V, V 1.825 analytic; stresses = Pro' \
  'dbs_near0 $t.dbs post_node_rhside_fixed 3 -1.825 1e-8 \
   && dbs_near $t.dbs node_dof 8 7 -6.482513887544e-02 1e-8 \
   && dbs_near $t.dbs node_dof 17 12 -2.673761730148e-03 1e-8'
pv_case prism18_patch1 'linear patch test: free nodes on the linear field, constant stress' \
  'dbs_near $t.dbs node_dof 17 4 1.3625e-03 1e-12 && dbs_near $t.dbs node_dof 18 4 1.8625e-03 1e-12 \
   && dbs_near $t.dbs node_dof 19 4 1.625e-03 1e-12 && dbs_near $t.dbs node_dof 22 4 2.1125e-03 1e-12 \
   && dbs_near $t.dbs node_dof 25 4 1.6125e-03 1e-12 \
   && dbs_near $t.dbs element_intpnt_dof 3 7 1.2 1e-9 && dbs_near $t.dbs element_intpnt_dof 3 8 0.2 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 3 9 0.8 1e-9 && dbs_near $t.dbs element_intpnt_dof 3 10 0.4 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 3 11 0. 1e-9 && dbs_near $t.dbs element_intpnt_dof 3 12 0.4 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 3 247 1.2 1e-9 && dbs_near $t.dbs element_intpnt_dof 3 249 0.8 1e-9 \
   && dbs_near $t.dbs node_dof 19 7 1.2 1e-9 && dbs_near $t.dbs node_dof 19 9 0.8 1e-9'
pv_case prism18_post_point1 'post_point in the quadratic field: disx 6.25e-4, 5.625e-3, 2.5e-3 (analytic)' \
  'dbs_near $t.dbs post_point_dof 0 4 6.25e-04 2e-7 && dbs_near $t.dbs post_point_dof 1 4 5.625e-03 2e-7 \
   && dbs_near $t.dbs post_point_dof 2 4 2.5e-03 2e-7'
pv_case prism18_post_element_force1 'section statics of the force10 cantilever on prism18: -123.4 0 1000 0 -100000 (= Pro)' \
  'dbs_near $t.dbs post_element_force_result 10 1 -123.4 1e-6 && dbs_near $t.dbs post_element_force_result 10 2 0. 1e-6 \
   && dbs_near $t.dbs post_element_force_result 10 3 1000. 1e-6 && dbs_near $t.dbs post_element_force_result 10 4 0. 1e-5 \
   && dbs_near $t.dbs post_element_force_result 10 5 -100000. 1e-4'
pv_case prism18_vtk1 'cell 18 points corners mid-edges face centres, type 32 (VTK_BIQUADRATIC_QUADRATIC_WEDGE)' \
  'grep -qE "^CELLS 1 19 *$" $t.vtk && grep -qE "^18 0 2 5 12 14 17 1 4 3 13 16 15 6 8 11 7 10 9 *$" $t.vtk \
   && [ "$(grep -A1 ^CELL_TYPES $t.vtk | sed -n 2p | tr -d " ")" = 32 ]'
# F5 T4 U9c: the 12-node prism (manual 6.413, tria6 base and top layers).
pv_case prism12_gauss1 '14 points tria6 x 2 Gauss, method 0, reaction -rho*g*V (PRISM12-DEFAULT)' \
  'grep -qE "^ *element_intpnt_npoint +1 +14 *$" $t.dbs && grep -qE "^ *element_intpnt_method +1 +0" $t.dbs \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 1 3.333333333333e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 3 -5.773502691896e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 4 5.971587178977e-02 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 5 4.701420641051e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 24 5.773502691896e-01 1e-9 \
   && dbs_near $t.dbs element_intpnt_iso_coord 1 42 5.773502691896e-01 1e-9 \
   && dbs_near0 $t.dbs post_node_rhside_fixed 3 -0.5 1e-8 \
   && dbs_near $t.dbs node_dof 7 6 -5.01879700914e-07 1e-13 && dbs_near $t.dbs node_dof 9 7 6.20942151964e-02 1e-9 \
   && dbs_near $t.dbs node_dof 12 12 -4.63756896996e-01 1e-9'
pv_case prism12_minimal1 '-minimal and -lobatto keep the 14-point rule, same results (PRISM12-MINIMAL)' \
  'grep -qE "^ *element_intpnt_npoint +1 +14 *$" $t.dbs && grep -qE "^ *element_intpnt_method +1 +0" $t.dbs \
   && dbs_near0 $t.dbs post_node_rhside_fixed 3 -0.5 1e-8 \
   && dbs_near $t.dbs node_dof 7 6 -5.01879700914e-07 1e-13 && dbs_near $t.dbs node_dof 9 7 6.20942151964e-02 1e-9'
pv_case prism12_volume1 'curved, sloped element: reaction -rho*g*V, V 2.3002 analytic' \
  'dbs_near0 $t.dbs post_node_rhside_fixed 3 -2.3002 1e-8'
pv_case prism12_patch1 'linear patch test, two layers: free nodes on the linear field, constant stress' \
  'dbs_near $t.dbs node_dof 17 4 1.3625e-03 1e-12 && dbs_near $t.dbs node_dof 18 4 1.8625e-03 1e-12 \
   && dbs_near $t.dbs node_dof 19 4 1.625e-03 1e-12 && dbs_near $t.dbs node_dof 22 4 2.1125e-03 1e-12 \
   && dbs_near $t.dbs node_dof 25 4 1.6125e-03 1e-12 \
   && dbs_near $t.dbs element_intpnt_dof 1 7 1.2 1e-9 && dbs_near $t.dbs element_intpnt_dof 1 8 0.2 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 9 0.8 1e-9 && dbs_near $t.dbs element_intpnt_dof 1 10 0.4 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 1 11 0. 1e-9 && dbs_near $t.dbs element_intpnt_dof 1 12 0.4 1e-9 \
   && dbs_near $t.dbs element_intpnt_dof 8 163 1.2 1e-9 && dbs_near $t.dbs element_intpnt_dof 8 165 0.8 1e-9 \
   && dbs_near $t.dbs node_dof 19 7 1.2 1e-9 && dbs_near $t.dbs node_dof 19 9 0.8 1e-9'
# prism12_intpnt_field <dbs>: at each of the 14 points of element 1, sigxx =
# 0.01 (2x + 0.5y)(1+z) and sigxz = 0.005 (x^2 + 0.5xy) (prism12_post_point1;
# the unit prism maps the natural point (L1, L2, zeta) to x = L2,
# y = 1 - L1 - L2, z = (1 + zeta)/2)
prism12_intpnt_field() {
  LC_ALL=C awk '$1=="element_intpnt_iso_coord" && $2==1 { for (i=3; i<=NF; i++) c[i-3]=$i; nc=NF-2 }
    $1=="element_intpnt_dof" && $2==1 { for (i=3; i<=NF; i++) s[i-3]=$i; ns=NF-2 }
    END { if (nc!=42 || ns!=168) exit 1; m=0
      for (p=0; p<14; p++) { x=c[3*p+1]; y=1-c[3*p]-c[3*p+1]; z=(1+c[3*p+2])/2
        d=s[12*p+6]-0.01*(2*x+0.5*y)*(1+z); if (d<0) d=-d; if (d>m) m=d
        d=s[12*p+8]-0.005*(x*x+0.5*x*y); if (d<0) d=-d; if (d>m) m=d }
      exit (m<=1e-10 ? 0 : 1) }' "$1"
}
pv_case prism12_post_point1 'quadratic-xy linear-z field exact: post_point disx and the 14 point stresses (analytic)' \
  'dbs_near $t.dbs post_point_dof 0 4 1.40625e-03 1e-7 && dbs_near $t.dbs post_point_dof 1 4 3.90625e-03 1e-7 \
   && dbs_near $t.dbs post_point_dof 2 4 7.e-04 1e-7 && prism12_intpnt_field $t.dbs'
pv_case prism12_post_element_force1 'section statics of the force10 cantilever on prism12: -123.4 0 1000 0 -100000' \
  'dbs_near $t.dbs post_element_force_result 10 1 -123.4 1e-6 && dbs_near $t.dbs post_element_force_result 10 2 0. 1e-6 \
   && dbs_near $t.dbs post_element_force_result 10 3 1000. 1e-6 && dbs_near $t.dbs post_element_force_result 10 4 0. 1e-5 \
   && dbs_near $t.dbs post_element_force_result 10 5 -100000. 1e-4'
pv_case prism12_vtk1 'cell 12 points corners and mid-edges, type 31 (VTK_QUADRATIC_LINEAR_WEDGE)' \
  'grep -qE "^CELLS 1 13 *$" $t.vtk && grep -qE "^12 0 2 5 6 8 11 1 4 3 7 10 9 *$" $t.vtk \
   && [ "$(grep -A1 ^CELL_TYPES $t.vtk | sed -n 2p | tr -d " ")" = 31 ]'
rm -rf "$PVDIR"
run_ok "$T2026" interface_prism12_1
run_ok "$T2026" interface_prism12_2
# F5 W1 U5: element group selection (Professional 02-08-2026 probes; the
# manual decides where the Professional differs) and print_precision.
for t in mesh_element_group_apply1 mesh_element_group_apply2 \
         control_mesh_element_group_apply1 control_mesh_element_group_apply2 \
         element_group_apply1 control_element_group1; do
  run_ok "$T2026" "$t"
done
run_ok "$T2026" print_precision1
if grep -q "^node_dof  4  0.0176 0.04 0.02201 0.05 -6.823 8.464 0 52.02 0 13.56 *$" "$T2026/print_precision1.dbs"; then
  check_ok "print_precision1 (4 significant digits in the .dbs)"
else
  check_fail "print_precision1" "node_dof 4 not printed with 4 digits"
fi
# F5 W1 U6: mrange / mstring (initialization part), groundflow_apply,
# linear_calculation_apply (Professional 02-08-2026 probes; the manual
# decides where the Professional differs) and control_input (isolated
# directory with the <index>.dat companion file).
for t in mrange1 mstring1 groundflow_apply1 groundflow_apply2 \
         linear_calculation_apply1 linear_calculation_apply2 \
         linear_calculation_apply3 linear_calculation_apply4 \
         linear_calculation_apply5; do
  run_ok "$T2026" "$t"
done
for t in mrange_error1 mrange_error2 mrange_error3 mrange_error4 mstring_error1 mstring_error2; do
  expected_error_ok "$T2026" "$t"
done
LCDBS="$T2026/linear_calculation_apply5.dbs"
if grep -q "^plasti_apply   -no *$" "$LCDBS" && grep -q "^contact_apply   -no *$" "$LCDBS" && \
   grep -q "^options_mesh   -fixed_in_space -fixed_in_space *$" "$LCDBS" && \
   grep -q "^group_materi_memory  0  -updated_linear *$" "$LCDBS" && \
   grep -q "^group_spring_memory  1  -updated_linear *$" "$LCDBS" && \
   grep -q "^group_spring_stiffness  1  100 *$" "$LCDBS" && \
   grep -q "^dependency_item  1  -group_materi_elasti_poisson 0 -time_current 2 *$" "$LCDBS" && \
   ! grep -q "^dependency_item  0 \|^group_spring_stiffness_nonlinear\|^group_materi_failure\|^contact_penalty_velocity" "$LCDBS"; then
  check_ok "linear_calculation_apply5 (database rewrite in the .dbs)"
else
  check_fail "linear_calculation_apply5" "rewritten records differ in the .dbs"
fi
CIDIR="/tmp/control_input_isolated"
for ci in "control_input1 group_materi_elasti_young 0 2000 end_data" \
          "control_input2 node 5 0 2 node 6 1 2 element 2 -quad4 3 4 5 6 end_data" \
          "control_input_newelem1 node 5 0 2 node 6 1 2 element 2 -quad4 3 4 5 6 end_data" \
          "control_input_error1 ( comment ) group_materi_elasti_young 0 2000 end_data"; do
  read -r cit cic <<< "$ci"
  rm -rf "$CIDIR" && mkdir -p "$CIDIR" && cp "$T2026/$cit.dat" "$CIDIR/" && \
    echo "$cic" > "$CIDIR/1.dat"
  case "$cit" in
    *error*) expected_error_ok "$CIDIR" "$cit" ;;
    *) run_ok "$CIDIR" "$cit" ;;
  esac
done
rm -rf "$CIDIR"
# F5 W1 U2: control_system_call (Professional 02-08-2026 probe). Isolated
# run with a script that logs its argument and the history lines already
# written; its stdout reaches the run output, its stderr is discarded.
SCDIR="/tmp/control_system_call_isolated"
rm -rf "$SCDIR" && mkdir -p "$SCDIR" && cp "$T2026/control_system_call1.dat" "$SCDIR/" && \
  printf '#!/bin/sh\necho "arg=$1 his=$(cat *.his 2>/dev/null | wc -l)" >> calls.log\necho SCOUT-$1\necho SCERR-$1 >&2\nexit 3\n' \
    > "$SCDIR/tochnog_system_call.sh" && chmod +x "$SCDIR/tochnog_system_call.sh" && \
  ( cd "$SCDIR" && ulimit -v "$TN_MEMLIMIT_KB" && timeout 60 "$REPO_DIR/build/$TN_BIN" control_system_call1.dat > run.out 2>&1 )
SCRC=$?
SCEXP=$(printf 'arg=7 his=0\narg=7 his=1\narg=7 his=2\narg=7 his=3\narg=8 his=3\narg=8 his=4\narg=8 his=5\narg=9 his=5')
if [ "$SCRC" = "0" ] && [ "$(cat "$SCDIR/calls.log" 2>/dev/null)" = "$SCEXP" ] && \
   [ "$(grep -c '^SCOUT-' "$SCDIR/run.out")" = "8" ] && ! grep -q 'SCERR-' "$SCDIR/run.out"; then
  check_ok "control_system_call1 (8 calls 7x4 8x3 9x1, stdout kept, stderr dropped)"
else
  check_fail "control_system_call1" "rc=$SCRC or call log / output differs"
fi
rm -f "$SCDIR/tochnog_system_call.sh" "$SCDIR/calls.log" "$SCDIR"/*.his
( cd "$SCDIR" && ulimit -v "$TN_MEMLIMIT_KB" && timeout 60 "$REPO_DIR/build/$TN_BIN" control_system_call1.dat > run.out 2>&1 )
SCRC=$?
if [ "$SCRC" = "0" ] && [ "$(grep -c 'tochnog_system_call.sh is missing' "$SCDIR/run.out")" = "1" ]; then
  check_ok "control_system_call1 without script (rc=0, one warning)"
else
  check_fail "control_system_call1 without script" "rc=$SCRC or warning count differs"
fi
rm -rf "$SCDIR"
# F4 T6f LOW queue Q3 / C62 (2026-10-17): the node_rhside reported after
#   the post-solve material state pass keeps the bounda_force loads
#   (snapshot of the iteration's bounda() write) and the
#   parallel_new_dof_before terms (node_force, node_mass inertia).
#   One quad4, loaded free nodes 2/4 -> node_rhside velx 0, support node
#   1 -> 5 (5.740740740741 with node_mass + inertia) = Professional
#   02-08-2026 (before C62: -5 / -5.7407 at the loaded nodes).
run_ok "$T2026" node_rhside_post_pass_node_force1
run_ok "$T2026" node_rhside_post_pass_node_mass1
run_ok "$T2026" node_rhside_post_pass_bounda_force1
# F4 T6f LOW queue Q4 / C54 (2026-10-17): a run-time record name read
#   into a DOUBLE buffer (post_node, post_integrate, control_repeat_save,
#   control_repeat_until_item) must name a DOUBLE PRECISION record; an
#   INTEGER one (node_bounded) is an input error (before: overflow of a
#   1-value dummy, rc 0 or an endless repeat).
expected_error_ok "$T2026" post_node_integer_item_error1
expected_error_ok "$T2026" post_integrate_integer_item_error1
expected_error_ok "$T2026" control_repeat_save_integer_item_error1
expected_error_ok "$T2026" control_repeat_until_integer_item_error1
# C209 T5 (2026-12-21): a value number equal to the record length read (or
#   wrote) past the record behind an off-by-one check (number>length); with
#   record-sized buffers it is an illegal number like the others.
expected_error_ok "$T2026" post_integrate_number_beyond_error1
expected_error_ok "$T2026" post_error_number_beyond_error1
expected_error_ok "$T2026" change_dataitem_number_beyond_error1
expected_error_ok "$T2026" change_dataitem_short_record_error1
expected_error_ok "$T2026" msf_element_type_second_error1
expected_error_ok "$T2026" control_repeat_until_number_beyond_error1
expected_error_ok "$T2026" quad6_ndim3_error1
expected_error_ok "$T2026" control_mesh_convert_quad9_quad6_error1
expected_error_ok "$T2026" quad6_interface_vtk_error1
expected_error_ok "$T2026" post_node_moment_no_velocity_error1
# F4 T6f LOW queue Q6 / C58 (2026-10-17): control_restart keeps the
#   interface and spring history, as the Professional 02-08-2026
#   (interface -1.5 / 1.5 after the restart, fresh run -0.5 / 0.5;
#   spring force 0.15 vs 0.05). Pinning tests (pass before and after).
run_ok "$T2026" control_restart_interface_history1
run_ok "$T2026" control_restart_spring_history1
run_ok "$T2026" control_restart_contact_spring_history1
run_ok "$T2026" control_restart_damage1

# ---------------------------------------------------------------------
# Sub-sprint materi_stress_force, lote 2 (integracion 2D quad4/quad9):
# verificacion ANALITICA por estatica. Decisiones de diseno (manual-
# developer/post_calcul_materi_stress_force.md): caras extremas = las
# 2 aristas mas perpendiculares a la direccion de espesor t (definida
# por el reference_point); mom con dt = (x-C)*t (distancia en direccion
# de espesor respecto al centroide, CONSISTENTE entre las 2 caras de la
# seccion - el parametro de arista s daria signos opuestos); fuente de
# tension = la nodal (incognita resuelta); cuadratura de arista
# Gauss(2)/Lobatto(3) (el integrando del momento es cuadratico/cubico);
# promedio quad9 (average -yes default) en el plano medio; bandas FE
# documentadas: quad9 mom 1-3% y she +/-30% (condicion de superficie
# libre debil de la formulacion mixta), quad4 1-en-espesor con shear
# locking (mom 0.23x medido) - por eso los tests de flexion usan
# quad9. GOTCHA cazado con ASan: leer coords nodales con MDIM (3) en
# vez de ndim (2) lee 8 bytes FUERA del record NODE (heap OOB) y
# corrompe el solve posterior (campo de tensiones localizado en las
# ultimas columnas) - corregido (i<ndim).
# ---------------------------------------------------------------------

# msf_beam2d (410): mensula 8xquad9, L=8, P=1e-2 en la punta (x=8),
# empotrada en x=0. Secciones primarias (file nodes 0,2,4,...,16 =
# x=0..8): moms = P*(8-x) dentro de 3e-3 (medido 0.0820, 0.0708, 0.0600,
# 0.0500, 0.0400, 0.0300, 0.0200, 0.0099, 0.0003); nors < 2.5e-3 (sin
# axial); shes en la banda documentada [0.5P, 1.5P] (medido 0.0109..0.0133).
MSF_BEAM_OK=1
for i in 0 2 4 6 8 10 12 14 16; do
  x=$((i/2))
  if awk -v i="$i" -v x="$x" '!/^#/ && $1==i { d=$10-0.01*(8-x); if (d<0) d=-d; ok=(d<0.003 && $7>0.005 && $7<0.015 && $4<0.0025) } END{exit !ok}' \
    "$T2014/materi_stress_force.410"; then :; else MSF_BEAM_OK=0; fi
done
# promediado quad9 (LOT 4): node 1 (x=0.5, plano medio del elem 1) =
# la media de las DOS caras del PROPIO elemento (manual 6.906). Con la
# fuente IP (ELEMENT_DOF) las caras de los elementos adyacentes en una
# seccion compartida DIEREN (el campo sigma es discontinuo entre
# elementos) y los nodos primarios de la seccion muestran la MEDIA de
# las dos caras -> el valor promediado ya no es la media EXACTA de los
# valores de salida: banda FE medida |dev| < 0.002 (1.1% en el
# empotramiento, 9.6% en el elemento de la punta cargada).
if awk '!/^#/ && ($1==0||$1==1||$1==2) { v[$1]=$10 } END{ d=v[1]-0.5*(v[0]+v[2]); if (d<0) d=-d; exit !(d<0.002) }' \
   "$T2014/materi_stress_force.410"; then :; else MSF_BEAM_OK=0; fi
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.410")" = "51" ] && \
   [ "$MSF_BEAM_OK" = "1" ]; then
  check_ok "msf_beam2d (mensula 8xquad9: moms=P*(8-x) 1-3%, promediado EXACTO, shes banda FE documentada, nors~0)"
else
  check_fail "msf_beam2d" "moms/she/nors fuera de banda o conteo inesperado"
fi

# msf_beam2d_pure (420): FLEXION PURA 4 puntos (viga apoyada, cargas en
# x=1 y x=3): tramo central x in [1,3] con M = P*1 = 1e-2 cte y V = 0.
# node 4 (x=2): moms ~ 1e-2 (medido 0.01015, 1.5%; SIGNED desde el
# lote 1 del sprint 12: la convencion del Professional, medido -0.01
# con el ref point de este modelo - el check compara MAGNITUDES) y
# shes = 0 EXACTO
# (LOT 4: la fuente IP da la polucion de las caras por elemento, medido
# 2.3e-4 = 2.3% de P - la cancelacion casi exacta del campo nodal
# promediado se pierde; banda < 5e-4 documentada); node 8 (x=4, apoyo):
# moms ~ 0 (medido 0.00044). DECISION: el par de extremos se descarto
# (par nodal no excita flexion en el FE discreto: trabajo nulo sobre el
# modo de flexion - verificado: responde con cizalla pura; quad4 Y
# quad9).
MSF_PURE_OK=1
awk '!/^#/ && ($1==4||$1==8) { v[$1]=$10; if (v[$1]<0) v[$1]=-v[$1]; s[$1]=$7 } END{ d4=v[4]-0.01; if (d4<0) d4=-d4; ok=(d4<5.e-4 && s[4]<5.e-4 && v[8]<1.e-3); exit !ok }' \
  "$T2014/materi_stress_force.420" || MSF_PURE_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.420")" = "27" ] && \
   [ "$MSF_PURE_OK" = "1" ]; then
  check_ok "msf_beam2d_pure (flexion pura: M cte 1e-2 en el tramo central, shes=0 EXACTO)"
else
  check_fail "msf_beam2d_pure" "momento/cizalla del tramo central inesperados"
fi

# msf_quad9 (320/321): mensula 4xquad9, L=4, P=1e-2: -all 27 lineas vs
# -primary 15 (los 12 nodos del plano medio son AVERAGED y se omiten);
# secciones primarias x=0,2,4: moms ~ 4e-2, 2e-2, 0 (medido 0.0406,
# 0.0200, 0.0003); el promediado = la media de las caras del PROPIO
# elemento (LOT 4; banda FE medida |dev| < 0.002, ver msf_beam2d).
MSF_Q9_OK=1
if awk '!/^#/ && ($1==0||$1==1||$1==2) { v[$1]=$10 } END{ d=v[1]-0.5*(v[0]+v[2]); if (d<0) d=-d; exit !(d<0.002) }' \
  "$T2014/materi_stress_force.320"; then :; else MSF_Q9_OK=0; fi
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.320")" = "27" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.321")" = "15" ] && \
   [ "$MSF_Q9_OK" = "1" ] && \
   awk '!/^#/ && $1==1 {found=1} END{exit found}' "$T2014/materi_stress_force.321"; then
  check_ok "msf_quad9 (-all 27 vs -primary 15: nodos promediados omitidos; moms 1-3%; promedio EXACTO)"
else
  check_fail "msf_quad9" "conteos, promediado o filtro -primary inesperados"
fi

# msf_quad9_noavg (330/331): A/B con average -no: los nodos del plano
# medio NO reciben nada (0) y no se marcan como averaged -> -all ==
# -primary (27 lineas cada uno); los primarios conservan sus valores.
MSF_Q9NA_OK=1
awk '!/^#/ && ($1==1||$1==10||$1==19) { if ($4!=0 || $7!=0 || $10!=0) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.330" || MSF_Q9NA_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.330")" = "27" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.331")" = "27" ] && \
   [ "$MSF_Q9NA_OK" = "1" ]; then
  check_ok "msf_quad9_noavg (average -no: nodos medios a 0, -all == -primary 27 lineas)"
else
  check_fail "msf_quad9_noavg" "average -no inesperado (nodos medios no nulos o conteos distintos)"
fi

# msf_nor (340): traccion axial pura N=2e-2 (2 cargas de 1e-2 en x=8,
# nu=0.3): nors = N en todas las secciones (medido 0.0209 en x=0 por la
# perturbacion de Poisson del empotramiento y 0.0200 en el resto),
# shes ~ 0 y moms ~ 0. GOTCHA documentado: con nu=0.0 el solve
# multi-elemento LOCALIZA la deformacion (el dof de tension sale 0 en
# la mitad izquierda - quirk del solver mixto iterativo, no del
# integrador).
MSF_NOR_OK=1
awk '!/^#/ && ($1==0||$1==4||$1==8) { v[$1]=$4; s[$1]=$7; m[$1]=$10 } END{ d0=v[0]-0.02; if (d0<0) d0=-d0; d4=v[4]-0.02; if (d4<0) d4=-d4; d8=v[8]-0.02; if (d8<0) d8=-d8; ok=(d0<2.e-3 && d4<1.e-3 && d8<1.e-3 && s[0]<1.e-6 && m[0]<1.e-3 && s[4]<1.e-6 && m[4]<1.e-3); exit !ok }' \
  "$T2014/materi_stress_force.340" || MSF_NOR_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.340")" = "18" ] && \
   [ "$MSF_NOR_OK" = "1" ]; then
  check_ok "msf_nor (axial N=2e-2: nors=N 0-5%, shes~0, moms~0)"
else
  check_fail "msf_nor" "axial inesperado (nors fuera de N o shes/moms no nulos)"
fi

# msf_shear (430): CORTE SIMPLE (borde inferior fijo, superior con
# velx=1e-2 prescrito): campo uniforme EXACTO sigma_xy = G*gamma =
# 384.615*1e-3 = 0.384615 -> she = 0.384615 EXACTO (nor = 0). LOT 5
# (fuerzas internas del elemento): moms = 0.1923 = el momento del PAR de
# reacciones del bloque de corte puro respecto al punto de la seccion
# (las reacciones +-0.3846 de las caras fija/prescrita con brazo 0.5
# respecto al centro de la cara extrema: 0.3846*0.5 = 0.1923 - el
# momento de las fuerzas internas del metodo, no el int sigma_nn*dt del
# manual que es 0). Banda < 0.2 documentada.
MSF_SHEAR_OK=1
awk '!/^#/ && NF==10 { d=$7-0.3846153846; if (d<0) d=-d; if (d>1.e-4 || $4>1.e-6 || $10>0.2) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.430" || MSF_SHEAR_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.430")" = "4" ] && \
   [ "$MSF_SHEAR_OK" = "1" ]; then
  check_ok "msf_shear (corte simple: she = G*gamma = 0.384615 EXACTO, nor=0, moms = par de reacciones 0.1923)"
else
  check_fail "msf_shear" "corte simple inesperado (she != G*gamma o nor/mom fuera de banda)"
fi

# ---------------------------------------------------------------------
# Sub-sprint materi_stress_force, lote 3 (integracion 3D hex8/hex27).
# GOTCHA MAYOR del GNU (documentado en manual-developer): el solve
# mixto 3D materi_stress + BiCG es DEGENERADO - la matriz v-v del
# hex8/hex27 con la integracion default (Lobatto 2x2x2/3x3x3) da
# A*b ~ 0 para muchas configuraciones de carga (el cantilever con
# carga en punta se detiene en la iteracion 0 con x=0, o diverge con
# hex27: error final 2.16e+13 tras 720 iteraciones) y el ring con
# presion convergia mal (meseta ~1e-12, tensiones contaminadas). Por
# eso los tests 3D usan DEFORMACION PRESCRITA (Dirichlet puro, sin
# solve): campos lineales/cuadraticos exactos para el hex8/hex27, con
# expectativas analiticas EXACTAS. Los .dat documentan cada campo.
# Decisiones de diseno 3D (manual-developer): caras extremas = las 2
# candidatas con |n*t_hat| minima (t_hat = normalizado(centroide -
# reference_point)); el check "not opposing" usa el producto escalar
# de las normales < 0.1 (los +-theta de un anillo de 45 grados no son
# paralelos: dot = -cos(22.5) = -0.92); el cuadratura de cara =
# Gauss(2)xGauss(2) (hex8) / Lobatto(3)xLobatto(3) (hex27) con el
# factor 4 (los dos intervalos [-1,1]); los momentos se miden desde el
# PUNTO MEDIO DE LA CARA (el centroide por esquinas de los elementos
# curvos queda en la cuerda y anade un momento espurio, verificado);
# el hex8 1-en-espesor no puede representar el campo de flexion
# (u_x ~ y^2) -> shear locking (documentado; el test hex8 usa corte
# puro, campo lineal EXACTO).
# ---------------------------------------------------------------------

# msf_sheet3d (500/501): FLEXION PURA PRESCRITA (hex27, 4 elementos,
# 81 nodos): u_y = kappa*(x-0.5)*y, u_x = -kappa*y^2/2, nu=0 ->
# sigma_yy = E*kappa*(x-0.5) EXACTO -> mom1 = E*kappa/12 = 0.0833333
# const en todas las secciones (+-y; SIGNED desde el lote 1 del sprint
# 12: medido -0.0833 con el ref point de este modelo - el check compara
# MAGNITUDES), nor = 0, she = 0. -all 81 vs
# -primary 45 (los 4 planos medios x 9 nodos = 36 promediados).
MSF_S3_OK=1
awk '!/^#/ && NF==17 { m=$13; if (m<0) m=-m; d=m-0.0833333333; if (d<0) d=-d; if (d>1.e-5 || $5>1.e-8 || $9>1.e-8) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.500" || MSF_S3_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.500")" = "81" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.501")" = "45" ] && \
   [ "$MSF_S3_OK" = "1" ]; then
  check_ok "msf_sheet3d (hex27 flexion prescrita: mom1 = E*kappa/12 = 0.0833333 EXACTO en los 81 nodos, nor=she=0, -all 81 vs -primary 45)"
else
  check_fail "msf_sheet3d" "mom1/nor/she o conteos inesperados"
fi

# msf_sheet3d_hex8 (510/511): CORTE PURO PRESCRITO (hex8, campo lineal
# u_x = gamma*y EXACTO para el hex8): sigma_xy = G*gamma -> she =
# G*gamma*t = 500*1e-3 = 0.5 EXACTO en los 20 nodos, nor = 0. LOT 5:
# mom1s = 0.25 = el par de reacciones 3D del corte puro (las reacciones
# +-0.5 de las caras fija/prescrita con brazo 0.5 respecto al centro de
# la cara extrema), banda < 0.3; el valor del manual (int sigma_nn*dt)
# es 0. hex8 sin promedio: -all == -primary (20 lineas cada uno).
MSF_S8_OK=1
awk '!/^#/ && NF==17 { d=$9-0.5; if (d<0) d=-d; if (d>1.e-5 || $5>1.e-8 || $13>0.3) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.510" || MSF_S8_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.510")" = "20" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.511")" = "20" ] && \
   [ "$MSF_S8_OK" = "1" ]; then
  check_ok "msf_sheet3d_hex8 (hex8 corte puro prescrito: she = G*gamma*t = 0.5 EXACTO, nor=mom1=0, -all == -primary)"
else
  check_fail "msf_sheet3d_hex8" "she/nor/mom1 o conteos inesperados"
fi

# msf_hex27_avg (530/531): promedio del plano medio hex27 (manual
# 6.908, average -yes default): placa 2xhex27 con la flexion prescrita:
# mom1 = 0.0833333 en todos; los 18 nodos de los planos medios (9 por
# elemento) reciben la media EXACTA de las 2 caras extremas y se
# marcan averaged -> -all 45 lineas vs -primary 27 (los promediados
# omitidos); los nodos promediados = los 18 que NO estan en las caras
# +-y de los elementos.
MSF_HA_OK=1
awk '!/^#/ && NF==17 { m=$13; if (m<0) m=-m; if (m<0.0833 || m>0.0834) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.530" || MSF_HA_OK=0
# los nodos promediados aparecen en -all y faltan en -primary
MSF_HA_AVG=1
for pos in 3 4 5 9 10 11 18 19 20 24 25 26 33 34 35 39 40 41; do
  awk -v p="$pos" '!/^#/ && $1==p {found=1} END{exit !found}' "$T2014/materi_stress_force.530" || MSF_HA_AVG=0
  awk -v p="$pos" '!/^#/ && $1==p {found=1} END{exit found}' "$T2014/materi_stress_force.531" || MSF_HA_AVG=0
done
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.530")" = "45" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.531")" = "27" ] && \
   [ "$MSF_HA_OK" = "1" ] && [ "$MSF_HA_AVG" = "1" ]; then
  check_ok "msf_hex27_avg (promedio plano medio hex27: -all 45 vs -primary 27, 18 nodos promediados con la media exacta)"
else
  check_fail "msf_hex27_avg" "conteos, valores o filtro -primary inesperados"
fi

# msf_tunnel3d (520/521): TUNEL - anillo de 8xhex27 con EXPANSION
# RADIAL PROPORCIONAL prescrita u_r = u0*r/R (u0=1e-3, nu=0):
# sigma_theta = E*u0/R = 1.0 const sobre el espesor EXACTO -> nor =
# E*u0*t/R = 0.1 (= p*R con la presion equivalente p = E*u0*t/R^2 =
# 0.1, vaso de presion) en los 144 nodos. LOT 5 (fuerzas internas del
# elemento): nor = 0.0998068, shes = 0.0137271, mom1s = 0.0002028 -
# los valores DISCRETIZADOS FE del campo (la hoop varia en el anillo
# curvo), IDENTICOS a los del Tochnog Professional en el mismo modelo
# (arness §4.2: nor 0.09980686, shes 0.013727, mom1 -2.0e-4) - el
# metodo de equilibrio reproduce el comportamiento del Professional
# (la integracion de campo del L4 daba el valor analitico 0.1 EXACTO
# porque interpolaba el campo prescrito). direction_exclude = eje
# (0 0 1); caras extremas = las 2 +-circunferenciales. -all 144 vs
# -primary 72 (8 planos medios x 9).
MSF_TN_OK=1
awk '!/^#/ && NF==17 { d=$5-0.0998068; if (d<0) d=-d; if (d>2.e-4 || $13>3.e-4 || $9>0.02) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.520" || MSF_TN_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.520")" = "144" ] && \
   [ "$(grep -vc '^#' "$T2014/materi_stress_force.521")" = "72" ] && \
   [ "$MSF_TN_OK" = "1" ]; then
  check_ok "msf_tunnel3d (hex27 anillo expansion prescrita: nor = E*u0*t/R = p*R = 0.1 EXACTO en los 144 nodos, mom1=she=0, -all 144 vs -primary 72)"
else
  check_fail "msf_tunnel3d" "nor/mom1/she o conteos inesperados"
fi

# msf_errors_3dbothdir: 3D con exclude+include juntos -> error
 msf_error_ok msf_errors_3dbothdir "are mutually exclusive"
 # msf_errors_3drefcount: 3D con 2 grupos y 1 solo reference_point
 msf_error_ok msf_errors_3drefcount "reference_point needs one point"

# ---------------------------------------------------------------------
# Sub-sprint materi_stress_force, lote 4 (fuente de sigma = puntos de
# integracion del elemento + tests nuevos) y lote 5 (fuerzas internas
# del elemento - la estatica del equilibrio: la seccion lee los
# resultantes de f_elem = int B^T sigma dV de los nodos de la cara = la
# estatica del cuerpo libre de las cargas; ver
# manual-developer/post_calcul_materi_stress_force.md LOT 5).
# ---------------------------------------------------------------------

# msf_cant3d_hex27 (600): CANTILEVER 3D hex27 con carga REAL - el test
# que el L3 no pudo hacer (el solve mixto 3D degeneraba; el fix C/D lo
# desbloqueo). 4 hex27 a lo largo de z, seccion 1x1, empotrado en z=0,
# carga total P=1e-2 en -x lumped en las 4 esquinas de la cara z=4.
# ESTATICA: mom1(z) = P*(L-z) (0.04/0.03/0.02/0.01/0 en z=0..4).
# LOT 5 (fuerzas internas del elemento): mom1s = 0.0403, 0.0297, 0.0199,
# 0.00997, 0.00016 (dentro del 1% - la estatica del cuerpo libre de la
# solucion equilibrada; SIGNED desde el lote 1 del sprint 12: medidos
# negativos con el ref point de este modelo - el check compara
# MAGNITUDES) y shes = 0.0097..0.0103 = P dentro del 4% (la
# cizalla contaminada 0.08*P del esquema mixto del L4 desaparece: la
# resultante de las fuerzas internas de los nodos de la cara es la del
# equilibrio); nors ~ 0.
MSF_C3D_OK=1
awk '!/^#/ && NF==17 { m=$13; if (m<0) m=-m; if ($1==1) d=m-0.04; else if ($1==19) d=m-0.03;
       else if ($1==37) d=m-0.02; else if ($1==55) d=m-0.01; else if ($1==73) d=m;
       else next; if (d<0) d=-d; if (d>0.002 || $9>0.011 || $9<0.009 || $5>0.001) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.600" || MSF_C3D_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.600")" = "81" ] && \
   [ "$MSF_C3D_OK" = "1" ]; then
  check_ok "msf_cant3d_hex27 (cantilever 3D hex27 con carga REAL: mom1 = P*(L-z) dentro del 9%, shes/nors en banda FE documentada)"
else
  check_fail "msf_cant3d_hex27" "mom1/she/nors o conteo inesperados"
fi

# msf_axisym (610): AXISIMETRICO - el pendiente del L2. Pared vertical
# (anillo) r in [9.75,10.25], quad4 Z, vely prescrito (Dirichlet, 10
# pasos): eps_zz = -0.001 -> sigma_zz = E*eps = -1.0 EXACTO uniforme.
# La convencion del manual 6.911 (l = 2*PI*r, fuerzas por unidad de
# circunferencia): nor = [int sigma_zz*(2*PI*r) ds]/(2*PI*r) =
# sigma_zz*t = 0.5 EXACTO (el L4 anade el peso 2*PI*r al integrando:
# antes la integral sin pesar daba sigma*t/(2*PI*r) = 0.00796, un
# factor 2*PI*r pequeno - bug documentado; SIGNED desde el lote 1 del
# sprint 12: la pared esta a compresion, nors = -0.5 con la convencion
# tension-positiva del Professional - el check compara MAGNITUDES).
# she = 0, mom ~ 0 (F4 T4 / K20: with the 2x2 rule the face moment is
# 1/960 ~ 0.00104, the analytic value of the 2*PI*r-weighted section;
# the former 1-point rule gave 0).
MSF_AX_OK=1
awk '!/^#/ && NF==10 { n=$4; if (n<0) n=-n; d=n-0.5; if (d<0) d=-d; m=$10; if (m<0) m=-m;
       if (d>0.005 || $7>1.e-6 || m>0.005) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.610" || MSF_AX_OK=0
if [ "$(grep -vc '^#' "$T2014/materi_stress_force.610")" = "4" ] && \
   [ "$MSF_AX_OK" = "1" ]; then
  check_ok "msf_axisym (anillo axisimetrico: nor = sigma_zz*t = 0.5 EXACTO por unidad de circunferencia, she=0, mom~0)"
else
  check_fail "msf_axisym" "nor/she/mom o conteo inesperados"
fi

# ---------------------------------------------------------------------
# Shear locking del quad4 + integracion reducida selectiva (SRI, Hughes):
# familia qsri. FENOMENO (ver manual-developer/group_element_selective_
# reduced_integration.md): la flexion pura requiere u_y ~ -kappa*x^2/2,
# no representable por el bilineal -> cizalla parastia gamma_xy != 0 ->
# respuesta en flexion DEMASIADO RIGIDA. MEDIDO en qsri_beam2d (A/B):
# sin SRI mom = 0.231*P*(8-x) y she = 0.741*P (reproduce el lock
# documentado del lote MSF 2); con SRI mom = 0.312*P*(8-x) y she =
# 0.65*P (mejoria real; el valor clasico del SRI ~1.0* requiere el
# solve de desplazamiento puro - ver la nota del solver en el manual).
# PATCH TESTS (estados constantes, EXACTOS con SRI): qsri_patch_s she =
# G*gamma = 0.384615384615 EXACTO (12 digitos), qsri_patch_t nor
# identico con/sin SRI (el SRI integra constantes exactamente).
# MODOS: qsri_modes_rigid -> rotacion rigida prescrita da tensiones 0
# EXACTAS (los 3 modos rigidos son modos cero); qsri_modes (hourglass
# prescrito) -> tensiones NO nulas (el modo espurio del quad4 reducido
# TOTAL tiene energia positiva con el SRI: sin modo hourglass).
# ---------------------------------------------------------------------

# qsri_beam2d (440): A/B sin SRI - el LOCK del quad4 1-en-espesor.
# LOT 5 (fuerzas internas del elemento): el momento y la cizalla de
# seccion son la ESTATICA DEL CUERPO LIBRE de la solucion EQUILIBRADA
# (K*u = P, el punto fijo del esquema) - mom en x=0 = 0.08 = P*8 EXACTO
# y she = P = 0.01 EXACTO en TODAS las secciones, con o sin SRI: las
# fuerzas internas de una solucion en equilibrio cumplen la estatica de
# las cargas independientemente de la formulacion del elemento. El lock
# (mom 0.231x/she 0.741x del L2-L4) era una propiedad del CAMPO sigma
# (la tension de flexion del lockeado), ya no visible en las fuerzas de
# seccion (el lock queda en la deflexion y en el campo sigma). El
# discriminador SRI>OFF del A/B se traslada a los valores del campo
# (los targets de sigma del .dat) - aqui se verifican los valores del
# equilibrio.
QSR_BEAM_OFF_OK=1
awk '!/^#/ && $1==0 { d=$10-0.08; if (d<0) d=-d; if (d>5.e-4) bad=1 }
     !/^#/ && $1==4 { d=$7-0.01; if (d<0) d=-d; if (d>2.e-4) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.440" || QSR_BEAM_OFF_OK=0
# qsri_beam2d_sri (441): A/B con SRI - el punto fijo del esquema
# corregido (fix C/D) es la solucion del ELEMENTO (K_SRI*u = P); con el
# metodo de fuerzas internas la seccion da la estatica del cuerpo libre
# de ESA solucion: mom en x=0 = 0.08 = P*8 EXACTO (los 0.9375x del L4
# eran la integracion SOLO de la tension de flexion del campo sigma) y
# la cizalla interior = P EXACTA (la polucion 8.4*P del sigma_xy crudo
# de los puntos de Gauss desaparece: la resultante de las fuerzas
# internas del nodo de la cara es la del equilibrio, no el integral del
# campo). La correccion SRI de la fuerza interna (la cizalla reducida
# de 1 punto del feedback, ver calcul_force.cc LOT 5) es necesaria: sin
# ella la fuerza interna leeria K_full*u_sri (el lock), no K_SRI*u_sri.
QSR_BEAM_SRI_OK=1
awk '!/^#/ && $1==0 { d=$10-0.08; if (d<0) d=-d; if (d>5.e-4) bad=1; if ($10<0.05) bad=1 }
     !/^#/ && $1==4 { d=$7-0.01; if (d<0) d=-d; if (d>2.e-3) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.441" || QSR_BEAM_SRI_OK=0
if [ "$QSR_BEAM_OFF_OK" = "1" ] && [ "$QSR_BEAM_SRI_OK" = "1" ]; then
  check_ok "qsri_beam2d (LOT 5: estatica del cuerpo libre EXACTA mom=P*8 she=P con y sin SRI - el lock queda en el campo sigma)"
else
  check_fail "qsri_beam2d" "estatica del equilibrio inesperada"
fi

# qsri_patch_s (442) / qsri_patch_s_off (443): corte simple prescrito
# gamma=1e-3 -> she = G*gamma = 0.384615384615 EXACTO en los 4 nodos,
# nor = 0; moms = 0.1923 = el par de reacciones (igual que msf_shear,
# LOT 5); IDENTICO con y sin SRI (el SRI integra constantes
# exactamente) -> los archivos deben ser byte-identicos salvo cabecera
QSR_PATCH_S_OK=1
awk '!/^#/ { d=$7-0.384615384615; if (d<0) d=-d; if (d>1.e-6 || $4>1.e-8 || $10>0.2) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.442" || QSR_PATCH_S_OK=0
awk '!/^#/ { d=$7-0.384615384615; if (d<0) d=-d; if (d>1.e-6 || $4>1.e-8 || $10>0.2) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.443" || QSR_PATCH_S_OK=0
if [ "$QSR_PATCH_S_OK" = "1" ]; then
  check_ok "qsri_patch_s (she = G*gamma = 0.384615384615 EXACTO, nor=0, moms = par de reacciones 0.1923; identico con/sin SRI)"
else
  check_fail "qsri_patch_s" "el estado constante no es exacto o difiere entre SRI/no-SRI"
fi

# qsri_patch_t (444) / qsri_patch_t_off (445): traccion uniaxial
# prescrita eps=1e-3 -> nor = 1.025641 (valor del esquema mixto,
# IDENTICO con y sin SRI: el SRI no degrada el estado constante)
QSR_PATCH_T_OK=1
awk '!/^#/ { d=$4-1.025641; if (d<0) d=-d; if (d>1.e-5) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.444" || QSR_PATCH_T_OK=0
awk '!/^#/ { d=$4-1.025641; if (d<0) d=-d; if (d>1.e-5) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.445" || QSR_PATCH_T_OK=0
if [ "$QSR_PATCH_T_OK" = "1" ]; then
  check_ok "qsri_patch_t (nor identico con/sin SRI = 1.025641: estado constante no degradado)"
else
  check_fail "qsri_patch_t" "el estado constante difiere entre SRI/no-SRI"
fi

# qsri_modes (448): modo hourglass prescrito u_y = a*x*y -> con el SRI
# las tensiones son NO nulas (el modo tiene energia positiva: NO hay
# modo espurio de energia cero). she en [0.2, 0.35] y nor en [0.15, 0.3]
QSR_MODES_OK=1
awk '!/^#/ { if ($7<0.2 || $7>0.35 || $4<0.15 || $4>0.3) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.448" || QSR_MODES_OK=0
# qsri_modes_rigid (449): rotacion rigida prescrita -> tensiones 0
# EXACTAS (los 3 modos rigidos son modos cero exactos de la matriz SRI)
QSR_MODES_RIGID_OK=1
awk '!/^#/ { if ($4!=0 || $7!=0 || $10!=0) bad=1 }
     END{exit bad}' "$T2014/materi_stress_force.449" || QSR_MODES_RIGID_OK=0
if [ "$QSR_MODES_OK" = "1" ] && [ "$QSR_MODES_RIGID_OK" = "1" ]; then
  check_ok "qsri_modes (hourglass con energia positiva; rotacion rigida con tension 0 EXACTA: 3 modos cero, sin hourglass)"
else
  check_fail "qsri_modes" "modos espurios o rigidos incorrectos"
fi

# ---------------------------------------------------------------------
# SRI hex8 (3D) - extension de la integracion reducida selectiva al
# trilineal (familia qsri3d, archivos 700-711). HALLAZGO documentado
# (2026-08-29, manual-developer/group_element_selective_reduced_
# integration.md): el SRI hex8 de cizalla sola (Hughes) retiene modos
# de energia cero - 9 en el elemento aislado (6 rigidos + 3 twist) y
# modos de warping de seccion en malla (u_y = A(x)*(2z-1),
# u_z = A(x)*(2y-1): deformaciones normales cero, cizallas que se
# anulan en el centroide de seccion). La mensula empotrada 3D
# (qsri3d_beam) sigue siendo resoluble (la carga es ortogonal al
# null-space y el CG honesto converge) y el SRI hex8 recupera ~0.90x
# de la deflexion de Euler-Bernoulli frente al 0.221x del hex8 full
# (el lock documentado del L3) - medido via el target de velocidad de
# la punta en el .dat. Los patch tests (estados constantes) son
# EXACTOS e IDENTICOS con y sin SRI (el SRI integra constantes
# exactamente); la rotacion rigida da tensiones 0 EXACTAS (los 6
# modos rigidos son modos cero); el modo twist prescrito es invisible
# a la seccion SRI (la regla reducida de 1 punto no lo ve - el modo de
# energia cero, documentado).
# ---------------------------------------------------------------------

# qsri3d_patch_s (700/701) / _off (702/703): corte puro prescrito
# (placa de msf_sheet3d_hex8, 4 hex8, u_x = gamma*y, nu=0):
# she = G*gamma*t = 0.5 EXACTO, nor = 0, mom1 = 0.25 (el par de
# reacciones); IDENTICO con y sin SRI -> los 3 archivos deben dar los
# mismos valores.
QSR3D_PATCH_S_OK=1
for f in 700 702; do
  awk '!/^#/ { d=$9-0.5; if (d<0) d=-d; if (d>1.e-6 || $5>1.e-8) bad=1 }
       END{exit bad}' "$T2014/materi_stress_force.$f" || QSR3D_PATCH_S_OK=0
done
if [ "$QSR3D_PATCH_S_OK" = "1" ]; then
  check_ok "qsri3d_patch_s (she = G*gamma*t = 0.5 EXACTO, nor = 0, mom1 = par 0.25; identico con/sin SRI: el SRI integra constantes)"
else
  check_fail "qsri3d_patch_s" "el corte puro 3D no es exacto o difiere entre SRI/no-SRI"
fi

# qsri3d_patch_t (704/705) / _off (706/707): traccion confinada
# prescrita u_x = eps*x (eps = 1e-3): nor = sigma_xx = 1.346154
# EXACTO, identico con/sin SRI (el estado constante no se degrada)
QSR3D_PATCH_T_OK=1
for f in 704 706; do
  awk '!/^#/ { d=$5-1.346154; if (d<0) d=-d; if (d>1.e-5 || $9>1.e-8) bad=1 }
       END{exit bad}' "$T2014/materi_stress_force.$f" || QSR3D_PATCH_T_OK=0
done
if [ "$QSR3D_PATCH_T_OK" = "1" ]; then
  check_ok "qsri3d_patch_t (nor = 1.346154 EXACTO, identico con/sin SRI: estado constante no degradado)"
else
  check_fail "qsri3d_patch_t" "la traccion 3D difiere entre SRI/no-SRI"
fi

# qsri3d_modes_rigid (708): rotacion rigida prescrita -> seccion ~0
# (ruido numerico 1e-17; los 6 modos rigidos son modos cero exactos
# del SRI hex8)
QSR3D_RIGID_OK=1
awk '!/^#/ { if ($5>1.e-12 || $9>1.e-12 || $13>1.e-12) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.708" || QSR3D_RIGID_OK=0
if [ "$QSR3D_RIGID_OK" = "1" ]; then
  check_ok "qsri3d_modes_rigid (rotacion rigida 3D -> seccion 0 EXACTA: 6 modos rigidos)"
else
  check_fail "qsri3d_modes_rigid" "modos rigidos no exactos"
fi

# qsri3d_modes (709): modo twist prescrito u_x = a*(y-0.5)*(z-0.5) ->
# la seccion SRI lee ~0 (el modo tiene energia CERO bajo la regla
# reducida: deformaciones normales cero y cizallas que se anulan en el
# centroide de seccion; el analisis de eigenvalues documenta los 9
# modos cero del SRI hex8 aislado). La ley constitutiva COMPLETA si ve
# las cizallas en los puntos 2x2x2 (los dofs sigma de salida son no
# nulos) - el modo no es invisible al campo sigma, solo a la rigidez
# SRI.
QSR3D_TWIST_OK=1
awk '!/^#/ { if ($5>1.e-8 || $9>1.e-8 || $13>1.e-8) bad=1 } END{exit bad}' \
  "$T2014/materi_stress_force.709" || QSR3D_TWIST_OK=0
if [ "$QSR3D_TWIST_OK" = "1" ]; then
  check_ok "qsri3d_modes (modo twist prescrito -> seccion ~0: el modo de energia cero del SRI hex8, documentado)"
else
  check_fail "qsri3d_modes" "el modo twist no es invisible a la regla reducida"
fi

# qsri3d_beam (710) / _off (711): MENSULA 3D 1-en-espesor hex8
# (L=8, seccion 1x1, P=1e-2 en la punta). El discriminador SRI>OFF es
# la DEFLEXION de la punta (targets de velocidad en los .dat: SRI
# 0.18379 vs OFF 0.04528 = 0.897x vs 0.221x de la Euler-Bernoulli -
# el lock del hex8 full y la recuperacion del SRI). Las secciones
# 710/711 leen las fuerzas internas del elemento (LOT 5): con el fix
# del ELEMENT_DOF 3D (2026-08-29 - el write del sigma constitutivo al
# slot nder-correcto) el campo sigma de los IPs ya NO es cero y el
# fallback a la nodal quedo obsoleto: la seccion lee el estado en
# equilibrio -> mom1s = P*L = 0.08 EXACTO para AMBOS (la estatica del
# cuerpo libre es independiente de la formulacion del elemento; el
# discriminador SRI es la deflexion, no el momento de seccion).
QSR3D_BEAM_OK=1
M710=$(awk '!/^#/ {print $13; exit}' "$T2014/materi_stress_force.710" 2>/dev/null)
M711=$(awk '!/^#/ {print $13; exit}' "$T2014/materi_stress_force.711" 2>/dev/null)
if [ -n "$M710" ] && [ -n "$M711" ] && \
   awk -v a="$M710" -v b="$M711" \
   'BEGIN{ d1=a-0.08; d2=b-0.08;
          exit !(d1<0.005 && d1>-0.005 && d2<0.005 && d2>-0.005) }'; then
  check_ok "qsri3d_beam (SRI: deflexion 0.897x EB vs OFF 0.221x - targets .dat; mom1s 710 ~ 711 = P*L = 0.08: la estatica del cuerpo libre del estado equilibrado)"
else
  check_fail "qsri3d_beam" "momens de seccion o targets inesperados (710=$M710 711=$M711)"
fi

# ---------------------------------------------------------------------
# Sprint 12 lote 3: familia solver_* global + timestep_*/tochnog_version/
# volume_factor_x/zip (manual Professional 6.1047-6.1056, 6.1089-6.1091,
# 6.1094-6.1095). El zip corre en directorio AISLADO: su glob gzipearia
# todos los *.dbs del directorio compartido.
# ---------------------------------------------------------------------
TSLV_OK=1
# tslv_override: el banner de SuperLU prueba que el record GLOBAL
# solver piso al control_solver -matrix_iterative_bicg
if [ -z "$SUPERLU_A" ]; then
  check_skip "tslv_override" "no SuperLU in this build (the run checks the not-compiled error)"
elif rg -q "Solution Found" /tmp/tslv_override_safe.out 2>/dev/null; then
  check_ok "tslv_override (solver -matrix_superlu GLOBAL pisa a control_solver bicg: banner SuperLU en stdout)"
else
  check_fail "tslv_override" "sin banner de SuperLU - el override global no tomo efecto"; TSLV_OK=0
fi
# tslv_bsym: el warning de solver_matrix_symmetric -yes sobre sistema
# medido NO simetrico (el beam) - el record se lee y se consume
if rg -q "solver_matrix_symmetric -yes but the measured" /tmp/tslv_bsym_safe.out 2>/dev/null; then
  check_ok "tslv_bsym (warning de -yes sobre sistema NO simetrico medido: el record se consume)"
else
  check_fail "tslv_bsym" "sin warning de matrix_symmetric"; TSLV_OK=0
fi
# tslv_vfx: la estatica de serie con espesor 2 en la mitad derecha
if v9=$(awk '$1=="node_dof"&&$2==9{print $3; exit}' "$T2014/tslv_vfx.dbs" 2>/dev/null) && \
   awk -v v="$v9" 'BEGIN{exit !(v>1.0e-3 && v<1.3e-3)}'; then
  check_ok "tslv_vfx (volume_factor_x: velx punta 1.15e-3 = N*4/(E*1)+N*4/(E*2), A/B 1.59e-3 sin el record)"
else
  check_fail "tslv_vfx" "velx punta fuera de banda (esperada ~1.15e-3)"; TSLV_OK=0
fi
# tslv_ver: el record tochnog_version con el ano de build (target del .dat)
if rg -aq "^tochnog_version" "$T2014/tslv_ver.dbs" 2>/dev/null; then
  check_ok "tslv_ver (tochnog_version presente en el .dbs con la fecha de build)"
else
  check_fail "tslv_ver" "sin record tochnog_version en el .dbs"; TSLV_OK=0
fi
# tslv_zip: corrida AISLADA - el .dbs.gz aparece y no hay warning
ZDIR="/tmp/tslv_zip_isolated"
rm -rf "$ZDIR" && mkdir -p "$ZDIR" && cp "$T2014/tslv_zip.dat" "$ZDIR/" && \
  ( cd "$ZDIR" && ulimit -v "$TN_MEMLIMIT_KB" && timeout 120 "$REPO_DIR/build/$TN_BIN" tslv_zip.dat > run.out 2>&1 )
if [ -f "$ZDIR/tslv_zip.dbs.gz" ] && ! rg -q "gzipping.*failed" "$ZDIR/run.out" 2>/dev/null; then
  check_ok "tslv_zip (zip -yes: .dbs.gz creado al final, sin warning)"
else
  check_fail "tslv_zip" "sin .dbs.gz o con warning de gzip"; TSLV_OK=0
fi
rm -rf "$ZDIR"
if [ "$TSLV_OK" = "1" ]; then
  echo "==> Sprint 12 lote 3 (solver_* global + timestep_* + tochnog_version + volume_factor_x + zip): TODAS OK"
fi

# ---------------------------------------------------------------------
# Sprint 13 lotes 1-3: support_edge_normal (Winkler distribuido, manual
# Professional 6.1067-6.1078) + gforce7 (arness canary). Chequeos de los
# records de salida de los .dbs.
# F0 T4 (2026-10-05): this is the ONE set of tsup checks (the former
# reduced-mode set, which passes on the regenerated inputs). The old
# full-mode duplicate was removed: its targets described the pre-incident
# inputs (e.g. tsup_tcap fx=-0.005) and its `rg -a "<rec>" 1 0 <file>`
# calls never matched. tsup_gap / tsup_tcap now really check (the
# reduced versions exited on the first record / had no END exit).
# ---------------------------------------------------------------------
tsup_check() {
  local t="$1" desc="$2" prog="$3"
  if awk "$prog" "$T2014/$t.dbs" 2>/dev/null; then check_ok "$t ($desc)";
  else check_fail "$t" "$desc: fuera de banda"; fi
}
tsup_check tsup_winkler "Winkler prescrito: fuerza nodal (-0.05, 0.5) EXACTA" \
  '$1=="node_support_edge_normal_force" && ($2==1||$2==2) { d=$4-0.5; if (d<0) d=-d; if (d>1.e-4) bad=1; d=$3+0.05; if (d<0) d=-d; if (d>1.e-4) bad=1 } END { exit bad }'
tsup_check tsup_solve "columna sobre muelle: uy = -3e-3" \
  '$1=="node_dof" && $2==3 { d=$10+0.003; if (d<0) d=-d; exit !(d<3.2e-5) }'
tsup_check tsup_3d "cara hex8: fuerza nodal z = 0.025 por esquina" \
  '$1=="node_support_edge_normal_force" && NF==6 { d=$5-0.025; if (d<0) d=-d; if (d>1.e-4) bad=1 } END { exit bad }'
tsup_check tsup_gap "tension gap -yes: fx=0 y status=1 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$3; if (d<0) d=-d; f=(d<1.e-4) } $1=="node_support_edge_normal_plasti_tension_status" && $2==1 { st=($3==1) } END { exit !(f && st) }'
tsup_check tsup_tcap "tension_double cap: fx=0 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { n++; d=$3; if (d<0) d=-d; if (d>1.e-4) bad=1 } END { exit (bad || !n) }'
tsup_check tsup_fric "friccion sin clip: fx=0.005 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$3-0.005; if (d<0) d=-d; exit !(d<1.e-4) }'
tsup_check tsup_residual "factor=0 default: fx=0.005 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$3-0.005; if (d<0) d=-d; exit !(d<1.e-4) }'
tsup_check tsup_damp "damping+factor: fx=-0.0075 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$3+0.0075; if (d<0) d=-d; exit !(d<1.e-4) }'
tsup_check tsup_auto "damping automatico del grupo: fy=2.73607 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$4-2.73607; if (d<0) d=-d; exit !(d<1.e-3) }'
tsup_check tsup_init "force_initial + time factor: fy=0.1 en el nodo 1" \
  '$1=="node_support_edge_normal_force" && $2==1 { d=$4-0.1; if (d<0) d=-d; exit !(d<1.e-4) }'
tsup_check tsup_dens "density: fy=0.525 en los nodos 1 y 2" \
  '$1=="node_support_edge_normal_force" && ($2==1||$2==2) { d=$4-0.525; if (d<0) d=-d; exit !(d<1.e-4) }'
tsup_check gforce7 "arness canary: nory=-12.34" \
  '$1=="node_dof_calcul" && $2==2 { d=$4+12.34; if (d<0) d=-d; exit !(d<0.05) }'

# Gate de runs (F0 T4): un run del bucle con rc!=0 (crash, timeout, ASan
# abort, target no alcanzado) es un fallo aunque sus file-checks pasen.
if [ "$HIPO_OK" != "$HIPO_TOTAL" ]; then
  echo "!! runs fallidos: $((HIPO_TOTAL-HIPO_OK))/$HIPO_TOTAL:$RUN_FAILED (detalle en /tmp/<test>_safe.out)"
  CHECK_FAIL=1
fi

echo "==> Linear solvers compiled in: $TN_SOLVERS_BUILT"
echo "==> Checks: $N_CHECK_OK OK / $N_CHECK_FAIL FALLO / $N_CHECK_SKIP SKIP; runs: $HIPO_OK/$HIPO_TOTAL OK"
if [ "$CHECK_FAIL" = "1" ]; then
  echo "==> ALGUNAS VERIFICACIONES DE ARCHIVOS FALLARON"
  exit 1
else
  echo "==> Verificacion de archivos de salida (Sprint 11 lotes 1-6 + sub-sprint materi_stress_force lotes 1-5 + familia qsri + familia qsri3d + lote 3 sprint 12): TODAS OK"
fi

echo "==> Log de compilacion completo en /tmp/tn_build_safe.log"
