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

/* Modified on September 28, 2010 by Fernando Lorenzo to add the LAPACK solver
   capability to tochnog
*/

#include "tochnog.h"
#include <sys/resource.h>
#include <algorithm>
#include <new>
#include <vector>

  // c routines
extern "C" 
  int dsbev_(char *jobz, char *uplo, integer *n, integer *kd, 
    doublereal *ab, integer *ldab, doublereal *w, doublereal *z, integer *
    ldz, doublereal *work, integer *info);
extern "C" 
  int dsbgv_(char *jobz, char *uplo, integer *n, integer *ka, 
    integer *kb, doublereal *ab, integer *ldab, doublereal *bb, integer *
    ldbb, doublereal *w, doublereal *z, integer *ldz, doublereal *work, 
    integer *info);
// Lapack band Solver
extern "C"
  int dgbsv_(integer *n, integer *kl, integer *ku, integer *
		   nrhs, double *mat, integer *ldmat, integer *ipiv, double *solve_b, 
		   integer *ldb, integer *info);
// Lapack dense LU solver (dgesv): the GNU substitute for PARDISO.
extern "C"
  int dgesv_(integer *n, integer *nrhs, double *a, integer *lda,
    integer *ipiv, double *b, integer *ldb, integer *info);
//Lapack Band Solver
extern "C" 
  long int solve_iterative_petsc( double **solve_A, double solve_b[],
    long int solve_nlocal, int nnz[], int **inz, 
    char *ksptype, char *pctype, long int mg, long int &iter );

extern "C" 
  long int solve_superlu( double *superlu_A, int *superlu_asub, int *superlu_xa, 
    int superlu_nnz, double solve_b[], long int solve_nlocal, long int nthread );

double *solve_solution;

// Sparse assembly helper for the column (SuperLU) / row (PETSc) lists
// used by the direct sparse solvers. inz[list] and solve_A[list] are
// parallel int/double arrays with nnz[list] used entries and
// length_inz[list] allocated capacity. If the row (col) index is already
// present the value is accumulated into its slot; otherwise a new slot is
// appended (growing the arrays when full) and the value stored there.
// Returns the slot index used for the value.
// (2026-09-04: the previous code searched with array_member() casting the
// int buffer to long int* - a long-stride scan over an int array. For
// columns with more than two entries the scan compared composite
// int-pairs against the searched index, so repeated (row,col) pairs were
// NOT merged: duplicate CSC entries, values accumulated into wrong slots
// and missing diagonals resulted, and SuperLU (colamd) crashed on the
// malformed structure. This helper scans with the correct int stride.)
static long int sparse_list_add( int **inz, double **solve_A,
  int *nnz, int *length_inz, long int list, int member,
  double value )

{
  long int i=0, index=-1;

  for ( i=0; i<nnz[list]; i++ ) {
    if ( inz[list][i]==member ) {
      index = i;
      break;
    }
  }
  if ( index<0 ) {
    if ( nnz[list]+1>length_inz[list] ) {
      int *int_ptr = get_new_int_short( 2*length_inz[list] );
      double *dbl_ptr = get_new_dbl( 2*length_inz[list] );
      for ( i=0; i<length_inz[list]; i++ ) {
        int_ptr[i] = inz[list][i];
        dbl_ptr[i] = solve_A[list][i];
      }
      for ( i=length_inz[list]; i<2*length_inz[list]; i++ ) {
        int_ptr[i] = 0;
        dbl_ptr[i] = 0.;
      }
      delete[] inz[list];
      delete[] solve_A[list];
      inz[list] = int_ptr;
      solve_A[list] = dbl_ptr;
      length_inz[list] *= 2;
    }
    index = nnz[list];
    nnz[list]++;
    inz[list][index] = member;
  }
  solve_A[list][index] += value;
  return index;
}

#define EPS_MAT 1.e-8
// C145 (2026-12-03): a direct-solver diagonal below EPS_MAT (a dof without
// stiffness, e.g. a node shared only by partially deleted elements, whose
// element matrix is zeroed) is replaced by the time increment, as the
// Professional 02-08-2026 does (measured: velocity increment = rhside/dt for
// dt 0.05 / 0.1 / 0.2, independent of the Young modulus). EPS_MAT itself
// gave a 1e8 amplification (vely -8.8e9 against -740). Set at each solve()
// entry; EPS_MAT when no positive time increment exists.
static double solve_zero_diagonal = EPS_MAT;
// C145: the solver equations whose diagonal was regularized in this solve
// (indexed by the local equation number), and the Professional's update of
// such a stiffless dof (measured 2026-12-04 on Professional 02-08-2026):
// - the first iteration of a step does not change it;
// - the first iteration of the first step of a control index that follows
//   another solved one resets it to zero when it is a velocity
//   (solve_control_start, set by top(); the initial velocity of the first
//   control index and the other dofs, e.g. the temperature of an empty
//   node, are kept);
// - in a step in which slow deletion freezes the released load of an element
//   (delete_capture_iteration, set by elem()) the second iteration does not
//   change it either.
static std::vector<char> solve_zero_diagonal_flag;
static long int solve_zero_diagonal_capture_step = 0;
extern long int delete_capture_iteration;
long int solve_control_start = 0;
static long int solve_any_previous = 0;
void solve_zero_diagonal_mark( long int ilocal )
{
  if ( ilocal<0 ) return;
  if ( (long int) solve_zero_diagonal_flag.size()<=ilocal )
    solve_zero_diagonal_flag.resize( ilocal+1, 0 );
  solve_zero_diagonal_flag[ilocal] = 1;
}
#define EPS_EIGEN 1.e-10
#define EPS_SOL 1.e15
#define INITIAL_SIZE 100

// Visit the element matrix entries of the current solve, mapped to local
// (solver) dof indices, with the mpc tie expansion of the energy-consistent
// slave elimination (DIAG §16) - the same entries the iterative products
// use: f( ilocal, jlocal, value ). Used by the direct retries after an
// iterative failure (SuperLU and band LU, F4 T6f C77).
template <class F> static void solve_retry_visit( long int max_element,
  long int *element_matrix_unknowns, F f )
{
  long int element=0, element_group=0, length=0, imat=0, iglobal=0,
    jglobal=0, ilocal=0, jlocal=0, ldum=0;
  double ddum[1], *element_matrix_values=NULL;

  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    element_group = 0;
    db( ELEMENT_GROUP, element, &element_group, ddum, ldum,
      VERSION_NORMAL, GET_IF_EXISTS );
    if ( !db_active_index( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL ) &&
         !db_active_index( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL ) )
      continue;
    if ( solve_options_matrix_group==-YES ) {
      length = db_len( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL );
      element_matrix_values =
        db_dbl( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL );
    }
    else {
      length = db_len( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL );
      element_matrix_values =
        db_dbl( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL );
    }
    get_element_matrix_unknowns( element, element_matrix_unknowns );
    long int mpc_tie_on = mpc_tie_elimination_active();
    for ( imat=0; imat<length; imat++ ) {
      iglobal = element_matrix_unknowns[imat*2+0];
      jglobal = element_matrix_unknowns[imat*2+1];
      long int nt = 1, it2 = 0;
      long int row_t[MPC_TIE_MAX_TARGETS], col_t[MPC_TIE_MAX_TARGETS];
      double fac_t[MPC_TIE_MAX_TARGETS];
      if ( mpc_tie_on &&
           ( mpc_tie_of_dof(iglobal)>=0 || mpc_tie_of_dof(jglobal)>=0 ) )
        nt = mpc_tie_targets( iglobal, jglobal, row_t, col_t, fac_t );
      else {
        row_t[0] = iglobal; col_t[0] = jglobal; fac_t[0] = 1.;
      }
      for ( it2=0; it2<nt; it2++ ) {
        ilocal = solve_global_local[row_t[it2]];
        jlocal = solve_global_local[col_t[it2]];
        if ( ilocal==-NO || jlocal==-NO ) continue;
        f( ilocal, jlocal, element_matrix_values[imat]*fac_t[it2] );
      }
    }
  }
}

// Room left for a direct retry, in bytes: the smaller of MemAvailable and
// the soft address-space limit headroom; -1 when it cannot be measured.
static long int solve_proc_kb( const char *file, const char *key );
static double solve_memory_room( void )
{
  struct rlimit lim;
  long int vm_kb = solve_proc_kb( "/proc/self/status", "VmSize:" );
  long int avail_kb = solve_proc_kb( "/proc/meminfo", "MemAvailable:" );
  if ( vm_kb<0 || avail_kb<=0 ) return -1.;
  double room = 1024.*(double)avail_kb;
  if ( getrlimit( RLIMIT_AS, &lim )==0 && lim.rlim_cur!=RLIM_INFINITY ) {
    double head = (double)lim.rlim_cur - 1024.*(double)vm_kb;
    if ( head<room ) room = head;
  }
  return room>0. ? room : 0.;
}

// Direct band LU retry after a Bi-CG failure (F4 T7, memory). The band
// matrix is built lazily, only here: the Bi-CG converges in nearly every
// solve, and the old always-allocated workspace ((3*band+1)*n doubles with
// the raw node-number band, plus a dense n*n copy) exhausted the memory of
// large models although it was never read. The element matrices are still
// in the database, so the fill reproduces the matrix of the iterative
// solve. The band LU runs in a reverse-free Cuthill-McKee node ordering
// (a Cuthill-McKee front, like the direct-solver ordering in solve()) when that
// ordering gives a smaller exact band than the node-number ordering; the
// Bi-CG ordering (solve_global_local) is not touched. The right-hand side
// is the original one (solve_b_temp, 1-based); the correction is returned
// in solve_b. Returns the dgbsv info.
// F4 T6f C77: returns SOLVE_BAND_RETRY_NO_MEMORY (without allocating the
// band) when the band matrix exceeds the memory budget.
#define BAND_RETRY_MEMORY_FRACTION 0.7
#define SOLVE_BAND_RETRY_NO_MEMORY -999999
static long int solve_band_retry( long int max_node, long int max_element,
  long int *element_matrix_unknowns, double *solve_b_orig )
{
  long int inod=0, jnod=0, nnod=0, jj=0, ipuknwn=0, ilocal=0, ldum=0,
    new_node=0, ready=0, anything=0, k=0, band_id=0, band_perm=0,
    *perm=NULL, *identity=NULL, *global_ordered=NULL, *ordered_global=NULL,
    *done=NULL, *node_node=NULL, length=0;
  integer n=0, kl=0, ku=0, ldmat=0, nrhs=1, info=0, *ipiv=NULL;
  double ddum[1], *mat=NULL, *rhs=NULL, *node_lhside=NULL;

  if ( solve_nlocal<=0 ) return 0;

  // Cuthill-McKee front ordering of the active nodes
  length = 1+max_node;
  global_ordered = get_new_int( length );
  ordered_global = get_new_int( length );
  done = get_new_int( length );
  array_set( global_ordered, -NO, length );
  array_set( ordered_global, -NO, length );
  array_set( done, 0, length );
  node_node = get_new_int( db_data_length( NODE_NODE ) );
  new_node = -1;
  while ( !ready ) {
    // start a new front at the first unordered active node
    ready = 1;
    for ( inod=0; ready && inod<=max_node; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) &&
           global_ordered[inod]==-NO ) {
        new_node++;
        global_ordered[inod] = new_node;
        ordered_global[new_node] = inod;
        ready = 0;
      }
    }
    anything = !ready;
    while ( anything ) {
      anything = 0;
      for ( k=0; k<=new_node; k++ ) {
        inod = ordered_global[k];
        if ( done[inod] ) continue;
        done[inod] = 1;
        anything = 1;
        nnod = 0;
        db( NODE_NODE, inod, node_node, ddum, nnod, VERSION_NORMAL,
          GET_IF_EXISTS );
        for ( jj=0; jj<nnod; jj++ ) {
          jnod = labs(node_node[jj]);
          if ( jnod<=max_node && global_ordered[jnod]==-NO &&
               db_active_index( NODE, jnod, VERSION_NORMAL ) ) {
            new_node++;
            global_ordered[jnod] = new_node;
            ordered_global[new_node] = jnod;
          }
        }
      }
    }
  }

  // local dof -> band row in the Cuthill-McKee ordering
  perm = get_new_int( solve_nlocal );
  identity = get_new_int( solve_nlocal );
  array_set( perm, -NO, solve_nlocal );
  k = 0;
  for ( jj=0; jj<=new_node; jj++ ) {
    inod = ordered_global[jj];
    for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
      ilocal = solve_global_local[inod*npuknwn+ipuknwn];
      if ( ilocal>=0 && ilocal<solve_nlocal && perm[ilocal]==-NO )
        perm[ilocal] = k++;
    }
  }
  for ( ilocal=0; ilocal<solve_nlocal; ilocal++ ) {
    identity[ilocal] = ilocal;
    if ( perm[ilocal]==-NO ) perm[ilocal] = k++;
  }
  assert( k==solve_nlocal );

  // exact band of both orderings; keep the smaller one
  solve_retry_visit( max_element, element_matrix_unknowns,
    [&]( long int il, long int jl, double ) {
      if ( labs(il-jl)>band_id ) band_id = labs(il-jl);
      if ( labs(perm[il]-perm[jl])>band_perm )
        band_perm = labs(perm[il]-perm[jl]);
    } );
  if ( band_id<=band_perm ) array_move( identity, perm, solve_nlocal );
  kl = ku = ( band_id<=band_perm ) ? band_id : band_perm;
  ldmat = 2*kl+ku+1;
  n = solve_nlocal;

  // F4 T6f C77: memory budget. The band matrix needs ldmat*n doubles
  // (n*bandwidth): on large 3D meshes that is tens of GB, and the old
  // allocation ended in std::bad_alloc. Refuse it with a clear error when
  // it exceeds BAND_RETRY_MEMORY_FRACTION of the room left.
  {
    double need = 8.*(double)ldmat*(double)n + 24.*(double)n;
    double room = solve_memory_room();
    if ( room>=0. && need>BAND_RETRY_MEMORY_FRACTION*room ) {
      pri( "" );
      pri( "Error: the direct band LU retry does not fit in memory." );
      pri( "Equations", (long int) n );
      pri( "Band width", (long int) kl );
      pri( "Memory needed (MB)", need/1048576. );
      pri( "Memory available (MB)", room/1048576. );
      delete[] global_ordered; delete[] ordered_global; delete[] done;
      delete[] node_node; delete[] perm; delete[] identity;
      return SOLVE_BAND_RETRY_NO_MEMORY;
    }
  }
  mat = get_new_dbl( ldmat*n );
  array_set( mat, 0., ldmat*n );
  ipiv = new integer[n];
  rhs = get_new_dbl( n );

  solve_retry_visit( max_element, element_matrix_unknowns,
    [&]( long int il, long int jl, double v ) {
      long int pi = perm[il], pj = perm[jl];
      long int ii = kl + ku + 1 + (pi+1) - (pj+1), jj = pj + 1;
      mat[(jj-1)*ldmat + ii - 1] += v;
    } );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    node_lhside = NULL;
    if ( db_active_index( NODE_LHSIDE, inod, VERSION_NORMAL ) )
      node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
    for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
      ilocal = solve_global_local[inod*npuknwn+ipuknwn];
      if ( ilocal==-NO ) continue;
      double &diag = mat[ perm[ilocal]*ldmat + kl + ku ];
      if ( node_lhside!=NULL ) diag += node_lhside[ipuknwn];
      if ( scalar_dabs(diag)<EPS_MAT ) {
        diag = solve_zero_diagonal;
        solve_zero_diagonal_mark( ilocal );
      }
    }
  }
  for ( ilocal=0; ilocal<solve_nlocal; ilocal++ )
    rhs[perm[ilocal]] = solve_b_orig[ilocal+1];

  dgbsv_( &n, &kl, &ku, &nrhs, mat, &ldmat, ipiv, rhs, &n, &info );

  for ( ilocal=0; ilocal<solve_nlocal; ilocal++ )
    solve_b[ilocal] = rhs[perm[ilocal]];

  delete[] global_ordered; delete[] ordered_global; delete[] done;
  delete[] node_node; delete[] perm; delete[] identity;
  delete[] mat; delete[] ipiv; delete[] rhs;
  (void)ldum;
  return info;
}

// DEV-B displacement-primary gate (materi_dynamic < 1): the factor is the
// effective one of materi_dynamic_effective() (control_materi_dynamic at
// the current ICONTROL overrules materi_dynamic, manual 6.141; the gate
// needs one of the two records). Deliberately
// conservative. Only the plain mechanical transient of the dynamic corpus
// family (elastic material, inertia_apply -yes, displacement+velocity
// dofs, iterative Bi-CG solver) may take the new scheme; any nonlinear or
// multi-physics extra keeps the historic f-blended path untouched. The
// Professional was measured to run exactly this branch for
// materi_dynamic < 1 (see manual-developer/dynamic_displacement_primary.md).
static long int disp_primary_gate( long int task )
{
  long int ldum_gate = 0, idum_gate[1], maxg = -1;
  double f_gate = 0., ddum_gate[1];
  if ( task!=-MATRIX_ITERATIVE_BICG ) return 0;
  {
    long int spec_gate = 0;
    f_gate = materi_dynamic_effective( &spec_gate );
    if ( !spec_gate ) return 0;
  }
  if ( f_gate<0. || f_gate>=1. ) return 0;
  if ( !materi_velocity || !materi_displacement ) return 0;
  {
    long int options_inertia_gate = -NO;
    db( OPTIONS_INERTIA, 0, &options_inertia_gate, ddum_gate, ldum_gate,
      VERSION_NORMAL, GET_IF_EXISTS );
    if ( options_inertia_gate!=-YES ) return 0;
  }
  // multi-physics / nonlinear exclusions
  if ( condif_temperature || groundflow_pressure || materi_damage ||
       materi_diffusion || materi_maxwell_stress || materi_history_variables ||
       wave_scalar || wave_fscalar || beam_rotation ) return 0;
  if ( materi_strain_plasti || materi_plasti_kappa ||
       materi_plasti_hypo_history || materi_plasti_camclay_history ||
       materi_plasti_gencam_bonded_history || materi_strain_plasti_gencam_bonded ||
       materi_strain_plasti_hardsoil || materi_strain_plasti_cap ||
       materi_strain_plasti_compression || materi_strain_plasti_diprisco ||
       materi_strain_plasti_druckprag || materi_plasti_f ||
       materi_strain_plasti_camclay || materi_strain_plasti_mohr_coul ||
       materi_strain_plasti_tension || materi_strain_plasti_vonmises ||
       materi_strain_total_kappa || materi_strain_total_compression_kappa ||
       materi_strain_total_shear_kappa || materi_strain_total_tension_kappa ||
       materi_plasti_f_nonlocal || materi_plasti_softvar_local ||
       materi_plasti_softvar_nonlocal ) return 0;
  db_highest_index( GROUP_MATERI_VISCOSITY, maxg, VERSION_NORMAL );
  if ( maxg>=0 ) return 0;
  db_highest_index( GROUP_MATERI_DAMPING, maxg, VERSION_NORMAL );
  if ( maxg>=0 ) return 0;
  db_highest_index( MPC_NODE_NUMBER, maxg, VERSION_NORMAL );
  if ( maxg>=0 ) return 0;
  return 1;
}

// -matrix_pardiso memory guard (F4 T9). The GNU solves -matrix_pardiso
// with SuperLU (dgssv) and falls back to the Bi-CG when the factorization
// fails. dgssv cannot release the L/U workspace it allocated when it runs
// out of memory (its GlobalLU_t is local to dgssv), so before the
// factorization the soft address-space limit is lowered to the current
// address space plus PARDISO_SUPERLU_MEMORY_FRACTION of the room left
// (the smaller of the soft limit headroom and MemAvailable): SuperLU then
// fails cleanly at that budget and the remaining room is left for the
// Bi-CG fallback. The diagnostic environment variable TN_PARDISO_SUPERLU_MB
// replaces that budget by the given number of megabytes (used by the
// build_safe.sh test of the fallback). Returns 1 when the limit was lowered
// (saved holds the limit to restore), 0 when no guard could be set (no
// /proc, no room).
#define PARDISO_SUPERLU_MEMORY_FRACTION 0.7
// Set after the first failed SuperLU factorization of -matrix_pardiso: the
// rest of the run uses the Bi-CG directly (a failed dgssv leaks its
// workspace, so repeated attempts would eat the room left for the Bi-CG).
static long int solve_pardiso_superlu_failed = 0;
static long int solve_proc_kb( const char *file, const char *key )

{
  long int kb = -1;
  char line[256];
  size_t lkey = strlen( key );
  FILE *fp = fopen( file, "r" );
  if ( fp==NULL ) return -1;
  while ( fgets( line, sizeof(line), fp )!=NULL ) {
    if ( strncmp( line, key, lkey )==0 ) {
      kb = atol( line+lkey );
      break;
    }
  }
  fclose( fp );
  return kb;
}

static long int solve_pardiso_memory_guard( struct rlimit &saved )

{
  long int vm_kb = solve_proc_kb( "/proc/self/status", "VmSize:" );
  long int avail_kb = solve_proc_kb( "/proc/meminfo", "MemAvailable:" );
  if ( vm_kb<0 || avail_kb<=0 ) return 0;
  if ( getrlimit( RLIMIT_AS, &saved )!=0 ) return 0;
  double vm = 1024.*(double)vm_kb, room = 1024.*(double)avail_kb;
  if ( saved.rlim_cur!=RLIM_INFINITY ) {
    double head = (double)saved.rlim_cur - vm;
    if ( head<room ) room = head;
  }
  if ( room<=0. ) return 0;
  double budget = PARDISO_SUPERLU_MEMORY_FRACTION*room;
  const char *env = getenv( "TN_PARDISO_SUPERLU_MB" );
  if ( env!=NULL && atof( env )>0. && 1048576.*atof( env )<room )
    budget = 1048576.*atof( env );
  struct rlimit lowered = saved;
  lowered.rlim_cur = (rlim_t) ( vm + budget );
  if ( setrlimit( RLIMIT_AS, &lowered )!=0 ) return 0;
  return 1;
}

// F4 T6f C77: first direct retry after an iterative failure (breakdown or
// no convergence): SuperLU (dgssv) on the compressed-column matrix of the
// same element entries (mpc tie expansion included) plus the NODE_LHSIDE
// diagonal, with the band-LU diagonal regularization (|diag| < EPS_MAT ->
// EPS_MAT). The factorization runs under the -matrix_pardiso memory guard,
// so an out-of-memory dgssv fails cleanly; a failed dgssv leaks its
// workspace, so after one failure the rest of the run skips this retry.
// The right-hand side is the original one (solve_b_orig, 1-based); the
// solution is returned in solve_b. Returns 1 on success, 0 when SuperLU is
// not compiled in, the matrix does not fit, or the factorization fails.
static long int solve_superlu_retry_failed = 0;
static long int solve_superlu_retry( long int max_node, long int max_element,
  long int *element_matrix_unknowns, double *solve_b_orig )
{
#if ( SUPERLU_USE || SUPERLU_MT_USE || SUPERLU_DIST_USE )
  long int n = solve_nlocal, j=0, k=0, inod=0, ipuknwn=0, nthread=1, ldum=0;
  double ddum[1];

  if ( n<=0 || solve_superlu_retry_failed ) return 0;
  db( OPTIONS_PROCESSORS, 0, &nthread, ddum, ldum, VERSION_NORMAL, GET );

  // column counts (duplicates included, one diagonal slot per column)
  long int *cnt = new (std::nothrow) long int[n+1];
  if ( cnt==NULL ) return 0;
  for ( j=0; j<=n; j++ ) cnt[j] = 0;
  solve_retry_visit( max_element, element_matrix_unknowns,
    [&]( long int, long int jl, double ) { cnt[jl+1]++; } );
  for ( j=0; j<n; j++ ) cnt[j+1] += cnt[j] + 1;
  long int nraw = cnt[n];
  if ( nraw>=INT_MAX ) { delete[] cnt; return 0; }
  int *row = new (std::nothrow) int[nraw];
  double *val = new (std::nothrow) double[nraw];
  long int *fill = new (std::nothrow) long int[n];
  if ( row==NULL || val==NULL || fill==NULL ) {
    delete[] row; delete[] val; delete[] fill; delete[] cnt;
    return 0;
  }
  for ( j=0; j<n; j++ ) {
    fill[j] = cnt[j];
    row[fill[j]] = (int) j;
    val[fill[j]++] = 0.;
  }
  solve_retry_visit( max_element, element_matrix_unknowns,
    [&]( long int il, long int jl, double v ) {
      row[fill[jl]] = (int) il;
      val[fill[jl]++] = v;
    } );
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE_LHSIDE, inod, VERSION_NORMAL ) ) continue;
    double *node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
    for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
      long int il = solve_global_local[inod*npuknwn+ipuknwn];
      if ( il!=-NO ) val[cnt[il]] += node_lhside[ipuknwn];
    }
  }
  delete[] fill;

  // sort every column by row and merge the duplicates in place
  int *xa = new (std::nothrow) int[n+1];
  if ( xa==NULL ) { delete[] row; delete[] val; delete[] cnt; return 0; }
  std::vector< std::pair<int,double> > col;
  long int nnz = 0;
  for ( j=0; j<n; j++ ) {
    col.clear();
    for ( k=cnt[j]; k<cnt[j+1]; k++ ) col.push_back( std::make_pair( row[k], val[k] ) );
    std::sort( col.begin(), col.end(),
      []( const std::pair<int,double> &a, const std::pair<int,double> &b ) {
        return a.first<b.first; } );
    xa[j] = (int) nnz;
    for ( k=0; k<(long int)col.size(); k++ ) {
      if ( nnz>xa[j] && row[nnz-1]==col[k].first ) val[nnz-1] += col[k].second;
      else {
        row[nnz] = col[k].first;
        val[nnz] = col[k].second;
        nnz++;
      }
    }
    for ( k=xa[j]; k<nnz; k++ )
      if ( row[k]==(int) j && scalar_dabs(val[k])<EPS_MAT ) {
        val[k] = solve_zero_diagonal;
        solve_zero_diagonal_mark( j );
      }
  }
  xa[n] = (int) nnz;
  delete[] cnt;

  for ( j=0; j<n; j++ ) solve_b[j] = solve_b_orig[j+1];
  struct rlimit saved_as;
  long int guarded = solve_pardiso_memory_guard( saved_as );
  long int ok = solve_superlu( val, row, xa, (int) nnz, solve_b, n, nthread );
  if ( guarded ) setrlimit( RLIMIT_AS, &saved_as );
  delete[] row; delete[] val; delete[] xa;
  if ( !ok ) solve_superlu_retry_failed = 1;
  return ok;
#else
  (void)max_node; (void)max_element; (void)element_matrix_unknowns;
  (void)solve_b_orig;
  return 0;
#endif
}

void solve( long int task )

{
  integer n=0, kl=0, ku=0, ldmat=0, ldmatlin=0, 
    ldmatss=0, lmat=0, lmatlin=0, lmatss=0, lz=0, 
    lw=0, lwork=0, info=0, kd=0, ldz=0, nrhs=0;
  long int i=0, a=0, b=0, imat=0, ii=0, jj=0, index=0, inod=0, jnod=0, nnod=0,
    max_node=0, ipuknwn=0, iuknwn=0, element=0, max_element=0,
    element_group=0, swit=0, length=0, band=0, itmp=0,
    iprinc=0, ilocal=0, jlocal=0, iglobal=0, jglobal=0, indx=0,
    lglobal_local=0, ready=0, iter=0, anything_ordered=0, 
    icontrol=0, ieigen=0, neigen=0, neigen_positive=0,
    new_node=0, ldum=0, succesful=0, test1=0, test2=0,
    mg=0, nthread=1, band_solver=0, bicg_solver=0,lapack_solver=0,
    petsc_solver=0, superlu_solver=0, pardiso_superlu=0, use_node_lhside=0, 
    control_options_solver_petsc_ksptype=-1, control_options_solver_petsc_pctype=-1,
    idum[1], control_eigen[2], *node_bounded=NULL, *dof_principal=NULL, 
    *node_node=NULL, *dof_label=NULL, *dof_type=NULL,
    *element_matrix_unknowns=NULL, *ipiv=NULL,
    *ordered_global=NULL, *global_ordered=NULL, *ordering_has_been_done=NULL;
  int superlu_nnz=0, *nnz=NULL, **inz=NULL,  *length_inz=NULL,
    *superlu_asub=NULL, *superlu_xa=NULL;
  double max=0., tmp=0., control_eigen_scale=0., ddum[1],
    *node_eigen=NULL, *options_relaxation=NULL,
    *mat=NULL, *matlin=NULL, *matss=NULL, *w=NULL, *z=NULL, *work=NULL, 
    *node_lhside=NULL, *node_rhside=NULL, *element_matrix_values=NULL,  
    *element_matrix_second_values=NULL, *node_dof_new=NULL,
    **solve_A=NULL, *superlu_A=NULL, *solve_b_temp=NULL;
  char jobz[10], uplo[10], *ksptype=NULL, *pctype=NULL, cdum[MCHAR];

  db_highest_index( ELEMENT, max_element, VERSION_NORMAL );
  if ( max_element<0 ) return;

  db_highest_index( NODE, max_node, VERSION_NORMAL );
  if ( max_node<0 ) return;

  {
    double dtime_zero = 0.;
    db( DTIME, 0, idum, &dtime_zero, ldum, VERSION_NEW, GET_IF_EXISTS );
    solve_zero_diagonal = dtime_zero>EPS_MAT ? dtime_zero : EPS_MAT;
    solve_zero_diagonal_flag.clear();
  }
  long int solve_iteration = 0;
  if ( task!=-CONTROL_EIGEN ) {
    db( NUMBER_ITERATIONS, 0, &solve_iteration, ddum, ldum, VERSION_NEW,
      GET_IF_EXISTS );
    if ( solve_iteration==1 ) {
      solve_zero_diagonal_capture_step = delete_capture_iteration;
      delete_capture_iteration = 0;
    }
  }
  long int solve_zero_diagonal_reset = 0;
  if ( task!=-CONTROL_EIGEN && solve_iteration==1 ) {
    solve_zero_diagonal_reset = solve_control_start && solve_any_previous;
    solve_control_start = 0;
    solve_any_previous = 1;
  }

  swit = set_swit(-1,-1,"solve");
  if ( swit ) pri( "In routine SOLVE" );
  if ( swit ) pri( "task", task );

  node_bounded = get_new_int(MPUKNWN);
  dof_principal = get_new_int(MUKNWN);
  length = db_data_length( NODE_NODE );
  node_node = get_new_int(length);     
  dof_label = get_new_int(MUKNWN);
  dof_type = get_new_int(MUKNWN);
  node_eigen = get_new_dbl(DATA_ITEM_SIZE);
  options_relaxation = get_new_dbl(MPRINC);

  db( DOF_LABEL, 0, dof_label, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_TYPE, 0, dof_type, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL, GET );
  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
  db( OPTIONS_PROCESSORS, 0, &nthread, ddum, ldum, VERSION_NORMAL, GET );
  array_set( options_relaxation, 1., nprinc );
  db( OPTIONS_RELAXATION, 0, idum, options_relaxation, ldum, 
    VERSION_NORMAL, GET_IF_EXISTS );
  db( CONTROL_OPTIONS_RELAXATION, icontrol, idum, options_relaxation, ldum, 
    VERSION_NORMAL, GET_IF_EXISTS );

  if ( SUPERLU_USE && PETSC_USE ) {
    pri( "Error: do not set both of SUPERLU_USE and PETSC_USE to 1" );
    exit(1);
  }

  if ( task==-MATRIX_ITERATIVE_BICG ) {
    bicg_solver = 1;
  }
  
  if ( task==-MATRIX_ITERATIVE_PETSC ) {
    if ( !PETSC_USE ) {
      pri( "Error: set PETSC_USE to 1 in tnpetsc.h" );
      exit(TN_EXIT_STATUS);
    }
    petsc_solver = 1;
    strcpy(cdum,"none");
    ksptype = cdum;
    pctype = cdum;
  }

  if ( task==-MATRIX_SUPERLU ) {
    if ( !SUPERLU_USE && !SUPERLU_MT_USE && !SUPERLU_DIST_USE ) {
      pri( "Error: set SUPERLU_USE to 1 in tnsuplu.h and recompile." );
      exit(TN_EXIT_STATUS);
    }
    superlu_solver = 1;
  }
  if ( task==-MATRIX_SUPERLU_DIST ) {
    if ( !SUPERLU_DIST_USE ) {
      pri( "Error: set SUPERLU_DIST_USE to 1 in tnsuplu.h and recompile." );
      exit(TN_EXIT_STATUS);
    }
    superlu_solver = 1;
  }
  if ( task==-MATRIX_SUPERLU_MT ) 
  {
    if ( !SUPERLU_MT_USE ) 
	{
      pri( "Error: set SUPERLU_MT_USE to 1 in tnsuplu.h and recompile." );
      exit(TN_EXIT_STATUS);
    }
    superlu_solver = 1;
  }

	/*----- lapack  ----*/  
	if ( task==-MATRIX_LAPACK ) 
	{   cout<< "Solving using Lapack Band Solver ..."<<endl;
		lapack_solver=1;
		band_solver = 1;
	}
	/*----- lapack  ----*/  

        /*----- pardiso (Professional): NOT compiled in the GNU.
          F4 T9 (2026-10-10, owner decision): -matrix_pardiso is solved
          with the SuperLU direct solver (the Professional default is
          PARDISO, a direct solver; the GNU Bi-CG needs >1 h on the
          Professional force11 where SuperLU takes ~10 s). When the
          SuperLU factorization fails (singular U, out of memory under
          the guard of solve_pardiso_memory_guard) the solve falls back
          to the iterative Bi-CG (with its band LU retry), the historic
          GNU route of -matrix_pardiso. The GNU default solver stays the
          Bi-CG: SuperLU does not scale to large 3D models (Professional
          large1 30x30x30 exhausts 4 GB). */
	if ( task==-MATRIX_PARDISO )
	{
          static long int warned_pardiso = 0;
          if ( SUPERLU_USE && !solve_pardiso_superlu_failed ) {
            if ( !warned_pardiso ) {
              pri( "Warning: -matrix_pardiso is not compiled in the GNU "
                "- solving with the SuperLU direct solver "
                "(Bi-CG if SuperLU fails)" );
              warned_pardiso = 1;
            }
            superlu_solver = 1;
            pardiso_superlu = 1;
          }
          else {
            if ( !warned_pardiso ) {
              pri( "Warning: -matrix_pardiso is not compiled in the GNU "
                "- falling back to the iterative Bi-CG solver" );
              warned_pardiso = 1;
            }
            bicg_solver = 1;
          }
	}

  // ---------------------------------------------------------------------
  // DEV-B displacement-primary transient branch (materi_dynamic < 1,
  // sprint 2026-09-08; design ProjectDocs/DIAG-SOLVE-MIXTO.md section 18
  // and manual-developer/dynamic_displacement_primary.md).
  //
  // MEASURED Professional semantics for materi_dynamic < 1 (reverse-
  // engineered from the 25-10-2023 binary, validated to machine precision
  // on 1-DOF dt-sweeps and 2D quad4 probes):
  //   r  = F - B^T sigma_t            (stress frozen at t for f = 0)
  //   w1 = (M + dt^2 K)^-1 r
  //   w2 = (M + dt^2 K)^-1 (M w1)
  //   a  = 2 w1 - w2                  (= alpha(dt^2 M^-1 K) M^-1 r with
  //                                    alpha(x) = (1+2x)/(1+x)^2)
  //   v += dt a;  u += dt v           (symplectic kinematics)
  // The momentum matrix keeps the FULL elastic stiffness (M/dt + dt*K)
  // while the right-hand-side stress keeps the (1-f)*sigma_t +
  // f*sigma_{t+dt} blend. The two solves implement the alpha operator
  // without an eigendecomposition (alpha = 2b - b^2 with
  // b = (I + dt^2 M^-1 K)^-1).
  //
  // Implementation: at iteration 1 of a gated step solve() sets
  // disp_primary_reference = -YES, which makes materi_dynamic_effective()
  // return 1 (no database record is changed), and element_loop()
  // re-assembles the momentum system with the full stiffness; solving that system
  // gives x1 = w1 (the equilibrium loop solves for the CORRECTION to the
  // iterate: node_dof_new += solve_b). A second solve with right-hand
  // side M*x1 gives x2, and the returned correction is
  //   dv = 2*x1 - x2   (= dt * a).
  // At iterations >= 2 the scheme is a one-shot map: solve() returns
  // without a correction. The gate (disp_primary_gate) is deliberately
  // conservative: only the plain mechanical transient (elastic,
  // inertia_apply -yes, Bi-CG, no plasticity/damping/viscosity/flow/
  // heat/damage extras) takes the new branch; everything else keeps the
  // historic path untouched.
  // ---------------------------------------------------------------------
  long int disp_primary_pass = 0;
  double disp_primary_f = 1.;
  double dtime_disp = 0.;
  double *disp_mass_dt = NULL, *disp_rhside = NULL, *disp_x1 = NULL,
    *disp_x2 = NULL;
  if ( disp_primary_gate( task ) ) {
    long int it_dp = 0, len_dp = 0, idum_dp[1];
    double ddum_dp[1];
    db( NUMBER_ITERATIONS, 0, idum_dp, ddum_dp, len_dp, VERSION_NEW, GET );
    it_dp = idum_dp[0];
    if ( it_dp>=2 ) {
      // The displacement-primary scheme is a ONE-SHOT map per step: the
      // full correction was applied at iteration 1. Later equilibrium
      // iterations must not add anything (their rhside is the frozen-
      // sigma residual of the NON-equilibrated scheme state, which the
      // map deliberately does not reduce).
      return;
    }
    disp_primary_pass = 1;
    disp_primary_f = materi_dynamic_effective( NULL );
    db( DTIME, 0, idum, &dtime_disp, ldum, VERSION_NEW, GET );
    // save the assembled A0 diagonal (= M/dt) and the momentum rhside
    disp_mass_dt = get_new_dbl( (1+max_node)*npuknwn );
    disp_rhside = get_new_dbl( (1+max_node)*npuknwn );
    array_set( disp_mass_dt, 0., (1+max_node)*npuknwn );
    array_set( disp_rhside, 0., (1+max_node)*npuknwn );
    for ( long int inod_dp=0; inod_dp<=max_node; inod_dp++ ) {
      if ( !db_active_index( NODE, inod_dp, VERSION_NORMAL ) ) continue;
      if ( db_active_index( NODE_LHSIDE, inod_dp, VERSION_NORMAL ) ) {
        double *lh_dp = db_dbl( NODE_LHSIDE, inod_dp, VERSION_NORMAL );
        for ( long int ipuk_dp=0; ipuk_dp<npuknwn; ipuk_dp++ )
          disp_mass_dt[inod_dp*npuknwn+ipuk_dp] = lh_dp[ipuk_dp];
      }
      if ( db_active_index( NODE_RHSIDE, inod_dp, VERSION_NORMAL ) ) {
        double *rh_dp = db_dbl( NODE_RHSIDE, inod_dp, VERSION_NORMAL );
        for ( long int ipuk_dp=0; ipuk_dp<npuknwn; ipuk_dp++ )
          disp_rhside[inod_dp*npuknwn+ipuk_dp] = rh_dp[ipuk_dp];
      }
    }
    // The mass is held in ELEMENT_MATRIX_VALUES for principal Bi-CG
    // velocity dofs (NODE_LHSIDE is only the diagonal-solver auxiliary and
    // is therefore zero here).  Extract the f=0 matrix diagonal, which is
    // exactly M/dt, before replacing the assembly with M/dt + dt*K.
    array_set( disp_mass_dt, 0., (1+max_node)*npuknwn );
    for ( long int elem_dp=0; elem_dp<=max_element; elem_dp++ ) {
          long int element_group_dp = 0, matrix_len_dp = 0;
          if ( db_active_index( ELEMENT_MATRIX_VALUES, elem_dp,
            VERSION_NORMAL ) ) continue;
          db( ELEMENT_GROUP, elem_dp, &element_group_dp, ddum_dp, len_dp,
            VERSION_NORMAL, GET_IF_EXISTS );
          if ( !db_active_index( GROUP_MATRIX_VALUES, element_group_dp,
            VERSION_NORMAL ) ) continue;
          matrix_len_dp = db_len( GROUP_MATRIX_VALUES, element_group_dp,
            VERSION_NORMAL );
          long int *unknowns_dp = get_new_int( 2*matrix_len_dp );
          get_element_matrix_unknowns( elem_dp, unknowns_dp );
          db( ELEMENT_MATRIX_VALUES, elem_dp, idum,
            db_dbl( GROUP_MATRIX_VALUES, element_group_dp, VERSION_NORMAL ),
            matrix_len_dp, VERSION_NORMAL, PUT );
          matrix_len_dp *= 2;
              db( ELEMENT_MATRIX_UNKNOWNS, elem_dp, unknowns_dp, ddum_dp,
            matrix_len_dp, VERSION_NORMAL, PUT );
          delete[] unknowns_dp;
        }
        for ( long int elem_dp=0; elem_dp<=max_element; elem_dp++ ) {
      long int element_group_dp = 0;
          long int matrix_len_dp = 0;
          double *matrix_dp = NULL;
          long int *unknowns_dp = NULL;
          if ( !db_active_index( ELEMENT_MATRIX_VALUES, elem_dp,
        VERSION_NORMAL ) ) continue;
      matrix_len_dp = db_len( ELEMENT_MATRIX_VALUES, elem_dp,
        VERSION_NORMAL );
      matrix_dp = db_dbl( ELEMENT_MATRIX_VALUES, elem_dp,
        VERSION_NORMAL );
      unknowns_dp = db_int( ELEMENT_MATRIX_UNKNOWNS, elem_dp,
        VERSION_NORMAL );
      for ( long int imat_dp=0; imat_dp<matrix_len_dp; imat_dp++ ) {
        long int row_dp = unknowns_dp[2*imat_dp];
        long int col_dp = unknowns_dp[2*imat_dp+1];
        if ( row_dp==col_dp && row_dp>=0 &&
          row_dp<(1+max_node)*npuknwn )
          disp_mass_dt[row_dp] += matrix_dp[imat_dp];
      }
    }
    // mass capture is complete; reassemble the implicit matrix.
        /*
          (1+max_node)*npuknwn );
        */
        // zero the nodal system and re-assemble with the flipped factor:
    // element_loop() ACCUMULATES into the db records, so a clean
    // re-assembly needs zeroed records first
    {
      double *zeros_dp = get_new_dbl( npuknwn );
      array_set( zeros_dp, 0., npuknwn );
      for ( long int inod_dp=0; inod_dp<=max_node; inod_dp++ ) {
        if ( !db_active_index( NODE, inod_dp, VERSION_NORMAL ) ) continue;
        db( NODE_LHSIDE, inod_dp, idum, zeros_dp, npuknwn,
          VERSION_NORMAL, PUT );
        db( NODE_RHSIDE, inod_dp, idum, zeros_dp, npuknwn,
          VERSION_NORMAL, PUT );
      }
      delete[] zeros_dp;
    }

    // The Professional auxiliary system uses the same reference mass and
    // elastic operator as the f=0 pass. Keep that selection while the
    // temporary factor supplies its full tangent.
    disp_primary_reference = -YES;
    element_loop();
    disp_primary_reference = -NO;

    // restore the momentum rhside of THIS iteration (the extra pass's
    // own right-hand side is discarded: only the matrix is taken)
    for ( long int inod_dp=0; inod_dp<=max_node; inod_dp++ ) {
      if ( !db_active_index( NODE, inod_dp, VERSION_NORMAL ) ) continue;
      if ( db_active_index( NODE_RHSIDE, inod_dp, VERSION_NORMAL ) ) {
        double *rh_dp = db_dbl( NODE_RHSIDE, inod_dp, VERSION_NORMAL );
        for ( long int ipuk_dp=0; ipuk_dp<npuknwn; ipuk_dp++ )
          rh_dp[ipuk_dp] = disp_rhside[inod_dp*npuknwn+ipuk_dp];
      }
    }
  }

  array_set( control_eigen, 0, 2 );
  if ( task==-CONTROL_EIGEN )
  {
    band_solver = 1;
    db( CONTROL_EIGEN, icontrol, control_eigen, ddum, length, VERSION_NORMAL, GET );
    if ( swit ) pri( "control_eigen", control_eigen, 2 );
    if ( !db( CONTROL_EIGEN_SCALE, icontrol, idum, &control_eigen_scale,
      ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) control_eigen_scale = 1;
    db_highest_index( NODE_LHSIDE, max_node, VERSION_NORMAL );
    if ( max_node<0 )
    {
      cout << "\nError: CONTROL_EIGEN is only possible after at least ";
      cout << "once CONTROL_TIMESTEP\n";
    }
  }

  solve_options_matrix_group = -NO;
  db( OPTIONS_MATRIX_GROUP, 0, &solve_options_matrix_group, ddum, ldum,
    VERSION_NORMAL, GET_IF_EXISTS );

  length = 2*MNOL*nprinc*MNOL*nprinc;
  element_matrix_unknowns = get_new_int( length );

  length = (1+max_node)*nprinc;
  solve_b = get_new_dbl( length );
  solve_b_temp = get_new_dbl( length );
  array_set( solve_b, 0., length );
  array_set( solve_b_temp, 0., length );

  length = (1+max_node)*nprinc;
  solve_x = get_new_dbl( length );
  array_set( solve_x, 0., length );

  lglobal_local = (1+max_node)*npuknwn*2;
  solve_global_local = get_new_int( lglobal_local );
  array_set( solve_global_local, -NO, lglobal_local );

  length = 1+max_node;
  global_ordered = get_new_int( length );
  ordered_global = get_new_int( length );
  ordering_has_been_done = get_new_int( length );
  array_set( global_ordered, -NO, length );
  array_set( ordered_global, -NO, length );
  array_set( ordering_has_been_done, 0, length );

    // order nodes numbers to minimize band width
  if ( bicg_solver )
  {
    for ( inod=0; inod<=max_node; inod++ )
    {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) )
      {
        global_ordered[inod] = inod;
        ordered_global[inod] = inod;
      }
    }
    // no band width here: the band LU retry after a Bi-CG failure
    // builds its own ordering and band (solve_band_retry, F4 T7)
  }
  else
  {
    new_node = 0;
    global_ordered[max_node] = new_node;
    ordered_global[new_node] = max_node;
    while ( !ready )
    {
      anything_ordered = 0;
      for ( inod=0; inod<=max_node; inod++ )
      {
        if ( global_ordered[inod]!=-NO && !ordering_has_been_done[inod] )
        {
          anything_ordered = 1;
          ordering_has_been_done[inod] = 1;
          db( NODE_NODE, inod, node_node, ddum, nnod, VERSION_NORMAL, GET );
          for ( jj=0; jj<nnod; jj++ )
          {
            jnod = labs(node_node[jj]);
            if ( global_ordered[jnod]==-NO )
            {
              new_node++;
              global_ordered[jnod] = new_node;
              ordered_global[new_node] = jnod;
              itmp = ( 1 + labs( global_ordered[inod] -
                global_ordered[jnod] ) ) * nprinc;
              if ( itmp>band ) band = itmp;
            }
          }
        }
      }
      if ( anything_ordered )
        ready = 0;
      else
      {
        ready = 1;
          // if needed, take new node if front has ended
        for ( inod=0; ready && inod<=max_node; inod++ )
        {
          if ( db_active_index( NODE, inod, VERSION_NORMAL ) &&
	       global_ordered[inod]==-NO )
          {
            new_node++;
	        global_ordered[inod] = new_node;
            ordered_global[new_node] = inod;
	        ready = 0;
          }
        }
      }
    }
  }
  if ( swit )
  {
    pri( "global_ordered", global_ordered, 1+max_node );
    pri( "ordered_global", ordered_global, 1+max_node );
  }

    // fill global = TOCHNOG -> local = SOLVER = TOCHNOG - BOUNDED info
  solve_nlocal = 0;
  for ( ii=0; ii<=max_node; ii++ )
  {
    inod = ordered_global[ii];
    if ( inod>=0 ) {
      array_set( node_bounded, 0, npuknwn );
      db( NODE_BOUNDED, inod, node_bounded, ddum, ldum, 
        VERSION_NORMAL, GET_IF_EXISTS );
      node_rhside = db_dbl( NODE_RHSIDE, inod, VERSION_NORMAL );
      for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ )
      {
        iuknwn = ipuknwn*nder;
        iglobal = inod*npuknwn + ipuknwn;
        test1 = !node_bounded[ipuknwn];
        test2 = dof_principal[iuknwn]>=0;
        if ( test1 && test2 )
        {
          solve_global_local[iglobal] = ilocal;
          solve_b[ilocal] = node_rhside[ipuknwn];
		  solve_b_temp[ilocal+1] = node_rhside[ipuknwn];
          ilocal++;
          solve_nlocal++;
        }
      }
    }
  }
  if ( band>solve_nlocal ) band = solve_nlocal;

    // DIAG §21: report the solve size to the mpc tie map - beyond
    // MPC_TIE_TIGHT_NMAX the elimination switches itself off (large
    // eliminated systems keep the value-constrained map, see mpc.cc)
    mpc_tie_solve_size( solve_nlocal );

    // energy-consistent slave elimination (DIAG-SOLVE-MIXTO §16): the
    // slave momentum rows (their element internal forces, including the
    // -B^T*sigma constitutive feedback of the current iterate) are added
    // to the tie master rows with the tie weights - the master equations
    // then carry the slave equilibrium of the SAME solve. Without this
    // redistribution the slave internal force share of the non-conforming
    // interface is lost and the fixed point is value-constrained.
    // (Regular Dirichlet rows are NOT redistributed - the mpc_linear_
    // quadratic ties are the only eliminated dofs.)
  if ( mpc_tie_elimination_active() ) {
    long int ntie = mpc_tie_count_get();
    for ( long int tie=0; tie<ntie; tie++ ) {
      long int sgl = mpc_tie_slave_dof( tie );
      long int snod = sgl / npuknwn;
      long int spuk = sgl % npuknwn;
      if ( snod>=0 && snod<=max_node &&
           db_active_index( NODE, snod, VERSION_NORMAL ) ) {
        node_rhside = db_dbl( NODE_RHSIDE, snod, VERSION_NORMAL );
        for ( long int im=0; im<mpc_tie_nmaster( tie ); im++ ) {
          long int mgl = mpc_tie_master_dof( tie, im );
          long int mlocal = solve_global_local[mgl];
          if ( mlocal>=0 ) {
            double w = mpc_tie_master_factor( tie, im );
            solve_b[mlocal] += w * node_rhside[spuk];
            solve_b_temp[mlocal+1] += w * node_rhside[spuk];
          }
        }
      }
    }
  }

  if ( swit )
  {
    pri( "solve_nlocal", solve_nlocal );
    pri( "band", band );
    pri( "right hand side", solve_b, solve_nlocal );
    pri( "solve_global_local", solve_global_local, lglobal_local );
  }

  if ( solve_nlocal!=0 )
  {
    if ( task==-CONTROL_EIGEN )
    {
      neigen = control_eigen[1];
      if ( swit ) pri( "neigen", neigen );
      if ( neigen>solve_nlocal ) neigen = solve_nlocal;
      if ( neigen>0 ) db_set_dbl( NODE_EIGEN, VERSION_NORMAL );
      if ( neigen*nuknwn>DATA_ITEM_SIZE )
      {
        pri( "Error: DATA_ITEM_SIZE is too small for NODE_EIGEN." );
        pri( "It should become at least", neigen*nuknwn );
        pri( "Change it in tochnog.h and recompile." );
        exit(TN_EXIT_STATUS);
      }
    }
    if ( petsc_solver )
    {
      solve_solution = get_new_dbl( solve_nlocal );
      array_set( solve_solution, 0., solve_nlocal );
    }
    if ( petsc_solver || superlu_solver )
    {
      nnz = get_new_int_short( solve_nlocal );
      length_inz = get_new_int_short( solve_nlocal );
      solve_A = new double * [solve_nlocal];
      inz = new int * [solve_nlocal];
      for ( ilocal=0; ilocal<solve_nlocal; ilocal++ )
      {
        nnz[ilocal] = 0;
        length_inz[ilocal] = INITIAL_SIZE;
        inz[ilocal] = get_new_int_short(INITIAL_SIZE);
        solve_A[ilocal] = get_new_dbl(INITIAL_SIZE);
        array_set( solve_A[ilocal], 0., INITIAL_SIZE );
      }
    }

    // band LU workspace (dgbsv): only for the band routes (-matrix_lapack,
    // eigen). The Bi-CG retry after a failure builds its own band matrix
    // lazily (solve_band_retry, F4 T7): allocating it here on every solve,
    // plus a dense n*n copy that was never read, exhausted the memory of
    // large models.
    kl = band;
    ku = band;
    ldmat = 2*kl+ku+1;
    lmat = ldmat*solve_nlocal;
    if ( band_solver && solve_nlocal>0 ) {
      mat = get_new_dbl( lmat );
      array_set( mat, 0., lmat );
      ipiv = get_new_int( solve_nlocal );
      array_set( ipiv, 0, solve_nlocal );
    }
    if ( band_solver )
    {
      n = solve_nlocal;
      if ( swit )
      {
        pri( "ldmat", ldmat );
        pri( "kl", kl );
        pri( "ku", ku );
      }
    }

    if ( neigen>0 ) {
      lw = solve_nlocal;
      w = get_new_dbl( lw );
      array_set( w, 0., lw );
      ldz = solve_nlocal;
      lz = ldz*solve_nlocal;
      z = get_new_dbl( lz );
      array_set( z, 0., lz );
      lwork = 3*solve_nlocal;
      work = get_new_dbl( lwork );
      array_set( work, 0., lwork );
      ldmatlin = ku+1;
      lmatlin = ldmatlin*solve_nlocal;
      matlin = get_new_dbl( lmatlin );
      array_set( matlin, 0., lmatlin );
      if ( swit ) pri( "ldmatlin", ldmatlin );
      if ( control_eigen[0]==-GENERALIZED ) {
        ldmatss = ku+1;
        lmatss = ldmatss*solve_nlocal;
        matss = get_new_dbl( lmatss );
        array_set( matss, 0., lmatss );
        if ( swit ) pri( "ldmatss", ldmatss );
      }
    }

// fill matrices in band format or profile format
    if ( band_solver || petsc_solver || superlu_solver ) {
      for ( element=0; element<=max_element; element++ ) {
        if ( db_active_index( ELEMENT, element, VERSION_NORMAL ) ) {
          element_group = 0;
          db( ELEMENT_GROUP, element, &element_group, ddum, ldum, 
            VERSION_NORMAL, GET_IF_EXISTS );
          test1 = db_active_index( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL );
          test2 = db_active_index( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL );
          if ( test1 || test2 ) {
            if ( solve_options_matrix_group==-YES ) {
              length = db_len( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL );
              element_matrix_values = 
                db_dbl( GROUP_MATRIX_VALUES, element_group, VERSION_NORMAL );
              if ( db_active_index( GROUP_MATRIX_SECOND_VALUES, 
                element_group, VERSION_NORMAL ) ) {
                element_matrix_second_values = 
                  db_dbl( GROUP_MATRIX_SECOND_VALUES, element_group, VERSION_NORMAL );
              }
            }
            else {
              length = db_len( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL );
              element_matrix_values = 
                db_dbl( ELEMENT_MATRIX_VALUES, element, VERSION_NORMAL );
              if ( db_active_index( ELEMENT_MATRIX_SECOND_VALUES, 
                element, VERSION_NORMAL ) ) {
                element_matrix_second_values = 
                  db_dbl( ELEMENT_MATRIX_SECOND_VALUES, element, VERSION_NORMAL );
              }
            }
            get_element_matrix_unknowns( element, element_matrix_unknowns );
            // energy-consistent slave elimination (DIAG §16): hoisted per
            // element so the (inactive) path costs one local test/entry
            long int mpc_tie_on =
              mpc_tie_elimination_active();
            for ( imat=0; imat<length; imat++ ) {
              iglobal = element_matrix_unknowns[imat*2+0];
              jglobal = element_matrix_unknowns[imat*2+1];
              // expand a slave row/column to its tie masters with the tie
              // weights (the identity when no mpc tie involves either
              // dof). The direct-LU retry matrices must match the REDUCED
              // system the iterative solver runs on.
              long int nt = 1, it2 = 0;
              long int row_t[MPC_TIE_MAX_TARGETS], col_t[MPC_TIE_MAX_TARGETS];
              double fac_t[MPC_TIE_MAX_TARGETS];
              if ( mpc_tie_on &&
                   ( mpc_tie_of_dof(iglobal)>=0 ||
                     mpc_tie_of_dof(jglobal)>=0 ) )
                nt = mpc_tie_targets( iglobal, jglobal, row_t, col_t,
                  fac_t );
              else {
                row_t[0] = iglobal; col_t[0] = jglobal; fac_t[0] = 1.;
              }
              for ( it2=0; it2<nt; it2++ ) {
                ilocal = solve_global_local[row_t[it2]];
                jlocal = solve_global_local[col_t[it2]];
                if ( ilocal!=-NO && jlocal!=-NO ) {
                  double val = element_matrix_values[imat] * fac_t[it2];
                  // the band fill feeds the -matrix_lapack and eigen
                  // routes; the sparse fill below feeds SuperLU/PETSc.
                  if ( mat && !petsc_solver && !superlu_solver ) {
                    ii = kl + ku + 1 + (ilocal+1) - (jlocal+1);
                    jj = jlocal + 1;
                    indx = (jj-1)*ldmat + ii;
                    mat[indx-1] += val;
                    if ( neigen>0 && jlocal>=ilocal ) {
                      double val2 = 0.;
                      if ( element_matrix_second_values!=NULL )
                        val2 = element_matrix_second_values[imat] *
                          fac_t[it2];
                      ii = ku + 1 + (ilocal+1) - (jlocal+1);
                      jj = jlocal + 1;
                      indx = (jj-1)*ldmatlin + ii;
                      matlin[indx-1] += val;
                      if ( control_eigen[0]==-GENERALIZED ) {
                        matss[indx-1] -= val2;
// prevent small negative diagonals due to limited numerical accuracy
                        if ( jlocal==ilocal ) matss[indx-1] += EPS_EIGEN; 
                      }
                    }
                  }
                  else {
                    assert( petsc_solver || superlu_solver );
                    if ( val!=0. ) {
                      if ( petsc_solver ) {
                        a = ilocal;
                        b = jlocal;
                      }
                      else {
                        assert( superlu_solver );
                        a = jlocal;
                        b = ilocal;
                      }
                      sparse_list_add( inz, solve_A, nnz, length_inz, a, b,
                        val );
                    }
                  }
                }
              }
            }
          }
        }
      }
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
          use_node_lhside = 0;
          if ( db_active_index( NODE_LHSIDE, inod, VERSION_NORMAL ) ) {
            use_node_lhside = 1;
            node_lhside = db_dbl( NODE_LHSIDE, inod, VERSION_NORMAL );
          }
          for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ )
          {
            iglobal = inod*npuknwn + ipuknwn;
            ilocal = solve_global_local[iglobal];
            jlocal = ilocal;
            if ( ilocal!=-NO ) {
              if ( mat && !petsc_solver && !superlu_solver ) {
                ii = kl + ku + 1 + (ilocal+1) - (jlocal+1);
                jj = jlocal + 1;
                indx = (jj-1)*ldmat + ii;
                if ( use_node_lhside ) mat[indx-1] += node_lhside[ipuknwn];
                if ( ilocal==jlocal && scalar_dabs(mat[indx-1])<EPS_MAT ) {
                  mat[indx-1] = solve_zero_diagonal;
                  solve_zero_diagonal_mark( ilocal );
                }
                if ( neigen>0 ) {
                  ii = ku + 1 + (ilocal+1) - (jlocal+1);
                  jj = jlocal + 1;
                  indx = (jj-1)*ldmatlin + ii;
                  if ( use_node_lhside ) matlin[indx-1] += node_lhside[ipuknwn];
                }
              }
              else {
                assert( petsc_solver || superlu_solver );
                if ( petsc_solver ) {
                  a = ilocal;
                  b = jlocal;
                }
                else {
                  assert( superlu_solver );
                  a = jlocal;
                  b = ilocal;
                }
                index = sparse_list_add( inz, solve_A, nnz, length_inz,
                  a, b, use_node_lhside ? node_lhside[ipuknwn] : 0. );
                if ( a==b && scalar_dabs(solve_A[a][index])<EPS_MAT ) {
                  solve_A[a][index] = solve_zero_diagonal;
                  solve_zero_diagonal_mark( ilocal );
                }
              }
            }
          }
        }
      }
    }

// call solver
    // SuperLU first: -matrix_superlu, and -matrix_pardiso (F4 T9), which
    // falls back to the Bi-CG below when the factorization fails.
    if ( superlu_solver ) {
      superlu_nnz = 0;
      for ( jlocal=0; jlocal<solve_nlocal; jlocal++ ) superlu_nnz += nnz[jlocal];
      superlu_A = get_new_dbl(superlu_nnz);
      superlu_asub = get_new_int_short(superlu_nnz);
      superlu_xa = get_new_int_short(solve_nlocal+1);
      for ( i=0; i<superlu_nnz; i++ ) superlu_A[i] = 0.;
      for ( i=0; i<superlu_nnz; i++ ) superlu_asub[i] = 0;
      for ( i=0; i<solve_nlocal+1; i++ ) superlu_xa[i] = 0;
      index = 0;
      for ( jlocal=0; jlocal<solve_nlocal; jlocal++ ) {
        for ( ilocal=0; ilocal<nnz[jlocal]; ilocal++ ) {
          assert(index<superlu_nnz);
          if ( ilocal==0 ) superlu_xa[jlocal] = index;
          superlu_A[index] = solve_A[jlocal][ilocal];
          superlu_asub[index] = inz[jlocal][ilocal];
          index++;
        }
        superlu_xa[solve_nlocal] = superlu_nnz;
      }
#if ( SUPERLU_USE || SUPERLU_MT_USE || SUPERLU_DIST_USE )
      {
        struct rlimit saved_as;
        long int guarded = 0;
        if ( pardiso_superlu )
          guarded = solve_pardiso_memory_guard( saved_as );
        succesful = solve_superlu( superlu_A, superlu_asub, superlu_xa, 
          superlu_nnz, solve_b, solve_nlocal, nthread );
        if ( guarded ) setrlimit( RLIMIT_AS, &saved_as );
      }
#endif
      // the compressed-column arrays are owned here (new[]); SuperLU only
      // destroys its SuperMatrix store (so_suplu.c, F4 T9)
      delete[] superlu_A;
      delete[] superlu_asub;
      delete[] superlu_xa;
      superlu_A = NULL;
      superlu_asub = NULL;
      superlu_xa = NULL;
      if ( !succesful && pardiso_superlu ) {
        static long int warned_pardiso_bicg = 0;
        if ( !warned_pardiso_bicg ) {
          pri( "Warning: SuperLU failed for -matrix_pardiso - "
            "falling back to the iterative Bi-CG solver "
            "(for the rest of the calculation)" );
          warned_pardiso_bicg = 1;
        }
        // dgssv overwrites the right-hand side only after a successful
        // factorization; restore it from the saved copy anyway
        for ( ilocal=0; ilocal<solve_nlocal; ilocal++ )
          solve_b[ilocal] = solve_b_temp[ilocal+1];
        array_set( solve_x, 0., solve_nlocal );
        bicg_solver = 1;
        solve_pardiso_superlu_failed = 1;
      }
    }
    if      ( bicg_solver ) {
      succesful = solve_iterative_bicg( );
      // CONVERGENCE (2026-08-30): if the iterative solver fails (3D
      // interfaces with kn >> E, ratio 1e10), retry with a direct solver.
      // F4 T6f C77: SuperLU first (sparse, small memory), then the band LU
      // (dgbsv, pivoting handles near-singular interface systems; built
      // only now, F4 T7, solve_band_retry) within a memory budget; a band
      // that does not fit stops with a clear error instead of bad_alloc.
      // F4 T6f C74: a breakdown (solve_iterative_bicg_breakdown) gets ONE
      // warning line per solve when a direct retry solves it; the full
      // breakdown diagnostic is printed only when the retries fail.
      if ( !succesful ) {
        long int bicg_breakdown = solve_iterative_bicg_breakdown;
        static long int warned_dense = 0;
        if ( !warned_dense && !bicg_breakdown ) {
          pri( "Warning: the iterative solver did not converge - "
            "retrying with a direct solver" );
          warned_dense = 1;
        }
        if ( solve_superlu_retry( max_node, max_element,
               element_matrix_unknowns, solve_b_temp ) ) {
          info = 0;
          if ( bicg_breakdown )
            pri( "Warning: iterative solver breakdown, system solved with "
              "the direct SuperLU" );
        }
        else {
          info = solve_band_retry( max_node, max_element,
            element_matrix_unknowns, solve_b_temp );
          if ( info==0 && bicg_breakdown )
            pri( "Warning: iterative solver breakdown, system solved with "
              "the direct band LU" );
        }
        if ( info !=0 ) {
          if ( bicg_breakdown ) solve_iterative_bicg_breakdown_report();
          if ( info==SOLVE_BAND_RETRY_NO_MEMORY ) {
            pri( "The iterative solver failed and no direct solver fits "
              "in memory." );
            pri( "Try control_solver -matrix_superlu, or relax "
              "control_solver_bicg_error." );
          }
          else {
            pri( "Error with Lapack direct solver." );
            pri( "Try one of the other solver option:" );
          }
          exit(TN_EXIT_STATUS);
        }
        succesful = 1;
      }
      // DEV-B displacement-primary second solve: x1 is the first velocity
      // correction dt*w1.  Therefore x2 solves the SAME (M/dt + dt*K)
      // system with right-hand side (M/dt)*x1 = M*w1; the returned
      // correction is dv = 2*x1 - x2 = dt*a with
      // a = alpha(dt^2 M^-1 K) M^-1 r (see the block comment above).
      // Only taken when the FIRST Bi-CG solve of the gated iteration-1
      // system converged; otherwise the plain solve above is kept
      // (graceful degradation to the historic f=0 semantics).
      if ( disp_primary_pass && succesful ) {
        disp_x1 = get_new_dbl( solve_nlocal );
        disp_x2 = get_new_dbl( solve_nlocal );
        array_move( solve_b, disp_x1, solve_nlocal );
        for ( long int inod_dp=0; inod_dp<=max_node; inod_dp++ ) {
          if ( !db_active_index( NODE, inod_dp, VERSION_NORMAL ) ) continue;
          for ( long int ipuk_dp=0; ipuk_dp<npuknwn; ipuk_dp++ ) {
            long int ig_dp = inod_dp*npuknwn + ipuk_dp;
            long int il_dp = solve_global_local[ig_dp];
            if ( il_dp!=-NO && il_dp>=0 )
              solve_b[il_dp] = disp_mass_dt[ig_dp] * disp_x1[il_dp];
          }
        }
        // The second right-hand side is M*x1.
            // solve_iterative_bicg() retains its iterate in solve_x between
            // calls. The second independent system must start at x=0.
            array_set( solve_x, 0., solve_nlocal );
            for ( long int i_dp=0; i_dp<solve_nlocal; i_dp++ )
              solve_b_temp[i_dp+1] = solve_b[i_dp];
            if (
            solve_iterative_bicg( )==1 ) {
          array_move( solve_b, disp_x2, solve_nlocal );
        }
        else {
          // no LU retry on this second solve: keep the full diagnostic
          if ( solve_iterative_bicg_breakdown )
            solve_iterative_bicg_breakdown_report();
          // second solve failed: keep the first solve only (x2 = 0
          // degrades the correction to 2*x1, still far closer to the
          // Professional map than the historic explicit update)
          array_set( disp_x2, 0., solve_nlocal );
          pri( "Warning: displacement-primary second solve did not "
            "converge - using the first solve only" );
        }
        for ( long int i_dp=0; i_dp<solve_nlocal; i_dp++ ) {
          solve_b[i_dp] = 2.*disp_x1[i_dp] - disp_x2[i_dp];
          solve_b_temp[i_dp+1] = solve_b[i_dp];
        }
      }
    }
    else if ( petsc_solver ) {
      if ( db( CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE, icontrol, &control_options_solver_petsc_ksptype, 
          ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) {
        ksptype = db_name( control_options_solver_petsc_ksptype );
      }
      if ( db( CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE, icontrol, &control_options_solver_petsc_pctype, 
          ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) {
        pctype = db_name( control_options_solver_petsc_pctype );
      }
      (void)ksptype; (void)pctype;
      if ( db( CONTROL_OPTIONS_SOLVER_PETSC_MG, icontrol, &mg, 
          ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) { }
#if PETSC_USE
      succesful = solve_iterative_petsc( solve_A, solve_b, solve_nlocal, 
        nnz, inz, ksptype, pctype, mg, iter );
#endif
      array_move( solve_solution, solve_b, solve_nlocal );
      length = 1;
      db( GLOBAL_SOLVER_ITERATIONS, 0, &iter, ddum, length, VERSION_NORMAL, PUT );    
    }
    else if ( !superlu_solver )
      succesful = 1;
    if ( !succesful ) {
      pri( "The solver did not find a solution." );
      exit_tn_on_error();
    }
//+++++Lapack Solver Section
	  
if (band_solver) 
{
	n = solve_nlocal;
	cout << "number of equations/size of matrix= "<<n<<endl;
	nrhs= 1;
	// check_solver: warn if diagonal terms are smaller than eps
	if ( check_solver_eps>0. ) {
	  long int idiag=0;
	  for ( idiag=0; idiag<n; idiag++ ) {
	    if ( scalar_dabs( mat[kl+ku + idiag*ldmat] )<check_solver_eps ) {
	      cout << "Warning: small diagonal term in equation " << idiag+1
	           << " (" << mat[kl+ku+idiag*ldmat] << " < eps="
	           << check_solver_eps << ").\n";
	      cout << "This normally indicates a problem in the input file.\n";
	    }
	  }
	}
	dgbsv_( &n, &kl, &ku, &nrhs, mat, &ldmat, ipiv, solve_b, &n, &info );
	
	if ( info !=0 ) 
	{
		pri( "Error with Lapack band solver." );
		pri( "Try one of the other solver option:" );
		exit(TN_EXIT_STATUS);
	}
/*	cout<<"Value of info is "<<info<<"\n";	*/
}
//+++++Lapack Solver Section	  
    if ( neigen>0 ) {
      jobz[0] = 'V';
      uplo[0] = 'U';
      n = solve_nlocal;
      kd = ku;
      if ( solve_nlocal==1 ) {
        if ( control_eigen[0]==-MATRIX ) {
          w[0] = matlin[lmatlin-1];
          z[0] = 1;
        }
        else {
          assert( control_eigen[0]==-GENERALIZED );
          w[0] = matlin[lmatlin-1]/matss[lmatss-1];
          z[0] = 1;
        }
      }
      else {
        if ( control_eigen[0]==-MATRIX )
          dsbev_( jobz, uplo, &n, &kd, matlin, &ldmatlin, 
            w, z, &ldz, work, &info);
        else {
          assert( control_eigen[0]==-GENERALIZED );
          dsbgv_(jobz, uplo, &n, &kd, &kd, matlin, &ldmatlin, matss, 
            &ldmatss, w, z, &ldz, work, &info );
        }
        if ( info ) {
          pri( "Error with eigen solver." );
          pri( "Try one of the following:" );
          pri( "  Linear elements." );
          pri( "  Less elements." );
          pri( "  -matrix_direct for CONTROL_OPTIONS_SOLVER." );
          exit(TN_EXIT_STATUS);
        }
        for ( jlocal=0; jlocal<solve_nlocal; jlocal++ ) {
          max = 0.;
          for ( ilocal=0; ilocal<solve_nlocal; ilocal++ ) {
            tmp = scalar_dabs(z[jlocal*solve_nlocal+ilocal]);
            if ( tmp>max ) max = tmp;
          }
          if ( control_eigen[0]==-MATRIX || max>0. ) {
            for ( ilocal=0; ilocal<solve_nlocal; ilocal++ )
              z[jlocal*solve_nlocal+ilocal] *= control_eigen_scale/max;
          }
        }
      }
      if ( swit ) pri( "w", w, solve_nlocal );
      neigen_positive = 0;
      for ( ieigen=0; ieigen<neigen; ieigen++ ) {
        if ( control_eigen[0]==-MATRIX || w[ieigen]>0. ) {
          work[neigen_positive] = w[ieigen];
          neigen_positive++;
        }
      }
      if ( neigen_positive>0 ) db( CONTROL_EIGEN_VALUES, 0, idum, work, 
        neigen_positive, VERSION_NORMAL, PUT );
    }

// fill dofs
    for ( inod=0; inod<=max_node; inod++ ) {
      if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
        // CONTROL_EIGEN is invoked from step_close() AFTER the end-of-step
        // db_version_delete(VERSION_NEW): node_dof at VERSION_NEW does not
        // exist in that call. The eigen task only fills NODE_EIGEN (the
        // historic jan-2014 behaviour, where band_solver - set by the eigen
        // task - was deliberately NOT part of this condition).
        if ( task!=-CONTROL_EIGEN &&
             ( bicg_solver || petsc_solver || superlu_solver || lapack_solver
               || band_solver ) )
          node_dof_new = db_dbl( NODE_DOF, inod, VERSION_NEW );
        for ( i=0; i<neigen_positive*nuknwn; i++ ) node_eigen[i] = 0.;
        iprinc=0;
        for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
          iuknwn = ipuknwn*nder;
          iglobal = inod*npuknwn + ipuknwn;
          if ( solve_global_local[iglobal]>=0 ) {
            ilocal = solve_global_local[iglobal];
            if ( ilocal!=-NO ) {
              if ( task!=-CONTROL_EIGEN &&
                   ( bicg_solver || petsc_solver || superlu_solver
                     || lapack_solver || band_solver ) ) {
                tmp = solve_b[ilocal];
                if ( dof_principal[iuknwn]>=0 ) tmp *= options_relaxation[iprinc];
                if ( ilocal<(long int) solve_zero_diagonal_flag.size() &&
                     solve_zero_diagonal_flag[ilocal] ) {
                  // C145: regularized (stiffless) dof, see
                  // solve_zero_diagonal_flag
                  if ( solve_iteration==1 ) {
                    tmp = 0.;
                    if ( solve_zero_diagonal_reset && materi_velocity &&
                         iuknwn>=vel_indx && iuknwn<vel_indx+ndim*nder )
                      node_dof_new[iuknwn] = 0.;
                  }
                  else if ( solve_iteration==2 &&
                            solve_zero_diagonal_capture_step )
                    tmp = 0.;
                }
                node_dof_new[iuknwn] += tmp;
                if ( node_dof_new[iuknwn]<-EPS_SOL || node_dof_new[iuknwn]>EPS_SOL ) {
                  pri( "Error: the solution seems to diverge for unknown ", 
                    db_name(dof_label[iuknwn]) );
                  pri( "value", node_dof_new[iuknwn] );
                  exit_tn_on_error();
                }
              }
              neigen_positive = 0;
              for ( ieigen=0; ieigen<neigen; ieigen++ ) {
                if ( w[ieigen]>0. ) {
                  node_eigen[neigen_positive*nuknwn+iuknwn] = z[ieigen*solve_nlocal+ilocal];
                  neigen_positive++;
                }
              }
            }
          }
          if ( dof_principal[iuknwn]>=0 ) iprinc++;
        }
        if ( neigen_positive>0 ) {
          length = neigen_positive*nuknwn;
          db( NODE_EIGEN, inod, idum, node_eigen, length, VERSION_NORMAL, PUT );
        }
      }
    }

    // band workspace of the -matrix_lapack / eigen routes
    if ( mat )
    {
      delete[] mat;
      delete[] ipiv;
      mat = NULL;
      ipiv = NULL;
    }
        // DEV-B displacement-primary scratch
        if ( disp_mass_dt!=NULL ) { delete[] disp_mass_dt; disp_mass_dt = NULL; }
        if ( disp_rhside!=NULL ) { delete[] disp_rhside; disp_rhside = NULL; }
        if ( disp_x1!=NULL ) { delete[] disp_x1; disp_x1 = NULL; }
        if ( disp_x2!=NULL ) { delete[] disp_x2; disp_x2 = NULL; }
    if ( petsc_solver ) 
	{
      delete[] solve_solution;
    }
    if ( petsc_solver || superlu_solver ) 
	{
      delete[] nnz;
      delete[] length_inz;
      for ( ilocal=0; ilocal<solve_nlocal; ilocal++ ) 
	  {
        delete[] solve_A[ilocal];
        delete[] inz[ilocal];
      }
      delete[] solve_A;
      delete[] inz;
    }
    if ( neigen>0 ) 
	{
      delete[] w;
      delete[] z;
      delete[] work;
      delete[] matlin;
      if ( control_eigen[0]==-GENERALIZED ) delete[] matss;
    }

  }

  delete[] element_matrix_unknowns;
  delete[] solve_b;
  delete[] solve_x;
  delete[] ordered_global;
  delete[] global_ordered;
  delete[] solve_global_local;
  delete[] ordering_has_been_done;

  delete[] node_bounded;
  delete[] dof_principal;
  delete[] node_node;
  delete[] dof_label;
  delete[] dof_type;
  delete[] node_eigen;
  delete[] options_relaxation;

  if ( swit ) pri( "Out routine SOLVE" );

}
