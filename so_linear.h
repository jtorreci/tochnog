// Linear solver interface of solve() (so.cc).
//
// solve() numbers the solver dofs, hands the system to one LinearSolver and
// writes the solution back into node_dof. A backend either receives the
// matrix entry by entry (assembled() == 1: add(), then add_node_diagonal()
// for every solver dof) or reads the element matrices itself (the Bi-CG).
// The right-hand side and the solution share one array (solve_b): solve()
// overwrites it in place.
//
// Backends (so_linear.cc): band LU (LAPACK dgbsv, -matrix_lapack and the
// eigen route), SuperLU (-matrix_superlu, -matrix_pardiso), PETSc (only
// with PETSC_USE), the iterative Bi-CG (so_bicg.cc) and, with SuiteSparse,
// CHOLMOD (-matrix_cholmod) and UMFPACK (-matrix_umfpack) and, with AMGCL,
// -matrix_amgcl (algebraic multigrid). The fallbacks
// between them (Bi-CG -> SuperLU retry -> band LU retry; -matrix_pardiso
// SuperLU -> Bi-CG) stay in so.cc, solve_linear_system().
//
// Introduced 2026-12-07 bit-identical to the previous inline code: each
// backend keeps the storage, the entry order and the messages of its old
// branch in solve().

#ifndef SO_LINEAR_H
#define SO_LINEAR_H

#include <sys/resource.h>

enum LinearSolverKind {
  LINEAR_SOLVER_NONE = 0,
  LINEAR_SOLVER_BICG,      // iterative Bi-CG / CG (so_bicg.cc)
  LINEAR_SOLVER_SUPERLU,   // direct sparse LU (so_suplu.c)
  LINEAR_SOLVER_PETSC,     // PETSc KSP (so_petsc.c, PETSC_USE only)
  LINEAR_SOLVER_BAND,      // direct band LU (LAPACK dgbsv)
  LINEAR_SOLVER_CHOLMOD,   // direct sparse Cholesky (SuiteSparse CHOLMOD)
  LINEAR_SOLVER_UMFPACK,   // direct sparse LU (SuiteSparse UMFPACK)
  LINEAR_SOLVER_AMGCL,     // AMG-preconditioned BiCGStab (AMGCL)
  LINEAR_SOLVER_MKL_PARDISO // Intel oneMKL PARDISO (private builds only)
};

class LinearSolver {
 public:
  virtual ~LinearSolver() {}
  virtual long int kind() const = 0;
  virtual const char *name() const = 0;
  // 1: the system is handed over with add() / add_node_diagonal();
  // 0: the backend reads the element matrices itself
  virtual long int assembled() const { return 1; }
  // 1: solver dofs numbered with the Cuthill-McKee front (band width,
  // fill-in); 0: node order (the Bi-CG)
  virtual long int cuthill_mckee() const { return 1; }
  // storage for n equations, lower = upper band width `band`
  virtual void setup( long int n, long int band ) { (void) n; (void) band; }
  // element matrix entry (row il, column jl, local numbering)
  virtual void add( long int il, long int jl, double val ) {
    (void) il; (void) jl; (void) val; }
  // after all element entries, once per solver dof: add the node
  // lhside (when has_lhside) to the diagonal, then replace a diagonal
  // below eps by zero_diagonal; returns 1 when it was replaced
  virtual long int add_node_diagonal( long int il, long int has_lhside,
    double lhside, double eps, double zero_diagonal ) {
    (void) il; (void) has_lhside; (void) lhside; (void) eps;
    (void) zero_diagonal; return 0; }
  // solve in place: b holds the right-hand side, on return the solution;
  // returns 1 when solved (the band LU stops the run on failure)
  virtual long int solve( double *b ) = 0;
};

// kind: LinearSolverKind. memory_guard: run the SuperLU factorization under
// solve_pardiso_memory_guard() (-matrix_pardiso). icontrol: control index
// (PETSc options).
LinearSolver *linear_solver_create( long int kind, long int memory_guard,
  long int nthread, long int icontrol );

// 1 when the build links SuiteSparse (TN_SUITESPARSE)
long int linear_suitesparse_available( void );
// 1 when the build includes AMGCL (TN_AMGCL)
long int linear_amgcl_available( void );
// 1 when the build opens Intel oneMKL PARDISO (TN_MKL_PARDISO)
long int linear_mkl_pardiso_available( void );

// so.cc: address-space cap around the SuperLU factorization of
// -matrix_pardiso (restored by the caller with setrlimit)
long int solve_pardiso_memory_guard( struct rlimit &saved );

#endif
