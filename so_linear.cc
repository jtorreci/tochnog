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

// Backends of the linear solver interface (so_linear.h). The code of each
// backend is the former inline branch of solve() in so.cc (2026-12-07),
// with the same storage, entry order, messages and exits.

#include "tochnog.h"
#include "so_linear.h"

extern "C"
  int dgbsv_(integer *n, integer *kl, integer *ku, integer *
		   nrhs, double *mat, integer *ldmat, integer *ipiv, double *solve_b,
		   integer *ldb, integer *info);
extern "C"
  long int solve_iterative_petsc( double **solve_A, double solve_b[],
    long int solve_nlocal, int nnz[], int **inz,
    char *ksptype, char *pctype, long int mg, long int &iter );
extern "C"
  long int solve_superlu( double *superlu_A, int *superlu_asub, int *superlu_xa,
    int superlu_nnz, double solve_b[], long int solve_nlocal, long int nthread );

extern double *solve_solution;

#define INITIAL_SIZE_LIST 100

// ---------------------------------------------------------------------------
// Band LU (LAPACK dgbsv): -matrix_lapack and the eigen route. Column-major
// band storage with kl = ku = band and ldmat = 2 kl + ku + 1 rows.
class BandLuSolver : public LinearSolver {
 public:
  BandLuSolver() : n_(0), kl_(0), ku_(0), ldmat_(0), mat_(NULL), ipiv_(NULL) {}
  ~BandLuSolver() {
    if ( mat_ ) {
      delete[] mat_;
      delete[] ipiv_;
    }
  }
  long int kind() const { return LINEAR_SOLVER_BAND; }
  const char *name() const { return "band LU"; }
  void setup( long int n, long int band ) {
    n_ = n; kl_ = band; ku_ = band;
    ldmat_ = 2*kl_ + ku_ + 1;
    long int lmat = ldmat_*n_;
    if ( n_>0 ) {
      mat_ = get_new_dbl( lmat );
      array_set( mat_, 0., lmat );
      ipiv_ = get_new_int( n_ );
      array_set( ipiv_, 0, n_ );
    }
  }
  void add( long int il, long int jl, double val ) {
    if ( mat_ ) mat_[entry( il, jl )] += val;
  }
  long int add_node_diagonal( long int il, long int has_lhside,
      double lhside, double eps, double zero_diagonal ) {
    if ( !mat_ ) return 0;
    long int indx = entry( il, il );
    if ( has_lhside ) mat_[indx] += lhside;
    if ( scalar_dabs( mat_[indx] )<eps ) {
      mat_[indx] = zero_diagonal;
      return 1;
    }
    return 0;
  }
  long int solve( double *b ) {
    integer n = n_, kl = kl_, ku = ku_, ldmat = ldmat_, nrhs = 1, info = 0;
    cout << "number of equations/size of matrix= " << n << endl;
    // check_solver: warn if diagonal terms are smaller than eps
    if ( check_solver_eps>0. ) {
      long int idiag=0;
      for ( idiag=0; idiag<n; idiag++ ) {
        if ( scalar_dabs( mat_[kl+ku + idiag*ldmat] )<check_solver_eps ) {
          cout << "Warning: small diagonal term in equation " << idiag+1
               << " (" << mat_[kl+ku+idiag*ldmat] << " < eps="
               << check_solver_eps << ").\n";
          cout << "This normally indicates a problem in the input file.\n";
        }
      }
    }
    dgbsv_( &n, &kl, &ku, &nrhs, mat_, &ldmat, ipiv_, b, &n, &info );
    if ( info!=0 ) {
      pri( "Error with Lapack band solver." );
      pri( "Try one of the other solver option:" );
      exit(TN_EXIT_STATUS);
    }
    return 1;
  }
 private:
  long int entry( long int il, long int jl ) const {
    long int ii = kl_ + ku_ + 1 + (il+1) - (jl+1), jj = jl + 1;
    return (jj-1)*ldmat_ + ii - 1;
  }
  long int n_, kl_, ku_, ldmat_;
  double *mat_;
  long int *ipiv_;
};

// ---------------------------------------------------------------------------
// Sparse lists (SuperLU columns, PETSc rows): per list the members in
// insertion order with their summed values. A repeated member is summed
// into its slot; a new one is appended (the arrays double when full).
// Zero element entries are not stored; the diagonal slot of every solver
// dof is created by add_node_diagonal().
class SparseListSolver : public LinearSolver {
 public:
  explicit SparseListSolver( long int by_column )
    : by_column_(by_column), n_(0), nnz_(NULL), length_(NULL), member_(NULL),
      value_(NULL) {}
  ~SparseListSolver() {
    if ( nnz_ ) {
      delete[] nnz_;
      delete[] length_;
      for ( long int i=0; i<n_; i++ ) {
        delete[] value_[i];
        delete[] member_[i];
      }
      delete[] value_;
      delete[] member_;
    }
  }
  void setup( long int n, long int band ) {
    (void) band;
    n_ = n;
    nnz_ = get_new_int_short( n_ );
    length_ = get_new_int_short( n_ );
    value_ = new double * [n_];
    member_ = new int * [n_];
    for ( long int i=0; i<n_; i++ ) {
      nnz_[i] = 0;
      length_[i] = INITIAL_SIZE_LIST;
      member_[i] = get_new_int_short( INITIAL_SIZE_LIST );
      value_[i] = get_new_dbl( INITIAL_SIZE_LIST );
      array_set( value_[i], 0., INITIAL_SIZE_LIST );
    }
  }
  void add( long int il, long int jl, double val ) {
    if ( val!=0. ) {
      if ( by_column_ ) list_add( jl, il, val );
      else list_add( il, jl, val );
    }
  }
  long int add_node_diagonal( long int il, long int has_lhside,
      double lhside, double eps, double zero_diagonal ) {
    long int index = list_add( il, il, has_lhside ? lhside : 0. );
    if ( scalar_dabs( value_[il][index] )<eps ) {
      value_[il][index] = zero_diagonal;
      return 1;
    }
    return 0;
  }
 protected:
  long int by_column_, n_;
  int *nnz_, *length_, **member_;
  double **value_;
 private:
  long int list_add( long int list, int member, double value ) {
    long int i=0, index=-1;
    for ( i=0; i<nnz_[list]; i++ ) {
      if ( member_[list][i]==member ) {
        index = i;
        break;
      }
    }
    if ( index<0 ) {
      if ( nnz_[list]+1>length_[list] ) {
        int *int_ptr = get_new_int_short( 2*length_[list] );
        double *dbl_ptr = get_new_dbl( 2*length_[list] );
        for ( i=0; i<length_[list]; i++ ) {
          int_ptr[i] = member_[list][i];
          dbl_ptr[i] = value_[list][i];
        }
        for ( i=length_[list]; i<2*length_[list]; i++ ) {
          int_ptr[i] = 0;
          dbl_ptr[i] = 0.;
        }
        delete[] member_[list];
        delete[] value_[list];
        member_[list] = int_ptr;
        value_[list] = dbl_ptr;
        length_[list] *= 2;
      }
      index = nnz_[list];
      nnz_[list]++;
      member_[list][index] = member;
    }
    value_[list][index] += value;
    return index;
  }
};

// SuperLU (dgssv, COLAMD): compressed columns in list order. Under
// -matrix_pardiso the factorization runs under the address-space guard.
class SuperLuSolver : public SparseListSolver {
 public:
  SuperLuSolver( long int memory_guard, long int nthread )
    : SparseListSolver( 1 ), memory_guard_(memory_guard), nthread_(nthread) {}
  long int kind() const { return LINEAR_SOLVER_SUPERLU; }
  const char *name() const { return "SuperLU"; }
  long int solve( double *b ) {
    long int i=0, il=0, jl=0, index=0, succesful=0;
    int superlu_nnz = 0, *superlu_asub=NULL, *superlu_xa=NULL;
    double *superlu_A=NULL;
    for ( jl=0; jl<n_; jl++ ) superlu_nnz += nnz_[jl];
    superlu_A = get_new_dbl(superlu_nnz);
    superlu_asub = get_new_int_short(superlu_nnz);
    superlu_xa = get_new_int_short(n_+1);
    for ( i=0; i<superlu_nnz; i++ ) superlu_A[i] = 0.;
    for ( i=0; i<superlu_nnz; i++ ) superlu_asub[i] = 0;
    for ( i=0; i<n_+1; i++ ) superlu_xa[i] = 0;
    for ( jl=0; jl<n_; jl++ ) {
      for ( il=0; il<nnz_[jl]; il++ ) {
        assert(index<superlu_nnz);
        if ( il==0 ) superlu_xa[jl] = index;
        superlu_A[index] = value_[jl][il];
        superlu_asub[index] = member_[jl][il];
        index++;
      }
      superlu_xa[n_] = superlu_nnz;
    }
#if ( SUPERLU_USE || SUPERLU_MT_USE || SUPERLU_DIST_USE )
    {
      struct rlimit saved_as;
      long int guarded = 0;
      if ( memory_guard_ )
        guarded = solve_pardiso_memory_guard( saved_as );
      succesful = solve_superlu( superlu_A, superlu_asub, superlu_xa,
        superlu_nnz, b, n_, nthread_ );
      if ( guarded ) setrlimit( RLIMIT_AS, &saved_as );
    }
#endif
    // the compressed-column arrays are owned here (new[]); SuperLU only
    // destroys its SuperMatrix store (so_suplu.c, F4 T9)
    delete[] superlu_A;
    delete[] superlu_asub;
    delete[] superlu_xa;
    return succesful;
  }
 private:
  long int memory_guard_, nthread_;
};

// PETSc KSP (so_petsc.c): row lists; options of the control index.
class PetscSolver : public SparseListSolver {
 public:
  explicit PetscSolver( long int icontrol )
    : SparseListSolver( 0 ), icontrol_(icontrol) {}
  ~PetscSolver() {
    if ( solve_solution!=NULL ) delete[] solve_solution;
    solve_solution = NULL;
  }
  long int kind() const { return LINEAR_SOLVER_PETSC; }
  const char *name() const { return "PETSc"; }
  void setup( long int n, long int band ) {
    solve_solution = get_new_dbl( n );
    array_set( solve_solution, 0., n );
    SparseListSolver::setup( n, band );
  }
  long int solve( double *b ) {
    long int succesful=0, iter=0, mg=0, length=0, ldum=0,
      control_options_solver_petsc_ksptype=-1,
      control_options_solver_petsc_pctype=-1;
    double ddum[1];
    char cdum[MCHAR], *ksptype=NULL, *pctype=NULL;
    strcpy( cdum, "none" );
    ksptype = cdum;
    pctype = cdum;
    if ( db( CONTROL_OPTIONS_SOLVER_PETSC_KSPTYPE, icontrol_,
        &control_options_solver_petsc_ksptype,
        ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) {
      ksptype = db_name( control_options_solver_petsc_ksptype );
    }
    if ( db( CONTROL_OPTIONS_SOLVER_PETSC_PCTYPE, icontrol_,
        &control_options_solver_petsc_pctype,
        ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) {
      pctype = db_name( control_options_solver_petsc_pctype );
    }
    (void)ksptype; (void)pctype;
    if ( db( CONTROL_OPTIONS_SOLVER_PETSC_MG, icontrol_, &mg,
        ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) { }
#if PETSC_USE
    succesful = solve_iterative_petsc( value_, b, n_,
      nnz_, member_, ksptype, pctype, mg, iter );
#endif
    array_move( solve_solution, b, n_ );
    length = 1;
    db( GLOBAL_SOLVER_ITERATIONS, 0, &iter, ddum, length, VERSION_NORMAL, PUT );
    return succesful;
  }
 private:
  long int icontrol_;
};

// ---------------------------------------------------------------------------
// Iterative Bi-CG / CG (so_bicg.cc): reads the element matrices itself,
// works on the global solve_b / solve_x and the node numbering.
class BicgSolver : public LinearSolver {
 public:
  long int kind() const { return LINEAR_SOLVER_BICG; }
  const char *name() const { return "Bi-CG"; }
  long int assembled() const { return 0; }
  long int cuthill_mckee() const { return 0; }
  long int solve( double *b ) {
    assert( b==solve_b );
    (void) b;
    return solve_iterative_bicg( );
  }
};

LinearSolver *linear_solver_create( long int kind, long int memory_guard,
  long int nthread, long int icontrol )

{
  if      ( kind==LINEAR_SOLVER_BICG ) return new BicgSolver();
  else if ( kind==LINEAR_SOLVER_SUPERLU )
    return new SuperLuSolver( memory_guard, nthread );
  else if ( kind==LINEAR_SOLVER_PETSC ) return new PetscSolver( icontrol );
  else if ( kind==LINEAR_SOLVER_BAND ) return new BandLuSolver();
  return NULL;
}
