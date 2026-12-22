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


// Stress recovery (see sri_stress_recovery_weight in miscel.cc): 1 when
// the quadrature resolved by the current pol() call is interior GAUSS, or
// a Lobatto rule whose points do not cover every node (quad9 / hex27
// -minimal, C79): the recovery operator is then a dense fit and the
// materi() stress block must also visit the nodes where h vanishes.
// stress_recovery_lobatto is 1 when the tensor rule is Lobatto (C79: the
// fit then uses the Lobatto point positions; with the points at the
// nodes the recovery is the point value). Read by general()/materi()
// while they loop over the integration points of the element just
// integrated by pol(), so they are the single source of truth for the
// rule actually in use. Thread local: the element loop may run in
// parallel threads and one group can mix rules (C71 on-axis Gauss).
thread_local long int stress_recovery_gauss = 0;
thread_local long int stress_recovery_lobatto = 0;
// C80 (F4 T6f, 2026-10-16): 1/f, the iso coordinate magnitude of the
// quad4/hex8 -reduced points, when the rule just resolved by pol() is
// that rule (0 otherwise). The recovery fit (miscel.cc) places its points
// there; thread local like the two flags above.
thread_local double stress_recovery_reduced_iso = 0.;
// C66 phase 2 (F4 T6f, 2026-10-16): HRZ lumping of the tria6. When the
// element just integrated by pol() is a tria6, lumped_hrz_active is 1 and
// lumped_hrz_weight[inol] is the constant per-point weight whose
// integral sum_g volume_g * weight equals the HRZ mass of node inol (the
// diagonal of the consistent mass, int N_i^2 dV, scaled to the element
// total). general() (inertia block) and materi() (h-weighted state
// numerators) use it instead of h; thread local like the flags above.
thread_local long int lumped_hrz_active = 0;
thread_local double lumped_hrz_weight[MNOL];

// element_intpnt_method / element_intpnt_iso_coord (manual Professional
// 6.442 / 6.439, F5 T2 V4b): the integration method actually used and the
// isoparametric coordinates (npoint x ndim, point-major) of the points of
// the rule just resolved by pol(). Written by every pol() call and read
// only by element_intpnt_set() right after its own serial pol() call;
// thread local like the recovery flags above. The method is the group
// method name (-gauss, -lobatto, -reduced) for the tensor elements and 0
// for the triangles, tetrahedra and prisms, as the Professional 02-08-2026
// prints it. Triangle and tetrahedron points are given in the area /
// volume coordinates (L1, L2(, L3)), the prisms add zeta in [-1,1].
static thread_local long int pol_method_used = 0;
static thread_local double pol_iso_used[MPOINT*MDIM];

// Weighting factor f of group_integration_method -reduced (manual
// Professional 6.620/6.621: "a weighted combination of lobatto and 1-point
// cell centered integration"; f = 1 is Lobatto, f infinite 1-point; "Default
// the factor is set to 10"). The GNU follows the manual default 10 when the
// record is absent; the Professional 02-08-2026 applies 1 (deliberate class
// A divergence, owner 2026-10-16, DIVERGENCES C80). f <= 0 is refused.
double integration_reduced_factor( long int element_group )

{
  long int ldum=0;
  double factor=10.;

  db_get_if_exists( GROUP_INTEGRATION_METHOD_REDUCED_FACTOR, element_group, &factor,
    ldum );
  if ( !( factor>0. ) )
    db_error( GROUP_INTEGRATION_METHOD_REDUCED_FACTOR, element_group );
  return factor;
}

// 1 when the stress dofs are a pure recovered field (Lagrangian, no
// convection of the stress dofs). Set by general() from the same condition
// that computes its local lagrange flag; see tochnog.h.
namespace tn {
long int &worker_stress_recovery_absolute()
{
  return current_run().worker.stress_recovery_absolute_value;
}
}
// Stress-only element pass flag (2026-09-15, mpc5 reporting sync): when set,
// elem()/materi() assemble ONLY the nodal stress recovery (from the solved
// velocity) into element_rhside/element_lhside, leaving every other dof
// untouched. Set by top() around a second element_loop() after solve().
namespace tn {
long int &worker_stress_recovery_post_pass()
{
  return current_run().worker.stress_recovery_post_pass_value;
}
}

// C93 (2026-11-26): global_element_dof_apply -no stores no
// ELEMENT_INTPNT_DOF, but post_element_force integrates the
// integration-point stresses (= Professional 02-08-2026, the same section
// forces as with -yes). element_loop() allocates this store, 6 stress
// components per point of each element (the stress_indx() order), only
// for -no with post_element_force records; elem() and materi() fill it as
// they would fill ELEMENT_INTPNT_DOF; calcul_force.cc reads it. Each element
// writes its own slots, so the threads never share one.
namespace tn {
double *&worker_materi_ip_stress()
{
  return current_run().worker.materi_ip_stress_values;
}
long int *&worker_materi_ip_stress_npoint()
{
  return current_run().worker.materi_ip_stress_npoint_values;
}
long int &worker_materi_ip_stress_nelem()
{
  return current_run().worker.materi_ip_stress_nelem_value;
}
} // namespace tn
thread_local double materi_ip_stress_current[6] = { 0., 0., 0., 0., 0., 0. };
thread_local long int materi_ip_stress_current_valid = 0;

// Quadratic triangle (tria6) shape functions h6[inol] and their
// derivatives p6[idim*6+inol] with respect to the area coordinates
// xi = L1, eta = L2 (L3 = 1 - L1 - L2); node order of pol(): corner 1,
// mid 1-2, corner 2, mid 3-1, mid 2-3, corner 3.
static void tria6_shape( double L1, double L2, double h6[], double p6[] )

{
  double L3 = 1. - L1 - L2;
  h6[0] = (2.*L1-1.)*L1;
  h6[1] = 4.*L1*L2;
  h6[2] = (2.*L2-1.)*L2;
  h6[3] = 4.*L3*L1;
  h6[4] = 4.*L2*L3;
  h6[5] = (2.*L3-1.)*L3;
  p6[0*6+0] =  2.*L1 + (2.*L1-1.);
  p6[0*6+1] =  4.*L2;
  p6[0*6+2] =  0.;
  p6[0*6+3] =  4.*-1.*L1 + 4*L3;
  p6[0*6+4] =  4.*L2*-1.;
  p6[0*6+5] =  -2.*L3 + (2.*L3-1.)*-1.;
  p6[1*6+0] =  0.;
  p6[1*6+1] =  4.*L1;
  p6[1*6+2] =  2.*L2 + (2.*L2-1.);
  p6[1*6+3] =  4.*-1.*L1;
  p6[1*6+4] =  4.*L3 + 4.*L2*-1.;
  p6[1*6+5] =  -2.*L3 + (2.*L3-1.)*-1.;
}

// prism18 (F5 T4 U9b, manual 6.413 and its side table 9.16): the product
// of the tria6 (tria6_shape, natural coordinates L1, L2) and the 3-node
// line in zeta in [-1,1] (interpolation_polynomial, nodes -1, 0, 1). Node
// order: three tria6 layers, bottom (zeta -1) nodes 0-5, middle (zeta 0)
// 6-11, top (zeta +1) 12-17, each in the tria6 order: node 6*k+t has
// N = h6_t(L1,L2) l_k(zeta) (Professional 02-08-2026 element_intpnt_h,
// equal to 1e-13). p is laid out as pol(): p[d*18+inol] = dN/d(L1, L2,
// zeta)[d].
void prism18_shape( double L1, double L2, double zeta, double h[],
  double p[] )

{
  long int t=0, k=0;
  double h6[6], p6[2*6], hz[3], pz[3];

  tria6_shape( L1, L2, h6, p6 );
  interpolation_polynomial( zeta, 3, hz, pz );
  for ( k=0; k<3; k++ ) {
    for ( t=0; t<6; t++ ) {
      h[6*k+t] = h6[t]*hz[k];
      p[0*18+6*k+t] = p6[0*6+t]*hz[k];
      p[1*18+6*k+t] = p6[1*6+t]*hz[k];
      p[2*18+6*k+t] = h6[t]*pz[k];
    }
  }
}

// prism12 (F5 T4 U9c, manual 6.413): the product of the tria6
// (tria6_shape) and the 2-node line in zeta in [-1,1]
// (interpolation_polynomial, nodes -1, 1). Node order: two tria6 layers,
// bottom (zeta -1) nodes 0-5, top (zeta +1) 6-11, each in the tria6 order:
// node 6*k+t has N = h6_t(L1,L2) l_k(zeta) (Professional 02-08-2026
// element_intpnt_h of its -minimal rule, equal to 6e-14). p is laid out as
// pol(): p[d*12+inol] = dN/d(L1, L2, zeta)[d].
void prism12_shape( double L1, double L2, double zeta, double h[],
  double p[] )

{
  long int t=0, k=0;
  double h6[6], p6[2*6], hz[2], pz[2];

  tria6_shape( L1, L2, h6, p6 );
  interpolation_polynomial( zeta, 2, hz, pz );
  for ( k=0; k<2; k++ ) {
    for ( t=0; t<6; t++ ) {
      h[6*k+t] = h6[t]*hz[k];
      p[0*12+6*k+t] = p6[0*6+t]*hz[k];
      p[1*12+6*k+t] = p6[1*6+t]*hz[k];
      p[2*12+6*k+t] = h6[t]*pz[k];
    }
  }
}

// C73: the iso coordinates of the points of the last pol() call of this
// thread (pol_iso_used; ndim values per point, affine to the reference cell)
void pol_iso_points( double iso[], long int npoint )

{
  auto &ini = tn::current_run().init;
  array_move( pol_iso_used, iso, npoint*ini.ndim );
}

void pol( long int element, long int element_group,
  long int name, long int nnol, double old_coord[], 
  double new_coord[], long int &npoint, double h[], 
  double old_d[], double new_d[], double new_b[], 
  double volume[] )

{
  auto &ini = tn::current_run().init;
  long int idim=0, jdim=0, ixi=0, ieta=0, izeta=0, nxi=1, neta=1, nzeta=1,
    ipoint=0, npol=0, length=0, axisymmetric=-NO, npoint_per_dir=0,
    inol_xi=0, inol_eta=0, inol_zeta=0, nnol_xi=1, nnol_eta=1, nnol_zeta=1, 
    inol=0, istrain=0, indx=0, ldum=0, rule_lobatto=0, rule_reduced=0,
    npol_dir=0,
    integration_method=-GAUSS, integration_points=-MINIMAL;
  double detj=0., radius=0., fac=0., L1=0., L2=0., L3=0., L4=0.,
    reduced_iso=0.,
    iso[MPOINT], xi[MPOINT], 
    eta[MPOINT], zeta[MPOINT], weight_iso[MPOINT], 
    weight_xi[MPOINT], weight_eta[MPOINT], weight_zeta[MPOINT], 
    xj[MDIM*MDIM], h_xi[MNOL], p_xi[MNOL], 
    h_eta[MNOL], p_eta[MNOL], h_zeta[MNOL], p_zeta[MNOL], 
    p[MPOINT*MDIM*MNOL], 
    xj_inv[MPOINT*MDIM*MDIM], weight[MPOINT], coord_ip[MDIM];

  stress_recovery_gauss = 0;
  stress_recovery_lobatto = 0;
  stress_recovery_reduced_iso = 0.;
  lumped_hrz_active = 0;
  pol_method_used = 0;

  db_get_if_exists( GROUP_AXISYMMETRIC, element_group, &axisymmetric, ldum );

  if ( name==-TRIA3 ) {
    nnol = 3; 
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points, 
      ldum );
    if ( integration_points==-NORMAL ) integration_points = -MINIMAL;
    // C83 (F4 T6f, 2026-10-16): an axisymmetric tria3 keeps the -maximal
    // rule (3 points at the nodes) unless a node lies on the symmetry
    // axis (|r| < EPS_COORD), where the hoop term h/r of the nodal point
    // is infinite and its volume 2*PI*r*w*detj zero (NaN, as C71); that
    // element gets the 1-point centroid rule. Professional 02-08-2026
    // probes: the same per-element switch on the node radius (as C71 /
    // C80); default and -minimal 1 point in both codes. Before: every
    // axisymmetric tria3 was forced to 1 point (initial version, no
    // comment; the r=0 singularity is the only reason found).
    if ( axisymmetric==-YES && integration_points==-MAXIMAL ) {
      for ( inol=0; inol<nnol; inol++ ) {
        if ( scalar_dabs(new_coord[inol*ini.ndim+0])<EPS_COORD )
          integration_points = -MINIMAL;
      }
    }
    if      ( integration_points==-MINIMAL ) {
      npoint = 1;
      weight[0] = 1.;
      array_set( h, 1./3., 3 );
      pol_iso_used[0] = pol_iso_used[1] = 1./3.;
      p[0] =  1.;
      p[1] =  0.;
      p[2] = -1.;
      p[3] =  0.;
      p[4] =  1.;
      p[5] = -1.;
    }
    else if ( integration_points==-MAXIMAL ) {
      npoint = nnol;
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        weight[ipoint] = 1./npoint;
        // the nodal points: node 1 (1,0), node 2 (0,1), node 3 (0,0)
        pol_iso_used[ipoint*2+0] = ( ipoint==0 ) ? 1. : 0.;
        pol_iso_used[ipoint*2+1] = ( ipoint==1 ) ? 1. : 0.;
        p[ipoint*ini.ndim*nnol+0] =  1.;
        p[ipoint*ini.ndim*nnol+1] =  0.;
        p[ipoint*ini.ndim*nnol+2] = -1.;
        p[ipoint*ini.ndim*nnol+3] =  0.;
        p[ipoint*ini.ndim*nnol+4] =  1.;
        p[ipoint*ini.ndim*nnol+5] = -1.;
        for ( inol=0; inol<nnol; inol++ ) {
          if ( inol==ipoint )
            h[ipoint*nnol+inol] = 1.;
          else
            h[ipoint*nnol+inol] = 0.;
        }
      }
    }
    else
      db_error( GROUP_INTEGRATION_POINTS, element_group );
  }
  else if ( name==-TRIA6 ) {
    // C66 phase 2 (F4 T6f, 2026-10-16, owner decision): the manual 6.623
    // rule, measured identical on the Professional 02-08-2026 (point
    // coordinates element_intpnt_iso_coord = L1,L2 in this order):
    // default and -maximal the 7-point degree-5 rule (Hammer/Radon),
    // -minimal the 4-point degree-3 rule (centroid weight -27/48). Plane
    // and axisymmetric; every point is interior (r > 0), so an element
    // with a node on the axis keeps the rule (Professional: no switch,
    // unlike the tria3 nodal rule, C83). Before: a 6-point nodal rule
    // (corner weight 1e-6, mid-side 1/3) for every value and
    // axisymmetric tria6 refused.
    double s15 = sqrt( 15. );
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21., tc = (6.-s15)/21.,
      td = (9.+2.*s15)/21.;
    double tri7[7][3] = { {1./3.,1./3.,9./40.},
      {tb,ta,(155.+s15)/1200.}, {ta,tb,(155.+s15)/1200.},
      {ta,ta,(155.+s15)/1200.}, {td,tc,(155.-s15)/1200.},
      {tc,td,(155.-s15)/1200.}, {tc,tc,(155.-s15)/1200.} };
    double tri4[4][3] = { {1./3.,1./3.,-27./48.}, {0.6,0.2,25./48.},
      {0.2,0.6,25./48.}, {0.2,0.2,25./48.} };
    integration_points = -MAXIMAL;
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points, 
      ldum );
    if ( integration_points==-MINIMAL ) npoint = 4;
    else npoint = 7;
    stress_recovery_gauss = 1;
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
      if ( npoint==7 ) {
        L1 = tri7[ipoint][0]; L2 = tri7[ipoint][1];
        weight[ipoint] = tri7[ipoint][2];
      }
      else {
        L1 = tri4[ipoint][0]; L2 = tri4[ipoint][1];
        weight[ipoint] = tri4[ipoint][2];
      }
      tria6_shape( L1, L2, &h[ipoint*nnol], &p[ipoint*ini.ndim*nnol] );
      pol_iso_used[ipoint*2+0] = L1;
      pol_iso_used[ipoint*2+1] = L2;
    }
  }
  else if ( name==-PRISM6 ) {
    // 6-noded prism (wedge): triangular base (nodes 1-3) at z=0 and
    // triangular top (nodes 4-6) at z=1 of the REFERENCE cell: the
    // standard triangle (area coords L1,L2,L3, area 1/2) times
    // zeta in [0,1] (volume 1/2). Shape functions: N_i = (1-z)*L_i
    // for the base, z*L_i for the top.
    //
    // CONVERGENCE (2026-09-07, interface-vs-wedge/tet4 bug, sprint
    // dev/iface-tri3d): the OLD rule of this branch was broken in two
    // ways. (1) The 6 integration weights were 0.25 each (sum 1.5 = 3x
    // the reference volume 0.5) AND the volume[] assembly below fell
    // through to the hex8 branch (weight*8*detj, the cube volume 8), so
    // every volume integral of the wedge came out 24x the physical one
    // (8*1.5/0.5): the stiffness, the mass, the gravity loads and the
    // nodal forces on the triangular faces (measured: a single wedge
    // with the exact field u=-z, E=1, sigma=-1 gives nodal reactions
    // +-4 instead of the consistent +-A/3 = +-1/6). Zero-thickness
    // prism6 interfaces against -prism6/-tet4 neighbours therefore
    // converged to sigma_iface = -24 instead of -1 (minimal model
    // zw.dat; interface11 el4 = -13.74 vs Pro -1). Hex8 neighbours
    // were exact because the hex8 branch is correct. (2) The old
    // z-levels (z=0.5 and z=0.75, both in the upper half) do NOT
    // integrate the zeta direction: the wedge of interface11 is an
    // OBLIQUE prism (the cut pieces connect a z=0.6 face to the z=1
    // face) whose Jacobian varies with zeta, and the mis-integrated
    // stiffness bends the field away from u=-z (interface11 node_dof
    // of the cut plane: -0.626..-0.758 instead of -0.6, per-pair
    // sigma_iface -0.32..-0.88 instead of uniform -1).
    //
    // New rule: 3-point degree-2 triangle rule (weights 1/6, sum 1/2
    // = the triangle area) x 2-point Gauss in zeta in [0,1] (weights
    // 1/2), i.e. 6 points of weight 1/12 (sum 1/2 = the reference
    // volume). This is the layout the Professional integrates (its
    // element_intpnt_coord of the zw.dbs prism elements shows zeta =
    // 0.2113248654 / 0.7886751346 = 1/2 +- 1/(2*sqrt(3))). With
    // sum(weight) = 1/2 the volume[] branch below integrates
    // weight*detj (no extra factor), exactly like the PRISM15 branch.
    // Default -maximal (manual 6.623: -minimal is the default only for
    // bar2, tria3 and tet4), so only an explicit -minimal selects the
    // 2-point rule below.
    integration_points = -MAXIMAL;
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points,
      ldum );
    nnol = 6;
    npoint = 6;   // 2 Gauss zeta-levels x 3 area points
    // C76 (F4 T6f, 2026-10-16): -minimal = 2 points, the triangle centroid
    // (1/3,1/3) at the same two Gauss levels in zeta, weight 1/4 each (sum
    // 1/2), the rule of the Professional 02-08-2026 (element_intpnt_iso_
    // coord; its nodal displacements of a 20x2x2 cantilever equal a
    // 2-point FE model to 1.5e-13). One spurious mode per element (7 zero
    // eigenvalues), restrained by any connected mesh tried; passes the
    // patch test and halves the bending error of the 6-point rule (tip
    // load Timoshenko, 20x2x2: -7.1 % vs -13.1 %). Before, the record was
    // read but ignored. Recovery: sum_g h_n(g) sig_g / sum_g h_n(g)
    // (miscel.cc, recovery kind 4). The default, -normal and -maximal keep
    // the interior 6-point rule (C75, deliberate divergence).
    if ( integration_points==-MINIMAL ) {
      double zeta_pt[2] = { 0.5 - 0.5/sqrt(3.), 0.5 + 0.5/sqrt(3.) };
      npoint = 2;
      stress_recovery_gauss = 1;
      L1 = 1./3.; L2 = 1./3.; L3 = 1./3.;
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        double zbase = 1.-zeta_pt[ipoint], ztop = zeta_pt[ipoint];
        weight[ipoint] = 0.25;
        // zeta printed on [-1,1], the Professional convention
        pol_iso_used[ipoint*3+0] = L1;
        pol_iso_used[ipoint*3+1] = L2;
        pol_iso_used[ipoint*3+2] = 2.*ztop - 1.;
        h[ipoint*nnol+0] = zbase*L1;
        h[ipoint*nnol+1] = zbase*L2;
        h[ipoint*nnol+2] = zbase*L3;
        h[ipoint*nnol+3] = ztop*L1;
        h[ipoint*nnol+4] = ztop*L2;
        h[ipoint*nnol+5] = ztop*L3;
        p[ipoint*ini.ndim*nnol+0*nnol+0] = zbase;
        p[ipoint*ini.ndim*nnol+0*nnol+1] = 0.;
        p[ipoint*ini.ndim*nnol+0*nnol+2] = -zbase;
        p[ipoint*ini.ndim*nnol+0*nnol+3] = ztop;
        p[ipoint*ini.ndim*nnol+0*nnol+4] = 0.;
        p[ipoint*ini.ndim*nnol+0*nnol+5] = -ztop;
        p[ipoint*ini.ndim*nnol+1*nnol+0] = 0.;
        p[ipoint*ini.ndim*nnol+1*nnol+1] = zbase;
        p[ipoint*ini.ndim*nnol+1*nnol+2] = -zbase;
        p[ipoint*ini.ndim*nnol+1*nnol+3] = 0.;
        p[ipoint*ini.ndim*nnol+1*nnol+4] = ztop;
        p[ipoint*ini.ndim*nnol+1*nnol+5] = -ztop;
        p[ipoint*ini.ndim*nnol+2*nnol+0] = -L1;
        p[ipoint*ini.ndim*nnol+2*nnol+1] = -L2;
        p[ipoint*ini.ndim*nnol+2*nnol+2] = -L3;
        p[ipoint*ini.ndim*nnol+2*nnol+3] =  L1;
        p[ipoint*ini.ndim*nnol+2*nnol+4] =  L2;
        p[ipoint*ini.ndim*nnol+2*nnol+5] =  L3;
      }
    }
    else {
      // Gauss-Legendre 2 points mapped to zeta in [0,1]
      double zeta_pt[2], zeta_w[2];
      zeta_pt[0] = 0.5 - 0.5/sqrt(3.);   // 0.211324865405187
      zeta_pt[1] = 0.5 + 0.5/sqrt(3.);   // 0.788675134594813
      zeta_w[0] = 0.5; zeta_w[1] = 0.5;
      // degree-2 triangle rule: (2/3,1/6,1/6) permutations, weights 1/6
      double tri_L1[3] = { 2./3., 1./6., 1./6. };
      double tri_L2[3] = { 1./6., 2./3., 1./6. };
      double tri_w[3]  = { 1./6., 1./6., 1./6. };
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        long int iz = ipoint/3, it = ipoint%3;
        double zz = zeta_pt[iz];
        L1 = tri_L1[it]; L2 = tri_L2[it]; L3 = 1. - L1 - L2;
        weight[ipoint] = zeta_w[iz]*tri_w[it]; // 1/12 each, sum 1/2
        double zbase = 1.-zz, ztop = zz;
        pol_iso_used[ipoint*3+0] = L1;
        pol_iso_used[ipoint*3+1] = L2;
        pol_iso_used[ipoint*3+2] = 2.*zz - 1.;
        // shape functions at zz: (1-z)*L on the base, z*L on the top
        h[ipoint*nnol+0] = zbase*L1;
        h[ipoint*nnol+1] = zbase*L2;
        h[ipoint*nnol+2] = zbase*L3;
        h[ipoint*nnol+3] = ztop*L1;
        h[ipoint*nnol+4] = ztop*L2;
        h[ipoint*nnol+5] = ztop*L3;
        // derivatives d/d(L1) (x-direction of the reference triangle):
        // base d/dxi of (1-z)*L1 = (1-z), etc.; top = z
        p[ipoint*ini.ndim*nnol+0*nnol+0] = zbase;
        p[ipoint*ini.ndim*nnol+0*nnol+1] = 0.;
        p[ipoint*ini.ndim*nnol+0*nnol+2] = -zbase;
        p[ipoint*ini.ndim*nnol+0*nnol+3] = ztop;
        p[ipoint*ini.ndim*nnol+0*nnol+4] = 0.;
        p[ipoint*ini.ndim*nnol+0*nnol+5] = -ztop;
        // derivatives d/d(L2) (y-direction of the reference triangle)
        p[ipoint*ini.ndim*nnol+1*nnol+0] = 0.;
        p[ipoint*ini.ndim*nnol+1*nnol+1] = zbase;
        p[ipoint*ini.ndim*nnol+1*nnol+2] = -zbase;
        p[ipoint*ini.ndim*nnol+1*nnol+3] = 0.;
        p[ipoint*ini.ndim*nnol+1*nnol+4] = ztop;
        p[ipoint*ini.ndim*nnol+1*nnol+5] = -ztop;
        // derivatives d/d(zeta): d/dz of (1-z)*L = -L (base), z*L = +L
        p[ipoint*ini.ndim*nnol+2*nnol+0] = -L1;
        p[ipoint*ini.ndim*nnol+2*nnol+1] = -L2;
        p[ipoint*ini.ndim*nnol+2*nnol+2] = -L3;
        p[ipoint*ini.ndim*nnol+2*nnol+3] =  L1;
        p[ipoint*ini.ndim*nnol+2*nnol+4] =  L2;
        p[ipoint*ini.ndim*nnol+2*nnol+5] =  L3;
      }
    }
  }
  else if ( name==-PRISM15 ) {
    // 15-node serendipity quadratic prism (wedge). Node order (verified
    // against the Professional .dbs of the corpus prism15.dat):
    //   1-3  base triangle corners (area coords L1,L2,L3), zeta=-1
    //   4-6  top triangle corners (L1,L2,L3), zeta=+1
    //   7-9  mid nodes of the vertical edges above corners 1-3, zeta=0
    //   10-12 base triangle edge mids (1-2),(2-3),(3-1), zeta=-1
    //   13-15 top triangle edge mids (1-2),(2-3),(3-1), zeta=+1
    // with L3 = 1-L1-L2 and zeta in [-1,1] (z_phys = (1+zeta)/2 for a
    // unit-height prism). In-plane interpolation is the quadratic
    // 6-node triangle; along z the interpolation is quadratic Lagrange
    // on the vertical edges (serendipity: the zeta^2 vertical-mid term
    // corrects the corner/mid functions, there are no mid nodes on the
    // rectangular side faces - that would be the 18-node prism).
    //   corner base/top:  N = L_i (1-/+zeta) (2L_i - 2 -/+ zeta)/2
    //   vertical mid:     N = L_i (1-zeta^2)
    //   base edge mid:    N = 2 L_i L_j (1-zeta)   (i,j the edge corners)
    //   top edge mid:     N = 2 L_i L_j (1+zeta)
    // Integration rule (matches the Professional, measured from its
    // element_intpnt_coord): 3-point Gauss in zeta x the 7-point
    // degree-5 triangle rule (Dunavant) = 21 points. The shape
    // functions and rule reproduce the Professional element_intpnt_h,
    // element_intpnt_coord and element_intpnt_dof of every point (C67,
    // 2026-10-16, 16 distorted prisms; the earlier check had missed two
    // wrong triangle points, see tri_pt below). The natural-domain measure
    // (triangle area 1/2 x zeta in [-1,1]) is 1, so volume[] uses the
    // plain weight*detj factor (see the volume chain below).
    nnol = 15;
    npoint = 21;
    // C67 (F4 T6f, 2026-10-16): recovered with the Professional physical
    // linear fit (miscel.cc, kind 1), a dense operator, so the materi()
    // stress block visits every (node, point) pair. The Professional
    // -minimal rule (2 zeta levels x the 4-point triangle rule with the
    // negative centroid weight) gives an indefinite stiffness (3 negative
    // eigenvalues on a distorted prism15) and is not implemented (BACKLOG
    // C82, owner decision pending): the GNU keeps 21 points for every
    // group_integration_points value.
    stress_recovery_gauss = 1;
    {
      double sqrt15 = sqrt( 15. );
      double zeta_pt[3] = { -sqrt(0.6), 0., sqrt(0.6) };
      double zeta_w[3]  = { 5./9., 8./9., 5./9. };
      double a = (6.+sqrt15)/21., b = (9.-2.*sqrt15)/21.;
      double c = (6.-sqrt15)/21., d = (9.+2.*sqrt15)/21.;
      // C67 (F4 T6f, 2026-10-16): the permutations of (a,a,b) and
      // (c,c,d). The former table had (b,b) and (d,d) instead of (a,a)
      // and (c,c): (d,d) lies OUTSIDE the triangle (L3 = -0.59) and the
      // rule was not even exact for linear integrands (monomial error
      // 0.025; corrected table exact to degree 5, 3e-17). Point order of
      // the Professional 02-08-2026 element_intpnt_iso_coord.
      double tri_pt[7][2] = { {1./3.,1./3.}, {b,a}, {a,b}, {a,a},
        {d,c}, {c,d}, {c,c} };
      double tri_w[7] = { 9./80., (155.+sqrt15)/2400., (155.+sqrt15)/2400.,
        (155.+sqrt15)/2400., (155.-sqrt15)/2400., (155.-sqrt15)/2400.,
        (155.-sqrt15)/2400. };
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        double zz = zeta_pt[ipoint/7];
        L1 = tri_pt[ipoint%7][0];
        L2 = tri_pt[ipoint%7][1];
        L3 = 1. - L1 - L2;
        weight[ipoint] = tri_w[ipoint%7]*zeta_w[ipoint/7];
        pol_iso_used[ipoint*3+0] = L1;
        pol_iso_used[ipoint*3+1] = L2;
        pol_iso_used[ipoint*3+2] = zz;
        for ( inol=0; inol<nnol; inol++ )
          h[ipoint*nnol+inol] = 0.;
        array_set( &p[ipoint*ini.ndim*nnol], 0., ini.ndim*nnol );
        // base corners (inol 0-2): N = L_i (1-zz) (2L_i-2-zz) / 2
        if ( true ) {
          double Lk[3] = { L1, L2, L3 };
          for ( long int k=0; k<3; k++ ) {
            long int i = k;
            double f = 0.5*(1.-zz)*(2.*Lk[k]-2.-zz);
            double g = 0.5*(1.-zz)*(4.*Lk[k]-2.-zz);
            double dh = 0.5*Lk[k]*(1.-2.*Lk[k]+2.*zz);
            h[ipoint*nnol+i] = Lk[k]*f;
            if ( k==0 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = g;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = 0.;
            }
            else if ( k==1 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = 0.;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = g;
            }
            else {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = -g;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = -g;
            }
            p[ipoint*ini.ndim*nnol+2*nnol+i] = dh;
          }
        }
        // top corners (inol 3-5): N = L_i (1+zz) (2L_i-2+zz) / 2
        if ( true ) {
          double Lk[3] = { L1, L2, L3 };
          for ( long int k=0; k<3; k++ ) {
            long int i = 3+k;
            double f = 0.5*(1.+zz)*(2.*Lk[k]-2.+zz);
            double g = 0.5*(1.+zz)*(4.*Lk[k]-2.+zz);
            double dh = 0.5*Lk[k]*(2.*Lk[k]-1.+2.*zz);
            h[ipoint*nnol+i] = Lk[k]*f;
            if ( k==0 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = g;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = 0.;
            }
            else if ( k==1 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = 0.;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = g;
            }
            else {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = -g;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = -g;
            }
            p[ipoint*ini.ndim*nnol+2*nnol+i] = dh;
          }
        }
        // vertical edge mids (inol 6-8): N = L_i (1-zz^2)
        if ( true ) {
          double Lk[3] = { L1, L2, L3 };
          for ( long int k=0; k<3; k++ ) {
            long int i = 6+k;
            h[ipoint*nnol+i] = Lk[k]*(1.-zz*zz);
            if ( k==0 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = 1.-zz*zz;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = 0.;
            }
            else if ( k==1 ) {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = 0.;
              p[ipoint*ini.ndim*nnol+1*nnol+i] = 1.-zz*zz;
            }
            else {
              p[ipoint*ini.ndim*nnol+0*nnol+i] = -(1.-zz*zz);
              p[ipoint*ini.ndim*nnol+1*nnol+i] = -(1.-zz*zz);
            }
            p[ipoint*ini.ndim*nnol+2*nnol+i] = -2.*zz*Lk[k];
          }
        }
        // base triangle edge mids (inol 9-11): edges (1,2),(2,3),(3,1)
        h[ipoint*nnol+9] = 2.*L1*L2*(1.-zz);
        p[ipoint*ini.ndim*nnol+0*nnol+9] = 2.*L2*(1.-zz);
        p[ipoint*ini.ndim*nnol+1*nnol+9] = 2.*L1*(1.-zz);
        p[ipoint*ini.ndim*nnol+2*nnol+9] = -2.*L1*L2;
        h[ipoint*nnol+10] = 2.*L2*L3*(1.-zz);
        p[ipoint*ini.ndim*nnol+0*nnol+10] = -2.*L2*(1.-zz);
        p[ipoint*ini.ndim*nnol+1*nnol+10] = 2.*(L3-L2)*(1.-zz);
        p[ipoint*ini.ndim*nnol+2*nnol+10] = -2.*L2*L3;
        h[ipoint*nnol+11] = 2.*L3*L1*(1.-zz);
        p[ipoint*ini.ndim*nnol+0*nnol+11] = 2.*(L3-L1)*(1.-zz);
        p[ipoint*ini.ndim*nnol+1*nnol+11] = -2.*L1*(1.-zz);
        p[ipoint*ini.ndim*nnol+2*nnol+11] = -2.*L3*L1;
        // top triangle edge mids (inol 12-14): edges (1,2),(2,3),(3,1)
        h[ipoint*nnol+12] = 2.*L1*L2*(1.+zz);
        p[ipoint*ini.ndim*nnol+0*nnol+12] = 2.*L2*(1.+zz);
        p[ipoint*ini.ndim*nnol+1*nnol+12] = 2.*L1*(1.+zz);
        p[ipoint*ini.ndim*nnol+2*nnol+12] = 2.*L1*L2;
        h[ipoint*nnol+13] = 2.*L2*L3*(1.+zz);
        p[ipoint*ini.ndim*nnol+0*nnol+13] = -2.*L2*(1.+zz);
        p[ipoint*ini.ndim*nnol+1*nnol+13] = 2.*(L3-L2)*(1.+zz);
        p[ipoint*ini.ndim*nnol+2*nnol+13] = 2.*L2*L3;
        h[ipoint*nnol+14] = 2.*L3*L1*(1.+zz);
        p[ipoint*ini.ndim*nnol+0*nnol+14] = 2.*(L3-L1)*(1.+zz);
        p[ipoint*ini.ndim*nnol+1*nnol+14] = -2.*L1*(1.+zz);
        p[ipoint*ini.ndim*nnol+2*nnol+14] = 2.*L3*L1;
      }
    }
  }
  else if ( name==-PRISM18 ) {
    // 18-node quadratic prism (F5 T4 U9b): shape functions prism18_shape()
    // (tria6 x 3-node line). Rule of the Professional 02-08-2026 default
    // and -maximal (element_intpnt_iso_coord, method 0): the 7-point tria6
    // rule (manual 6.622, point order of the TRIA6 branch) x 3 Gauss levels
    // in zeta, triangle fastest = 21 points, the layout of the PRISM15
    // branch. Its -minimal rule (the 4-point tria6 rule with the -27/48
    // centroid weight x 2 Gauss levels, 8 points) is the one C82 rejected
    // for the prism15 (indefinite stiffness): the GNU keeps the 21 points
    // for every group_integration_points value (DIVERGENCES PRISM18-MINIMAL).
    // group_integration_method is not read (manual 6.620: bars, quads and
    // hexes; the Professional also ignores it). Natural-domain measure 1
    // (triangle 1/2 x zeta 2): volume[] = weight*detj.
    double s15 = sqrt( 15. );
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21., tc = (6.-s15)/21.,
      td = (9.+2.*s15)/21.;
    double tri7[7][3] = { {1./3.,1./3.,9./40.},
      {tb,ta,(155.+s15)/1200.}, {ta,tb,(155.+s15)/1200.},
      {ta,ta,(155.+s15)/1200.}, {td,tc,(155.-s15)/1200.},
      {tc,td,(155.-s15)/1200.}, {tc,tc,(155.-s15)/1200.} };
    double zeta_pt[3] = { -sqrt(0.6), 0., sqrt(0.6) };
    double zeta_w[3]  = { 5./9., 8./9., 5./9. };
    nnol = 18;
    npoint = 21;
    stress_recovery_gauss = 1;
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
      L1 = tri7[ipoint%7][0];
      L2 = tri7[ipoint%7][1];
      // tria6 weights sum to 1, the triangle area is 1/2
      weight[ipoint] = 0.5*tri7[ipoint%7][2]*zeta_w[ipoint/7];
      pol_iso_used[ipoint*3+0] = L1;
      pol_iso_used[ipoint*3+1] = L2;
      pol_iso_used[ipoint*3+2] = zeta_pt[ipoint/7];
      prism18_shape( L1, L2, zeta_pt[ipoint/7], &h[ipoint*nnol],
        &p[ipoint*ini.ndim*nnol] );
    }
  }
  else if ( name==-PRISM12 ) {
    // 12-node prism (F5 T4 U9c): shape functions prism12_shape() (tria6 x
    // 2-node line). Manual 6.623: the seven-point tria6 scheme for
    // -maximal, and as many Gauss points as nodes in the zeta direction
    // (2): 14 points, triangle fastest (point order of the PRISM18 branch).
    // The Professional 02-08-2026 stops on its default / -maximal rule
    // ("element_intpnt_iso_coord", DIVERGENCES PRISM12-DEFAULT). Its
    // -minimal rule (the 4-point tria6 rule with the -27/48 centroid weight
    // x 2 Gauss levels) gives an indefinite stiffness (a fixed-base prism of
    // height 0.2 stops in pardiso): the C82 / C132 rule applies and the GNU
    // keeps the 14 points for every group_integration_points value
    // (DIVERGENCES PRISM12-MINIMAL). group_integration_method is not read
    // (as the prism18; the Professional ignores -lobatto too). The element
    // is 3D only. Natural-domain measure 1: volume[] = weight*detj.
    if ( ini.ndim!=3 ) db_error( ELEMENT, element );
    double s15 = sqrt( 15. );
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21., tc = (6.-s15)/21.,
      td = (9.+2.*s15)/21.;
    double tri7[7][3] = { {1./3.,1./3.,9./40.},
      {tb,ta,(155.+s15)/1200.}, {ta,tb,(155.+s15)/1200.},
      {ta,ta,(155.+s15)/1200.}, {td,tc,(155.-s15)/1200.},
      {tc,td,(155.-s15)/1200.}, {tc,tc,(155.-s15)/1200.} };
    double zeta_pt[2] = { -1./sqrt(3.), 1./sqrt(3.) };
    nnol = 12;
    npoint = 14;
    stress_recovery_gauss = 1;
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
      L1 = tri7[ipoint%7][0];
      L2 = tri7[ipoint%7][1];
      // tria6 weights sum to 1, the triangle area is 1/2, Gauss weights 1
      weight[ipoint] = 0.5*tri7[ipoint%7][2];
      pol_iso_used[ipoint*3+0] = L1;
      pol_iso_used[ipoint*3+1] = L2;
      pol_iso_used[ipoint*3+2] = zeta_pt[ipoint/7];
      prism12_shape( L1, L2, zeta_pt[ipoint/7], &h[ipoint*nnol],
        &p[ipoint*ini.ndim*nnol] );
    }
  }
  else if ( name==-TET4 ) {
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points, 
      ldum );
    if ( axisymmetric==-YES ) integration_points = -MINIMAL;
    if ( integration_points==-NORMAL ) integration_points = -MINIMAL;
    nnol = 4; 
    if ( integration_points==-MINIMAL ) {
      npoint = 1; weight[0] = 1.;
      array_set( h, 1./4., 4 );
      array_set( pol_iso_used, 0.25, 3 );
      p[0]  =  1.;
      p[1]  =  0.;
      p[2]  =  0.;
      p[3]  = -1.;
      p[4]  =  0.;
      p[5]  =  0.;
      p[6]  =  1.;
      p[7]  = -1.;
      p[8]  =  0.;
      p[9]  =  1.;
      p[10] =  0.;
      p[11] = -1.;
    }
    else if ( integration_points==-MAXIMAL ) {
      // C67 (F4 T6f, 2026-10-16): manual 6.623 "a five-point integration
      // scheme will be used with -maximal integration", and so does the
      // Professional 02-08-2026 (element_intpnt_iso_coord: the tet10
      // Keast points, centroid weight -4/5 and (1/2,1/6,1/6,1/6) 9/20).
      // Before: 4 points at the nodes. The tet4 strain is constant, so a
      // linear material gives the same stiffness and the same lumped
      // masses (sum_g h w = 1/4 per node); the recovery is the physical
      // linear fit (miscel.cc, kind 1). Coordinates as the tet10 branch:
      // xi = L1 (node 0), eta = L2 (node 2), zeta = L3 (node 1).
      npoint = 5;
      stress_recovery_gauss = 1;
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        if ( ipoint==0 ) {
          L1 = L2 = L3 = 0.25;
          weight[ipoint] = -4./5.;
        }
        else {
          L1 = ( ipoint==1 ) ? 0.5 : 1./6.;
          L3 = ( ipoint==2 ) ? 0.5 : 1./6.;
          L2 = ( ipoint==3 ) ? 0.5 : 1./6.;
          weight[ipoint] = 9./20.;
        }
        // iso coordinates in the Professional convention (coordinate k
        // = h of corner k, as its tet4 and tet10 records): (L1, L3, L2)
        // here, because this branch puts L3 on node 1 and L2 on node 2.
        // Point k+1 (k = 1..3) has 1/2 on corner k: the Professional
        // point order (F5 T2, owner decision 2026-11-02; points 3 and 4
        // were swapped before, TET4-MAX-ORDER).
        pol_iso_used[ipoint*3+0] = L1;
        pol_iso_used[ipoint*3+1] = L3;
        pol_iso_used[ipoint*3+2] = L2;
        h[ipoint*nnol+0] = L1;
        h[ipoint*nnol+1] = L3;
        h[ipoint*nnol+2] = L2;
        h[ipoint*nnol+3] = 1. - L1 - L2 - L3;
        p[ipoint*ini.ndim*nnol+0]  =  1.;
        p[ipoint*ini.ndim*nnol+1]  =  0.;
        p[ipoint*ini.ndim*nnol+2]  =  0.;
        p[ipoint*ini.ndim*nnol+3]  = -1.;
        p[ipoint*ini.ndim*nnol+4]  =  0.;
        p[ipoint*ini.ndim*nnol+5]  =  0.;
        p[ipoint*ini.ndim*nnol+6]  =  1.;
        p[ipoint*ini.ndim*nnol+7]  = -1.;
        p[ipoint*ini.ndim*nnol+8]  =  0.;
        p[ipoint*ini.ndim*nnol+9]  =  1.;
        p[ipoint*ini.ndim*nnol+10] =  0.;
        p[ipoint*ini.ndim*nnol+11] = -1.;
      }
    }
    else
      db_error( GROUP_INTEGRATION_POINTS, element_group );
  }
  else if ( name==-TET10 ) {
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points, 
      ldum );
    // C31 (F4 T4, 2026-10-09): Keast 5-point rule (degree 3), the rule of
    // the Professional 02-08-2026: the centroid with weight -4/5 and the
    // four points (1/2,1/6,1/6,1/6) with weight 9/20 (normalised to a
    // total of 1, as every rule here). It integrates the quadratic
    // stiffness and the consistent body load (corner -V/20, mid-edge V/5)
    // exactly. The former nodal rule (corners ~0, mid-edges 1/6) was exact
    // only for linear integrands (tet10_2 under gravity: sigzz -0.894
    // instead of -1). Its companions: the nodal stress recovery is the
    // Professional linear least-squares fit (sri_stress_recovery_weight,
    // miscel.cc) and the lumped inertia/capacity of the principal dofs
    // uses the positive HRZ masses (general.cc), not h.
    npoint = 5;
    stress_recovery_gauss = 1;
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
      if ( ipoint==0 ) {
        L1 = 0.25;
        L2 = 0.25;
        L3 = 0.25;
        weight[ipoint] = -4./5.;
      }
      else {
        L1 = ( ipoint==1 ) ? 0.5 : 1./6.;
        L2 = ( ipoint==2 ) ? 0.5 : 1./6.;
        L3 = ( ipoint==3 ) ? 0.5 : 1./6.;
        weight[ipoint] = 9./20.;
      }
      L4 = 1. - L1 - L2 - L3;
      pol_iso_used[ipoint*3+0] = L1;
      pol_iso_used[ipoint*3+1] = L2;
      pol_iso_used[ipoint*3+2] = L3;

      h[ipoint*nnol+0] = (2.*L1-1.)*L1;
      h[ipoint*nnol+1] = 4.*L1*L2;
      h[ipoint*nnol+2] = (2.*L2-1.)*L2;
      h[ipoint*nnol+3] = 4.*L3*L1;
      h[ipoint*nnol+4] = 4.*L2*L3;
      h[ipoint*nnol+5] = (2.*L3-1.)*L3;
      h[ipoint*nnol+6] = 4.*L1*L4;
      h[ipoint*nnol+7] = 4.*L2*L4;
      h[ipoint*nnol+8] = 4.*L3*L4;
      h[ipoint*nnol+9] = (2.*L4-1.)*L4;

      p[ipoint*ini.ndim*nnol+0*nnol+0] = 2.*L1 + (2.*L1-1.);
      p[ipoint*ini.ndim*nnol+0*nnol+1] = 4.*L2;  
      p[ipoint*ini.ndim*nnol+0*nnol+2] = 0.;
      p[ipoint*ini.ndim*nnol+0*nnol+3] = 4.*L3;
      p[ipoint*ini.ndim*nnol+0*nnol+4] = 0.;
      p[ipoint*ini.ndim*nnol+0*nnol+5] = 0.;
      p[ipoint*ini.ndim*nnol+0*nnol+6] = 4.*L4 + 4.*L1*-1.;
      p[ipoint*ini.ndim*nnol+0*nnol+7] = 4.*L2*-1.;
      p[ipoint*ini.ndim*nnol+0*nnol+8] = 4.*L3*-1.;
      p[ipoint*ini.ndim*nnol+0*nnol+9] = 2.*-1.*L4 + (2.*L4-1.)*-1.;

      p[ipoint*ini.ndim*nnol+1*nnol+0] = 0.;
      p[ipoint*ini.ndim*nnol+1*nnol+1] = 4.*L1;
      p[ipoint*ini.ndim*nnol+1*nnol+2] = 2.*L2 + (2.*L2-1.);
      p[ipoint*ini.ndim*nnol+1*nnol+3] = 0.;
      p[ipoint*ini.ndim*nnol+1*nnol+4] = 4.*L3;
      p[ipoint*ini.ndim*nnol+1*nnol+5] = 0.;
      p[ipoint*ini.ndim*nnol+1*nnol+6] = 4.*L1*-1.;
      p[ipoint*ini.ndim*nnol+1*nnol+7] = 4.*L4 + 4.*L2*-1.;
      p[ipoint*ini.ndim*nnol+1*nnol+8] = 4.*L3*-1.;
      p[ipoint*ini.ndim*nnol+1*nnol+9] = 2.*-1.*L4 + (2.*L4-1.)*-1.;

      p[ipoint*ini.ndim*nnol+2*nnol+0] = 0.;
      p[ipoint*ini.ndim*nnol+2*nnol+1] = 0.;
      p[ipoint*ini.ndim*nnol+2*nnol+2] = 0.;
      p[ipoint*ini.ndim*nnol+2*nnol+3] = 4.*L1;
      p[ipoint*ini.ndim*nnol+2*nnol+4] = 4.*L2;
      p[ipoint*ini.ndim*nnol+2*nnol+5] = 2.*L3 + (2.*L3-1.);
      p[ipoint*ini.ndim*nnol+2*nnol+6] = 4.*L1*-1.;
      p[ipoint*ini.ndim*nnol+2*nnol+7] = 4.*L2*-1.;
      p[ipoint*ini.ndim*nnol+2*nnol+8] = 4.*L4 + 4.*L3*-1.;
      p[ipoint*ini.ndim*nnol+2*nnol+9] = 2.*-1.*L4 + (2.*L4-1.)*-1.;

    }
  }
  else {
    if      ( name==-BAR2 || name==-QUAD4  || name==-HEX8   ) npol = 2;
    else if ( name==-BAR3 || name==-QUAD9  || name==-HEX27  ) npol = 3;
    else if ( name==-BAR4 || name==-QUAD16 || name==-HEX64  ) npol = 4;
    // continuum quad6 (manual 6.413, 2 sides of 3 nodes): the Lagrange
    // tensor element quadratic in xi and linear in eta, node order xi
    // fastest (Professional 02-08-2026, element_intpnt_h). An interface
    // quad6 never reaches pol() (elem.cc dispatches on GROUP_INTERFACE).
    else if ( name==-QUAD6 && ini.ndim==2 ) npol = 3;
    else db_error( ELEMENT, element );
    if ( ini.ndim>=1 ) nnol_xi = npol;
    if ( ini.ndim>=2 ) nnol_eta = ( name==-QUAD6 ) ? 2 : npol;
    if ( ini.ndim==3 ) nnol_zeta = npol;
    nnol = nnol_xi * nnol_eta * nnol_zeta;
    if ( name==-BAR2 )
      integration_points = -MINIMAL;
    else
      integration_points = -MAXIMAL;
    // K20 (F4 T4, 2026-10-09): no forced 1-point rule for axisymmetric
    // materi_velocity and no refusal of the quadratic elements. The
    // Professional 02-08-2026 integrates the axisymmetric quad4 with 2x2
    // and the quad9 with 3x3 Gauss (the default rule below); the 1-point
    // rule made the hoop term element-constant (axisym2 ring 1.000e-3 vs
    // analytic/Pro 1.0498e-3) and left the quad4 hourglass modes free.
    db_get_if_exists( GROUP_INTEGRATION_POINTS, element_group, &integration_points, 
      ldum );
    db_get_if_exists( GROUP_INTEGRATION_METHOD, element_group, &integration_method, 
      ldum );
    // group_element_selective_reduced_integration (SRI, Hughes): for the
    // bilinear quad4 and the trilinear hex8 with the keyword active the
    // FULL rule becomes the classic Gauss rule (2x2 / 2x2x2; the
    // codebase default is the Lobatto rule at the element corners,
    // which over-integrates the quadratic bending energy and caps a
    // shear-only SRI at ~0.35x of the exact section moment; measured).
    // The shear terms are handled in materi(): D is split into D_norm
    // (integrated here with this full rule) and D_shear (integrated
    // with 1 Gauss point at the centroid).
    if ( sri_active( element, element_group, name, nnol ) )
      integration_method = -GAUSS;
    if ( integration_points==-NORMAL ) integration_points = -MAXIMAL;
    if ( integration_method==-REDUCED )
      reduced_iso = 1. / integration_reduced_factor( element_group );
    build_rule:
    rule_lobatto = 0;
    rule_reduced = 0;
    npoint = 1;
    for ( idim=0; idim<MDIM; idim++ ) {
      npol_dir = ( name==-QUAD6 && idim==1 ) ? 2 : npol;
      if ( idim>ini.ndim-1 )
        npoint_per_dir = 1;
      else if ( integration_points==-MINIMAL ) 
        npoint_per_dir = npol_dir - 1;
      else if ( integration_points==-MAXIMAL ) 
        npoint_per_dir = npol_dir;
      else
        db_error( GROUP_INTEGRATION_POINTS, element_group );
      npoint *= npoint_per_dir;
      if      ( integration_method==-GAUSS ) {
        integration_gauss( npoint_per_dir, iso, weight_iso );
        stress_recovery_gauss = 1;
      }
      else if ( integration_method==-LOBATTO ) {
        integration_lobatto( npoint_per_dir, iso, weight_iso );
        stress_recovery_gauss = 0;
        rule_lobatto = 1;
      }
      else if ( integration_method==-REDUCED && npol==2 &&
                npoint_per_dir==2 && ( name==-QUAD4 || name==-HEX8 ) ) {
        // C80 (F4 T6f, 2026-10-16): the quad4/hex8 -reduced rule of the
        // Professional 02-08-2026 (135 probes, residual <= 2e-13): 2 points
        // per direction at iso +-1/f with equal weights (1 each on
        // [-1,1]^n, i.e. 1/2 here). Every other -reduced case falls to
        // the branches below: 1 point (bar2 default, quad4/hex8 -minimal)
        // = Gauss; npol points (bar2 -maximal, bar3/quad9/hex27 default)
        // = Lobatto, factor ignored; bar3/quad9/hex27 -minimal = Gauss.
        iso[0] = -reduced_iso;
        iso[1] =  reduced_iso;
        weight_iso[0] = 0.5;
        weight_iso[1] = 0.5;
        stress_recovery_gauss = 1;
        rule_reduced = 1;
      }
      else if ( npoint_per_dir<npol_dir ) {
        integration_gauss( npoint_per_dir, iso, weight_iso );
        stress_recovery_gauss = 1;
      }
      else {
        integration_lobatto( npoint_per_dir, iso, weight_iso );
        stress_recovery_gauss = 0;
        rule_lobatto = 1;
      }
      if ( idim==0 ) {
        nxi = npoint_per_dir;
        array_move( iso, xi, nxi );
        array_move( weight_iso, weight_xi, nxi );
      }
      else if ( idim==1 ) {
        neta = npoint_per_dir;
        array_move( iso, eta, neta );
        array_move( weight_iso, weight_eta, neta );
      }
      else {
        assert( idim==2 );
        nzeta = npoint_per_dir;
        array_move( iso, zeta, nzeta );
        array_move( weight_iso, weight_zeta, nzeta );
      }
    }
    // C79 (F4 T6f, 2026-10-13): the Lobatto rules. With npol points per
    // direction (-maximal) they sit at the nodes and the Professional
    // 02-08-2026 takes the point value per element; with fewer (-minimal)
    // the quad9/hex27 points are the corners only and the Professional
    // fits them like its 2x2 Gauss rule (dense operator, so the materi()
    // stress block must visit the h=0 nodes too: stress_recovery_gauss).
    stress_recovery_lobatto = rule_lobatto;
    if ( rule_lobatto ) stress_recovery_gauss = ( nxi<npol ) ? 1 : 0;
    // C80: every -reduced rule of the quad and hex elements is recovered
    // by the Professional with the physical linear fit 1,x,y(,z) at its
    // points (kind 1, miscel.cc), the 3x3(x3) Lobatto points of the
    // quad9/hex27 included (unlike -lobatto: the point value). C67
    // (2026-10-16): the same for the bars (bar2 -maximal, bar3, bar4) and
    // the quad16 (Professional 02-08-2026, every node of distorted
    // probes); for the bar2 the two points are the end nodes, where the
    // fit equals the point value.
    if ( integration_method==-REDUCED && rule_lobatto )
      stress_recovery_gauss = 1;
    stress_recovery_reduced_iso = rule_reduced ? reduced_iso : 0.;
    pol_method_used = integration_method;
    if ( npoint>MPOINT ) {
      tn::out() << "\nError: too many int. points in element " << element << ".\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    for ( izeta=0; izeta<nzeta; izeta++ ) {
      interpolation_polynomial( zeta[izeta], nnol_zeta, h_zeta, p_zeta );
      for ( ieta=0; ieta<neta; ieta++ ) {
        interpolation_polynomial( eta[ieta], nnol_eta, h_eta, p_eta );
        for ( ixi=0; ixi<nxi; ixi++ ) {
          interpolation_polynomial( xi[ixi], nnol_xi, h_xi, p_xi );
          inol = 0;
          ipoint = izeta*neta*nxi + ieta*nxi + ixi;
          weight[ipoint] = weight_xi[ixi]*weight_eta[ieta]*weight_zeta[izeta];
          pol_iso_used[ipoint*ini.ndim+0] = xi[ixi];
          if ( ini.ndim>=2 ) pol_iso_used[ipoint*ini.ndim+1] = eta[ieta];
          if ( ini.ndim==3 ) pol_iso_used[ipoint*ini.ndim+2] = zeta[izeta];
          for ( inol_zeta=0; inol_zeta<nnol_zeta; inol_zeta++ ) {
            for ( inol_eta=0; inol_eta<nnol_eta; inol_eta++ ) {
              for ( inol_xi=0; inol_xi<nnol_xi; inol_xi++ ) {
                h[ipoint*nnol+inol] = h_xi[inol_xi] * h_eta[inol_eta] *
                  h_zeta[inol_zeta];
                if ( ini.ndim>=1 ) {
                  p[ipoint*ini.ndim*nnol+0*nnol+inol] =
                    p_xi[inol_xi]*h_eta[inol_eta]*h_zeta[inol_zeta];
                }
                if ( ini.ndim>=2 ) {
                  p[ipoint*ini.ndim*nnol+1*nnol+inol] =
                    h_xi[inol_xi]*p_eta[inol_eta]*h_zeta[inol_zeta];
                }
                if ( ini.ndim==3 ) {
                  p[ipoint*ini.ndim*nnol+2*nnol+inol] =
                    h_xi[inol_xi]*h_eta[inol_eta]*p_zeta[inol_zeta];
                }
                inol++;
              }
            }
          }
        }
      }
    }
    // C71 (F4 T6f, 2026-10-13): an axisymmetric element whose Lobatto
    // points lie on the symmetry axis (|r| < EPS_COORD) is integrated
    // with the Gauss rule instead. At r=0 the hoop term h/r of new_b
    // is infinite and the volume 2*PI*r*w*detj is zero, so B^T sig dV
    // = inf*0 = NaN (sfnet tube1 -lobatto: NaN velocities). Professional
    // 02-08-2026 probes: the element touching the axis gets the Gauss
    // point coordinates and values, the off-axis elements of the same
    // -lobatto group keep the Lobatto points; switch threshold absolute,
    // between 9e-10 (Gauss) and 1e-9 (Lobatto) on the node radius.
    if ( axisymmetric==-YES && rule_lobatto && integration_method!=-GAUSS ) {
      for ( ipoint=0; ipoint<npoint; ipoint++ ) {
        matrix_ab( &h[ipoint*nnol], new_coord, coord_ip, 1, nnol, ini.ndim );
        if ( scalar_dabs(coord_ip[0])<EPS_COORD ) {
          integration_method = -GAUSS;
          goto build_rule;
        }
      }
    }
    // C80 (F4 T6f, 2026-10-16): with -reduced the Professional 02-08-2026
    // integrates an axisymmetric quad4 with a NODE on the axis with the
    // 2x2 Gauss rule, also when the reduced points are off the axis
    // (factor 2: element touching r=0 at iso +-0.577, the others at
    // +-0.5); factor 1 puts the points on the axis (same NaN as C71).
    if ( axisymmetric==-YES && rule_reduced ) {
      for ( inol=0; inol<nnol; inol++ ) {
        if ( scalar_dabs(new_coord[inol*ini.ndim+0])<EPS_COORD ) {
          integration_method = -GAUSS;
          goto build_rule;
        }
      }
    }
  }

  for ( ipoint=0; ipoint<npoint; ipoint++ ) {
    matrix_ab( &p[ipoint*ini.ndim*nnol], old_coord, xj, ini.ndim, nnol, ini.ndim );
    if ( !matrix_inverse( xj, &xj_inv[ipoint*ini.ndim*ini.ndim], detj, ini.ndim ) ) {
      detj = 0.;
      array_set( &xj_inv[ipoint*ini.ndim*ini.ndim], 0., ini.ndim*ini.ndim );
    }
    matrix_ab( &xj_inv[ipoint*ini.ndim*ini.ndim], &p[ipoint*ini.ndim*nnol], 
      &old_d[ipoint*ini.ndim*nnol], ini.ndim, ini.ndim, nnol );
    matrix_ab( &p[ipoint*ini.ndim*nnol], new_coord, xj, ini.ndim, nnol, ini.ndim );
    if ( !matrix_inverse( xj, &xj_inv[ipoint*ini.ndim*ini.ndim], detj, ini.ndim ) ) {
      detj = 0.;
      array_set( &xj_inv[ipoint*ini.ndim*ini.ndim], 0., ini.ndim*ini.ndim );
    }
    matrix_ab( &xj_inv[ipoint*ini.ndim*ini.ndim], &p[ipoint*ini.ndim*nnol], 
      &new_d[ipoint*ini.ndim*nnol], ini.ndim, ini.ndim, nnol );
    detj = scalar_dabs( detj );
    if      ( name==-TRIA3 ) volume[ipoint] = weight[ipoint]*detj/2.;
    else if ( name==-TRIA6 ) volume[ipoint] = weight[ipoint]*detj/2.;
    else if ( name==-TET4  ) volume[ipoint] = weight[ipoint]*detj/6.;
    else if ( name==-TET10 ) volume[ipoint] = weight[ipoint]*detj/6.;
    else if ( name==-PRISM15 ) volume[ipoint] = weight[ipoint]*detj;
    else if ( name==-PRISM18 ) volume[ipoint] = weight[ipoint]*detj;
    else if ( name==-PRISM12 ) volume[ipoint] = weight[ipoint]*detj;
    else if ( name==-PRISM6 ) {
      // CONVERGENCE (2026-09-07, interface-vs-wedge/tet4 bug, sprint
      // dev/iface-tri3d): the wedge FELL THROUGH to the hex8 branch
      // below (weight*8*detj), but its reference cell is the standard
      // triangle (area 1/2) x zeta in [0,1] (volume 1/2), NOT the hex8
      // cube of volume 8; the old PRISM6 branch weights also summed to
      // 1.5 = 3x the reference volume. The assembled element volume
      // (and with it the stiffness, gravity loads, mass and every
      // nodal force derived from volume[]) came out 24x the physical
      // one (8*1.5/0.5 = 24), so the nodal force a compressed wedge
      // exerts on its triangular faces was 24x the consistent load
      // (measured: u=-z, E=1, sigma=-1 -> reactions +-4 per node
      // instead of +-A/3 = +-1/6) - the exact factor seen in the
      // zero-thickness prism6 interface minimal model (sigma_iface
      // -24 vs Professional -1) and in interface11 (sigma_el4 -13.74
      // vs -1). Hex8-neighbour interfaces were exact because the hex8
      // integration is correct. The rewritten PRISM6 branch above uses
      // weights summing to 1/2 (the reference volume), so here the
      // integral is the plain weight*detj (PRISM15 pattern).
      volume[ipoint] = weight[ipoint]*detj;
    }
    else if ( ini.ndim==1  )     volume[ipoint] = weight[ipoint]*2.*detj;
    else if ( ini.ndim==2 )      volume[ipoint] = weight[ipoint]*4.*detj;
    else                     volume[ipoint] = weight[ipoint]*8.*detj;
    if ( axisymmetric==-YES ) {
      matrix_ab( &h[ipoint*nnol], new_coord, coord_ip, 1, nnol, ini.ndim );
      radius = scalar_dabs(coord_ip[0]);
      volume[ipoint] *= 2. * PIRAD * radius;
    }
  }

  // C66 phase 2 (F4 T6f, 2026-10-16, owner decision; DELIBERATE
  // DIVERGENCE TRIA6-HRZ): HRZ lumping of the tria6. The row sum of the
  // consistent mass (the Professional 02-08-2026, independent of the
  // rule) gives the plane corner nodes 0 (a free dynamic step fails with
  // a zero pivot) and the axisymmetric corners negative masses; the
  // h-weighted lumped state dofs divide by the same zero. HRZ: the
  // diagonal of the consistent mass, int N_i^2 dV (dV = 2 pi r dA when
  // axisymmetric), integrated with the 7-point degree-5 rule whatever
  // rule the element uses (exact on straight-edged elements), scaled so
  // that it sums to the element volume. Plane straight-edged: corner
  // A/19, mid-side 16A/57; axisymmetric: the r-weighted diagonal scaled
  // to 2 pi A r_c. The weight is constant over the points of the rule in
  // use: sum_g volume_g * weight_i = the HRZ mass of node i.
  if ( name==-TRIA6 ) {
    double s15 = sqrt( 15. ), h6[6], p6[2*6], xjq[4], diag[6],
      vq=0., vtot=0., dsum=0., vrule=0., rq=0.;
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21., tc = (6.-s15)/21.,
      td = (9.+2.*s15)/21.;
    double q7[7][3] = { {1./3.,1./3.,9./40.},
      {tb,ta,(155.+s15)/1200.}, {ta,tb,(155.+s15)/1200.},
      {ta,ta,(155.+s15)/1200.}, {td,tc,(155.-s15)/1200.},
      {tc,td,(155.-s15)/1200.}, {tc,tc,(155.-s15)/1200.} };
    array_set( diag, 0., 6 );
    for ( ipoint=0; ipoint<7; ipoint++ ) {
      tria6_shape( q7[ipoint][0], q7[ipoint][1], h6, p6 );
      matrix_ab( p6, new_coord, xjq, ini.ndim, nnol, ini.ndim );
      vq = q7[ipoint][2] * scalar_dabs( xjq[0]*xjq[3]-xjq[1]*xjq[2] ) / 2.;
      if ( axisymmetric==-YES ) {
        rq = 0.;
        for ( inol=0; inol<nnol; inol++ ) rq += h6[inol]*new_coord[inol*ini.ndim+0];
        vq *= 2. * PIRAD * scalar_dabs(rq);
      }
      for ( inol=0; inol<nnol; inol++ ) diag[inol] += vq*h6[inol]*h6[inol];
      vtot += vq;
    }
    for ( inol=0; inol<nnol; inol++ ) dsum += diag[inol];
    for ( ipoint=0; ipoint<npoint; ipoint++ ) vrule += volume[ipoint];
    if ( dsum>0. && scalar_dabs(vrule)>0. ) {
      for ( inol=0; inol<nnol; inol++ )
        lumped_hrz_weight[inol] = diag[inol] * vtot / dsum / vrule;
      lumped_hrz_active = 1;
    }
  }

  // check_element_shape: warn if element is too distorted
  if ( ini.check_element_shape_factor>0. ) {
    double vol_avg=0., distortion=0.;
    long int ip2=0;
    for ( ip2=0; ip2<npoint; ip2++ ) vol_avg += scalar_dabs(volume[ip2]);
    vol_avg /= npoint;
    if ( vol_avg>0. ) {
      for ( ip2=0; ip2<npoint; ip2++ )
        distortion += scalar_dabs(volume[ip2]-vol_avg)/vol_avg;
      distortion /= npoint;
      if ( distortion>ini.check_element_shape_factor ) {
        char warn_str[MCHAR];
        snprintf( warn_str, MCHAR,
          "Warning: element with distorted shape, distortion=%g > factor=%g",
          distortion, ini.check_element_shape_factor );
        pri( warn_str );
      }
    }
  }

  if ( ini.materi_velocity ) {
    array_set( new_b, 0., npoint*MSTRAIN*nnol*ini.ndim );
    for ( ipoint=0; ipoint<npoint; ipoint++ ) {
      for ( inol=0; inol<nnol; inol++ ) {
        for ( istrain=0; istrain<MSTRAIN; istrain++ ) {
          if      ( istrain==0 ) {
            idim = 0;
            jdim = 0;
            fac  = 1.;
          }
          else if ( istrain==1 ) {
            idim = 0;
            jdim = 1;
            fac  = 2.;
          }
          else if ( istrain==2 ) {
            idim = 0;
            jdim = 2;
            fac  = 2.;
          }
          else if ( istrain==3 ) {
            idim = 1;
            jdim = 1;
            fac  = 1.;
          }
          else if ( istrain==4 ) {
            idim = 1;
            jdim = 2;
            fac  = 2.;
          }
          else {
            assert( istrain==5 );
            idim = 2;
            jdim = 2;
            fac  = 1.;
          }
          if ( jdim<ini.ndim ) {
            indx = ipoint*MSTRAIN*nnol*ini.ndim + istrain*nnol*ini.ndim + inol*ini.ndim + idim;
            new_b[indx] += 0.5 * fac * new_d[ipoint*ini.ndim*nnol+jdim*nnol+inol];
            indx = ipoint*MSTRAIN*nnol*ini.ndim + istrain*nnol*ini.ndim + inol*ini.ndim + jdim;
            new_b[indx] += 0.5 * fac * new_d[ipoint*ini.ndim*nnol+idim*nnol+inol];
          }
          if ( axisymmetric==-YES && istrain==5 ) {
            matrix_ab( &h[ipoint*nnol], new_coord, coord_ip, 1, nnol, ini.ndim );
            radius = scalar_dabs(coord_ip[0]);
            indx = ipoint*MSTRAIN*nnol*ini.ndim + istrain*nnol*ini.ndim + inol*ini.ndim + 0;
            new_b[indx] += h[ipoint*nnol+inol] / radius;
          }
        }
      }
    }
  }

  length = db_len( ELEMENT, element, VERSION_NORMAL );
  if ( length!=nnol+1 ) db_error( ELEMENT, element );

}

void interpolation_polynomial( double iso, long int npol, double h_pol[],
  double p_pol[] )

{
  long int i=0, j=0, k=0;
  double tmp=0., iso_points[MPOINT], ddum[MPOINT];

  if      ( npol==1 ) {
    h_pol[0] = 1.;
    p_pol[0] = 0.;
  }
  else if ( npol==2 ) {
    h_pol[0] = 0.5*(1.-iso);
    h_pol[1] = 0.5*(1.+iso);
    p_pol[0] = -0.5;
    p_pol[1] = +0.5;
  }
  else {
    assert( integration_lobatto( npol, iso_points, ddum ) );
    for ( k=0; k<npol; k++ ) {
      h_pol[k] = 1.;
      p_pol[k] = 0.;
      for ( i=0; i<npol; i++ ) {
        if ( i!=k ) {
          h_pol[k] *= (iso-iso_points[i])/(iso_points[k]-iso_points[i]);
          tmp = 1.;
          for ( j=0; j<npol; j++ ) {
            if ( j==i )
              tmp *= 1./(iso_points[k]-iso_points[j]);
            else if ( j!=k )
              tmp *= (iso-iso_points[j])/(iso_points[k]-iso_points[j]);
          }
          p_pol[k] += tmp;
        }
      }
    }
  }
}

// element_intpnt_h / _iso_coord / _method / _npoint (manual Professional
// 6.438 / 6.439 / 6.442 / 6.443, F5 T2 V4b): print records with, per
// element, the interpolation polynomial of every node in every
// integration point (point-major: per point the nnol values), the
// isoparametric coordinates of the points (per point ndim values), the
// integration method actually used and the number of points. The manual
// is silent on when they are filled; the Professional 02-08-2026 writes
// them in every run for every isoparametric element and interface
// element (not for truss, beam or spring elements), so the GNU fills them
// at the end of every step_start() (top.cc), after the mesh operations of
// the step and outside the parallel element loop (db allocation). The
// rule is the one of pol() itself (a serial call per element on the
// node coordinates), so the records always show the rule the element
// loop integrates with. pol() resets its thread-local recovery state at
// every call, so the extra call does not leak into the element loop; the
// element shape check is switched off during the call (no duplicate
// warning). element_intpnt_h is left out when npoint*nnol exceeds
// DATA_ITEM_SIZE (hex27, prism15, quad16 -maximal), where the
// Professional writes it (729 values for the hex27).
//
// Interface elements (group_interface) are integrated per facing node
// pair by interface_element() (interface.cc), not by pol(); their layout
// is the Professional 02-08-2026 one: a point per pair (i, i+ns1) with
// h = 1/2 on both nodes, the Lobatto points along the side (2D: (xi,0);
// 3D quadrilateral face: (xi,eta,0), xi fastest) with method -lobatto,
// and for the triangular face of the prism6 interface the corner points
// (1,0,0), (0,1,0), (0,0,0) with method 0.
long int element_intpnt_supported( long int name, long int nnol )
{
  auto &ini = tn::current_run().init;
  if ( ini.ndim==1 )
    return ( name==-BAR2 && nnol==2 ) || ( name==-BAR3 && nnol==3 ) ||
      ( name==-BAR4 && nnol==4 );
  if ( ini.ndim==2 )
    return ( name==-TRIA3 && nnol==3 ) || ( name==-TRIA6 && nnol==6 ) ||
      ( name==-QUAD4 && nnol==4 ) || ( name==-QUAD9 && nnol==9 ) ||
      ( name==-QUAD16 && nnol==16 ) || ( name==-QUAD6 && nnol==6 );
  return ( name==-TET4 && nnol==4 ) || ( name==-TET10 && nnol==10 ) ||
    ( name==-PRISM6 && nnol==6 ) || ( name==-PRISM15 && nnol==15 ) ||
    ( name==-PRISM18 && nnol==18 ) || ( name==-PRISM12 && nnol==12 ) ||
    ( name==-HEX8 && nnol==8 ) || ( name==-HEX27 && nnol==27 );
}

static long int element_intpnt_interface( long int name, long int nnol,
  long int &npoint, long int &method, double h[], double iso[] )
{
  auto &ini = tn::current_run().init;
  long int ns1=nnol/2, nf=0, ip=0, i=0, j=0;
  double pts[MPOINT], wts[MPOINT];

  if ( nnol%2!=0 ) return 0;
  if ( ini.ndim==3 && name==-PRISM12 ) {
    // PRISM12-INTERFACE (2026-12-06): the 7 points of the tria6 rule,
    // iso = (L1, L2, 0) and h = N_a/2 on both sides (Professional
    // 02-08-2026, probe p12: element_intpnt_npoint 7, method 0)
    double s15 = sqrt( 15. );
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21., tc = (6.-s15)/21.,
      td = (9.+2.*s15)/21.;
    double tri7[7][2] = { {1./3.,1./3.}, {tb,ta}, {ta,tb}, {ta,ta},
      {td,tc}, {tc,td}, {tc,tc} };
    double h12[12], p12[3*12];
    npoint = 7;
    method = 0;
    array_set( h, 0., npoint*nnol );
    for ( ip=0; ip<npoint; ip++ ) {
      iso[ip*3+0] = tri7[ip][0];
      iso[ip*3+1] = tri7[ip][1];
      iso[ip*3+2] = 0.;
      prism12_shape( tri7[ip][0], tri7[ip][1], -1., h12, p12 );
      for ( i=0; i<ns1; i++ ) {
        h[ip*nnol+i] = 0.5*h12[i];
        h[ip*nnol+i+ns1] = 0.5*h12[i];
      }
    }
    return 1;
  }
  if ( ini.ndim==2 && ns1>=2 && ns1<=4 ) {
    integration_lobatto( ns1, pts, wts );
    npoint = ns1;
    method = -LOBATTO;
    for ( ip=0; ip<npoint; ip++ ) {
      iso[ip*2+0] = pts[ip];
      iso[ip*2+1] = 0.;
    }
  }
  else if ( ini.ndim==3 && ( ns1==4 || ns1==9 ) ) {
    nf = ( ns1==4 ) ? 2 : 3;
    integration_lobatto( nf, pts, wts );
    npoint = ns1;
    method = -LOBATTO;
    for ( j=0; j<nf; j++ ) {
      for ( i=0; i<nf; i++ ) {
        ip = j*nf + i;
        iso[ip*3+0] = pts[i];
        iso[ip*3+1] = pts[j];
        iso[ip*3+2] = 0.;
      }
    }
  }
  else if ( ini.ndim==3 && ns1==3 ) {
    npoint = 3;
    method = 0;
    array_set( iso, 0., 9 );
    iso[0*3+0] = 1.;
    iso[1*3+1] = 1.;
  }
  else
    return 0;
  array_set( h, 0., npoint*nnol );
  for ( ip=0; ip<npoint; ip++ ) {
    h[ip*nnol+ip] = 0.5;
    h[ip*nnol+ip+ns1] = 0.5;
  }
  return 1;
}

void element_intpnt_set( void )

{
  auto &ini = tn::current_run().init;
  long int element=0, max_element=0, element_group=0, name=0, nnol=0,
    length=0, npoint=0, method=0, inol=0, ldum=0, 
    el[1+MNOL], is_interface=0, axisymmetric=-NO, ip=0, idim=0;
  double save_shape_factor=ini.check_element_shape_factor,
    coord[MNOL*MDIM], iso[MPOINT*MDIM], xp[MPOINT*MDIM], detf[MPOINT],
    u[MNOL*MDIM], node_dof[MUKNWN], average[MUKNWN];

  if ( db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET )<0 ) return;
  double *h = get_new<double>( MPOINT*MNOL );
  double *old_d = get_new<double>( MPOINT*MDIM*MNOL );
  double *new_d = get_new<double>( MPOINT*MDIM*MNOL );
  double *new_b = get_new<double>( MPOINT*MSTRAIN*MNOL*MDIM );
  double *volume = get_new<double>( MPOINT );

  ini.check_element_shape_factor = 0.;
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db_get( ELEMENT, element, el, length );
    name = el[0];
    nnol = length - 1;
    element_group = 0;
    db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
    is_interface = db_active_index( GROUP_INTERFACE, element_group,
      VERSION_NORMAL );
      // ELEMENT-INTPNT-DOF-ZERO-RECORD: no element_intpnt_* record for an
      // element of a -empty group (as the Professional 02-08-2026)
    if ( group_type_only_empty( element_group ) ) continue;
    if ( is_interface ) {
      if ( !element_intpnt_interface( name, nnol, npoint, method, h, iso ) )
        continue;
    }
    else if ( !element_intpnt_supported( name, nnol ) ) continue;
    for ( inol=0; inol<nnol; inol++ )
      db_get( NODE, el[1+inol], &coord[inol*ini.ndim], ldum );
    if ( !is_interface ) {
      pol( element, element_group, name, nnol, coord, coord, npoint, h,
        old_d, new_d, new_b, volume );
      method = pol_method_used;
      array_move( pol_iso_used, iso, npoint*ini.ndim );
    }
    length = 1;
    db_put( ELEMENT_INTPNT_METHOD, element, &method, length );
    db_put( ELEMENT_INTPNT_NPOINT, element, &npoint, length );
    length = npoint*ini.ndim;
    db_put( ELEMENT_INTPNT_ISO_COORD, element, iso, length );
    length = npoint*nnol;
      // variable_length item: more than DATA_ITEM_SIZE values allowed
      // (hex27 3x3x3: 729), as the Professional (INTPNT-H-LENGTH)
    db_put( ELEMENT_INTPNT_H, element, h, length );
      // without unknowns the Professional writes no element_intpnt_*
      // record; the GNU keeps only the four rule records it wrote before
    if ( ini.nuknwn==0 ) continue;

      // element_intpnt_coord: per point sum_n h_n x_n
    for ( ip=0; ip<npoint; ip++ ) {
      for ( idim=0; idim<ini.ndim; idim++ ) {
        xp[ip*ini.ndim+idim] = 0.;
        for ( inol=0; inol<nnol; inol++ )
          xp[ip*ini.ndim+idim] += h[ip*nnol+inol] * coord[inol*ini.ndim+idim];
      }
    }
    length = npoint*ini.ndim;
    db_put( ELEMENT_INTPNT_COORD, element, xp, length );

      // element_intpnt_detf (not for interfaces, as the Professional):
      // 1 + div u (+ u_r/r axisymmetric), the linear volume ratio the
      // Professional 02-08-2026 writes (measured on a distorted quad4)
    if ( !is_interface ) {
      axisymmetric = -NO;
      db_get_if_exists( GROUP_AXISYMMETRIC, element_group, &axisymmetric, ldum );
      for ( inol=0; inol<nnol && ini.materi_displacement; inol++ ) {
        db_get( NODE_DOF, el[1+inol], node_dof, ldum );
        for ( idim=0; idim<ini.ndim; idim++ )
          u[inol*ini.ndim+idim] = node_dof[ini.dis_indx+idim*ini.nder];
      }
      for ( ip=0; ip<npoint; ip++ ) {
        detf[ip] = 1.;
        if ( !ini.materi_displacement ) continue;
        for ( idim=0; idim<ini.ndim; idim++ ) {
          for ( inol=0; inol<nnol; inol++ )
            detf[ip] += new_d[ip*ini.ndim*nnol+idim*nnol+inol] *
              u[inol*ini.ndim+idim];
        }
        if ( axisymmetric==-YES && xp[ip*ini.ndim]!=0. ) {
          for ( inol=0; inol<nnol; inol++ )
            detf[ip] += h[ip*nnol+inol] * u[inol*ini.ndim] / xp[ip*ini.ndim];
        }
      }
      length = npoint;
      db_put( ELEMENT_INTPNT_DETF, element, detf, length );
    }

      // element_intpnt_dof_average: plain mean over the points of
      // element_intpnt_dof (zeros when the element has none)
    array_set( average, 0., ini.nuknwn );
    if ( db_active_index( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL ) ) {
      double *edof = db_dbl( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL );
      long int n = db_len( ELEMENT_INTPNT_DOF, element, VERSION_NORMAL ) /
        ini.nuknwn;
      for ( ip=0; ip<n; ip++ ) {
        for ( long int iuknwn=0; iuknwn<ini.nuknwn; iuknwn++ )
          average[iuknwn] += edof[ip*ini.nuknwn+iuknwn] / n;
      }
    }
    length = ini.nuknwn;
    db_put( ELEMENT_INTPNT_DOF_AVERAGE, element, average, length );
  }
  ini.check_element_shape_factor = save_shape_factor;

  delete[] h;
  delete[] old_d;
  delete[] new_d;
  delete[] new_b;
  delete[] volume;
}
