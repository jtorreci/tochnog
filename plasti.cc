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

#ifndef EPS_SIG
#define EPS_SIG 1.e-5
#endif
// Relative central-difference step of the von Mises flow direction (C181):
// the Professional 02-08-2026 uses 1e-2, which gives its von Mises plastic
// strain a small volumetric part under a high mean stress. C119
// (2026-12-13, owner decision): di Prisco uses the same 1e-2 step
// (EPS_SIG_DIPRISCO); diprisc1 gap to the Professional 0.019 -> 0.0027.
// The other laws keep EPS_SIG.
#ifndef EPS_SIG_VONMISES
#define EPS_SIG_VONMISES 1.e-2
#endif
#ifndef EPS_SIG_DIPRISCO
#define EPS_SIG_DIPRISCO 1.e-2
#endif
#define EPS_DIR 1.e-10
#define EPS_PRISCO_1 1.e-8
#define EPS_PRISCO_2 1.e-5
#define EPS_GENCAM 1.e-8

// Lagioia-Puzrin-Potts (1996) surface of the bonded-soil Cam clay
// (group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils).
// The stress-dilatancy rule d = mu (M-eta) (alpha M/eta + 1) integrates to
// ln(p*/p_c) + I(eta) = 0 with I(eta) = int_0^eta e/Q(e) de and
// Q(e) = (1-mu) e^2 + mu (1-alpha) M e + mu alpha M^2.
// gencam_eta_limit returns the smallest positive root of Q (where the
// surface reaches p* = 0), or DBL_MAX when Q stays positive.
static double gencam_eta_limit( double mu, double alpha, double M )
{
  double A = 1. - mu, b = mu*(1.-alpha)*M, c = mu*alpha*M*M, lim = DBL_MAX,
    D = 0., s = 0., qr = 0., r = 0.;

  if ( c<=0. ) {
      // alpha = 0: Q = e (A e + b), the integrand is 1/(A e + b)
    if ( A<0. && scalar_dabs(A)>EPS_GENCAM*EPS_GENCAM ) lim = -b/A;
    return lim;
  }
  if ( scalar_dabs(A)<=EPS_GENCAM*EPS_GENCAM ) {
    if ( b<0. ) lim = -c/b;
    return lim;
  }
  D = b*b - 4.*A*c;
  if ( D<0. ) return lim;
  s = sqrt(D);
  qr = -0.5*( b + ( b<0. ? -s : s ) );
  r = qr/A;
  if ( r>0. && r<lim ) lim = r;
  r = c/qr;
  if ( r>0. && r<lim ) lim = r;
  return lim;
}

// I(eta) for 0 <= eta < gencam_eta_limit. With real roots r1, r2 of Q the
// partial fractions e/Q = (r1/(e-r1) - r2/(e-r2))/(A (r1-r2)) give
// I = (r1 ln(1-eta/r1) - r2 ln(1-eta/r2)) / (A (r1-r2)); the roots are
// formed without cancellation, so the form stays accurate when mu -> 1
// (A -> 0, r1 -> infinity) and when alpha -> 0 (r2 -> 0).
static double gencam_integral( double mu, double alpha, double M, double eta )
{
  double A = 1. - mu, b = mu*(1.-alpha)*M, c = mu*alpha*M*M, D = 0., s = 0.,
    qr = 0., r1 = 0., r2 = 0., J = 0.;

  if ( eta<=0. ) return 0.;
  if ( c<=0. ) {
    if ( scalar_dabs(A)<=EPS_GENCAM*EPS_GENCAM ) return eta/b;
    return log1p(A*eta/b)/A;
  }
  if ( scalar_dabs(A)<=EPS_GENCAM*EPS_GENCAM ) {
    if ( scalar_dabs(b)<=EPS_GENCAM*M ) return eta*eta/(2.*c);
    return eta/b - c/(b*b)*log1p(b*eta/c);
  }
  D = b*b - 4.*A*c;
  if ( D<0. ) {
    s = sqrt(-D);
    J = 2./s*( atan((2.*A*eta+b)/s) - atan(b/s) );
    return log1p((A*eta*eta+b*eta)/c)/(2.*A) - b/(2.*A)*J;
  }
  s = sqrt(D);
  qr = -0.5*( b + ( b<0. ? -s : s ) );
  r2 = c/qr;
  if ( D==0. ) {
    r1 = r2;
    return ( log1p(-eta/r1) + eta/(r1-eta) )/A;
  }
  return ( qr/A*log1p(-eta*A/qr) - r2*log1p(-eta/r2) ) / ( qr - A*r2 );
}

// eta on the surface for p*/p_c = x, 0 < x <= 1: the root of
// I(eta) = -ln(x) on [0, gencam_eta_limit) (I increases with eta),
// safeguarded Newton with I'(eta) = eta/Q(eta).
static double gencam_eta_of_x( double mu, double alpha, double M, double x )
{
  long int iter=0;
  double T = -log(x), lim = gencam_eta_limit( mu, alpha, M ), lo = 0.,
    hi = 0., eta = 0., I = 0., Q = 0., step = 0.;

  if ( T<=0. ) return 0.;
  if ( lim<DBL_MAX ) hi = lim;
  else {
    hi = M;
    while ( gencam_integral( mu, alpha, M, hi )<T && iter<1000 ) {
      lo = hi; hi *= 2.; iter++;
    }
  }
  eta = 0.5*(lo+hi);
  for ( iter=0; iter<200; iter++ ) {
    I = gencam_integral( mu, alpha, M, eta );
    if ( I<T ) lo = eta; else hi = eta;
    Q = (1.-mu)*eta*eta + mu*(1.-alpha)*M*eta + mu*alpha*M*M;
    step = ( eta>0. && Q>0. ) ? (I-T)*Q/eta : 0.;
    if ( step!=0. && eta-step>lo && eta-step<hi ) eta -= step;
    else eta = 0.5*(lo+hi);
    if ( hi-lo<=EPS_GENCAM*EPS_GENCAM*(1.+hi) ||
         scalar_dabs(step)<=EPS_GENCAM*EPS_GENCAM*(1.+eta) ) break;
  }
  return eta;
}

// Yield function with stress dimension, zero on the surface, negative inside.
// For p* >= 0.05 p_c it is p_c (ln(p*/p_c) + I(eta)): the return mapping of
// stress.cc converges cleanly on it (a steady critical state, no spurious
// plastic volume change). Near and beyond the apex, where ln(p*/p_c) tends to
// -infinity, it is q - p* eta(p*/p_c), which stays finite and continuous
// through the apex p* = 0 (f = q). Both forms have the same sign everywhere and
// the same zero set. Beyond the cap f = q + M (p* - p_c); beyond the apex
// (tension, p* < 0) f = q - C p* with C the slope of the surface at the apex
// (or M when the surface reaches the apex tangentially).
static double gencam_yield( double mu, double alpha, double M,
  double p_star, double q, double p_c )
{
  double lim = gencam_eta_limit( mu, alpha, M );

  if ( p_star>=p_c ) return q + M*(p_star-p_c);
  if ( p_star>=0.05*p_c && q/p_star<lim*(1.-EPS_GENCAM) )
    return p_c*( log(p_star/p_c) + gencam_integral( mu, alpha, M, q/p_star ) );
  if ( p_star>0. ) return q - p_star*gencam_eta_of_x( mu, alpha, M, p_star/p_c );
  return q - p_star*( lim<DBL_MAX ? lim : M );
}

// Plastic potential: ln(p*) + I(eta) has the potential surfaces of every
// size as level sets, so its gradient is the flow direction. Where the
// closed form does not apply (p* <= 0, or eta at or beyond the limit, that
// is at and beyond the apex) the smooth q^2/(2 C p_c) - C p* is used (C as in
// gencam_yield): dilatant flow that is purely volumetric under isotropic
// tension, so the vertex of the cone does not produce spurious shear flow.
static double gencam_potential( double mu, double alpha, double M,
  double p_star, double q, double p_c )
{
  double lim = gencam_eta_limit( mu, alpha, M ), eta = 0., C = 0.;

  if ( p_star>EPS_GENCAM*p_c ) {
    eta = q/p_star;
    if ( eta<lim*(1.-EPS_GENCAM) )
      return p_c*( log(p_star/p_c) + gencam_integral( mu, alpha, M, eta ) );
  }
  C = lim<DBL_MAX ? lim : M;
  return q*q/(2.*C*p_c) - C*p_star;
}

// yield_principal_stresses - principal stresses, unsorted, for the yield
// values of the Mohr-Coulomb and tension laws (C200, 2026-12-17).
// matrix_eigenvalues() loses digits near equal eigenvalues (acos: ~1e-7 of
// the stress at a double root, more near a hydrostatic state). That is where
// the edge, apex and corner returns end, and it is above the yield tolerance
// (1e-9 of the stress): a correct state was iterated up to the cap. Near
// equal values the Jacobi rotation is used, which keeps all digits.
#define EPS_EQUAL_PRINCIPAL 1.e-3
static void yield_principal_stresses( double sig[], double sig_princ[] )

{
  long int i=0, j=0, nrot=0, equal=0;
  double size=0., sig_work[MDIM*MDIM], v[MDIM*MDIM];

  matrix_eigenvalues( sig, sig_princ );
  for ( i=0; i<MDIM; i++ )
    size = scalar_dmax( size, scalar_dabs(sig_princ[i]) );
  for ( i=0; i<MDIM; i++ )
    if ( scalar_dabs(sig_princ[i]-sig_princ[(i+1)%MDIM])<
         EPS_EQUAL_PRINCIPAL*size ) equal = 1;
  if ( !equal ) return;
  for ( i=0; i<MDIM; i++ )
    for ( j=0; j<MDIM; j++ )
      sig_work[i*MDIM+j] = 0.5*( sig[i*MDIM+j] + sig[j*MDIM+i] );
  matrix_jacobi( sig_work, MDIM, sig_princ, v, &nrot );
}

// mohr_coul_hs_data - friction angle phi, cohesion c and dilatancy angle
// phi_flow (radians) of group_materi_plasti_mohr_coul_hardening_softening
// or its _direct variant (angles in degrees, like every
// group_materi_plasti_mohr_coul_direct record) at the hardening variable in
// unknowns. Used by plasti_rule() and by the edge and apex return in
// stress.cc (C199), so that both see the same surface. The wall reduction
// is not applied here. Returns 0 when the group has neither record.
// Manual Professional 6.731: c and phi (both yield and flow) vary LINEARLY
// with the size of the deviatoric plastic strain kappa_shear
// (materi_plasti_kappa_shear dof kapsh, manual 4.25) from the _0 values at
// 0 up to the _1 values at kappa_shear_crit, constant afterwards. The total
// kappa (materi_plasti_kappa, 4.24) is used only when the shear dof is not
// initialized.
long int mohr_coul_hs_data( long int element, long int gr,
  double unknowns[], double &phi, double &c, double &phi_flow )

{
  auto &ini = tn::current_run().init;
  long int i=0, ldum=0;
  double kappa_now=0., ratio=1., p[DATA_ITEM_SIZE];

  if ( !get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING,
      gr, element, unknowns, p, ldum, GET_IF_EXISTS ) ) {
    if ( !get_group_data(
        GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING,
        gr, element, unknowns, p, ldum, GET_IF_EXISTS ) ) return 0;
    for ( i=0; i<=3; i+=3 ) {
      p[i] *= PIRAD/180.;
      p[i+2] *= PIRAD/180.;
    }
  }
  if ( ini.materi_plasti_kappa_shear )
    kappa_now = unknowns[ini.kapsh_indx];
  else if ( ini.materi_plasti_kappa )
    kappa_now = unknowns[ini.kap_indx];
  if ( p[6]>0. ) {
    ratio = kappa_now/p[6];
    if ( ratio>1. ) ratio = 1.;
    if ( ratio<0. ) ratio = 0.;
  }
  phi = p[0] + ratio*(p[3]-p[0]);
  c = p[1] + ratio*(p[4]-p[1]);
  phi_flow = p[2] + ratio*(p[5]-p[2]);
  return 1;
}

// hardsoil_q - shear stress q = sig1 - sig3 of group_materi_plasti_hardsoil,
// the difference of the extreme principal stresses (C207, 2026-12-19).
// Professional 02-08-2026, plane strain biaxial: sigyy stops at -100 - qf
// with the intermediate stress -189.6 and no plastic strain in its
// direction, so the law works on the principal stresses (Mohr-Coulomb),
// not on the von Mises invariant (used before; both are sig1 - sig3 in a
// triaxial state). s_sum returns sig_max + sig_min, the volumetric part of
// the plastic potential.
static double hardsoil_q( double sig[], double &s_sum )

{
  long int i=0;
  double sig_princ[MDIM], s_max=0., s_min=0.;

  yield_principal_stresses( sig, sig_princ );
  s_max = s_min = sig_princ[0];
  for ( i=1; i<MDIM; i++ ) {
    s_max = scalar_dmax( s_max, sig_princ[i] );
    s_min = scalar_dmin( s_min, sig_princ[i] );
  }
  s_sum = s_max + s_min;
  return s_max - s_min;
}

// hardsoil_failure - failure shear stress qf of group_materi_plasti_hardsoil
// and the sine of the friction angle used in it. sig3 is the largest
// algebraic principal stress (the manual's minor principal stress).
// group_materi_plasti_bounda (manual 6.686, C115): on a wall phi and c are
// reduced by the wall factor in qf only; the moduli E50 / Eur keep the input
// phi and c (Professional 02-08-2026, other/hardsoil1 with the inner edge as
// wall: = phi times 2/3 for c 0; with c 10 the explicit reduction also
// changes E50 / Eur).
static double hardsoil_failure( double phi, double c,
  long int plasti_on_boundary, double sig3, double &sin_phi_f )

{
  double phi_f = phi, c_f = c, base_f = 0.;

  if ( plasti_on_boundary ) {
    phi_f = phi * BOUNDARY_REDUCTION_FACTOR;
    c_f = c * BOUNDARY_REDUCTION_FACTOR;
  }
  base_f = -sig3;
  if ( c_f!=0. ) base_f += c_f * cos(phi_f) / sin(phi_f);
  sin_phi_f = sin(phi_f);
  return 2. * sin_phi_f * base_f / ( 1. - sin_phi_f );
}

// hardsoil_sin_psi_mobilized - sine of the mobilized dilatancy angle of
// group_materi_plasti_hardsoil (C207, 2026-12-19), the stress-dilatancy
// relation of Rowe as used by Schanz et al. (1999):
//   sin psi_m = ( sin phi_m - sin phi_cv ) / ( 1 - sin phi_m sin phi_cv ),
//   sin phi_cv = ( sin phi - sin psi ) / ( 1 - sin phi sin psi ),
// zero below phi_cv (no plastic contraction) and psi at failure. The
// mobilized friction follows from q = 2 sin phi_m (sig3 + c cot phi) /
// (1 - sin phi_m), so sin phi_m = q s / ( q s + qf (1 - s) ) with s =
// sin phi; it is capped at s (sin psi_m at most sin psi). Professional
// 02-08-2026, axisymmetric triaxial with psi 0 / 5 / 17.2 degrees: the
// plastic strain increments follow this relation within 1 %.
static double hardsoil_sin_psi_mobilized( double q, double qf,
  double sin_phi, double psi )

{
  double sin_psi = sin(psi), sin_m = 0., sin_cv = 0., result = 0.;

  if ( q<=0. || qf<=0. || sin_phi>=1. ) return 0.;
  sin_m = q*sin_phi / ( q*sin_phi + qf*(1.-sin_phi) );
  if ( sin_m>sin_phi ) sin_m = sin_phi;
  sin_cv = ( sin_phi - sin_psi ) / ( 1. - sin_phi*sin_psi );
  result = ( sin_m - sin_cv ) / ( 1. - sin_m*sin_cv );
  if ( result<0. ) result = 0.;
  return result;
}

// hardsoil_flow_dir - gradient of the plastic potential g = q + sin_psi
// (sig_max + sig_min) of group_materi_plasti_hardsoil, q = sig_max -
// sig_min, from the eigenvectors: d sig_k / d sig = v_k v_k. Near an edge
// of the Mohr-Coulomb pyramid (two principal stresses closer than
// EPS_HS_EDGE of q) are an edge and share the flow equally; the weights
// are symmetric in the three values (a middle value picked by index got
// weight from both sides near an isotropic state). A one-sided gradient (central
// difference, or an exact-tie test with a 1e-5 band) put all the flow on
// the larger of two values that differ by round-off or by the E50/Eur
// switch, and the axisymmetric triaxial field grew lopsided (Eur = 3 E50:
// sigxx -94.7, sigzz -116.1 instead of -100; C207 verifier). Fixed 1e-2.
#define EPS_HS_EDGE 1.e-2
static void hardsoil_flow_dir( double sig[], double sin_psi, double dir[] )

{
  long int i=0, j=0, k=0, nrot=0;
  double a[MDIM*MDIM], d[MDIM], v[MDIM*MDIM], band=0., d_max=0.,
    d_min=0., sum_max=0., sum_min=0., w_max[MDIM], w_min[MDIM];

  for ( i=0; i<MDIM; i++ )
    for ( j=0; j<MDIM; j++ )
      a[i*MDIM+j] = 0.5*( sig[i*MDIM+j] + sig[j*MDIM+i] );
  matrix_jacobi( a, MDIM, d, v, &nrot );
  d_max = d_min = d[0];
  for ( i=0; i<MDIM; i++ ) {
    d_max = scalar_dmax( d_max, d[i] );
    d_min = scalar_dmin( d_min, d[i] );
  }
  band = EPS_HS_EDGE*( d_max - d_min );
    // weight of each principal direction in d sig_max / d sig and
    // d sig_min / d sig: equal shares for the values within band of the
    // extreme one. A tie, not a linear blend: a blend gave the slightly
    // larger of two lateral stresses slightly more flow, and with psi >
    // phi the difference grew (verifier probe, sigxx -229 against the cell
    // pressure -100). Symmetric in the three values. The band is a fraction
    // of q = sig_max - sig_min, so the two extremes never share and the
    // shear part of the flow does not vanish near an isotropic state (a
    // band of the stress size gave 1/3 each there and, with psi > phi,
    // pure dilation that could not reduce q: tension, verifier probe)
  for ( k=0; k<MDIM; k++ ) {
    w_max[k] = w_min[k] = 0.;
    if ( d_max-d[k]<=band ) w_max[k] = 1.;
    if ( d[k]-d_min<=band ) w_min[k] = 1.;
    sum_max += w_max[k]; sum_min += w_min[k];
  }
  for ( k=0; k<MDIM; k++ ) {
    w_max[k] /= sum_max; w_min[k] /= sum_min;
  }
  for ( i=0; i<MDIM; i++ )
    for ( j=0; j<MDIM; j++ ) {
      dir[i*MDIM+j] = 0.;
      for ( k=0; k<MDIM; k++ )
        dir[i*MDIM+j] += ( (1.+sin_psi)*w_max[k] - (1.-sin_psi)*w_min[k] ) *
          v[i*MDIM+k]*v[j*MDIM+k];
    }
}

void plasti_rule( long int element, long int gr, 
  long int plasti_on_boundary, double user_data[],
  double new_unknowns[], double new_grad_new_unknowns[],
  double old_hisv[], double new_hisv[], double old_epp[],
  double inc_epp[], double inc_ept[], long int task, long int &plasti_type, 
  double sig[], double &f, double &new_f, double dir[] )

{
  auto &ini = tn::current_run().init;

  long int i=0, swit=0, idim=0, jdim=0, ind=0, tmp_plasti_type=-1, in_apex=0, 
    length=0, group_materi_plasti_user=-NO, 
    test1=0, test2=0, test3=0, test4=0, test5=0,
    test6=0, test7=0, test8=0, test9=0, ldum=0, icontrol=0,
    tension_cutoff=-NO, tension_limit=-NO, tension_norm=-NO,
    prisco_record=GROUP_MATERI_PLASTI_DIPRISCO,
    options_skip_plasticity=-NO;
  double sig_yield=0., sigm=0., signorm=0., K=0., K_flow=0., alpha=0.,
    dev=0., devp=0., q=0., p=0., C=0., kappa_0=0., n=0., options_nonlocal=0.,
    f_flow_right=0., f_flow_left=0., phi=0., c=0., sig0=0.,
    phi_flow=0., alpha_flow=0., f_yield=NO_YIELD_F, f_flow=NO_YIELD_F, 
    sig_eq=0., tmp_sig_eq=0., void_fraction=0., tmp=0., tmp1=0., tmp2=0.,
    q1=0., q2=0., q3=0., m1=0., m20=0., m21=0., m22=0., m23=0.,
    prisco_gamma=0., prisco_j2eta=0., prisco_j3eta=0.,
    prisco_r=0., prisco_betaf=0., prisco_rc=0., prisco_cp=0., 
    prisco_kinc=0., prisco_bp=0., prisco_ksi=0., prisco_ksi_c=0.,
    prisco_ksi_e=0., prisco_thetahat=1.,
    prisco_theta=0., prisco_thetahat_c=0., prisco_thetahat_e=0.,
    prisco_tp=0., prisco_betafhat=0., 
    prisco_r0=0., prisco_st0=0., prisco_b4=0., prisco_b5=0., prisco_b7=0.,
    prisco_beta=0., prisco_betaf0=0., prisco_r1tmp=0.,
    prisco_r2tmp=0., prisco_rt=0., prisco_el=0., prisco_ed=0.,
    prisco_e=0., prisco_w=0.,
    pa=0., pb=0., R=0., t=0., epp_vol=0., 
    phi0=0., c0=0., phi0_flow=0., phi1=0., c1=0., 
    phi1_flow=0., kappa=0., kappa_crit=0., I1=0., I2=0., I3=0.,
    plasti_on_boundary_factor=BOUNDARY_REDUCTION_FACTOR,
    m=0., lambda=0., e=0., N=0., de=0., p0=0., dp0=0., rdum=0.,
    M=0., pc=0., p_star=0., pc_star=0.,
    hs_elasti[7], hs_sig3=0., hs_base=0., hs_E50=0., hs_Eur=0., hs_qf=0.,
    hs_qa=0., hs_gp_extra=0., hs_ccot=0., hs_Rf=0., gammap=0.,
    prisco_rv[MDIM][MDIM], prisco_st[MDIM][MDIM], prisco_rr[MDIM][MDIM],
    prisco_st1[MDIM][MDIM], prisco_st2[MDIM][MDIM], prisco_sv0[MDIM][MDIM],
    prisco_chi[MDIM*MDIM], prisco_chihat[MDIM*MDIM],
    prisco_ss[MDIM*MDIM], prisco_etas[MDIM*MDIM], prisco_epinc[MDIM*MDIM],
    prisco_epp_dev[MDIM*MDIM], prisco_incepp_dev[MDIM*MDIM],
    sig_princ_apex[MDIM], sig_dev[MDIM*MDIM], sig_tmp[MDIM*MDIM], 
    plasti_data[DATA_ITEM_SIZE], sig_princ[MDIM], ddum[MDIM*MDIM],
    e_vec[MDIM], f_vec[MDIM], work[MDIM*MDIM],
    geo_sig[MDIM*MDIM], geo_inc_epp[MDIM*MDIM], 
    geo_old_epp[MDIM*MDIM], geo_inc_ept[MDIM*MDIM];

  db_get_if_exists( OPTIONS_SKIP_PLASTICITY, 0, &options_skip_plasticity, ldum );
  db_get_if_exists( ICONTROL, 0, &icontrol, ldum );
  db_get_if_exists( CONTROL_OPTIONS_SKIP_PLASTICITY, icontrol, &options_skip_plasticity, ldum );
  if ( options_skip_plasticity==-YES ) return;
  // group_time_fill (manual 6.770): no plasticity while the element is
  // being filled (Professional 02-08-2026: elastic until birth_filled,
  // plastic from the step that reaches it)
  if ( group_time_fill_factor( gr )<1. ) return;

  swit = set_swit(element,-1,"plasti_rule");
  if ( task==GET_FLOW_RULE ) swit = 0;
  if ( swit ) pri( "In PLASTI_RULE" );

  if ( swit ) {
    if      ( task==GET_YIELD_RULE ) 
      pri( "GET_YIELD_RULE" );
    else if ( task==GET_FLOW_RULE ) {
      pri( "GET_FLOW_RULE" );
      pri( "plasti_type", plasti_type );
    }
    else if ( task==GET_FLOW_RULE_GRAD ) {
      pri( "GET_FLOW_RULE_GRAD" );
      pri( "plasti_type", plasti_type );
    }
    pri( "sig", sig, MDIM, MDIM );
  }

  db_get_if_exists( OPTIONS_NONLOCAL, 0, &options_nonlocal, ldum );
  db_get_if_exists( GROUP_MATERI_PLASTI_USER, 0, &group_materi_plasti_user, ldum );
  // wall through group_materi_plasti_bounda (per listed index, C115) or
  // group_materi_plasti_mpc (manual 6.734), group.cc
  if ( plasti_on_boundary )
    plasti_on_boundary_factor = plasti_wall_factor( gr, plasti_on_boundary );

    // mean stress
  sigm = ( sig[0] + sig[4] + sig[8] ) / 3.;
  if ( swit ) pri( "sigm", sigm );

    // deviatoric strains and stresses
  array_move( sig, sig_dev, MDIM*MDIM );
  for ( idim=0; idim<MDIM; idim++ ) sig_dev[idim*MDIM+idim] -= sigm;

    // equivalent stress
  sig_eq = sqrt(scalar_dabs(array_inproduct(sig_dev,sig_dev,MDIM*MDIM))/2.);
  if ( swit ) pri( "sig_eq", sig_eq );

    // geoetechnical convention
  array_multiply( sig, geo_sig, -1., MDIM*MDIM );
  array_multiply( inc_ept, geo_inc_ept, -1., MDIM*MDIM );
  array_multiply( inc_epp, geo_inc_epp, -1., MDIM*MDIM );
  if ( ini.materi_strain_plasti ) array_multiply( old_epp, geo_old_epp, -1., MDIM*MDIM );

  f = NO_YIELD_F;
  if ( get_group_data( GROUP_MATERI_PLASTI_CAMCLAY, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAMCLAY;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAMCLAY;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_camclay" );
      if ( ini.materi_history_variables<2 ) {
        pri( "Error: GROUP_MATERI_PLASTI_CAMCLAY needs 'materi_history_variables 2'" );
        tn::fatal(1);
      }
      m = plasti_data[0];
      // group_materi_plasti_bounda (manual 6.686): on a wall M is reduced
      // by the wall factor (C115, Professional 02-08-2026: validation_13
      // with the right edge as wall = M times 2/3 given explicitly)
      if ( plasti_on_boundary ) m *= plasti_on_boundary_factor;
      kappa = plasti_data[1];
      lambda = plasti_data[2];
      if ( scalar_dabs(lambda-kappa)==0. ) db_error( GROUP_MATERI_PLASTI_CAMCLAY, gr );
      e = old_hisv[0];
      // p0 is the stored preconsolidation pressure (cchis1). The GNU
      // legacy closure derived p0 from the void ratio e and the current
      // pressure p through the 4th material parameter N
      // (p0 = exp((N-kappa*ln(p)-(1+e))/(lambda-kappa))); the
      // Professional layout (manual 2.2.x, group_materi_plasti_camclay
      // 6.689 = M kappa lambda) tracks p0 EXPLICITLY as a history
      // variable (materi_plasti_camclay_history / node_dof -cchis1) and
      // derives N from the initial state. Fall back to the N-based
      // closure only for legacy inputs that still give 4 values AND have
      // no initialized p0.
      p = -sigm;
      p0 = old_hisv[1];
      if ( p0<=0. ) {
        if ( ldum>=4 ) {
          N = plasti_data[3];
          p0 = exp((N-kappa*log(p)-(1+e))/(lambda-kappa));
        }
        else {
          pri( "\nError: GROUP_MATERI_PLASTI_CAMCLAY needs initial p0."
               "\nSpecify initia 'materi_plasti_camclay_history' and initialize"
               " -cchis1 (p0) with control_reset_dof." );
          tn::fatal(1);
        }
      }
      if ( swit ) {
        pri( "e", e );
        pri( "p0", p0 );
      }
      dev = (geo_inc_ept[0]+geo_inc_ept[4]+geo_inc_ept[8]);
      de = -dev*(1.+e);
      devp = (geo_inc_epp[0]+geo_inc_epp[4]+geo_inc_epp[8]);
      dp0 = devp * p0 * (1.+e)/(lambda-kappa);
      if ( swit ) {
        pri( "dev", dev );
        pri( "devp", devp );
        pri( "de", de );
        pri( "dp0", dp0 );
      }
      e += de;
      p0 += dp0;
      q = sqrt( 
        0.5*( scalar_square(geo_sig[0]-geo_sig[4])+
              scalar_square(geo_sig[4]-geo_sig[8])+
              scalar_square(geo_sig[0]-geo_sig[8]) ) + 
        3.*( scalar_square(geo_sig[1]) +
             scalar_square(geo_sig[2]) +
             scalar_square(geo_sig[5]) ) );
      f_yield = q*q - m*m*(p*(p0-p));
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_CAMCLAY;
        }
        if ( swit ) pri( "f_yield", f_yield );

        new_hisv[0] = e;
        new_hisv[1] = p0;
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_GENCAM_BONDED, gr, element,
      new_unknowns, plasti_data, length, GET_IF_EXISTS ) ) {
      // bonded-soil Cam clay (manual Professional 6.700, 4.21, 4.38; Nova
      // bonded-soil model, see manual-user page of the record):
      // p* = p + p_t, p_c = p_s + p_m + p_t, p_t = k p_m;
      // yield f and plastic potential g of the Lagioia-Puzrin-Potts form;
      // dp_s = rho_s p_s (deps_v^p + xi_s deps_s^p),
      // dp_m = -rho_m p_m (|deps_v^p| + xi_m deps_s^p).
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_GENCAM_BONDED;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_GENCAM_BONDED;
    if ( test1 || test2 || test3 ) {
      double gc_mu_f=0., gc_alpha_f=0., gc_M_f=0., gc_mu_g=0., gc_alpha_g=0.,
        gc_M_g=0., gc_rho_s=0., gc_xi_s=0., gc_rho_m=0., gc_xi_m=0., gc_k=0.,
        gc_ps=0., gc_pm=0., gc_pt=0., gc_pc=0., gc_devp=0., gc_desp=0.,
        gc_dev[MDIM*MDIM];
      if ( swit ) pri( "plasti_gencam_bonded" );
      if ( length!=11 ) db_error( GROUP_MATERI_PLASTI_GENCAM_BONDED, gr );
      gc_mu_f = plasti_data[0]; gc_alpha_f = plasti_data[1]; gc_M_f = plasti_data[2];
      gc_mu_g = plasti_data[3]; gc_alpha_g = plasti_data[4]; gc_M_g = plasti_data[5];
      gc_rho_s = plasti_data[6]; gc_xi_s = plasti_data[7];
      gc_rho_m = plasti_data[8]; gc_xi_m = plasti_data[9]; gc_k = plasti_data[10];
      if ( gc_mu_f<=0. || gc_alpha_f<0. || gc_M_f<=0. ||
           gc_mu_g<=0. || gc_alpha_g<0. || gc_M_g<=0. ||
           gc_rho_s<0. || gc_rho_m<0. || gc_k<0. )
        db_error( GROUP_MATERI_PLASTI_GENCAM_BONDED, gr );
      if ( !ini.materi_plasti_gencam_bonded_history ) {
        pri( "\nError: group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils"
             " needs initia 'materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history'." );
        tn::fatal(TN_EXIT_STATUS);
      }
      gc_ps = old_hisv[0];
      gc_pm = old_hisv[1];
      if ( gc_ps<=0. || gc_pm<0. ) {
        pri( "\nError: group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils"
             " needs an initial p_s > 0 and p_m >= 0."
             "\nInitialize -gencamhis0 (p_s) and -gencamhis1 (p_m), for example with control_reset_dof." );
        tn::fatal(TN_EXIT_STATUS);
      }
      p = -sigm;
      q = sqrt(
        0.5*( scalar_square(geo_sig[0]-geo_sig[4])+
              scalar_square(geo_sig[4]-geo_sig[8])+
              scalar_square(geo_sig[0]-geo_sig[8]) ) +
        3.*( scalar_square(geo_sig[1]) +
             scalar_square(geo_sig[2]) +
             scalar_square(geo_sig[5]) ) );
      if ( task==GET_YIELD_RULE ) {
          // hardening with the current plastic strain increment
          // (compression positive), integrated exactly for constant rates
        gc_devp = geo_inc_epp[0] + geo_inc_epp[4] + geo_inc_epp[8];
        array_move( geo_inc_epp, gc_dev, MDIM*MDIM );
        for ( idim=0; idim<MDIM; idim++ ) gc_dev[idim*MDIM+idim] -= gc_devp/3.;
        gc_desp = sqrt( 2./3.*scalar_dabs(array_inproduct(gc_dev,gc_dev,MDIM*MDIM)) );
        gc_ps *= exp( gc_rho_s*(gc_devp+gc_xi_s*gc_desp) );
        gc_pm *= exp( -gc_rho_m*(scalar_dabs(gc_devp)+gc_xi_m*gc_desp) );
      }
      gc_pt = gc_k*gc_pm;
      gc_pc = gc_ps + gc_pm + gc_pt;
      if ( swit ) {
        pri( "p_s", gc_ps );
        pri( "p_m", gc_pm );
        pri( "p", p );
        pri( "q", q );
      }
      if ( task==GET_YIELD_RULE ) {
        f_yield = gencam_yield( gc_mu_f, gc_alpha_f, gc_M_f, p+gc_pt, q, gc_pc );
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_GENCAM_BONDED;
        }
        if ( swit ) pri( "f_yield", f_yield );
        new_hisv[0] = gc_ps;
        new_hisv[1] = gc_pm;
      }
      else {
        assert( task==GET_FLOW_RULE );
          // only the gradient of the potential is used
        f_flow = gencam_potential( gc_mu_g, gc_alpha_g, gc_M_g, p+gc_pt, q, gc_pc );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_CAP, gr, element, new_unknowns, 
    plasti_data, length, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAP;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAP;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_cap" );
        /* get data */
      c = plasti_data[0];
      phi = plasti_data[1];
      alpha = plasti_data[2];
      R = plasti_data[3];
      epp_vol = scalar_dabs( new_unknowns[ini.epp_indx+0] + new_unknowns[ini.epp_indx+3] + 
        new_unknowns[ini.epp_indx+5] );
        /* epp_vol-pb table */
      length -= 4;
      if ( !table_xy( &plasti_data[4], "GROUP_MATERI_PLASTI_CAP",
          length, epp_vol, pb ) ) db_error( GROUP_MATERI_PLASTI_CAP, gr );
        /* invariants */
      p = -sigm;
      t = sqrt(3.) * sig_eq; 
        /* pa */
      tmp = (1.+R*tan(phi));
      if ( tmp==0. ) db_error( GROUP_MATERI_PLASTI_CAP, gr );
      pa = (pb-R*c)/tmp;
        /* yield rule and flow rule */
      if ( cos(phi)==0. ) db_error( GROUP_MATERI_PLASTI_CAP, gr );
      tmp = 1. + alpha - (alpha/cos(phi));
      if ( tmp==0. ) db_error( GROUP_MATERI_PLASTI_CAP, gr );
      f_yield = sqrt( scalar_square(p-pa) + scalar_square(R*t/tmp) ) - 
        R*(c+pa*tan(phi));
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_CAP;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_CAP1, gr, element, new_unknowns, 
    plasti_data, length, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAP1;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_CAP1;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_cap1" );
        // manual Professional 6.691 (theory cap1): 8 parameters
        // phi c M lambda_star kappa_star K_ref p_ref m. M is READ from
        // the record (typically 6*sin(phi)/(3-sin(phi))). Surface:
        // f = q^2/M^2 + p*(p* - p*c) with p* = p + c*cot(phi),
        // p*c = pc + c*cot(phi), pc the materi_plasti_cap1_history
        // node dof (initial value given via node_dof). The hardening
        // (stress.cc) grows pc with the cap plastic volume strain, so
        // the surface translates along the p axis. Combined with shear
        // laws (DP, MC, ...) the standard driver picks the largest f.
      c = plasti_data[0];
      phi = plasti_data[1];
      M = plasti_data[2];
        // cot(phi) diverges at phi=0: the manual expects phi>0; the
        // tension pole at phi=pi/2 (cot = 0) is also rejected
      if ( cos(phi)==0. || sin(phi)==0. ) db_error( GROUP_MATERI_PLASTI_CAP1, gr );
      if ( M==0. ) db_error( GROUP_MATERI_PLASTI_CAP1, gr );
      if ( !ini.materi_plasti_cap1_history ) {
        pri( "Error: GROUP_MATERI_PLASTI_CAP1 needs initia 'materi_plasti_cap1_history'" );
        tn::fatal(TN_EXIT_STATUS);
      }
      pc = scalar_dabs( new_unknowns[ini.cap1_indx] ); // C68b: c1his <= 0 stored
        // invariants: p compression-positive; q invariant to the sign
      p = -( sig[0] + sig[4] + sig[8] ) / 3.;
      q = sqrt( 
        0.5*( scalar_square(sig[0]-sig[4])+
              scalar_square(sig[4]-sig[8])+
              scalar_square(sig[0]-sig[8]) ) + 
        3.*( scalar_square(sig[1]) +
             scalar_square(sig[2]) +
             scalar_square(sig[5]) ) );
      tmp = c * cos(phi) / sin(phi);
      p_star = p + tmp;
      pc_star = pc + tmp;
      f_yield = q*q/(M*M) + p_star*(p_star - pc_star);
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_CAP1;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_HARDSOIL, gr, element, new_unknowns,
    plasti_data, length, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_HARDSOIL;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_HARDSOIL;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_hardsoil" );
        // manual Professional 6.703 + theory "Hardening-Soil model":
        // 4 parameters phi c psi Rf. The yield function reads
        // f = q/(E50*(1 - q/qa)) - 2*q/Eur - gamma_p with q the
        // equivalent shear stress, qa = qf/Rf the asymptotic shear
        // stress and gamma_p the equivalent plastic shear strain
        // (here the materi_plasti_kappa dof, see below). E50 and Eur
        // are the power-law moduli of group_materi_elasti_hardsoil
        // evaluated at the CURRENT minor principal stress sig3
        // (coupled elasticity-plasticity, one-step lag documented).
        // The manual does not give the explicit qf; standard Schanz:
        // at Mohr-Coulomb failure in triaxial (q = sig1 - sig3,
        // sig1 = sig3*(1+sin(phi))/(1-sin(phi)) +
        // 2c*cos(phi)/(1-sin(phi))) qf = sig1 - sig3 =
        // 2*sin(phi)*(sig3 + c*cot(phi))/(1-sin(phi)) with sig3 the
        // minor principal stress in the manual (compression-positive)
        // convention: sig3_manual = -sig3_code + c*cot(phi),
        // sig3_code = largest algebraic eigenvalue (least compressive).
        // q is capped at qf (Mohr-Coulomb failure). Flow: the gradient
        // of q plus the volumetric part of the mobilized dilatancy angle
        // (Rowe, from psi; C207), added in GET_FLOW_RULE_GRAD.
      phi = plasti_data[0];
      c = plasti_data[1];
      hs_Rf = plasti_data[3];
      if ( sin(phi)<=0. || cos(phi)<=0. ) db_error( GROUP_MATERI_PLASTI_HARDSOIL, gr );
      if ( hs_Rf<=0. ) db_error( GROUP_MATERI_PLASTI_HARDSOIL, gr );
      if ( !get_group_data( GROUP_MATERI_ELASTI_HARDSOIL, gr, element,
          new_unknowns, hs_elasti, ldum, GET_IF_EXISTS ) ) {
        pri( "Error: GROUP_MATERI_PLASTI_HARDSOIL needs group_materi_elasti_hardsoil" );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( hs_elasti[0]<=0. || hs_elasti[4]<=0. )
        db_error( GROUP_MATERI_ELASTI_HARDSOIL, gr );
      hs_ccot = 0.;
      if ( c!=0. ) hs_ccot = c * cos(phi) / sin(phi);
        // minor principal stress: largest algebraic eigenvalue (the
        // manual's sig3, least compressive; see the elastic block)
      matrix_eigenvalues( sig, sig_princ );
      hs_sig3 = sig_princ[0];
      for ( i=1; i<MDIM; i++ )
        if ( sig_princ[i]>hs_sig3 ) hs_sig3 = sig_princ[i];
      hs_base = -hs_sig3 + hs_ccot;
      hs_E50 = hs_elasti[0];
      hs_Eur = hs_elasti[4];
      if ( hs_base>0. ) {
        if ( hs_elasti[1]+hs_ccot<=0. || hs_elasti[5]+hs_ccot<=0. )
          db_error( GROUP_MATERI_ELASTI_HARDSOIL, gr );
        hs_E50 = hs_elasti[0] *
          scalar_power( hs_base/(hs_elasti[1]+hs_ccot), hs_elasti[3] );
        hs_Eur = hs_elasti[4] *
          scalar_power( hs_base/(hs_elasti[5]+hs_ccot), hs_elasti[3] );
      }
      if ( hs_elasti[3]==0. ) { hs_E50 = hs_elasti[0]; hs_Eur = hs_elasti[4]; }
        // base <= 0 (sig3 very tensile beyond the cohesion): E = Eref
        // (same clamp as the elastic block) and the yield surface does
        // not exist -> no yielding from the hardsoil law (documented;
        // use a tension cut-off for those states)
      if ( hs_base<=0. ) {
        f_yield = NO_YIELD_F;
        f_flow = NO_YIELD_F;
      }
      else {
          // gamma_p: the accumulated plastic strain size kappa
          // (materi_plasti_kappa dof, kappa = int sqrt(0.5*deps_p:deps_p),
          // the same measure the manual calls "equivalent plastic shear
          // strain"; the yield function is calibrated to it, see
          // manual-developer) plus the optional extra initial
          // contribution from control_materi_plasti_hardsoil_gammap_initial
          // (stored per element by set_stress on the first timestep)
        // gamma_p (C157, = Professional 02-08-2026): the hardening-soil
        // measure |eps1 - eps2 - eps3| of the HARDSOIL plastic strain
        // (materi_strain_plasti_hardsoil), principal values in the
        // geotechnical convention, eps1 the most compressive (Schanz et
        // al. 1999: gamma_p = 2 eps1_p - eps_v_p). new_unknowns holds its
        // step-start value (stress.cc set_stress hist_unknowns), so the
        // surface is frozen during the return. Before: the
        // materi_plasti_kappa dof, which the Professional neither needs
        // nor reads.
        gammap = 0.;
        if ( ini.materi_strain_plasti_hardsoil ) {
          double hs_epp[MDIM*MDIM], hs_epp_princ[MDIM], hs_e1 = 0.,
            hs_scale = 0.;
          long int hs_k = 0;
          for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ ) {
              hs_epp[idim*MDIM+jdim] = hs_epp[jdim*MDIM+idim] =
                -new_unknowns[ini.hsepp_indx+hs_k*ini.nder];
              hs_scale = scalar_dmax( hs_scale,
                scalar_dabs(new_unknowns[ini.hsepp_indx+hs_k*ini.nder]) );
              hs_k++;
            }
          }
          if ( hs_scale>0. ) {
            // scaled to entries of order 1. Needed until C186, when
            // matrix_eigenvalues was wrong for small entries; kept, as
            // removing it only moves the round-off of the double root of
            // a triaxial state (sigyy 8e-8 relative)
            array_multiply( hs_epp, hs_epp, 1./hs_scale, MDIM*MDIM );
            matrix_eigenvalues( hs_epp, hs_epp_princ );
            array_multiply( hs_epp_princ, hs_epp_princ, hs_scale, MDIM );
            hs_e1 = hs_epp_princ[0];
            for ( i=1; i<MDIM; i++ )
              if ( hs_epp_princ[i]>hs_e1 ) hs_e1 = hs_epp_princ[i];
            gammap = scalar_dabs( 2.*hs_e1 -
              ( hs_epp_princ[0] + hs_epp_princ[1] + hs_epp_princ[2] ) );
          }
        }
        hs_gp_extra = 0.;
        ldum = 0;
        db_get_if_exists( ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL, element,
          &hs_gp_extra, ldum );
        gammap += hs_gp_extra;
        q = hardsoil_q( sig, rdum );
        hs_qf = hardsoil_failure( phi, c, plasti_on_boundary, hs_sig3, rdum );
        hs_qa = hs_qf / hs_Rf;
          // yield function multiplied by (1 - q/qa) > 0 (C157): the same
          // surface for q < qa, continuous and positive beyond the
          // asymptote, so a trial with q >= qa is returned (the
          // Professional does; before, f = DBL_MAX/1e6 there and the
          // point stayed elastic).
        f_yield = q/hs_E50 - ( 1. - q/hs_qa ) * ( 2.*q/hs_Eur + gammap );
          // failure surface (C207, 2026-12-19): q is capped at qf, the
          // Mohr-Coulomb failure stress in a triaxial state (Professional
          // 02-08-2026: sigyy -369.0125 = -100 - qf in an axisymmetric
          // triaxial test, the hyperbola alone passed it). Scaled by E50
          // to the strain units of the hyperbola; f is their maximum.
        f_yield = scalar_dmax( f_yield, ( q - hs_qf ) / hs_E50 );
          // flow: the gradient of q = sig1 - sig3; the dilatancy part of
          // the mobilized dilatancy angle is added in GET_FLOW_RULE_GRAD
          // (hardsoil_sin_psi_mobilized, at the step-start stress)
        f_flow = q;
      }
      if ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_HARDSOIL;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }

  if ( get_group_data( GROUP_MATERI_PLASTI_COMPRESSION, gr, element, new_unknowns, 
    plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_COMPRESSION;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_COMPRESSION;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_compression" );
      sig_yield = plasti_data[0];
      if ( swit ) pri( "sig_yield", sig_yield );
      matrix_eigenvalues( sig, sig_princ );
      if ( swit ) pri( "sig_princ", sig_princ, MDIM );
      tmp_sig_eq = 0.;
      for ( idim=0; idim<MDIM; idim++ ) {
        if ( sig_princ[idim]<0. ) {
          tmp_sig_eq += sig_princ[idim] * sig_princ[idim];
        }
      }
      tmp_sig_eq = sqrt( scalar_dabs(tmp_sig_eq) ); 
      f_yield = tmp_sig_eq - sig_yield;
      f_flow = tmp_sig_eq - sig_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_COMPRESSION;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
    // group_materi_plasti_diprisco_density: the ten diprisco data are
    // interpolated linearly between the loose set {first ten} and the dense
    // set {next ten} with the current void ratio e {history variable 12}:
    // w = {el-e}/{el-ed} clamped to [0,1]; e evolves with the total
    // volumetric strain, e_new = e + {1+e} * tr{inc_ept}
  prisco_record = GROUP_MATERI_PLASTI_DIPRISCO;
  if ( get_group_data( GROUP_MATERI_PLASTI_DIPRISCO_DENSITY, gr, element, 
      new_unknowns, plasti_data, ldum, GET_IF_EXISTS ) ) {
    prisco_record = GROUP_MATERI_PLASTI_DIPRISCO_DENSITY;
    prisco_el = plasti_data[20];
    prisco_ed = plasti_data[21];
    if ( prisco_el<=prisco_ed ) {
      pri( "Error in group_materi_plasti_diprisco_density. The el should be larger than the ed." );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( ini.materi_history_variables<12 ) {
      pri( "Error: group_materi_plasti_diprisco_density needs materi_plasti_diprisco_history 12." );
      tn::fatal(TN_EXIT_STATUS);
    }
    prisco_e = old_hisv[MDIM*MDIM+2];
    prisco_w = ( prisco_el - prisco_e ) / ( prisco_el - prisco_ed );
    if ( prisco_w<0. ) prisco_w = 0.;
    if ( prisco_w>1. ) prisco_w = 1.;
    for ( i=0; i<10; i++ )
      plasti_data[i] = ( 1. - prisco_w ) * plasti_data[i] + 
        prisco_w * plasti_data[10+i];
    new_hisv[MDIM*MDIM+2] = prisco_e + ( 1. + prisco_e ) * 
      ( inc_ept[0] + inc_ept[4] + inc_ept[8] );
    if ( swit ) {
      pri( "prisco_e", prisco_e );
      pri( "prisco_w", prisco_w );
    }
  }
  if ( prisco_record==GROUP_MATERI_PLASTI_DIPRISCO_DENSITY ||
       get_group_data( GROUP_MATERI_PLASTI_DIPRISCO, gr, element, new_unknowns, 
    plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_DIPRISCO;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_DIPRISCO;
    if ( test1 || test2 || test3 ) {
      get_group_data( GROUP_MATERI_PLASTI_DIPRISCO_RT, gr, element, new_unknowns, 
        &prisco_rt, ldum, GET_IF_EXISTS );
        // geotechnical notation
      array_multiply( sig, geo_sig, -1., MDIM*MDIM );
      array_multiply( inc_epp, geo_inc_epp, -1., MDIM*MDIM );
      array_multiply( old_epp, geo_old_epp, -1., MDIM*MDIM );
      if ( swit ) pri( "plasti_diprisco" );
      assert( ini.materi_history_variables>=11 );
      sigm = ( geo_sig[0] + geo_sig[4] + geo_sig[8] ) / 3.;
      array_move( geo_sig, sig_dev, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) sig_dev[idim*MDIM+idim] -= sigm;
      if ( swit ) pri( "sig_dev", sig_dev, MDIM, MDIM );
        // history variables
      array_move( old_hisv, prisco_chi, MDIM*MDIM );
      tmp = array_size( prisco_chi, MDIM*MDIM );
        // C166: a zero chi tensor (history never initialised) is an
        // input error, as in the Professional
      if ( tmp==0. ) {
        pri( "Error, illegal history variables for GROUP_MATERI_PLASTI_DIPRISCO" );
        exit_tn_on_error();
      }
      array_multiply( prisco_chi, prisco_chi, 1./tmp, MDIM*MDIM );
      prisco_beta = old_hisv[MDIM*MDIM];
      prisco_rc = - old_hisv[MDIM*MDIM+1];
        // user data
      prisco_gamma = plasti_data[0];
      prisco_betafhat = plasti_data[1];
      prisco_bp = plasti_data[2];
      prisco_cp = plasti_data[3];
      prisco_tp = plasti_data[4];
      prisco_thetahat_c = plasti_data[5];
      prisco_thetahat_e = plasti_data[6];
      prisco_ksi_c = plasti_data[7];
      prisco_ksi_e = plasti_data[8];
      prisco_betaf0 = plasti_data[9];
        // fixed data
      prisco_r = array_inproduct( geo_sig, prisco_chi, MDIM*MDIM );
      if ( prisco_bp<=0. ) db_error( prisco_record, gr );
      if ( swit ) {
        pri( "prisco_chi", prisco_chi, MDIM*MDIM );
        pri( "prisco_betaf", prisco_betaf );
        pri( "prisco_rc", prisco_rc );
        pri( "prisco_gamma", prisco_gamma );
        pri( "prisco_betafhat", prisco_betafhat );
        pri( "prisco_bp", prisco_bp );
        pri( "prisco_cp", prisco_cp );
        pri( "prisco_tp", prisco_tp );
        pri( "prisco_thetahat_c", prisco_thetahat_c );
        pri( "prisco_thetahat_e", prisco_thetahat_e );
        pri( "prisco_ksi_c", prisco_ksi_c );
        pri( "prisco_ksi_e", prisco_ksi_e );
        pri( "prisco_r", prisco_r );
      }
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          prisco_ss[ind] = geo_sig[ind] - prisco_r * prisco_chi[ind];
          if ( scalar_dabs(prisco_r)<EPS_PRISCO_1 ) {
            prisco_etas[ind] = 0.;
          }
          else
            prisco_etas[ind] = prisco_ss[ind] * sqrt(3.) / (prisco_r+prisco_rt); 
        }
      }
      if ( swit ) {
        pri( "prisco_ss", prisco_ss, MDIM, MDIM );
        pri( "prisco_etas", prisco_etas, MDIM, MDIM );
      }
      prisco_j2eta = array_inproduct( prisco_etas, prisco_etas, MDIM*MDIM );
      matrix_ab( prisco_etas, prisco_etas, work, MDIM, MDIM, MDIM );
      prisco_j3eta = array_inproduct( work, prisco_etas, MDIM*MDIM );
      if ( swit ) {
        pri( "prisco_j2eta", prisco_j2eta );
        pri( "prisco_j3eta", prisco_j3eta );
      }
        // betaf calculation
      prisco_betaf = prisco_betafhat + ( prisco_betaf0 - prisco_betafhat ) *
        exp( - prisco_beta * prisco_tp );
        // second yield function
      prisco_r1tmp = (prisco_rc/sqrt(3.))*EPS_PRISCO_2;
      prisco_r2tmp = 0.;
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          if ( prisco_etas[ind]>prisco_r2tmp ) prisco_r2tmp = prisco_etas[ind];
        }
      }
      if ( prisco_r<prisco_r1tmp && task==GET_YIELD_RULE && prisco_rt==0. ) {
        f_yield = NO_YIELD_F;
        f_flow = NO_YIELD_F;
      }
      else if ( prisco_r2tmp >= 2.7 && task==GET_YIELD_RULE ) {
        f_yield = NO_YIELD_F;
        f_flow = NO_YIELD_F;
      }
      else {
          // normal yield rule and flow rule
        tmp = (prisco_r+prisco_rt)/(prisco_rc+prisco_rt);
        f_yield = 3. * prisco_betaf * ( prisco_gamma - 3. ) * 
          log ( scalar_dabs(tmp) ) -
          prisco_gamma * prisco_j3eta + (9./4.) * ( prisco_gamma - 1. ) * prisco_j2eta;
        f_flow  = 9. * ( prisco_gamma - 3. ) * 
          log ( scalar_dabs(tmp) ) -
          prisco_gamma * prisco_j3eta + (9./4.) * ( prisco_gamma - 1. ) * prisco_j2eta;
      }
      tmp = ( prisco_etas[0] + prisco_etas[4] + prisco_etas[8] ) ;
        // load angle
      array_set( &prisco_st1[0][0], 0., MDIM*MDIM );
      array_set( &prisco_st2[0][0], 0., MDIM*MDIM );
      prisco_st1[0][0] = 0.8164965809;
      prisco_st1[1][1] = - prisco_st1[0][0] / 2.;
      prisco_st1[2][2] = - prisco_st1[0][0] / 2.;
      tmp = array_size( geo_sig, MDIM*MDIM );
      if ( tmp!=0. )
        array_multiply( geo_sig, &prisco_sv0[0][0], 1./tmp, MDIM*MDIM );
      else 
        array_set( &prisco_sv0[0][0], 0., MDIM*MDIM );

      prisco_r0 = prisco_chi[0]+prisco_chi[4]+prisco_chi[8];
      prisco_st0 = prisco_sv0[0][0]+prisco_sv0[1][1]+
                   prisco_sv0[2][2];

      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          prisco_rv[idim][jdim] = prisco_chi[ind];
          prisco_st[idim][jdim] = prisco_sv0[idim][jdim];
          if ( idim==jdim ) {
            prisco_rv[idim][jdim] -= prisco_r0/3.;
            prisco_st[idim][jdim] -= prisco_st0/3.;
          }
          prisco_rr[idim][jdim] = prisco_st[idim][jdim] - prisco_rv[idim][jdim];
        }
      }
      if ( swit ) {
        pri( "prisco_betaf", prisco_betaf );
        pri( "prisco_r0", prisco_r0 );
        pri( "prisco_st0", prisco_st0 );
        pri( "prisco_sv0", &prisco_sv0[0][0], MDIM*MDIM );
        pri( "prisco_rv", &prisco_rv[0][0], MDIM*MDIM );
        pri( "prisco_st", &prisco_st[0][0], MDIM*MDIM );
        pri( "prisco_rr", &prisco_rr[0][0], MDIM*MDIM );
      }
      tmp = array_size( &prisco_rr[0][0], MDIM*MDIM );
      if ( tmp<EPS_PRISCO_1 ) tmp = EPS_PRISCO_1;
      array_multiply( &prisco_rr[0][0], &prisco_rr[0][0], 1./tmp, MDIM*MDIM );
//        alternative method
//      matrix_eigenvalues( &prisco_rr[0][0], work );
//      prisco_st2[0][0] = work[0];
//      prisco_st2[1][1] = work[1];
//      prisco_st2[2][2] = work[2];
      tmp1 = (prisco_rr[0][0]+prisco_rr[1][1])/2.;
      tmp2 = (prisco_rr[0][0]-prisco_rr[1][1])/2.;
      tmp2 = tmp2*tmp2+prisco_rr[0][1]*prisco_rr[0][1];
      tmp2 = sqrt(tmp2);
      prisco_st2[0][0] = tmp1+tmp2;
      prisco_st2[1][1] = tmp1-tmp2;
      prisco_st2[2][2] = prisco_rr[2][2];

      prisco_b4 = array_inproduct( &prisco_st2[0][0], &prisco_st1[0][0], MDIM*MDIM );
      prisco_b7 = scalar_dabs(prisco_b4);
      if ( prisco_b7>1. ) prisco_b7 = 1.;
      if ( prisco_b4>1. ) prisco_b4 = 1.;
      if ( prisco_b4<0. ) prisco_b4 = -prisco_b7;
      prisco_b5 = acos(prisco_b4); 
      if ( prisco_b5<(1./3)*PIRAD ) {
        prisco_b5 = scalar_dabs(prisco_b5);
      }
      else {
        if ( prisco_b5<(3./3.)*PIRAD ) {
          prisco_b5 = prisco_b5 - (2./3.)*PIRAD;
          prisco_b5 = scalar_dabs(prisco_b5);
        }
        else {
          if ( prisco_b5<(5./3.)*PIRAD ) {
            prisco_b5 = prisco_b5 - (4./3.)*PIRAD;
            prisco_b5 = scalar_dabs(prisco_b5);
          }
        }
      }
        // ksi, theta
      prisco_ksi = 0.5*(prisco_ksi_c+prisco_ksi_e) +
        0.5*(prisco_ksi_c-prisco_ksi_e)*(2.*prisco_b5*prisco_b5-4.*prisco_b5+1.);
      prisco_thetahat = 0.5*(prisco_thetahat_c+prisco_thetahat_e) +
        0.5*(prisco_thetahat_c-prisco_thetahat_e)*(2.*prisco_b5*prisco_b5-4.*prisco_b5+1.);
      prisco_theta = prisco_thetahat;
      if ( swit ) {
        pri( "prisco_b4", prisco_b4 );
        pri( "prisco_b5", prisco_b5 );
        pri( "prisco_b7", prisco_b7 );
        pri( "prisco_kinc", prisco_kinc );
        pri( "prisco_ksi", prisco_ksi );
        pri( "prisco_thetahat", prisco_thetahat );
        pri( "prisco_theta", prisco_theta );
      }
      tmp1 = array_inproduct( geo_inc_epp, prisco_chi, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          prisco_epinc[ind] = geo_inc_epp[ind] - tmp1 * prisco_chi[ind];
        }
      }
      tmp2 = prisco_ksi * array_size( prisco_epinc, MDIM*MDIM );
      prisco_rc += (prisco_rc/prisco_bp) * ( tmp1 + tmp2 );
      if (prisco_rc <= EPS_PRISCO_2) prisco_rc = EPS_PRISCO_2;
      if ( swit ) {
        pri( "prisco_epinc", prisco_epinc, MDIM, MDIM );
        pri( "tmp1", tmp1 );
        pri( "tmp2", tmp2 );
        pri( "prisco_rc", prisco_rc );
      }
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          prisco_chihat[ind] = prisco_rr[idim][jdim] * sin( prisco_theta );
          if ( idim==jdim ) prisco_chihat[ind] += cos( prisco_theta ) / sqrt( 3. );
        }
      }
      prisco_kinc = prisco_cp * array_size( geo_inc_epp, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          ind = idim*MDIM+jdim;
          prisco_chi[ind] += prisco_kinc * ( prisco_chihat[ind] - prisco_chi[ind] );
        }
      }
      array_normalize( prisco_chi, MDIM*MDIM );
      if ( swit ) {
        pri( "prisco_chihat", prisco_chihat, MDIM, MDIM );
        pri( "prisco_chi", prisco_chi, MDIM, MDIM );
      }
      array_move( geo_old_epp, work, MDIM*MDIM );
      array_add( work, geo_inc_epp, work, MDIM*MDIM );
      tmp1 = (work[0] + work[4] + work[8])/3. ;
      tmp2 = (geo_inc_epp[0] + geo_inc_epp[4] + geo_inc_epp[8])/3. ;
      array_move( work, prisco_epp_dev, MDIM*MDIM );
      array_move( geo_inc_epp, prisco_incepp_dev, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) {
        ind = idim*MDIM + idim;
        prisco_epp_dev[ind] -= tmp1;
        prisco_incepp_dev[ind] -= tmp2;
      }

      if ( swit ) {
        pri( "prisco_epp_dev", prisco_epp_dev, MDIM*MDIM );
        pri( "prisco_incepp_dev", prisco_incepp_dev, MDIM*MDIM );
      }
      tmp1 = array_inproduct( prisco_epp_dev, prisco_incepp_dev, MDIM*MDIM );
      tmp2 = array_inproduct( prisco_epp_dev, prisco_epp_dev, MDIM*MDIM );
      tmp2 = sqrt( scalar_dabs( tmp2 ) ); 
      if ( tmp2<EPS_PRISCO_1 ) tmp2 = EPS_PRISCO_1;
      tmp = tmp1 / tmp2;
      prisco_beta += tmp;
      if ( swit ) pri( "prisco_beta new", prisco_beta );
      array_move( prisco_chi, new_hisv, MDIM*MDIM );
      new_hisv[MDIM*MDIM] = prisco_beta;
      new_hisv[MDIM*MDIM+1] = - prisco_rc;
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_DIPRISCO;
        }
        if ( swit ) {
          pri( "f_yield", f_yield );
          pri( "new_hisv", new_hisv, ini.materi_history_variables );
        }
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( mohr_coul_hs_data( element, gr, new_unknowns, phi, c, phi_flow ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_mohr_coul_hardening_softening" );
      if ( plasti_on_boundary ) {
        // wall reduction of phi, phi_flow and c (manual 6.687, C114)
        phi *= plasti_on_boundary_factor;
        phi_flow *= plasti_on_boundary_factor;
        c *= plasti_on_boundary_factor;
      }
      yield_principal_stresses( sig, sig_princ );
      {
        double sig_max = sig_princ[0], sig_min = sig_princ[0];
        long int ipr;
        for ( ipr=1; ipr<MDIM; ipr++ ) {
          if ( sig_princ[ipr]>sig_max ) sig_max = sig_princ[ipr];
          if ( sig_princ[ipr]<sig_min ) sig_min = sig_princ[ipr];
        }
        f_yield = 0.5*(sig_max-sig_min) + 0.5*(sig_max+sig_min)*sin(phi)
                 - c*cos(phi);
        f_flow  = 0.5*(sig_max-sig_min) + 0.5*(sig_max+sig_min)*sin(phi_flow)
                 - c*cos(phi);
      }
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHR_COUL;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHR_COUL;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_mohr_coul" );
      phi = plasti_data[0];
      c = plasti_data[1];
      phi_flow = plasti_data[2];
      if ( plasti_on_boundary ) {
        // wall reduction of phi, phi_flow and c (manual 6.687, C114)
        phi *= plasti_on_boundary_factor;
        phi_flow *= plasti_on_boundary_factor;
        c *= plasti_on_boundary_factor;
      }
      // Mohr-Coulomb (manual Professional: 0.5(sig1-sig3) +
      // 0.5(sig1+sig3) sin(phi) - c cos(phi) = 0, sig1 the LARGEST and
      // sig3 the SMALLEST principal stress, tension-positive). The flow
      // rule uses phi_flow (non-associative when different).
      yield_principal_stresses( sig, sig_princ );
      {
        double sig_max = sig_princ[0], sig_min = sig_princ[0];
        long int ipr;
        for ( ipr=1; ipr<MDIM; ipr++ ) {
          if ( sig_princ[ipr]>sig_max ) sig_max = sig_princ[ipr];
          if ( sig_princ[ipr]<sig_min ) sig_min = sig_princ[ipr];
        }
        f_yield = 0.5*(sig_max-sig_min) + 0.5*(sig_max+sig_min)*sin(phi)
                 - c*cos(phi);
        f_flow  = 0.5*(sig_max-sig_min) + 0.5*(sig_max+sig_min)*sin(phi_flow)
                 - c*cos(phi);
      }
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_MOHR_COUL;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_DRUCKPRAG, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    tension_cutoff = -NO;
    db_get_if_exists( GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONCUTOFF, 0, &tension_cutoff, ldum );
    tension_limit = -NO;
    db_get_if_exists( GROUP_MATERI_PLASTI_DRUCKPRAG_TENSIONLIMIT, 0, &tension_limit, ldum );
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG;
    test3 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG_APEX;
    test4 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG;
    test5 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG_APEX;
    if ( test1 || test2 || test3 || test4 || test5 ) {
      if ( swit ) pri( "check plasti_druckprag" );
      phi = plasti_data[0];
      phi_flow = plasti_data[2];
      c = plasti_data[1];
      if ( plasti_on_boundary ) {
        // wall reduction of phi, phi_flow and c (manual 6.687, C114)
        phi *= plasti_on_boundary_factor;
        phi_flow *= plasti_on_boundary_factor;
        c *= plasti_on_boundary_factor;
      }
      alpha = 2.*sin(phi)/((3.-sin(phi))*sqrt(3.));
      alpha_flow = 2.*sin(phi_flow)/((3.-sin(phi_flow))*sqrt(3.));
      K = 6.*c*cos(phi)/((3.-sin(phi))*sqrt(3.));
      K_flow = 6.*c*cos(phi_flow)/((3.-sin(phi_flow))*sqrt(3.));
      test1 = task==GET_YIELD_RULE&&plasti_type==-NONE && phi>0.;
      test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG_APEX;
      test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG_APEX;
      if ( test1 || test2 || test3 ) {
          // separate yield and flow rule for apex
        matrix_eigenvalues( sig, sig_princ );
        array_set( sig_princ_apex, c*cos(phi)/sin(phi), MDIM );
        array_set( e_vec, 1./sqrt(3.), MDIM );
        array_subtract( sig_princ, sig_princ_apex, f_vec, MDIM );
        in_apex = array_inproduct(f_vec,e_vec,MDIM)>0. && tension_cutoff==-YES;
        if ( in_apex || plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG_APEX ) {
          f_yield = array_size( f_vec, MDIM );
          f_flow = array_size( f_vec, MDIM );
        }
        else {
          f_yield = NO_YIELD_F;
          f_flow = NO_YIELD_F;
        }
        if      ( task==GET_YIELD_RULE ) {
          if (  f_yield>f ) {
            f = f_yield;
            tmp_plasti_type = GROUP_MATERI_PLASTI_DRUCKPRAG_APEX;
          }
          if ( swit ) pri( "f_yield", f_yield );
        }
        else {
          assert( task==GET_FLOW_RULE );
          f = f_flow;
          if ( swit ) pri( "f_flow", f_flow );
        }
      }
      if ( !in_apex ) {
        test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
        test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG;
        test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_DRUCKPRAG;
        if ( test1 || test2 || test3 ) {
          if ( tension_limit==-YES && sigm>0. ) {
            f_yield = sig_eq - K;
            f_flow = sig_eq - K_flow;
          }
          else {
            f_yield = 3.*alpha*sigm + sig_eq - K;
            f_flow = 3.*alpha_flow*sigm + sig_eq - K_flow;
          }
          if      ( task==GET_YIELD_RULE ) {
            if (  f_yield>f ) {
              f = f_yield;
              tmp_plasti_type = GROUP_MATERI_PLASTI_DRUCKPRAG;
            }
            if ( swit ) pri( "f_yield", f_yield );
          }
          else {
            assert( task==GET_FLOW_RULE );
            f = f_flow;
            if ( swit ) pri( "f_flow", f_flow );
          }
        }
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_GURSON, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_GURSON;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_GURSON;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_gurson" );
      void_fraction = new_unknowns[ini.void_indx];
      sig_yield = plasti_data[0];
      q1 = plasti_data[1];
      q2 = plasti_data[2];
      q3 = plasti_data[3];
      f_yield = (3.*sig_eq*sig_eq)/(sig_yield*sig_yield) +
        2.*q1*void_fraction*cosh(q2*3.*sigm/(2.*sig_yield)) -
        (1.+(q3*void_fraction)*(q3*void_fraction) );
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_GURSON;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_HLC, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_HLC;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_HLC;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_hlc" );
      void_fraction = new_unknowns[ini.void_indx];
      sig_yield = plasti_data[0];
      m21 = plasti_data[1];
      m22 = plasti_data[2];
      m23 = plasti_data[3];
      m1  = plasti_data[4];
      m20 = (m21 - m22 * void_fraction) * exp(m23*sigm/sig_yield);
      f_yield = (3.*sig_eq*sig_eq)/(sig_yield*sig_yield) +
        (1+1/m20)*void_fraction*m1*exp(3.*sigm/(2.*sig_yield)) - 1.;
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_HLC;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_MATSUOKANAKAI, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI;
    test3 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX;
    test4 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI;
    test5 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX;
    if ( test1 || test2 || test3 || test4 || test5 ) {
      if ( swit ) pri( "check plasti_matsuokanakai" );
      phi = plasti_data[0];
      c = plasti_data[1];
      phi_flow = plasti_data[2];
      if ( plasti_on_boundary ) {
        // wall reduction of phi, phi_flow and c (manual 6.687, C114)
        phi *= plasti_on_boundary_factor;
        phi_flow *= plasti_on_boundary_factor;
        c *= plasti_on_boundary_factor;
      }
      alpha_flow = 2.*sin(phi_flow)/((3.-sin(phi_flow))*sqrt(3.));
      if ( phi>0. )
         sig0 = c * cos(phi) / sin(phi);
      else
         sig0 = 0.;
      array_move( sig, sig_tmp, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) sig_tmp[idim*MDIM+idim] -= sig0;
      matrix_eigenvalues( sig_tmp, sig_princ );
      I1 = sig_princ[0] + sig_princ[1] + sig_princ[2];
      I2 = -sig_princ[0]*sig_princ[1] - sig_princ[1]*sig_princ[2] - 
        sig_princ[2]*sig_princ[0];
      I3 = sig_princ[0] * sig_princ[1] * sig_princ[2];
      test1 = task==GET_YIELD_RULE&&plasti_type==-NONE && phi>0.;
      test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX;
      test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX;
      if ( test1 || test2 || test3 ) {
          // separate yield and flow rule for apex
        array_set( sig_princ_apex, 0., MDIM );
        array_set( e_vec, 1./sqrt(3.), MDIM );
        array_subtract( sig_princ, sig_princ_apex, f_vec, MDIM );
        in_apex = array_inproduct(f_vec,e_vec,MDIM)>0. && tension_cutoff==-YES;
        if ( in_apex || plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX ) {
          f_yield = array_size( f_vec, MDIM );
          f_flow = array_size( f_vec, MDIM );
        }
        else {
          f_yield = NO_YIELD_F;
          f_flow = NO_YIELD_F;
        }
        if      ( task==GET_YIELD_RULE ) {
          if (  f_yield>f ) {
            f = f_yield;
            tmp_plasti_type = GROUP_MATERI_PLASTI_MATSUOKANAKAI_APEX;
          }
          if ( swit ) pri( "f_yield", f_yield );
        }
        else {
          assert( task==GET_FLOW_RULE );
          f = f_flow;
          if ( swit ) pri( "f_flow", f_flow );
        }
      }
      if ( !in_apex ) {
        test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
        test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI;
        test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MATSUOKANAKAI;
        if ( test1 || test2 || test3 ) {
          f_yield = I3 + scalar_square(cos(phi))/(9.-scalar_square(sin(phi))) * I1*I2;
          f_flow = 3.*alpha_flow*sigm + sig_eq;
          if      ( task==GET_YIELD_RULE ) {
            if (  f_yield>f ) {
              f = f_yield;
              tmp_plasti_type = GROUP_MATERI_PLASTI_MATSUOKANAKAI;
            }
            if ( swit ) pri( "f_yield", f_yield );
          }
          else {
            assert( task==GET_FLOW_RULE );
            f = f_flow;
            if ( swit ) pri( "f_flow", f_flow );
          }
        }
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_MOHRCOUL, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ||
       get_group_data( GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    db_get_if_exists( GROUP_MATERI_PLASTI_MOHRCOUL_TENSIONCUTOFF, 0, &tension_cutoff, ldum );
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_01;
    test3 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_12;
    test4 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_20;
    test5 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_APEX;
    test6 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_01;
    test7 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_12;
    test8 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_20;
    test9 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_APEX;
    if ( test1 || test2 || test3 || test4 || test5 || test6 || test7 || test8 || test9 ) {
      if ( swit ) pri( "check plasti_mohrcoul" );
      if ( get_group_data( GROUP_MATERI_PLASTI_MOHRCOUL_SOFTENING, gr, element, 
          new_unknowns, plasti_data, ldum, GET_IF_EXISTS ) ) {
        phi0 = plasti_data[0];
        c0 = plasti_data[1];
        phi0_flow = plasti_data[2];
        phi1 = plasti_data[3];
        c1 = plasti_data[4];
        phi1_flow = plasti_data[5];
        kappa_crit = plasti_data[6];
        kappa = new_unknowns[ini.kap_indx];
        if ( kappa>=kappa_crit ) {
          phi = phi1;
          c = c1;
          phi_flow = phi1_flow;
        }
        else {
          tmp = kappa/kappa_crit;
          phi = phi0 + tmp*(phi1-phi0);
          c = c0 + tmp*(c1-c0);
          phi_flow = phi0_flow + tmp*(phi1_flow-phi0_flow);
        }
      }
      else {
        phi = plasti_data[0];
        c = plasti_data[1];
        phi_flow = plasti_data[2];
      }
      if ( plasti_on_boundary ) {
        // wall reduction of phi, phi_flow and c (manual 6.687, C114)
        phi *= plasti_on_boundary_factor;
        phi_flow *= plasti_on_boundary_factor;
        c *= plasti_on_boundary_factor;
      }
      matrix_eigenvalues( sig, sig_princ );
      test1 = task==GET_YIELD_RULE&&plasti_type==-NONE && phi>0.;
      test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_APEX;
      test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_APEX;
      if ( test1 || test2 || test3 ) {
          // separate yield and flow rule for apex
        array_set( sig_princ_apex, c*cos(phi)/sin(phi), MDIM );
        array_set( e_vec, 1./sqrt(3.), MDIM );
        array_subtract( sig_princ, sig_princ_apex, f_vec, MDIM );
        in_apex = array_inproduct(f_vec,e_vec,MDIM)>0. && tension_cutoff==-YES;
        if ( in_apex || plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_APEX ) {
          f_yield = array_size( f_vec, MDIM );
          f_flow = array_size( f_vec, MDIM );
        }
        else {
          f_yield = NO_YIELD_F;
          f_flow = NO_YIELD_F;
        }
        if      ( task==GET_YIELD_RULE ) {
          if (  f_yield>f ) {
            f = f_yield;
            tmp_plasti_type = GROUP_MATERI_PLASTI_MOHRCOUL_APEX;
          }
          if ( swit ) pri( "f_yield", f_yield );
        }
        else {
          assert( task==GET_FLOW_RULE );
          f = f_flow;
          if ( swit ) pri( "f_flow", f_flow );
        }
      }
      if ( !in_apex ) {
        test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
        test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_01;
        test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_01;
        if ( test1 || test2 || test3 ) {
          f_yield = 0.5*scalar_dabs(sig_princ[0]-sig_princ[1]) +
           0.5*(sig_princ[0]+sig_princ[1])*sin(phi) - c*cos(phi);
          f_flow = 0.5*scalar_dabs(sig_princ[0]-sig_princ[1]) + 
            0.5*(sig_princ[0]+sig_princ[1])*sin(phi_flow) - c*cos(phi_flow);
          if      ( task==GET_YIELD_RULE ) {
            if ( f_yield>f ) {
              f = f_yield;
              tmp_plasti_type = GROUP_MATERI_PLASTI_MOHRCOUL_01;
              if ( swit ) pri( "f_yield", f_yield );
            }
          }
          else {
            assert( task==GET_FLOW_RULE );
            f = f_flow;
            if ( swit ) pri( "f_flow", f_flow );
          }
        }
        test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
        test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_12;
        test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_12;
        if ( test1 || test2 || test3 ) {
          f_yield = 0.5*scalar_dabs(sig_princ[1]-sig_princ[2]) +
           0.5*(sig_princ[1]+sig_princ[2])*sin(phi) - c*cos(phi);
          f_flow = 0.5*scalar_dabs(sig_princ[1]-sig_princ[2]) + 
            0.5*(sig_princ[1]+sig_princ[2])*sin(phi_flow) - c*cos(phi_flow);
          if      ( task==GET_YIELD_RULE ) {
            if ( f_yield>f ) {
              f = f_yield;
              tmp_plasti_type = GROUP_MATERI_PLASTI_MOHRCOUL_12;
              if ( swit ) pri( "f_yield", f_yield );
            }
          }
          else {
            assert( task==GET_FLOW_RULE );
            f = f_flow;
            if ( swit ) pri( "f_flow", f_flow );
          }
        }
        test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
        test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_20;
        test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_MOHRCOUL_20;
        if ( test1 || test2 || test3 ) {
          f_yield = 0.5*scalar_dabs(sig_princ[2]-sig_princ[0]) +
           0.5*(sig_princ[2]+sig_princ[0])*sin(phi) - c*cos(phi);
          f_flow = 0.5*scalar_dabs(sig_princ[2]-sig_princ[0]) + 
            0.5*(sig_princ[2]+sig_princ[0])*sin(phi_flow) - c*cos(phi_flow);
          if      ( task==GET_YIELD_RULE ) {
            if ( f_yield>f ) {
              f = f_yield;
              tmp_plasti_type = GROUP_MATERI_PLASTI_MOHRCOUL_20;
              if ( swit ) pri( "f_yield", f_yield );
            }
          }
          else {
            assert( task==GET_FLOW_RULE );
            f = f_flow;
            if ( swit ) pri( "f_flow", f_flow );
          }
        }
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_STRESS, gr, element, new_unknowns, 
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_STRESS;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_STRESS;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_stress" );
      sig_yield = plasti_data[0];
      if ( swit ) pri( "sig_yield", sig_yield );
      matrix_eigenvalues( sig, sig_princ );
      if ( swit ) pri( "sig_princ", sig_princ, MDIM );
      tmp_sig_eq = 0.;
      for ( idim=0; idim<MDIM; idim++ ) {
        tmp_sig_eq += sig_princ[idim] * sig_princ[idim];
      }
      tmp_sig_eq = sqrt( scalar_dabs(tmp_sig_eq) ); 
      f_yield = tmp_sig_eq - sig_yield;
      f_flow = tmp_sig_eq - sig_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_STRESS;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  // materi_plasti_tension_apply / control_materi_plasti_tension_apply
  // -no (manual Professional 6.804 / 6.150): tension plasticity ignored
  if ( !materi_apply_gate_off( MATERI_PLASTI_TENSION_APPLY,
       CONTROL_MATERI_PLASTI_TENSION_APPLY ) &&
       get_group_data( GROUP_MATERI_PLASTI_TENSION, gr, element, new_unknowns, 
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_TENSION;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_TENSION;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "check plasti_tension" );
      sig_yield = plasti_data[0];
      // C115 (2026-12-10): on a wall the tensile strength is multiplied
      // by the wall factor, as the Professional 02-08-2026 (1D bar, yield
      // 1, wall: sigxx 0.666667; factors 0.5 0.9 on the first index: 0.5).
      // The manual 6.686 list does not name the tension.
      if ( plasti_on_boundary ) sig_yield *= plasti_on_boundary_factor;
      if ( swit ) pri( "sig_yield", sig_yield );
      yield_principal_stresses( sig, sig_princ );
      if ( swit ) pri( "sig_princ", sig_princ, MDIM );
        // C116 (Professional 02-08-2026): Rankine cut-off, every principal
        // stress at most sig_yield. The yield and flow value is the
        // largest principal stress minus the limit: the flow follows the
        // largest principal direction (the numerical gradient of
        // plasti_rule averages equal largest principal stresses, so an
        // equal biaxial corner returns along both), and a principal
        // stress still above the limit after the return is cut by the
        // restart of the stress update. Before C116 the GNU used the
        // norm of the positive principal stresses, which yields at
        // sig_yield/sqrt(2) in equal biaxial tension and makes a lateral
        // tension below the limit flow. group_materi_plasti_tension_norm
        // -yes (GNU extension) restores that norm criterion, with
        // biaxial interaction (metals / ductile materials).
      tension_norm = -NO;
      db_get_if_exists( GROUP_MATERI_PLASTI_TENSION_NORM, gr, &tension_norm, ldum );
      if ( tension_norm==-YES ) {
        tmp_sig_eq = 0.;
        for ( idim=0; idim<MDIM; idim++ ) {
          if ( sig_princ[idim]>0. )
            tmp_sig_eq += sig_princ[idim]*sig_princ[idim];
        }
        tmp_sig_eq = sqrt( tmp_sig_eq );
      }
      else {
        tmp_sig_eq = sig_princ[0];
        for ( idim=1; idim<MDIM; idim++ )
          if ( sig_princ[idim]>tmp_sig_eq ) tmp_sig_eq = sig_princ[idim];
      }
      f_yield = tmp_sig_eq - sig_yield;
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if (  f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_TENSION;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  if ( get_group_data( GROUP_MATERI_PLASTI_VONMISES, gr, element, new_unknowns,
      plasti_data, ldum, GET_IF_EXISTS ) ) {
    test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
    test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_VONMISES;
    test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_VONMISES;
    if ( test1 || test2 || test3 ) {
      if ( swit ) pri( "plasti_vonmises" );
      if ( get_group_data( GROUP_MATERI_PLASTI_VONMISES_NADAI, gr, element, 
        new_unknowns, work, ldum, GET_IF_EXISTS ) ) {
        C = work[0];
        kappa_0 = work[1];
        n = work[2];
        sig_yield = plasti_data[0] + C * scalar_power(kappa_0+new_unknowns[ini.kap_indx],n);
      }
      else
        sig_yield = plasti_data[0];
      f_yield = sig_eq*sqrt(3.) - sig_yield;
      f_flow = f_yield;
      if      ( task==GET_YIELD_RULE ) {
        if ( f_yield>f ) {
          f = f_yield;
          tmp_plasti_type = GROUP_MATERI_PLASTI_VONMISES;
        }
        if ( swit ) pri( "f_yield", f_yield );
      }
      else {
        assert( task==GET_FLOW_RULE );
        f = f_flow;
        if ( swit ) pri( "f_flow", f_flow );
      }
    }
  }
  test1 = task==GET_YIELD_RULE&&plasti_type==-NONE;
  test2 = task==GET_YIELD_RULE&&plasti_type==GROUP_MATERI_PLASTI_USER;
  test3 = task==GET_FLOW_RULE&&plasti_type==GROUP_MATERI_PLASTI_USER;
  if ( test1 || test2 || test3 ) {
    if ( swit ) pri( "check plasti_user" );
    if      ( task==GET_YIELD_RULE ) {
      f_yield = NO_YIELD_F;
      if ( group_materi_plasti_user==-YES )
        user_plasti( 1, user_data, new_unknowns, old_hisv, new_hisv, sig, f_yield );
      if ( f_yield>f ) {
        f = f_yield;
        tmp_plasti_type = GROUP_MATERI_PLASTI_USER;
      }
      if ( swit ) pri( "f_yield", f_yield );
    }
    else {
      assert( task==GET_FLOW_RULE );
      if ( group_materi_plasti_user==-YES )
        user_plasti( 2, user_data, new_unknowns, old_hisv, new_hisv, sig, f_flow );
      f = f_flow;
      if ( swit ) pri( "f_flow", f_flow );
    }
  }
  new_f = f;
  if ( ini.materi_plasti_f && ini.derivatives ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      tmp = new_grad_new_unknowns[idim*ini.nuknwn+ini.f_indx+idim*ini.nder];
      f += options_nonlocal * tmp;
    }
  }
  if ( task==GET_YIELD_RULE && plasti_type==-NONE ) plasti_type = tmp_plasti_type;
  if ( task==GET_YIELD_RULE || task==GET_FLOW_RULE ) {
    if ( swit ) {
      pri( "new_f", new_f );
      pri( "f", f );
      pri( "plasti_type", plasti_type );
    }
  }

      // use central differences to determine flow direction
  signorm = array_size( sig, MDIM*MDIM );
  if ( task==GET_FLOW_RULE_GRAD ) {
    double eps_sig = EPS_SIG;
    if ( plasti_type==GROUP_MATERI_PLASTI_VONMISES ) eps_sig = EPS_SIG_VONMISES;
    if ( plasti_type==GROUP_MATERI_PLASTI_DIPRISCO ) eps_sig = EPS_SIG_DIPRISCO;
    array_move( sig, sig_tmp, MDIM*MDIM );
    for ( i=0; i<MDIM*MDIM; i++ ) {
      sig_tmp[i] += eps_sig * signorm;
      plasti_rule( element, gr, plasti_on_boundary, 
        user_data, new_unknowns, new_grad_new_unknowns,
        old_hisv, new_hisv, old_epp, inc_epp, inc_ept,
        GET_FLOW_RULE, plasti_type, sig_tmp, f_flow_right, rdum, ddum );
      sig_tmp[i] -= 2. * eps_sig * signorm;
      plasti_rule( element, gr, plasti_on_boundary, 
        user_data, new_unknowns, new_grad_new_unknowns,
        old_hisv, new_hisv, old_epp, inc_epp, inc_ept,
        GET_FLOW_RULE, plasti_type, sig_tmp, f_flow_left, rdum, ddum );
      dir[i] = (f_flow_right-f_flow_left)/(2.*eps_sig*signorm);
      sig_tmp[i] += eps_sig * signorm;
    }
      // C195 (2026-12-15): the stress is symmetric, so the flow direction
      // is the symmetric part of the gradient. Laws that read only the
      // upper shear components (camclay: 3(s01^2+s02^2+s12^2) in q) gave
      // 6 s01 in dir[1] and 0 in dir[3]; the elasticity tensor (C0101 =
      // 2G, C0110 = 0, built for symmetric tensors) then doubled the
      // plastic shear and the result depended on the frame.
    for ( i=0; i<MDIM; i++ ) {
      for ( long int j=i+1; j<MDIM; j++ ) {
        double sym = 0.5*(dir[i*MDIM+j]+dir[j*MDIM+i]);
        dir[i*MDIM+j] = dir[j*MDIM+i] = sym;
      }
    }
      // group_materi_plasti_hardsoil (C207, 2026-12-19): the Mohr-Coulomb
      // plastic potential with the mobilized dilatancy angle, g = q +
      // sin(psi_m) (sig_max + sig_min), q = sig_max - sig_min; in a
      // triaxial state -eps_lateral/eps_axial = (1 + sin psi_m)/(2 (1 -
      // sin psi_m)), and no plastic strain along the intermediate stress
      // (Professional 02-08-2026). The gradient is analytic, with psi_m
      // held fixed (hardsoil_flow_dir); it replaces the numerical one.
      // psi_m follows the step-start stress (materi_stress of
      // new_unknowns, set to the step-start value by set_stress), not the
      // elastic trial, which is beyond the surface and gave psi_m = psi
      // long before failure.
    if ( plasti_type==GROUP_MATERI_PLASTI_HARDSOIL &&
         get_group_data( GROUP_MATERI_PLASTI_HARDSOIL, gr, element,
           new_unknowns, plasti_data, length, GET_IF_EXISTS ) ) {
      double hs_sin_phi = 0., hs_sin_psi = 0., hs_q = 0., hs_qf_dir = 0.,
        hs_sig3_dir = 0., hs_sig[MDIM*MDIM], hs_sum = 0.;
      long int hs_k = 0;
      array_move( sig, hs_sig, MDIM*MDIM );
      if ( ini.materi_stress ) {
        for ( idim=0; idim<MDIM; idim++ )
          for ( jdim=idim; jdim<MDIM; jdim++ ) {
            hs_sig[idim*MDIM+jdim] = hs_sig[jdim*MDIM+idim] =
              new_unknowns[ini.stres_indx+hs_k*ini.nder];
            hs_k++;
          }
      }
      hs_q = hardsoil_q( hs_sig, hs_sum );
      hs_sig3_dir = 0.5*( hs_sum + hs_q );
      hs_qf_dir = hardsoil_failure( plasti_data[0], plasti_data[1],
        plasti_on_boundary, hs_sig3_dir, hs_sin_phi );
      hs_sin_psi = hardsoil_sin_psi_mobilized( hs_q, hs_qf_dir, hs_sin_phi,
        plasti_data[2] );
      hardsoil_flow_dir( sig, hs_sin_psi, dir );
    }
  }

  if ( swit ) pri( "Out PLASTI_RULE" );
}
