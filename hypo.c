#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "tn_output.h"
/* hypo.f -- translated by f2c (version 19980831), then ported to pure C.
   The original required linking with -lf2c; the f2c runtime I/O (s_wsle,
   do_lio, e_wsle, s_stop) and pow_dd have been replaced with C equivalents.
*/

#define TRUE_ 1
#define FALSE_ 0
#define abs(x) ((x) >= 0 ? (x) : -(x))


/* Table of constant values */

static long int c__9 = 9;

/* Set by hypoplasticity() (hypoplas.cc) before each call:
   materi_plasti_hypo_substepping / control_materi_plasti_hypo_substepping
   -no switch off the accuracy substepping (manual Professional 6.803,
   6.149; the halving after a failed substep stays), and
   group_materi_plasti_hypo_minimum_void_ratio resets a void ratio below
   the minimum to the minimum (6.715). Thread-local: the element loop
   runs in parallel and the minimum depends on the element group. */
__thread long int hypo_substepping_off = 0;
/* materi_plasti_hypo_substepping_order -second (GNU extension, feature
   hypo-step-doubling T6): second-order substepping on top of the step
   doubling. Set by hypoplasticity() (hypoplas.cc); see hypo_. */
__thread long int hypo_substepping_second = 0;
__thread long int hypo_minimum_void_ratio_on = 0;
__thread long int hypo_void_ratio_exact = 0;
/* group_materi_plasti_hypo_wolffersdorff_niemunis nu z */
__thread long int hypo_niemunis_on = 0;
__thread double hypo_niemunis_nu = 0., hypo_niemunis_z = 0.;
/* group_materi_plasti_hypo_strain_isa chi_max Ca (ISA extension of the
   intergranular strain, see hypo_isa_substep). hypo_isa_c points to the
   9 components of the back strain c and hypo_isa_eacc to the accumulated
   strain: the old values on entry, the new values on exit. hypo_isa_rho
   returns rho of the last substep for the history output. */
__thread long int hypo_isa_on = 0;
__thread double hypo_isa_chimax = 0., hypo_isa_ca = 0., hypo_isa_rho = 0.;
__thread double *hypo_isa_c = 0, *hypo_isa_eacc = 0;
/* Post-processing values of the last accepted substep for the hyhis
   layout (materi_plasti_hypo_history, manual Professional 4.23), measured
   on the Professional 02-08-2026: hypo_post_phimob is the mobilized
   friction angle (Mohr) of the midpoint stress of the substep, (start +
   end)/2, and hypo_post_msize the size sqrt(Mijkl Mijkl) of the tangent
   of the substep (with the intergranular strain factors).
   hypo_post_sigstart is the start stress of the last sigma_ call (the
   second half step of the accepted substep), where the Professional
   evaluates the Masin post-processing values (hypo7-9 hyhis2 and hyhis5). */
__thread double hypo_post_phimob = 0., hypo_post_msize = 0.,
  hypo_post_sigstart[9];
static __thread unsigned long hypo_run_generation = 0;
static __thread double sigma_start_stress[9];
/* Start stress of the accepted substep h for the midpoint of
   hypo_post_phimob: with step doubling the last sigma_ call is the second
   step h/2, but the Professional takes the midpoint over the whole substep
   h (hypo_wolff_history_slots1 hyhis2: 5.5e-4 from the Professional
   instead of 1.2e-2 with the h/2 midpoint). Set by hypo_ for that call. */
static __thread double *hypo_mid_start = 0;
/* Void ratio per time step (Professional 02-08-2026, BACKLOG C115): sigma_
   computes e = e0 + (1 + e0) eps_vol from the void ratio at the start of
   the time step and the WHOLE strain increment of the step, so every
   substep uses (and stores) the end-of-step void ratio. Set by hypo_. */
static __thread double hypo_step_e0 = 0., *hypo_step_inc = 0;
/* materi_plasti_hypo_substepping_order -second: sigma_ computes the exact
   void ratio of each substep, e = (1 + e) exp(eps_vol(substep)) - 1, from
   the void ratio at the start of the substep. Set by hypo_. */
static __thread long int hypo_substep_e_exp = 0;
/* Mean stress at the start of the time step: the Masin clay m_R and m_T
   of every substep (Professional 02-08-2026 hypo_law "p equation 34",
   other/hypo12 with n_g 0.5). Set by hypo_. */
static __thread double hypo_step_p = 0.;
/* Step doubling (Professional 02-08-2026, BACKLOG C115): a substep h is
   accepted when one Euler step h and two Euler steps h/2 differ by at most
   HYPO_STEP_DOUBLING_TOL of the stress norm; the two-step result is kept. */
#define HYPO_STEP_DOUBLING_TOL 1.e-3
/* hypo_law (Professional 02-08-2026): a substep below this fraction of the
   time step is accepted without the step-doubling test; a failed substep
   (sigma_ error) at or above it is halved, below it ends the time step */
#define HYPO_STEP_DOUBLING_HMIN 2.e-3
/* hypo_law: the relative test applies only above this stress norm (and
   the void ratio test above this void ratio) */
#define HYPO_STEP_DOUBLING_FLOOR 1.e-9
/* state of the current substep, passed from hypo_ to sigma_ */
static __thread double isa_alpha = 1., isa_rhochi = 0., isa_yh = 0.,
  isa_n[9];

/* ------------------------------------------------------------------------------ */
/* Niemunis visco-hypoplasticity (manual Professional "Niemunis visco law",
   group_materi_plasti_hypo_niemunis_visco phi nu Dr Iv ee0 pe0 lambda betaR
   kappa; Niemunis 2003, habilitation, section 4.2). Tension positive,
   T = effective stress, all tensors 3x3 with index i+3*j.

     That = T/trT, That* = That - 1/3, tan psi = sqrt3 |That*|,
     F = sqrt(tan^2 psi/8 + (2 - tan^2 psi)/(2 + sqrt2 tan psi cos3theta))
         - tan psi/(2 sqrt2)
     a = sqrt3 (3 - sin phi)/(2 sqrt2 sin phi)
     b2 = (1 + a^2/3)(1 - 2 nu)/(1 + nu) - 1   (b2 < 0 rejected by hypoplas.cc)
     L = fb [F^2 I + a^2 That That + b2 (I - 1/3 1 1)],
     fb = -trT/((1 + a^2/3) kappa)
     B = F^2/a^2 (That + That*) + (That:That) That* - That (That*:That*)
     Dvis = -Dr B/|B| (1/OCR)^(1/Iv), OCR = pe/pe+,
     pe = pe0 ((1 + ee0)/(1 + e))^(1/lambda)
     pe+ = p/(betaR - 1) [betaR sqrt(1 + eta^2 (betaR^2 - 1)) - 1], eta < 1
         = p (1 + eta^2)(1 + betaR)/2,                                eta >= 1
     eta = q/(M p), M = 6 F sin phi/(3 - sin phi)
     dT = M:D - L:Dvis, with the intergranular strain stiffness
     M = [rho^chi mT + (1 - rho^chi) mR] L + rho^chi (1 - mT) L:h h   (h:D > 0)
       = [rho^chi mT + (1 - rho^chi) mR] L + rho^chi (mR - mT) L:h h  (h:D <= 0)

   niemunis_visco_shape() returns That, That*, F and pe+ for a stress;
   niemunis_visco_peplus() is used by hypoplasticity() for the initial void
   ratio from group_materi_plasti_hypo_niemunis_visco_ocr. */
static int niemunis_visco_shape(double *t, double *data, double *that,
	double *thatd, double *f, double *peplus)
{
    long int i, j, k;
    double tr, nrm, tanpsi, cos3th, tmp, sinphi, p, q, m, eta, betar, t3;

    tr = t[0] + t[4] + t[8];
    if (tr >= 0.) return 1;
    for (i = 0; i < 9; ++i) that[i] = t[i] / tr;
    for (i = 0; i < 9; ++i) thatd[i] = that[i];
    thatd[0] -= 1. / 3.; thatd[4] -= 1. / 3.; thatd[8] -= 1. / 3.;
    nrm = 0.;
    for (i = 0; i < 9; ++i) nrm += thatd[i] * thatd[i];
    nrm = sqrt(nrm);
    tanpsi = sqrt(3.) * nrm;
    cos3th = 0.;
    if (nrm > 1e-12) {
	t3 = 0.;
	for (i = 0; i < 3; ++i)
	    for (j = 0; j < 3; ++j)
		for (k = 0; k < 3; ++k)
		    t3 += thatd[i + 3 * j] * thatd[j + 3 * k] * thatd[k + 3 * i];
	cos3th = -sqrt(6.) * t3 / (nrm * nrm * nrm);
	if (cos3th > 1.) cos3th = 1.;
	if (cos3th < -1.) cos3th = -1.;
    }
    tmp = tanpsi * tanpsi / 8. + (2. - tanpsi * tanpsi) /
	    (2. + sqrt(2.) * tanpsi * cos3th);
    if (tmp < 0.) tmp = 0.;
    *f = sqrt(tmp) - tanpsi / (2. * sqrt(2.));
    sinphi = sin(data[0] * .017453292777777778);
    p = -tr / 3.;
    q = 0.;
    for (i = 0; i < 9; ++i) {
	tmp = t[i] - ((i == 0 || i == 4 || i == 8) ? tr / 3. : 0.);
	q += tmp * tmp;
    }
    q = sqrt(1.5 * q);
    m = 6. * *f * sinphi / (3. - sinphi);
    eta = m > 0. ? q / (m * p) : 0.;
    betar = data[7];
    if (eta < 1.) {
	if (fabs(betar - 1.) < 1e-8)
	    *peplus = p * (1. + eta * eta);
	else
	    *peplus = p / (betar - 1.) *
		    (betar * sqrt(1. + eta * eta * (betar * betar - 1.)) - 1.);
    } else
	*peplus = p * (1. + eta * eta) * (1. + betar) / 2.;
    if (*peplus <= 0.) return 1;
    return 0;
}

/* ------------------------------------------------------------------------------ */
/* Masin (2005) basic clay hypoplasticity (group_materi_plasti_hypo_masin,
   Appendix C; the same equations as masin_basic.c mb_rate) as a rate law of
   hypo_, as the Professional 02-08-2026 integrates it (hypo_law step
   doubling around inc_sigma, measured with its print_debug trace):
     L = 3 fs (c1 I + c2 a^2 That That), I the symmetric identity,
     N = fd L : (-Y m/|m|), the stress increment L:D + N |D| (or the
     intergranular strain stiffness of sigma_) times the substep;
     the structure s (hyhis4, active for s >= 1) is updated first in every
     substep, s += sdot dt with sdot = -(k/lambda*)(s - sf)
     sqrt(trD^2 + A/(1-A) 2/3 |devD|^2) of the old s, and fs, fd, alpha and
     c1 use the new s.
   p = phi_c [deg] lambda* kappa* N r k A sf structure_on; his[0] = e,
   his[4] = s; d the strain rate of the substep. Returns 1 on an invalid
   state. */
#define MASIN_PI 3.14159265358979323846
int masin_clay_rate(const double *t, double e, const double *d,
	const double *p, int use_igs, double rho, const double *n,
	double pstep, double sens, double *rate, double *m);
/* Masin (2007) structure: the explicit update of s over the substep dt
   with the strain rate d, s += -(k/lambda*)(s - sf)
   sqrt(trD^2 + A/(1-A) 2/3 |devD|^2) dt (nothing for A >= 1), as the
   Professional 02-08-2026 does first in every substep of the basic and
   the HCEA clay law. Returns the new s. */
static double masin_structure_update(double s, const double *d, double dt,
	double lambda, double k, double A, double sf)
{
    int i;
    if (A < 1.) {
	double trd = d[0] + d[4] + d[8], dd = 0., dv;
	for (i = 0; i < 9; ++i) {
	    dv = d[i] - ((i == 0 || i == 4 || i == 8) ? trd / 3. : 0.);
	    dd += dv * dv;
	}
	s += -(k / lambda) * (s - sf) *
	    sqrt(trd * trd + A / (1. - A) * (2. / 3.) * dd) * dt;
    }
    return s;
}
static int masin_basic_ln(double *t, double *his, long int nhis, double *d,
	double dt, double *p, double *lmat, double *nmat)
{
    double phi, lambda, kappa, nvoid, r, k, A, sf, s, si = 1., e;
    double tr, a, alpha, c1, c2, den, fs, fd, y, tanpsi, cos3, farg, f;
    double that[9], tdev[9], m[9], larg[9], tt[9];
    double i1, i2, i3, ts2, ts3, that2, mnorm, ld;
    int structure_on, i, j, q, l;

    phi = p[0] * MASIN_PI / 180.;
    lambda = p[1]; kappa = p[2]; nvoid = p[3]; r = p[4];
    k = p[5]; A = p[6]; sf = p[7];
    e = his[0];
    tr = t[0] + t[4] + t[8];
    if (lambda <= 0. || kappa <= 0. || r <= 0. || tr >= -1.e-12 ||
	    e <= -0.999999) return 1;
    s = nhis >= 5 ? his[4] : 0.;
    structure_on = p[8] > 0. && s >= 1.;
    if (structure_on) {
	if (A < 1.) {
	    s = masin_structure_update(s, d, dt, lambda, k, A, sf);
	    his[4] = s;
	}
	structure_on = s >= 1.;
	if (structure_on) {
	    si = (s - k * (s - sf)) / s;
	    if (si < 1.e-12) si = 1.e-12;
	}
    }
    a = sqrt(3.) * (3. - sin(phi)) / (2. * sqrt(2.) * sin(phi));
    alpha = log((lambda - kappa * si) / (lambda + kappa * si) *
	    (3. + a * a) / (a * sqrt(3.))) / log(2.);
    den = 3. + a * a - pow(2., alpha) * a * sqrt(3.);
    if (fabs(den) < 1.e-14) return 1;
    c1 = 2. * den / (9. * r * si);
    c2 = 1. + (1. - c1) * 3. / (a * a);
    for (i = 0; i < 9; ++i) {
	that[i] = t[i] / tr;
	tdev[i] = that[i] - ((i == 0 || i == 4 || i == 8) ? 1. / 3. : 0.);
    }
    i1 = tr;
    i2 = 0.;
    for (i = 0; i < 9; ++i) i2 += t[i] * t[i];
    i2 = 0.5 * (i2 - i1 * i1);
    i3 = t[0] * (t[4] * t[8] - t[7] * t[5]) - t[3] * (t[1] * t[8] - t[7] * t[2])
	+ t[6] * (t[1] * t[5] - t[4] * t[2]);
    if (i3 >= -1.e-18) return 1;
    y = (sqrt(3.) * a / (3. + a * a) - 1.) *
	((i1 * i2 + 9. * i3) * (1. - sin(phi) * sin(phi)) /
	 (8. * i3 * sin(phi) * sin(phi))) + sqrt(3.) * a / (3. + a * a);
    ts2 = 0.;
    for (i = 0; i < 9; ++i) ts2 += tdev[i] * tdev[i];
    tanpsi = sqrt(3. * ts2);
    for (i = 0; i < 3; ++i)
	for (j = 0; j < 3; ++j) {
	    tt[i + 3 * j] = 0.;
	    for (q = 0; q < 3; ++q) tt[i + 3 * j] += tdev[i + 3 * q] * tdev[q + 3 * j];
	}
    ts3 = 0.;
    for (i = 0; i < 3; ++i)
	for (q = 0; q < 3; ++q) ts3 += tt[i + 3 * q] * tdev[q + 3 * i];
    cos3 = ts2 < 1.e-24 ? 1. : -sqrt(6.) * ts3 / pow(ts2, 1.5);
    if (cos3 > 1.) cos3 = 1.;
    if (cos3 < -1.) cos3 = -1.;
    farg = 0.125 * tanpsi * tanpsi +
	(2. - tanpsi * tanpsi) / (2. + sqrt(2.) * tanpsi * cos3);
    if (farg <= 0.) return 1;
    f = sqrt(farg) - tanpsi / (2. * sqrt(2.));
    if (f <= 1.e-14) return 1;
    that2 = 0.;
    for (i = 0; i < 9; ++i) that2 += that[i] * that[i];
    for (i = 0; i < 9; ++i)
	m[i] = -(a / f) * (that[i] + tdev[i] - that[i] / 3. *
		((6. * that2 - 1.) / ((f / a) * (f / a) + that2)));
    mnorm = 0.;
    for (i = 0; i < 9; ++i) mnorm += m[i] * m[i];
    mnorm = sqrt(mnorm);
    if (mnorm <= 1.e-14) return 1;
    for (i = 0; i < 9; ++i) larg[i] = -y * m[i] / mnorm;
    fs = -si * tr / lambda / den;
    fd = -2. * tr / 3. * exp((log(1. + e) - nvoid) / lambda);
    if (structure_on) fd /= s;
    fd = pow(fd, alpha);
    for (i = 0; i < 3; ++i)
	for (j = 0; j < 3; ++j)
	    for (q = 0; q < 3; ++q)
		for (l = 0; l < 3; ++l)
		    lmat[i + 3 * j + 9 * q + 27 * l] = 3. * fs *
			(c1 * 0.5 * ((i == q && j == l) + (i == l && j == q)) +
			 c2 * a * a * that[i + 3 * j] * that[q + 3 * l]);
    for (i = 0; i < 9; ++i) {
	ld = 0.;
	for (q = 0; q < 9; ++q) ld += lmat[i + 9 * q] * larg[q];
	nmat[i] = fd * ld;
    }
    return 0;
}

int niemunis_visco_peplus(double *t, double *data, double *peplus)
{
    double that[9], thatd[9], f;
    return niemunis_visco_shape(t, data, that, thatd, &f, peplus);
}

/* stress update over the substep dt with the strain rate d; mm gets the
   tangent M (index i+3*(j+3*(k+3*l))), his[0] the void ratio (already
   updated), his[5] the OCR and *stiffness the size of M. Returns 1 for a
   stress state without compression. */
static int niemunis_visco_rate(double *t, double *mm, double *his,
	long int nhis, double *d, double dt, double *data, long int iuseepi,
	double rho, double mr, double mt, double chi, double epid,
	double *hdir, double *stiffness)
{
    long int i, j, k, l, ind;
    double that[9], thatd[9], f, peplus, sinphi, a, a2, b2, nu, tr, fb,
	    bmat[9], bnrm, tt, tdtd, pe, ocr, creep, dvis[9], lmat[81], lh[9],
	    fac, coef, rhochi, dt_[9], tmp, delta_ij, delta_kl, iso, mval;

    if (niemunis_visco_shape(t, data, that, thatd, &f, &peplus)) return 1;
    tr = t[0] + t[4] + t[8];
    sinphi = sin(data[0] * .017453292777777778);
    a = sqrt(3.) * (3. - sinphi) / (2. * sqrt(2.) * sinphi);
    a2 = a * a;
    nu = data[1];
    b2 = (1. + a2 / 3.) * (1. - 2. * nu) / (1. + nu) - 1.;
    fb = -tr / ((1. + a2 / 3.) * data[8]);

/*       L = fb Lhat */
    for (i = 0; i < 3; ++i)
	for (j = 0; j < 3; ++j)
	    for (k = 0; k < 3; ++k)
		for (l = 0; l < 3; ++l) {
		    ind = i + 3 * (j + 3 * (k + 3 * l));
		    iso = 0.5 * ((i == k && j == l ? 1. : 0.) +
			    (i == l && j == k ? 1. : 0.));
		    delta_ij = (i == j) ? 1. : 0.;
		    delta_kl = (k == l) ? 1. : 0.;
		    lmat[ind] = fb * (f * f * iso + a2 * that[i + 3 * j] *
			    that[k + 3 * l] + b2 * (iso - delta_ij * delta_kl / 3.));
		}

/*       viscous strain rate */
    tt = 0.;
    tdtd = 0.;
    for (i = 0; i < 9; ++i) {
	tt += that[i] * that[i];
	tdtd += thatd[i] * thatd[i];
    }
    bnrm = 0.;
    for (i = 0; i < 9; ++i) {
	bmat[i] = f * f / a2 * (that[i] + thatd[i]) + tt * thatd[i] -
		that[i] * tdtd;
	bnrm += bmat[i] * bmat[i];
    }
    bnrm = sqrt(bnrm);
    pe = data[5] * pow((1. + data[4]) / (1. + his[0]), 1. / data[6]);
    ocr = pe / peplus;
    creep = data[2] * pow(1. / ocr, 1. / data[3]);
    for (i = 0; i < 9; ++i) dvis[i] = bnrm > 0. ? -creep * bmat[i] / bnrm : 0.;
    if (nhis >= 6) his[5] = ocr;

/*       tangent M with intergranular strain */
    fac = 1.;
    coef = 0.;
    if (iuseepi == 1) {
	rhochi = pow(rho, chi);
	fac = rhochi * mt + (1. - rhochi) * mr;
	coef = epid >= 0. ? rhochi * (1. - mt) : rhochi * (mr - mt);
	for (i = 0; i < 9; ++i) {
	    lh[i] = 0.;
	    for (k = 0; k < 9; ++k) lh[i] += lmat[i + 9 * k] * hdir[k];
	}
    }
    for (i = 0; i < 9; ++i)
	for (k = 0; k < 9; ++k) {
	    mm[i + 9 * k] = fac * lmat[i + 9 * k];
	    if (iuseepi == 1) mm[i + 9 * k] += coef * lh[i] * hdir[k];
	}

/*       stiffness measure (hyhis3) = Professional 02-08-2026: size of M
         with the unsymmetrised identity delta_ik delta_jl in the F^2 and
         b2 terms (as the von Wolffersdorff lmat). M:D is the same for a
         symmetric D, so only the printed size differs from |mm|. */
    tmp = 0.;
    for (i = 0; i < 3; ++i)
	for (j = 0; j < 3; ++j)
	    for (k = 0; k < 3; ++k)
		for (l = 0; l < 3; ++l) {
		    ind = i + 3 * j + 9 * (k + 3 * l);
		    iso = 0.5 * ((i == k && j == l ? 1. : 0.) +
			    (i == l && j == k ? 1. : 0.));
		    mval = mm[ind] + fac * fb * (f * f + b2) *
			    ((i == k && j == l ? 1. : 0.) - iso);
		    tmp += mval * mval;
		}
    *stiffness = sqrt(tmp);

/*       dT = M:D - L:Dvis */
    for (i = 0; i < 9; ++i) {
	dt_[i] = 0.;
	for (k = 0; k < 9; ++k)
	    dt_[i] += mm[i + 9 * k] * d[k] - lmat[i + 9 * k] * dvis[k];
    }
    for (i = 0; i < 9; ++i) t[i] += dt_[i] * dt;
    return 0;
}
__thread double hypo_minimum_void_ratio = 0.;

/* A C++ RunContext generation is the only run value that enters this C
   translation unit. Reset all carried thread-local state before the C++
   caller writes the switches for the current integration point. */
void hypo_set_run(unsigned long generation)
{
    int i;
    if (hypo_run_generation == generation) return;
    hypo_run_generation = generation;
    hypo_substepping_off = 0;
    hypo_substepping_second = 0;
    hypo_minimum_void_ratio_on = 0;
    hypo_minimum_void_ratio = 0.;
    hypo_void_ratio_exact = 0;
    hypo_niemunis_on = 0;
    hypo_niemunis_nu = 0.;
    hypo_niemunis_z = 0.;
    hypo_isa_on = 0;
    hypo_isa_chimax = 0.;
    hypo_isa_ca = 0.;
    hypo_isa_rho = 0.;
    hypo_isa_c = 0;
    hypo_isa_eacc = 0;
    hypo_post_phimob = 0.;
    hypo_post_msize = 0.;
    hypo_mid_start = 0;
    hypo_step_e0 = 0.;
    hypo_step_inc = 0;
    hypo_substep_e_exp = 0;
    hypo_step_p = 0.;
    isa_alpha = 1.;
    isa_rhochi = 0.;
    isa_yh = 0.;
    for (i = 0; i < 9; ++i) {
	hypo_post_sigstart[i] = 0.;
	sigma_start_stress[i] = 0.;
	isa_n[i] = 0.;
    }
}

static double c_b45 = 1.5;
static long int c__81 = 81;

/* ------------------------------------------------------------------------------ */
/* ISA extension of the intergranular strain (Fuentes & Triantafyllidis 2015,
   Poblete et al. 2016; equations as in the numgeo theory manual,
   "Hypoplasticity + ISA"), without the cyclic mobility terms. All tensors
   are 3x3 (9 components); h = intergranular strain, c = back strain.

     F_H = |h - c| - R/2,   N = (h - c)/|h - c|
     elastic (F_H < 0, or N:de <= 0):  dh = de
     plastic (F_H = 0, N:de > 0):
       c_b = R/2 de/|de|,  cbar = b_h (c_b - c)/R,
       dlambda = N:de/(1 + N:cbar),  dh = de - dlambda N,  dc = dlambda cbar
       rho = 1 - |R N - h|/(2R),  chi = chi_0 + eacc (chi_max - chi_0)
       y_h = rho^chi <N:de>/|de|,  deacc = Ca/R (1 - y_h - eacc) |de|
     stiffness (sigma_): M = m (L + rho^chi Nhyp N) plastic, m_R L elastic,
       m = m_R + (1 - m_R) y_h

   hypo_isa_substep integrates h, c and eacc over the strain increment de of
   the time step dtime as the Professional 02-08-2026
   (calculate_materi_strain_intergranular, called once per time step before
   the stress substeps):
     nsub equal sub-increments de/nsub (dt_sub = dtime/nsub, D = de/dtime);
     per sub-increment a trial h_tr = h + de/nsub with the old c: elastic
     (h = h_tr) when |h_tr - c| < R/2, otherwise plastic with N from h_tr:
       L = N:D/(1 + N:cbar),  k = L dt_sub b_h/R,  g = L dt_sub/(R/2),
       c += L dt_sub cbar/(1 + k),  h += (D dt_sub - g (h - c))/(1 + g)
     nsub = 1, 2, 4, ... with substepping (one sub-increment with -no): from
     nsub = 2 on, the change of h in the last sub-increment is compared with
     h and that of c with c (HYPO_ISA_TOL, norms above HYPO_ISA_FLOOR);
     nsub doubles while a test fails (twice when both fail) or nsub <
     HYPO_ISA_NMIN, up to HYPO_ISA_NMAX.
   When the last sub-increment is plastic: N = (h - c)/|h - c|, c is set
   back on the surface (c = h - R/2 N), rho = 1 - |R N - h|/(2R), and
   HYPO_ISA_NITER times: chi = chi_0 + eacc (chi_max - chi_0),
   y_h = rho^chi <N:D/|D|>, eacc += Ca/R (1 - y_h - eacc) |de|. The
   Professional repeats this update 10 times with substepping (1 with -no),
   so its eacc grows about ten times faster than the published rate; the
   GNU keeps one update, the published rate (owner decision 2026-12-13,
   DIVERGENCES ISA-EACC-RATE, class D). The stiffness state of
   every stress substep is the END state: isa_n = N, isa_rhochi = rho^chi,
   isa_yh, isa_alpha 0 (plastic, last sub-increment) or 1 (elastic, m_R L;
   rho, chi, y_h and eacc are then left unchanged). */
#define HYPO_ISA_TOL 1.e-3
#define HYPO_ISA_FLOOR 1.e-9
#define HYPO_ISA_NMIN 10
#define HYPO_ISA_NMAX 1999
#define HYPO_ISA_NITER 1
static double isa_dot(const double *a, const double *b)
{
    double s = 0.;
    int i;
    for (i = 0; i < 9; ++i) s += a[i] * b[i];
    return s;
}

static void hypo_isa_substep(double *h, double *c, double *eacc,
	const double *de, double dtime, long int doubling, double r,
	double bh, double chi0, double chimax, double ca)
{
    double h0[9], c0[9], d[9], dhat[9], sub[9], hp[9], cp[9], a[9], n[9],
	cb[9], cbar[9], hb[9], f = -1., dts, nn, nd, ncb, lam, k, g, rho,
	chi, nhat, yh = 0., den;
    long int i, it, isub, nsub = 1, next, niter;

    isa_alpha = 1.;
    isa_rhochi = 0.;
    isa_yh = 0.;
    for (i = 0; i < 9; ++i) {
	h0[i] = h[i];
	c0[i] = c[i];
	d[i] = dtime != 0. ? de[i] / dtime : de[i];
    }
    nn = sqrt(isa_dot(d, d));
    for (i = 0; i < 9; ++i) dhat[i] = nn > 0. ? d[i] / nn : 0.;
    for (;;) {
	dts = dtime / nsub;
	for (i = 0; i < 9; ++i) {
	    h[i] = h0[i];
	    c[i] = c0[i];
	    sub[i] = dtime != 0. ? de[i] * (dts / dtime) : de[i];
	}
	for (isub = 0; isub < nsub; ++isub) {
	    for (i = 0; i < 9; ++i) {
		hp[i] = h[i];
		cp[i] = c[i];
		a[i] = h[i] + sub[i] - c[i];
	    }
	    nn = sqrt(isa_dot(a, a));
	    f = nn - r / 2.;
	    if (f < 0.) {
		for (i = 0; i < 9; ++i) h[i] += sub[i];
		continue;
	    }
	    for (i = 0; i < 9; ++i) {
		n[i] = nn > 0. ? a[i] / nn : 0.;
		cb[i] = r / 2. * dhat[i];
		cbar[i] = bh / r * (cb[i] - c[i]);
	    }
	    nd = isa_dot(n, d);
	    ncb = isa_dot(cbar, n);
	    lam = nd / (1. + ncb);
	    k = lam * dts * bh / r;
	    if (1. + k > 1.e-11)
		for (i = 0; i < 9; ++i) c[i] += lam * dts * cbar[i] / (1. + k);
	    g = lam * dts / (r / 2.);
	    if (1. + g > 1.e-11)
		for (i = 0; i < 9; ++i)
		    h[i] += (d[i] * dts - g * (h[i] - c[i])) / (1. + g);
	}
	if (!doubling) break;
	if (nsub == 1) {
	    nsub = 2;
	    continue;
	}
	for (i = 0; i < 9; ++i) a[i] = h[i] - hp[i];
	nn = sqrt(isa_dot(h, h));
	if (nn > HYPO_ISA_FLOOR && sqrt(isa_dot(a, a)) > HYPO_ISA_TOL * nn)
	    next = 2 * nsub;
	else next = nsub < HYPO_ISA_NMIN ? 2 * nsub : nsub;
	for (i = 0; i < 9; ++i) a[i] = c[i] - cp[i];
	nn = sqrt(isa_dot(c, c));
	if (nn > HYPO_ISA_FLOOR && sqrt(isa_dot(a, a)) > HYPO_ISA_TOL * nn)
	    next *= 2;
	if (next == nsub || next > HYPO_ISA_NMAX) break;
	nsub = next;
    }
    if (f < 0.) return;

    /* plastic end state: back strain on the surface, rho, chi, y_h, eacc */
    for (i = 0; i < 9; ++i) a[i] = h[i] - c[i];
    nn = sqrt(isa_dot(a, a));
    for (i = 0; i < 9; ++i) {
	isa_n[i] = nn > 0. ? a[i] / nn : 0.;
	c[i] = h[i] - r / 2. * isa_n[i];
	hb[i] = r * isa_n[i] - h[i];
    }
    rho = 1. - sqrt(isa_dot(hb, hb)) / (2. * r);
    hypo_isa_rho = rho;
    nhat = isa_dot(isa_n, dhat);
    niter = HYPO_ISA_NITER;
    chi = chi0;
    for (it = 0; it < niter; ++it) {
	chi = chi0 + (chimax - chi0) * *eacc;
	yh = nhat > 0. ? pow(rho, chi) * nhat : 0.;
	den = sqrt(isa_dot(de, de));
	*eacc += ca / r * (1. - yh - *eacc) * den;
    }
    isa_rhochi = pow(rho, chi);
    isa_yh = yh;
    isa_alpha = 0.;
}

/* ------------------------------------------------------------------------------ */
/* Intergranular strain (Niemunis & Herle 1997, non-ISA) over the whole time
   step, as the Professional 02-08-2026 (calculate_materi_strain_intergranular,
   called once per step before the stress substeps):
     explicit Euler in nsub equal sub-increments de/nsub of the step strain
     increment de; per sub-increment, with n = h/|h|, rho = |h|/R and the
     strain rate d = de/dt:  dh = de/nsub - rho^beta_r n (n:de/nsub) when
     n:d > HYPO_IGS_EPS, else dh = de/nsub;
     nsub = 1 without substepping (-no); otherwise
     nsub = 1, 2, 4, ...: from nsub = 2 on, the last sub-increment is compared
     with h; nsub doubles while |dh_last| > HYPO_IGS_TOL |h| (|h| > 1e-9) or
     nsub < HYPO_IGS_NMIN, up to HYPO_IGS_NMAX;
     at the end rho = |h|/R, and h is scaled back to R when rho > 1.
   The stiffness state for every stress substep is rho (end), the direction
   n and n:d of the last sub-increment (its start state).
   heun (materi_plasti_hypo_substepping_order -second only, GNU extension,
   feature task T8): each sub-increment is a Heun step (explicit trapezoid:
   the mean of the rate at its start and at the Euler predictor) instead of
   explicit Euler. The Euler error (about tolerance times the step) sets an
   error floor of -second with the intergranular strain; Heun removes it.
   The sub-increment count and its control are unchanged. */
#define HYPO_IGS_EPS 1.e-11
#define HYPO_IGS_TOL 1.e-3
#define HYPO_IGS_NMIN 10
#define HYPO_IGS_NMAX 1999
/* rate of hypo_igs_step over one sub-increment dsub from the state hs */
static void hypo_igs_rate(const double *hs, const double *dsub,
	const double *d, double r, double betar, double *k)
{
    double size = sqrt(isa_dot(hs, hs)), nn[9], f;
    int i;

    for (i = 0; i < 9; ++i) {
	nn[i] = size > 0. ? hs[i] / size : 0.;
	k[i] = dsub[i];
    }
    if (isa_dot(nn, d) > HYPO_IGS_EPS) {
	f = pow(size / r, betar) * isa_dot(nn, dsub);
	for (i = 0; i < 9; ++i) k[i] -= f * nn[i];
    }
}
static void hypo_igs_step(double *h, const double *de, double dtime,
	double r, double betar, double *rho, double *n, double *epid,
	long int sd_on, long int heun)
{
    double h0[9], hs[9], d[9], dsub[9], size = 0., nd = 0., rp, dd, f;
    long int nsub = 1, next, isub;
    int i;

    for (i = 0; i < 9; ++i) {
	h0[i] = h[i];
	d[i] = dtime != 0. ? de[i] / dtime : de[i];
	n[i] = 0.;
    }
    for (;;) {
	for (i = 0; i < 9; ++i) {
	    h[i] = h0[i];
	    dsub[i] = de[i] / (double) nsub;
	}
	for (isub = 0; isub < nsub; ++isub) {
	    for (i = 0; i < 9; ++i) hs[i] = h[i];
	    size = sqrt(isa_dot(hs, hs));
	    for (i = 0; i < 9; ++i) {
		h[i] = hs[i] + dsub[i];
		n[i] = size > 0. ? hs[i] / size : 0.;
	    }
	    nd = isa_dot(n, d);
	    *epid = nd;
	    if (heun) {
		double k1[9], k2[9], hp[9];
		hypo_igs_rate(hs, dsub, d, r, betar, k1);
		for (i = 0; i < 9; ++i) hp[i] = hs[i] + k1[i];
		hypo_igs_rate(hp, dsub, d, r, betar, k2);
		for (i = 0; i < 9; ++i) h[i] = hs[i] + .5 * (k1[i] + k2[i]);
	    } else if (nd > HYPO_IGS_EPS) {
		rp = pow(size / r, betar);
		f = rp * isa_dot(n, dsub);
		for (i = 0; i < 9; ++i) h[i] -= f * n[i];
	    }
	}
	/* without substepping (-no) one sub-increment (Professional
	   02-08-2026, other/hypo9 with -no: nsub 1) */
	if (!sd_on) break;
	if (nsub == 1) {
	    nsub = 2;
	    continue;
	}
	size = sqrt(isa_dot(h, h));
	dd = 0.;
	for (i = 0; i < 9; ++i) dd += (h[i] - hs[i]) * (h[i] - hs[i]);
	dd = sqrt(dd);
	next = 2 * nsub;
	if (!(size > 1.e-9 && dd > HYPO_IGS_TOL * size) &&
		nsub >= HYPO_IGS_NMIN) next = nsub;
	if (next == nsub || next > HYPO_IGS_NMAX) break;
	nsub = next;
    }
    size = sqrt(isa_dot(h, h));
    *rho = size / r;
    if (*rho > 1.) {
	for (i = 0; i < 9; ++i) h[i] /= *rho;
	*rho = 1.;
    }
}

/* ------------------------------------------------------------------------------ */
/* Subroutine */ int hypo_(stress, mmat, his, inc_ept__, time, dtime, nhis, 
	data, ndata, cohesion, epi_r__, epi_mr__, epi_mt__, epi_betar__, 
	epi_chi__, old_epi__, new_epi__, iusepres, iuseepi, ihypotype, 
	softvar_nonloc, softvar_loc, find_local_sv, options_nonlocal)

long int *find_local_sv, *options_nonlocal;
double *softvar_nonloc, *softvar_loc;
double *stress, *mmat, *his, *inc_ept__, *time, *dtime;
long int *nhis;
double *data;
long int *ndata;
double *cohesion, *epi_r__, *epi_mr__, *epi_mt__, *epi_betar__, *
	epi_chi__, *old_epi__, *new_epi__;
long int *iusepres, *iuseepi, *ihypotype;
{
    /* System generated locals */
    double d__1;

    /* Builtin functions */
    double exp();

    /* Local variables */
    double epid;
    double stress_work__[9]	/* was [3][3] */;
    extern /* Subroutine */ int copy_();
    double dstr[9]	/* was [3][3] */, his_save__[100],
	     new_epi_save__[9]	/* was [3][3] */;
    long int i__;
    double trace;
    extern /* Subroutine */ int sigma_();
    long int error;
    extern /* Subroutine */ int minus_();
    extern double power_();
    double direction_epi__[9]	/* was [3][3] */, ed, ei, ep, dt;
    extern /* Subroutine */ int pridbl_(), privec_();
    double dt_tot__;
    long int switch__;
    extern /* Subroutine */ int mul_();
    double tmp, epi_rho__;
    extern double normvec_();
    double stress_save__[9]	/* was [3][3] */;
    double sd_one__[9], sd_h, sd_e1 = 0.;
    long int sd_on, sd_phase, sd_second;

    int counter=0;
    double dnorm_nonloc[1]={0};

/* Routine for hypoplastic stress calculation. */

/* Copyright: Dennis Roddeman */
/*            FEAT Finite Element Application Technology */
/*            dennis.roddeman@feat.nl */

/*   This program is free software; you can redistribute it and/or modify */
/*   it under the terms of the GNU General Public License as published by */
/*   the Free Software Foundation; either version 2 of the License, or */
/*   (at your option) any later version. */

/*   This program is distributed in the hope that it will be useful, */
/*   but WITHOUT ANY WARRANTY; without even the implied warranty of */
/*   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the */
/*   GNU General Public License for more details. */


/*   You should have received a copy of the GNU General Public License */
/*   along with this program; if not, write to the Free Software Foundation */
/*   59 Temple Place, Suite 330, Boston, MA, 02111-1307, USA */

/* ------------------------------------------------------------------------------ */




/* ****************** test for valid old void ratio *************** */
    /* Parameter adjustments */
    stress -= 4;
    mmat -= 40;
    inc_ept__ -= 4;
    --time;
    --his;
    --data;
    --cohesion;
    old_epi__ -= 4;
    new_epi__ -= 4;

    /* Function Body */
    if (his[1] <= 0.) {
	tn_out_printf("Illegal porosity detected in hypoplasticity.\n");
	tn_out_printf("Remember to initialise node_dof records.\n");
	return 1;
    }

/* ****************** initialise pressure dependent void ratio **** */
    if (*iusepres == 1 && time[1] == 0.) {
	trace = (double)0.;
	
	for (i__ = 1; i__ <= 3; ++i__) {
	    trace += stress[i__ + i__ * 3];
	}
	d__1 = -trace / data[2];
	tmp = exp(-power_(&d__1, &data[3]));
	ep = his[1] * tmp;
	ei = data[6] * tmp;
	ed = data[5] * tmp;

	if (ep > ei) {
	    his[1] = ei;
	} else if (ep < ed) {
	    his[1] = ed;
	} else {
	    his[1] = ep;
	}
    }
/* *********************  stress with sub-stepping **************** */
    /* Step doubling (Professional 02-08-2026, BACKLOG C115): sd_h is the
       trial substep, sd_phase 0 computes one Euler step sd_h from the saved
       state, 1 and 2 the two Euler steps sd_h/2; after phase 2 the two-step
       result is accepted when it differs from the one-step result by at
       most HYPO_STEP_DOUBLING_TOL of its norm, otherwise sd_h is halved.
       sd_h does not grow again. Without substepping (-no, or the nonlocal
       search for ||D||^2) one Euler step per substep is taken. */
    sd_on = !hypo_substepping_off &&
	!(options_nonlocal[0] && find_local_sv[0]);
    /* materi_plasti_hypo_substepping_order -second (GNU extension, T6):
       on top of the step doubling, (1) the accepted substep is the
       Richardson extrapolation 2 s2 - s1 of the two-step (s2) and one-step
       (s1) stresses, (2) the void ratio is the exact one of each substep
       instead of the per-step one, and (3) the non-ISA intergranular
       strain gives the stress substeps its mid-step state. Ignored without
       step doubling (-no, nonlocal search) and for ISA. */
    sd_second = hypo_substepping_second && sd_on && !hypo_isa_on;
    sd_phase = 0;
    sd_h = *dtime;
    hypo_step_e0 = his[1];
    hypo_step_p = -(stress[4] + stress[8] + stress[12]) / 3.;
    hypo_step_inc = sd_second ? 0 : &inc_ept__[4];
    hypo_substep_e_exp = sd_second;
    dt = *dtime;
    /* ISA without substepping (-no): one stress substep of the whole time
       step, as every other route (Professional 02-08-2026, other/hypo10
       with -no: hyhis1 = dtime; feature hypo-step-doubling T9) */
    epid = 0.;
    dt_tot__ = 0.;
    switch__ = FALSE_;
    copy_(&old_epi__[4], &new_epi__[4], &c__9);
    counter=0;
    /* ISA: intergranular strain, back strain and accumulated strain over
       the whole time step; the stiffness state (end of step) is used by
       every stress substep (Professional 02-08-2026) */
    if (*iuseepi == 1 && hypo_isa_on)
	hypo_isa_substep(&new_epi__[4], hypo_isa_c, hypo_isa_eacc,
		&inc_ept__[4], *dtime, sd_on, *epi_r__, *epi_betar__, *epi_chi__,
		hypo_isa_chimax, hypo_isa_ca);
    /* intergranular strain (non-ISA): integrated once over the whole time
       step; its end state is the stiffness state of every stress substep
       (Professional 02-08-2026, see hypo_igs_step) */
    if (*iuseepi == 1 && !hypo_isa_on && !sd_second)
	hypo_igs_step(&new_epi__[4], &inc_ept__[4], *dtime, *epi_r__,
		*epi_betar__, &epi_rho__, direction_epi__, &epid, sd_on, 0);
    /* -second: the stress substeps use the state after half the time step
       (rho, direction, epid of a copy integrated over dtime/2); the state
       of the whole step is still the one stored. Both are integrated
       with Heun sub-increments (T8: second order, see hypo_igs_step) */
    if (*iuseepi == 1 && !hypo_isa_on && sd_second) {
	double epi_mid[9], inc_mid[9], rho_end, dir_end[9], epid_end;
	for (i__ = 0; i__ < 9; ++i__) {
	    epi_mid[i__] = new_epi__[4 + i__];
	    inc_mid[i__] = inc_ept__[4 + i__] * .5;
	}
	hypo_igs_step(epi_mid, inc_mid, *dtime * .5, *epi_r__,
		*epi_betar__, &epi_rho__, direction_epi__, &epid, sd_on, 1);
	hypo_igs_step(&new_epi__[4], &inc_ept__[4], *dtime, *epi_r__,
		*epi_betar__, &rho_end, dir_end, &epid_end, sd_on, 1);
    }

    while(dt_tot__ < *dtime) {
    	counter++;
        /*printf("%lg\n", (double)counter);*/
	
/*           *** adjust, if required, last sub-step size */
	if (sd_phase == 0) {
	    if (sd_h > *dtime - dt_tot__) {
		sd_h = *dtime - dt_tot__;
	    }
/*           *** remember in case timestep size will change */
	    copy_(&his[1], his_save__, nhis);
	    copy_(&stress[4], stress_save__, &c__9);
	    if (*iuseepi == 1) {
		copy_(&new_epi__[4], new_epi_save__, &c__9);
	    }
	    dt = sd_h;
	}
	else dt = sd_h / 2.;
/*           *** strain increment for sub step */
	copy_(&inc_ept__[4], dstr, &c__9);
	d__1 = dt / *dtime;
	mul_(dstr, &d__1, &c__9);
	if(options_nonlocal[0] && !find_local_sv[0]) 
	   dnorm_nonloc[0]=sqrt(softvar_nonloc[0]);	

/*           *** calculate new stress */
	if (!sd_on || sd_phase == 0) error = FALSE_;
	hypo_mid_start = (sd_on && sd_phase == 2) ? stress_save__ : 0;
	sigma_(&switch__, &error, &stress[4], &mmat[40], &his[1], dstr, &dt,
		nhis, &data[1], ndata, &cohesion[1], &epi_rho__, epi_mr__, 
		epi_mt__, epi_betar__, epi_chi__, &epid, direction_epi__, 
		iuseepi, ihypotype,
		softvar_nonloc, softvar_loc, find_local_sv, options_nonlocal, 
		dnorm_nonloc);
	if (!sd_on) {
	    if (error) {
		/* failed substep: halve the substep and restart it */
		if (sd_h >= *dtime * 1.9999999999999999e-6) {
		    sd_h /= 2.;
		    copy_(his_save__, &his[1], nhis);
		    copy_(stress_save__, &stress[4], &c__9);
		    if (*iuseepi == 1) {
			copy_(new_epi_save__, &new_epi__[4], &c__9);
		    }
		} else {
		    goto L210;
		}
	    } else dt_tot__ += dt;
	} else if (sd_phase == 0) {
	    /* one Euler step sd_h done: keep it, restart for two of sd_h/2;
	       an error is kept and judged after the two half steps */
	    copy_(&stress[4], sd_one__, &c__9);
	    sd_e1 = his[1];
	    copy_(his_save__, &his[1], nhis);
	    copy_(stress_save__, &stress[4], &c__9);
	    if (*iuseepi == 1) {
		copy_(new_epi_save__, &new_epi__[4], &c__9);
	    }
	    sd_phase = 1;
	} else if (sd_phase == 1) {
	    sd_phase = 2;
	} else {
	    /* two Euler steps sd_h/2 done (Professional hypo_law): below
	       HYPO_STEP_DOUBLING_HMIN dtime the substep is accepted, or ends
	       the time step when it failed; above it a failed substep is
	       halved, and otherwise halved when the stress (norm above
	       HYPO_STEP_DOUBLING_FLOOR) or the void ratio of the two results
	       differ by more than HYPO_STEP_DOUBLING_TOL relative */
	    long int reject = FALSE_;
	    double s2n;
	    sd_phase = 0;
	    if (sd_h >= *dtime * HYPO_STEP_DOUBLING_HMIN) {
		if (error) reject = TRUE_;
		else {
		    minus_(&stress[4], sd_one__, stress_work__, &c__9);
		    s2n = normvec_(&stress[4], &c__9);
		    if (s2n > HYPO_STEP_DOUBLING_FLOOR &&
			    normvec_(stress_work__, &c__9) >
			    s2n * HYPO_STEP_DOUBLING_TOL) reject = TRUE_;
		    else if (his[1] > HYPO_STEP_DOUBLING_FLOOR &&
			    fabs(his[1] - sd_e1) >
			    his[1] * HYPO_STEP_DOUBLING_TOL) reject = TRUE_;
		}
	    } else if (error) {
		goto L210;
	    }
	    if (reject) {
		sd_h /= 2.;
		copy_(his_save__, &his[1], nhis);
		copy_(stress_save__, &stress[4], &c__9);
		if (*iuseepi == 1) {
		    copy_(new_epi_save__, &new_epi__[4], &c__9);
		}
	    } else {
		/* -second: Richardson extrapolation of the accepted substep.
		   Guard: the extrapolated stress is kept only when its
		   largest principal stress does not exceed max(0, that of
		   the two-step result); otherwise the two-step result s2
		   stays (no extrapolation into tension). */
		if (sd_second) {
		    extern int eigen_();
		    double s_rich[9], ev2[3], evr[3], m2, mr;
		    for (i__ = 0; i__ < 9; ++i__)
			s_rich[i__] = 2. * stress[4 + i__] - sd_one__[i__];
		    eigen_(&stress[4], ev2);
		    eigen_(s_rich, evr);
		    m2 = ev2[0]; mr = evr[0];
		    for (i__ = 1; i__ < 3; ++i__) {
			if (ev2[i__] > m2) m2 = ev2[i__];
			if (evr[i__] > mr) mr = evr[i__];
		    }
		    if (mr <= (m2 > 0. ? m2 : 0.))
			copy_(s_rich, &stress[4], &c__9);
		}
		dt_tot__ += sd_h;
	    }
	}
/* L200: */
    }
L210:
    hypo_step_inc = 0;
    hypo_substep_e_exp = 0;
    hypo_mid_start = 0;
    hypo_isa_c = 0;
    hypo_isa_eacc = 0;
/*       store for plotting: the trial substep h (Professional hyhis1) */
    his[2] = sd_on ? sd_h : dt;
/*       ISA: rho of the intergranular strain (history slot 7, as the
         Professional 02-08-2026) */
    if (*iuseepi == 1 && hypo_isa_on && *nhis >= 8) his[8] = hypo_isa_rho;

/* ***************  some last printing ******************** */
    switch__ = FALSE_;
    if (switch__) {
	pridbl_("dt    ", &dt, (long int)6);
	privec_("stress", &stress[4], &c__9, (long int)6);
    }

    return 0;
} /* hypo_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int sigma_(switch__, error, stress, mmat, his, dstr, dt, 
	nhis, data, ndata, cohesion, epi_rho__, epi_mr__, epi_mt__, 
	epi_betar__, epi_chi__, epid, direction_epi__, iuseepi, ihypotype,
	softvar_nonloc, softvar_loc, find_local_sv, options_nonlocal, dnorm_nonloc)

long int *find_local_sv, *options_nonlocal;
double *softvar_nonloc, *softvar_loc, *dnorm_nonloc;
long int *switch__, *error;
double *stress, *mmat, *his, *dstr, *dt;
long int *nhis;
double *data;
long int *ndata;
double *cohesion, *epi_rho__, *epi_mr__, *epi_mt__, *epi_betar__, *
	epi_chi__, *epid, *direction_epi__;
long int *iuseepi, *ihypotype;
{


    /* System generated locals */
    double d__1, d__2, d__3, d__4, dmob_1, dmob_2;

    /* Builtin functions */
    double sqrt(), sin(), exp(), asin();

    /* Local variables */
    double alfa, beta;
    extern /* Subroutine */ int abdyadic_();
    double eold, phic, edot, lmat[81]	/* 
	    was [3][3][3][3] */, nmat[9]	/* was [3][3] */, nval, rval, that[
	    9]	/* was [3][3] */, tmin, tmax;
    extern /* Subroutine */ int copy_(), zero_();
    double a, work1[9]	/* was [3][3] */, d__[9]	/* 
	    was [3][3] */, e, f, work2[9]	/* was [3][3] */;
    long int i__, j, k, l, m, n;
    extern /* Subroutine */ int eigen_();
    extern double power_();
    double lwork[81]	/* was [3][3][3][3] */, tcohesion[9]	/* 
	    was [3][3] */;
    extern /* Subroutine */ int addfac_();
    double cos3th, ec, ed, fd, fe, fb, ei, hs, c1=0., c2=0., xi, re, powxi;
    extern /* Subroutine */ int unity4_();
    double eigval[3];
    extern /* Subroutine */ int pridbl_();
    double d_size__, phimob, ec0, ed0, epi_rhochi__;
    extern /* Subroutine */ int privec_();
    double tanpsi, ei0;
    extern long int null_array__();
    double inc_stress__[9]	/* was [3][3] */;
    extern /* Subroutine */ int abc_(), add_();
    double fac;
    extern /* Subroutine */ int dev_();
    extern double tra_();
    extern /* Subroutine */ int mul_();
    double tmp;
    extern /* Subroutine */ int a4bc_();
    extern long int negativ_();
    double thatdev[9]	/* was [3][3] */;
    extern double normvec_();
    extern /* Subroutine */ int extract_();
    extern double normmat_();

/* ------------------------------------------------------------------------------ */





/*       old void ratio */
    /* Parameter adjustments */
    stress -= 4;
    mmat -= 40;
    dstr -= 4;
    --his;
    --data;
    direction_epi__ -= 4;

    /* unused parameters (kept for ABI compatibility with f2c signature) */
    (void)nhis;
    (void)ndata;
    (void)epi_betar__;
    (void)softvar_nonloc;

    /* Function Body */
    copy_(&stress[4], hypo_post_sigstart, &c__9);
    copy_(hypo_mid_start ? hypo_mid_start : &stress[4], sigma_start_stress,
	&c__9);
/*       new void ratio: from the start of the time step and the whole
         strain increment of the step (hypo_step_e0, hypo_step_inc), the
         same for every substep (Professional 02-08-2026) */
    extract_(&dstr[4], dt, d__);
    eold = hypo_step_inc ? hypo_step_e0 : his[1];
    {
	double *g = hypo_step_inc ? hypo_step_inc : &dstr[4];
	edot = (eold + 1.) * (g[0] + g[4] + g[8]);
	e = eold + edot;
    }
/*       group_materi_plasti_hypo_void_ratio_linear -no: exact volume
         change from the determinant of I + strain increment */
    if (hypo_void_ratio_exact) {
	double *g = hypo_step_inc ? hypo_step_inc : &dstr[4];
	double g00 = 1. + g[0], g11 = 1. + g[4], g22 = 1. + g[8];
	double det = g00 * (g11 * g22 - g[5] * g[7])
		   - g[3] * (g[1] * g22 - g[2] * g[7])
		   + g[6] * (g[1] * g[5] - g[2] * g11);
	e = (eold + 1.) * det - 1.;
    }
    /* materi_plasti_hypo_substepping_order -second: exact void ratio of
       the substep (hypo_step_inc is 0, so eold and g are the substep's) */
    if (hypo_substep_e_exp) {
	double *g = &dstr[4];
	e = (eold + 1.) * exp(g[0] + g[4] + g[8]) - 1.;
    }
    if (hypo_minimum_void_ratio_on && e < hypo_minimum_void_ratio)
	e = hypo_minimum_void_ratio;
    his[1] = e;

/*       Masin (2005) basic clay law: L and N of the substep (and the
         structure s of the substep), then the shared stress increment */
    if (*ihypotype == 3) {
	phic = data[1] * .017453292777777778;
	re = 0.;
	if (masin_basic_ln(&stress[4], &his[1], *nhis, d__, *dt, &data[1],
		lmat, nmat)) {
	    *error = TRUE_;
	    return 0;
	}
	goto L_increment;
    }

/*       Masin HCEA clay law (and its visco record): rate and tangent of
         masin.c masin_clay_rate, the intergranular strain state of
         hypo_igs_step (Professional 02-08-2026) */
    if (*ihypotype == 4) {
	double sens = 0.;
	phic = data[1] * .017453292777777778;
	re = 0.;
	/* the clay structure record (data[31] > 0, s = hyhis4 active for
	   s >= 1): s updated first in the substep, as the basic law
	   (Professional 02-08-2026, other/hypo12 with its structure record;
	   feature hypo-step-doubling T10); the rate uses the new s */
	if (*ndata >= 31 && data[31] > 0. && *nhis >= 5 && his[5] >= 1.) {
	    his[5] = masin_structure_update(his[5], d__, *dt, data[3],
		    data[8], data[9], data[10]);
	    sens = his[5];
	}
	if (masin_clay_rate(&stress[4], his[1], d__, &data[1], (int)*iuseepi,
		*epi_rho__, &direction_epi__[4], hypo_step_p, sens,
		inc_stress__, &mmat[40])) {
	    *error = TRUE_;
	    return 0;
	}
	mul_(inc_stress__, dt, &c__9);
	add_(&stress[4], inc_stress__, &stress[4], &c__9);
	goto L_mobilised;
    }

/*       Niemunis visco-hypoplasticity: own stress update and tangent */
    if (*ihypotype == 2) {
	phic = data[1] * .017453292777777778;
	if (niemunis_visco_rate(&stress[4], &mmat[40], &his[1], *nhis, d__,
		*dt, &data[1], *iuseepi, *epi_rho__, *epi_mr__, *epi_mt__,
		*epi_chi__, *epid, &direction_epi__[4], &re)) {
	    *error = TRUE_;
	    return 0;
	}
	goto L_mobilised;
    }

/*       von Wolffersdorff */
    phic = data[1] * .017453292777777778;
    hs = data[2];
    nval = data[3];
    ec0 = data[4];
    ed0 = data[5];
    ei0 = data[6];
    alfa = data[7];
    beta = data[8];
    rval = 0;
    powxi = 1;

/*       hypo clay */
    if( *ihypotype == 1 ) {
    	rval = data[9];
	powxi = data[10];
    }

/*       subtract cohesion to get hypoplastic law for cohesion */
    copy_(&stress[4], tcohesion, &c__9);
    for (i__ = 1; i__ <= 3; ++i__) {
	tcohesion[i__ + i__ * 3 - 4] -= *cohesion;
    }

    zero_(inc_stress__, &c__9);

    d__1 = tra_(tcohesion);
    if (null_array__(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    copy_(tcohesion, that, &c__9);
    d__1 = 1. / tra_(tcohesion);
    mul_(that, &d__1, &c__9);
    dev_(that, thatdev);
    tanpsi = sqrt(3.) * normmat_(thatdev);
    abc_(thatdev, thatdev, work1);
    abc_(thatdev, work1, work2);
    /* Isotropy threshold 1e-9 as in the Professional (decoded,
       hypo-step-doubling T9/T11): below it cos3th = 1. */
    if (tra_(work1) < 1e-9) {
	cos3th = 1.;
    } else {
	d__1 = tra_(work1);
	cos3th = -sqrt(6.) * tra_(work2) / power_(&d__1, &c_b45);
	if (cos3th < -1.) {
	    cos3th = -1.;
	}
	if (cos3th > 1.) {
	    cos3th = 1.;
	}
    }
    if (*switch__) {
	pridbl_("tanpsi", &tanpsi, (long int)6);
	pridbl_("cos3th", &cos3th, (long int)6);
    }

    a = sqrt(3.) * (3. - sin(phic)) / (sqrt(2.) * 2. * sin(phic));
    tmp = tanpsi * tanpsi / 8. + (2. - tanpsi * tanpsi) / (sqrt(2.) * tanpsi *
	     cos3th + 2.);
    if (negativ_(&tmp)) {
	*error = TRUE_;
	goto L1000;
    }
    f = sqrt(tmp) - tanpsi / (sqrt(2.) * 2.);
    if (*switch__) {
	pridbl_("f     ", &f, (long int)6);
	pridbl_("a     ", &a, (long int)6);
    }

    d__1 = -tra_(tcohesion);
    if (negativ_(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    d__1 = -tra_(tcohesion) / hs;
    tmp = exp(-power_(&d__1, &nval));
    ei = tmp * ei0;
    ec = tmp * ec0;
    ed = tmp * ed0;
    if (*switch__) {
	pridbl_("ei    ", &ei, (long int)6);
	pridbl_("ec    ", &ec, (long int)6);
	pridbl_("ed    ", &ed, (long int)6);
    }

    d__1 = ec / e;
    if (negativ_(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    d__1 = ec / e;
    fe = power_(&d__1, &beta);
    d__1 = ec - ed;
    if (null_array__(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }

    d__1 = (e - ed) / (ec - ed);
    re = d__1;
    fd = power_(&d__1, &alfa);
    if (e < 1.0001*ed) fd=0.0001;

    if (null_array__(&ei)) {
	*error = TRUE_;
	goto L1000;
    }
    if (negativ_(&ei0)) {
	*error = TRUE_;
	goto L1000;
    }
    if (negativ_(&ec0)) {
	*error = TRUE_;
	goto L1000;
    }
    d__1 = ec0 - ed0;
    if (null_array__(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    d__1 = (ei0 - ed0) / (ec0 - ed0);
    if (negativ_(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    d__1 = ei0 / ec0;
    d__2 = -tra_(tcohesion) / hs;
    d__3 = 1. - nval;
    d__4 = (ei0 - ed0) / (ec0 - ed0);
    fb = hs / nval * ((ei + 1.) / ei) * power_(&d__1, &beta) * power_(&d__2, &
	    d__3) / (a * a + 3. - sqrt(3.) * a * power_(&d__4, &alfa));

    if( *ihypotype == 1 ) {
        eigen_(&stress[4], eigval);
        dmob_1 = abs(eigval[0]), dmob_2 = abs(eigval[1]), dmob_1 = ((dmob_1>dmob_2)?dmob_1:dmob_2), dmob_2 
	    = abs(eigval[2]);
        tmax = -((dmob_1>dmob_2)?dmob_1:dmob_2);
        dmob_1 = abs(eigval[0]), dmob_2 = abs(eigval[1]), dmob_1 = ((dmob_1<dmob_2)?dmob_1:dmob_2), dmob_2 
	    = abs(eigval[2]);
        tmin = -((dmob_1<dmob_2)?dmob_1:dmob_2);
        if ((dmob_1 = tmax + tmin, abs(dmob_1)) < 1e-12) 
	   phimob = phic;
        else 
	   phimob = asin((dmob_1 = tmax - tmin, abs(dmob_1)) / (dmob_2 = tmax + tmin, 
		abs(dmob_2)));
		
    	xi = (sin(phic) - sin(phimob))/sin(phic);
    	if ( xi < 0 ) xi = 0;
	xi = power_(&xi, &powxi);
    	c1 = (1 + (a*a)/3 - a/(sqrt(3.)))/(1.5 * rval);
	c1 = power_(&c1, &xi);
    	c2 = 1. + (1. - c1)*(3. / (a * a));
        fb = hs / nval * ((ei + 1.) / ei) * power_(&d__1, &beta) * power_(&d__2, &
	    d__3) / (c2 * a * a + 3. * c1 - sqrt(3.) * a * power_(&d__4, &alfa));
    }
    
/*       Niemunis extension {Niemunis 2003, eq. 4.211, 4.221, 4.223}:
         f_d consistent with the lower bound e = e_d */
    if (hypo_niemunis_on && *ihypotype == 0) {
	double pt = -tra_(tcohesion) / hs, nm1 = nval - 1., mt, fdbar, fd1;
	mt = -nval * ed / hs * power_(&pt, &nm1);
	fdbar = -(sqrt(3.) * (e + 1.) + mt * fb * fe * 3. / sqrt(3.) *
		(a * a + 3.)) / (mt * fb * fe * 3. * a);
	d__1 = fabs(e - ed) / (ec - ed);
	fd1 = power_(&d__1, &alfa);
	if (e < ed) fd1 = -fd1;
	fd = fd1;
	if (fd < 1.) {
	    d__1 = 1. - fd;
	    fd += power_(&d__1, &hypo_niemunis_z) * fdbar;
	}
    }

    if (*switch__) {
	pridbl_("fb    ", &fb, (long int)6);
	pridbl_("fe    ", &fe, (long int)6);
	pridbl_("fd    ", &fd, (long int)6);
    }

    abc_(that, that, work1);
    d__1 = tra_(work1);
    if (null_array__(&d__1)) {
	*error = TRUE_;
	goto L1000;
    }
    fac = fb * fe / tra_(work1);

/*        first linear */
    tmp = fac * f * f;
    if( *ihypotype == 1 ) tmp = fac * f * f * c1;
    unity4_(lmat);
    mul_(lmat, &tmp, &c__81);
    
/*        second linear */
    tmp = fac * a * a;
    if( *ihypotype == 1 ) tmp = fac * a * a * c2;
    abdyadic_(that, that, lwork);
    mul_(lwork, &tmp, &c__81);
    add_(lwork, lmat, lmat, &c__81);

/*        Niemunis extension: b2 {I - 1/3 1 1} with b2 from the Poisson
          ratio nu at the hydrostatic axis {Niemunis 2003, eq. 4.183} */
    if (hypo_niemunis_on && *ihypotype == 0) {
	double b2 = (1. + a * a / 3. + a / sqrt(3.)) * (1. - 2. * hypo_niemunis_nu)
		/ (1. + hypo_niemunis_nu) - 1.;
	for (i__ = 1; i__ <= 3; ++i__) {
	    for (j = 1; j <= 3; ++j) {
		for (k = 1; k <= 3; ++k) {
		    for (l = 1; l <= 3; ++l) {
			tmp = 0.;
			if (i__ == k && j == l) tmp += 1.;
			if (i__ == j && k == l) tmp -= 1. / 3.;
			lmat[i__ + (j + (k + l * 3) * 3) * 3 - 40] += fac * b2 * tmp;
		    }
		}
	    }
	}
    }
    
/*        nonlinear */
    tmp = fac * fd * a * f;
    add_(that, thatdev, nmat, &c__9);
    mul_(nmat, &tmp, &c__9);

/*        Niemunis extension: the flow rule m stays unchanged {Niemunis
          2003, below eq. 4.183}, so N = -fd Y L:m follows the b2 term of
          L: N := N + b2 dev{Lhat^-1 : N}, Lhat = F^2 I + a^2 That That */
    if (hypo_niemunis_on && *ihypotype == 0) {
	double b2 = (1. + a * a / 3. + a / sqrt(3.)) * (1. - 2. * hypo_niemunis_nu)
		/ (1. + hypo_niemunis_nu) - 1.;
	double tn = 0., tt = 0., x[9], trx;
	for (i__ = 0; i__ < 9; ++i__) {
	    tn += that[i__] * nmat[i__];
	    tt += that[i__] * that[i__];
	}
	for (i__ = 0; i__ < 9; ++i__)
	    x[i__] = (nmat[i__] - a * a * that[i__] * tn / (f * f + a * a * tt))
		/ (f * f);
	trx = (x[0] + x[4] + x[8]) / 3.;
	x[0] -= trx; x[4] -= trx; x[8] -= trx;
	for (i__ = 0; i__ < 9; ++i__) nmat[i__] += b2 * x[i__];
    }

/*        total stress increment and material stiffness */
L_increment:
    if (*iuseepi == 1 && hypo_isa_on) {
/*        ISA: m_R L when the step ended elastic (isa_alpha 1),
          m (L + rho^chi Nhyp N) when it ended plastic (isa_alpha 0,
          hypo_isa_substep) */
	double mfac = *epi_mr__ + (1. - *epi_mr__) * isa_yh, nd = 0.,
		elastic[9], work[9];
	for (i__ = 0; i__ < 9; ++i__) nd += isa_n[i__] * d__[i__];
	for (i__ = 1; i__ <= 3; ++i__) {
	    for (j = 1; j <= 3; ++j) {
		for (k = 1; k <= 3; ++k) {
		    for (l = 1; l <= 3; ++l) {
			tmp = lmat[i__ + (j + (k + l * 3) * 3) * 3 - 40];
			if (isa_alpha < 1.) {
			    tmp = mfac * (tmp + isa_rhochi * nmat[i__ + j * 3 - 4]
				    * isa_n[k + l * 3 - 4]);
			} else {
			    tmp *= *epi_mr__;
			}
			mmat[i__ + (j + (k + l * 3) * 3) * 3] = tmp;
		    }
		}
	    }
	}
	a4bc_(lmat, d__, elastic);
	for (i__ = 0; i__ < 9; ++i__) {
	    work[i__] = isa_alpha * *epi_mr__ * elastic[i__];
	    if (isa_alpha < 1.) {
		work[i__] += (1. - isa_alpha) * mfac * (elastic[i__] +
			isa_rhochi * nmat[i__] * nd);
	    }
	    inc_stress__[i__] = work[i__];
	}
    } else if (*iuseepi == 1) {
	epi_rhochi__ = power_(epi_rho__, epi_chi__);
	for (i__ = 1; i__ <= 3; ++i__) {
	    for (j = 1; j <= 3; ++j) {
		for (k = 1; k <= 3; ++k) {
		    for (l = 1; l <= 3; ++l) {
			tmp = epi_rhochi__ * *epi_mt__ + (1. - epi_rhochi__) *
				 *epi_mr__;
			mmat[i__ + (j + (k + l * 3) * 3) * 3] = tmp * lmat[
				i__ + (j + (k + l * 3) * 3) * 3 - 40];
			if (*epid > 0.) {
			    mmat[i__ + (j + (k + l * 3) * 3) * 3] += 
				    epi_rhochi__ * nmat[i__ + j * 3 - 4] * 
				    direction_epi__[k + l * 3];
			}
			for (m = 1; m <= 3; ++m) {
			    for (n = 1; n <= 3; ++n) {
				if (*epid >= 0.) {
				    mmat[i__ + (j + (k + l * 3) * 3) * 3] += 
					    epi_rhochi__ * (1. - *epi_mt__) * 
					    lmat[i__ + (j + (m + n * 3) * 3) *
					     3 - 40] * direction_epi__[m + n *
					     3] * direction_epi__[k + l * 3];
				} else {
				    mmat[i__ + (j + (k + l * 3) * 3) * 3] += 
					    epi_rhochi__ * (*epi_mr__ - *
					    epi_mt__) * lmat[i__ + (j + (m + 
					    n * 3) * 3) * 3 - 40] * 
					    direction_epi__[m + n * 3] * 
					    direction_epi__[k + l * 3];
				}
/* L50: */
			    }
/* L60: */
			}
/* L70: */
		    }
/* L80: */
		}
/* L90: */
	    }
/* L100: */
	}
	a4bc_(&mmat[40], d__, inc_stress__);
    } else {
	d_size__ = normvec_(d__, &c__9);
	for (i__ = 1; i__ <= 3; ++i__) {
	    for (j = 1; j <= 3; ++j) {
		for (k = 1; k <= 3; ++k) {
		    for (l = 1; l <= 3; ++l) {
			mmat[i__ + (j + (k + l * 3) * 3) * 3] = lmat[i__ + (j 
				+ (k + l * 3) * 3) * 3 - 40];
			if(0 && !options_nonlocal[0]) {/*Use only linear stiffness if nonlocal ||D||*/
				if (d_size__ > 0.) {
				    mmat[i__ + (j + (k + l * 3) * 3) * 3] += nmat[i__ 
					    + j * 3 - 4] * d__[k + l * 3 - 4] / d_size__;
				}
			}
/* L170: */
		    }
/* L180: */
		}
/* L190: */
	    }
/* L200: */
	}
	a4bc_(lmat, d__, inc_stress__);
	d__1 = normmat_(d__);
	/*d__1=||D||*/
	if(options_nonlocal[0] && find_local_sv[0]) softvar_loc[0]=d__1*d__1;
	if(options_nonlocal[0] && !find_local_sv[0]) d__1=dnorm_nonloc[0];

	addfac_(inc_stress__, nmat, &d__1, &c__9);
    }
/*       from rate to increment */
    mul_(inc_stress__, dt, &c__9);
    add_(&stress[4], inc_stress__, &stress[4], &c__9);
    if (*switch__) {
	privec_("stress", &stress[4], &c__9, (long int)6);
    }

L_mobilised:
/*       mobilised friction angle for postprocessing */
    eigen_(&stress[4], eigval);
/* Computing MAX */
    d__1 = abs(eigval[0]), d__2 = abs(eigval[1]), d__1 = ((d__1>d__2)?d__1:d__2), d__2 
	    = abs(eigval[2]);
    tmax = -((d__1>d__2)?d__1:d__2);
/* Computing MIN */
    d__1 = abs(eigval[0]), d__2 = abs(eigval[1]), d__1 = ((d__1<d__2)?d__1:d__2), d__2 
	    = abs(eigval[2]);
    tmin = -((d__1<d__2)?d__1:d__2);
    if ((d__1 = tmax + tmin, abs(d__1)) < 1e-12) {
	phimob = phic;
    } else {
	phimob = asin((d__1 = tmax - tmin, abs(d__1)) / (d__2 = tmax + tmin, 
		abs(d__2)));
	phimob = phimob * 360. / 6.2831853999999998;
    }
    his[3] = phimob;

/*       hyhis layout: phimob of the midpoint stress and size of M */
    {
	double smid[9], emid[3], amax, amin, msum = 0.;
	int q;
	/* without substepping (-no) the Professional takes the angle of
	   the start-of-step stress (its sigma(0,...) call before the stress
	   loop, hypo_law 02-08-2026); with substepping the midpoint */
	for (q = 0; q < 9; ++q)
	    smid[q] = hypo_substepping_off ? sigma_start_stress[q] :
		0.5 * (sigma_start_stress[q] + stress[4 + q]);
	eigen_(smid, emid);
	amax = -fmax(fabs(emid[0]), fmax(fabs(emid[1]), fabs(emid[2])));
	amin = -fmin(fabs(emid[0]), fmin(fabs(emid[1]), fabs(emid[2])));
	if (fabs(amax + amin) < 1e-12)
	    hypo_post_phimob = phic * 360. / 6.2831853999999998;
	else
	    hypo_post_phimob = asin(fabs(amax - amin) / fabs(amax + amin))
		* 360. / 6.2831853999999998;
	for (q = 0; q < 81; ++q) msum += mmat[40 + q] * mmat[40 + q];
	hypo_post_msize = sqrt(msum);
    }

    /*       effective stiffness */
    /*his[4] = effective_stiffness__;*/
    his[4] = re;

L1000:

    return 0;
} /* sigma_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int abc_(a, b, c__)
double *a, *b, *c__;
{
    long int idi, jdi, kdi;

/* ------------------------------------------------------------------------------ */



    /* Parameter adjustments */
    c__ -= 4;
    b -= 4;
    a -= 4;

    /* Function Body */
    for (idi = 1; idi <= 3; ++idi) {
	for (jdi = 1; jdi <= 3; ++jdi) {
	    c__[idi + jdi * 3] = 0.;
	    for (kdi = 1; kdi <= 3; ++kdi) {
		c__[idi + jdi * 3] += a[idi + kdi * 3] * b[kdi + jdi * 3];
/* L10: */
	    }
/* L20: */
	}
/* L30: */
    }

    return 0;
} /* abc_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int a4bc_(a, b, c__)
double *a, *b, *c__;
{
    long int idi, jdi, kdi, ldi;

/* ------------------------------------------------------------------------------ */



    /* Parameter adjustments */
    c__ -= 4;
    b -= 4;
    a -= 40;

    /* Function Body */
    for (idi = 1; idi <= 3; ++idi) {
	for (jdi = 1; jdi <= 3; ++jdi) {
	    c__[idi + jdi * 3] = 0.;
	    for (kdi = 1; kdi <= 3; ++kdi) {
		for (ldi = 1; ldi <= 3; ++ldi) {
		    c__[idi + jdi * 3] += a[idi + (jdi + (kdi + ldi * 3) * 3) 
			    * 3] * b[kdi + ldi * 3];
/* L10: */
		}
/* L20: */
	    }
/* L30: */
	}
/* L40: */
    }

    return 0;
} /* a4bc_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int add_(a, b, c__, n)
double *a, *b, *c__;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ----------------------------------------------------------------------------- */


    /* Parameter adjustments */
    --c__;
    --b;
    --a;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	c__[i__] = a[i__] + b[i__];
/* L10: */
    }

    return 0;
} /* add_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int addfac_(tot, inc, factor, n)
double *tot, *inc, *factor;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ----------------------------------------------------------------------------- */


    /* Parameter adjustments */
    --inc;
    --tot;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	tot[i__] += *factor * inc[i__];
/* L10: */
    }

    return 0;
} /* addfac_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int copy_(a, b, n)
double *a, *b;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ------------------------------------------------------------------------------ */


    /* Parameter adjustments */
    --b;
    --a;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	b[i__] = a[i__];
/* L10: */
    }

    return 0;
} /* copy_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int dev_(a, adev)
double *a, *adev;
{
    long int idi, jdi;
    extern double tra_();

/* ------------------------------------------------------------------------------ */



    /* Parameter adjustments */
    adev -= 4;
    a -= 4;

    /* Function Body */
    for (idi = 1; idi <= 3; ++idi) {
	for (jdi = 1; jdi <= 3; ++jdi) {
	    adev[idi + jdi * 3] = a[idi + jdi * 3];
/* L10: */
	}
	adev[idi + idi * 3] -= tra_(&a[4]) / 3.;
/* L20: */
    }

    return 0;
} /* dev_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int extract_(dstr, dt, d__)
double *dstr, *dt, *d__;
{
    /* System generated locals */
    double d__1;

    /* Local variables */
    extern /* Subroutine */ int copy_(), mul_();

/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    d__ -= 4;
    dstr -= 4;

    /* Function Body */
    copy_(&dstr[4], &d__[4], &c__9);
    d__1 = (double)1. / *dt;
    mul_(&d__[4], &d__1, &c__9);

    return 0;
} /* extract_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int minus_(a, b, c__, n)
double *a, *b, *c__;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ----------------------------------------------------------------------------- */


    /* Parameter adjustments */
    --c__;
    --b;
    --a;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	c__[i__] = a[i__] - b[i__];
/* L10: */
    }

    return 0;
} /* minus_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int mul_(a, scal, n)
double *a, *scal;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ----------------------------------------------------------------------------- */


    /* Parameter adjustments */
    --a;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	a[i__] = *scal * a[i__];
/* L10: */
    }

    return 0;
} /* mul_ */


/* ----------------------------------------------------------------------------- */
long int negativ_(x)
double *x;
{
    /* System generated locals */
    long int ret_val;

/* ------------------------------------------------------------------------------ */


    if (*x < (double)1e-8) {
	ret_val = TRUE_;
    } else {
	ret_val = FALSE_;
    }

    return ret_val;
} /* negativ_ */


/* ------------------------------------------------------------------------------ */
double normmat_(a)
double *a;
{
    /* System generated locals */
    double ret_val;

    /* Builtin functions */
    double sqrt();

    /* Local variables */
    double work[9]	/* was [3][3] */;
    extern /* Subroutine */ int abc_();
    extern double tra_();

/* ------------------------------------------------------------------------------ */



    /* Parameter adjustments */
    a -= 4;

    /* Function Body */
    abc_(&a[4], &a[4], work);
    ret_val = sqrt(tra_(work));

    return ret_val;
} /* normmat_ */


/* ------------------------------------------------------------------------------ */
double normvec_(a, n)
double *a;
long int *n;
{
    /* System generated locals */
    long int i__1;
    double ret_val;

    /* Builtin functions */
    double sqrt();

    /* Local variables */
    long int i__;

/* ------------------------------------------------------------------------------ */


    /* Parameter adjustments */
    --a;

    /* Function Body */
    ret_val = 0.;
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	ret_val += a[i__] * a[i__];
/* L10: */
    }
    ret_val = sqrt(ret_val);

    return ret_val;
} /* normvec_ */


/* ----------------------------------------------------------------------------- */
long int null_array__(x)
double *x;
{
    /* System generated locals */
    long int ret_val;

/* ------------------------------------------------------------------------------ */


    if (abs(*x) < (double)1e-8) {
	ret_val = TRUE_;
    } else {
	ret_val = FALSE_;
    }

    return ret_val;
} /* null_array__ */


/* ------------------------------------------------------------------------------ */
double power_(x, y)
double *x, *y;
{
    /* System generated locals */
    double ret_val;

/* ------------------------------------------------------------------------------ */


    ret_val = pow(*x, *y);

    return ret_val;
} /* power_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int pridbl_(label, a, label_len)
char *label;
double *a;
long int label_len;
{


/* ------------------------------------------------------------------------------ */


    tn_out_printf(" %.*s %.12g\n", (int)label_len, label, *a);

    return 0;
} /* pridbl_ */


/* Subroutine */ int priint_(label, a, label_len)
char *label;
long int *a;
long int label_len;
{


/* ------------------------------------------------------------------------------ */


    tn_out_printf(" %.*s %ld\n", (int)label_len, label, (long)*a);

    return 0;
} /* priint_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int pritxt_(label, label_len)
char *label;
long int label_len;
{


/* ------------------------------------------------------------------------------ */


    tn_out_printf(" %.*s\n", (int)label_len, label);

    return 0;
} /* pritxt_ */


/* ------------------------------------------------------------------------------ */
/* Subroutine */ int privec_(label, a, n, label_len)
char *label;
double *a;
long int *n;
long int label_len;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;


/* ------------------------------------------------------------------------------ */


    /* Parameter adjustments */
    --a;

    /* Function Body */
    tn_out_printf(" %.*s:", (int)label_len, label);
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	tn_out_printf(" %.12g", a[i__]);
    }
    tn_out_printf("\n");

    return 0;
} /* privec_ */


/* ------------------------------------------------------------------------------ */
double tra_(a)
double *a;
{
    /* System generated locals */
    double ret_val;

/* ------------------------------------------------------------------------------ */



    /* Parameter adjustments */
    a -= 4;

    /* Function Body */
    ret_val = a[4] + a[8] + a[12];

    return ret_val;
} /* tra_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int zero_(a, n)
double *a;
long int *n;
{
    /* System generated locals */
    long int i__1;

    /* Local variables */
    long int i__;

/* ----------------------------------------------------------------------------- */


    /* Parameter adjustments */
    --a;

    /* Function Body */
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	a[i__] = 0.;
/* L10: */
    }

    return 0;
} /* zero_ */



/* ----------------------------------------------------------------------------- */
/* Subroutine */ int eigen_(sigmat, eigval)
double *sigmat, *eigval;
{
    /* Builtin functions */
    double sqrt(), acos(), cos();

    /* Local variables */
    double bigr, p, q, r__, s, t;
    extern /* Subroutine */ int invar_();
    double i1, i2, i3, y0, y1, y2, phi, inv[3], tmp;

/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    --eigval;
    sigmat -= 4;

    /* Function Body */
    invar_(&sigmat[4], inv);
    i1 = inv[0];
    i2 = inv[1];
    i3 = inv[2];
    r__ = -i1;
    s = i2;
    t = -i3;
    p = (s * 3. - r__ * r__) / 3.;
    q = r__ * 2. * r__ * r__ / 27. - r__ * s / 3. + t;
    if (abs(q) < 1e-10) {
	y0 = -sqrt((abs(p)));
	y1 = sqrt((abs(p)));
	y2 = 0.;
    } else {
	bigr = sqrt(abs(p) / 3.);
	if (q < 0.) {
	    bigr = -bigr;
	}
	tmp = q / (bigr * 2. * bigr * bigr);
	if (tmp < -1.) {
	    tmp = -1.;
	}
	if (tmp > 1.) {
	    tmp = 1.;
	}
	phi = acos(tmp);
	y0 = bigr * -2. * cos(phi / 3.);
	y1 = bigr * -2. * cos(phi / 3. + 2.0943953196207681);
	y2 = bigr * -2. * cos(phi / 3. + 4.1887906392415362);
    }
    eigval[1] = y0 - r__ / 3.;
    eigval[2] = y1 - r__ / 3.;
    eigval[3] = y2 - r__ / 3.;

    return 0;
} /* eigen_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int invar_(sigmat, inv)
double *sigmat, *inv;
{
    extern /* Subroutine */ int determ_();

/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    --inv;
    sigmat -= 4;

    /* Function Body */
    inv[1] = sigmat[4] + sigmat[8] + sigmat[12];
    inv[2] = sigmat[4] * sigmat[8] + sigmat[8] * sigmat[12] + sigmat[12] * 
	    sigmat[4] - sigmat[7] * sigmat[5] - sigmat[11] * sigmat[9] - 
	    sigmat[6] * sigmat[10];
    determ_(&sigmat[4], &inv[3]);

    return 0;
} /* invar_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int determ_(a, det)
double *a, *det;
{
/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    a -= 4;

    /* Function Body */
    *det = a[4] * (a[8] * a[12] - a[9] * a[11]) - a[7] * (a[5] * a[12] - a[6] 
	    * a[11]) + a[10] * (a[5] * a[9] - a[6] * a[8]);

    return 0;
} /* determ_ */

/* ----------------------------------------------------------------------------- */
/* Subroutine */ int unity4_(a)
double *a;
{
    long int idi, jdi, kdi, ldi;

/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    a -= 40;

    /* Function Body */
    for (idi = 1; idi <= 3; ++idi) {
	for (jdi = 1; jdi <= 3; ++jdi) {
	    for (kdi = 1; kdi <= 3; ++kdi) {
		for (ldi = 1; ldi <= 3; ++ldi) {
		    if (idi == kdi && jdi == ldi) {
			a[idi + (jdi + (kdi + ldi * 3) * 3) * 3] = 1.;
		    } else {
			a[idi + (jdi + (kdi + ldi * 3) * 3) * 3] = 0.;
		    }
/* L70: */
		}
/* L80: */
	    }
/* L90: */
	}
/* L100: */
    }

    return 0;
} /* unity4_ */


/* ----------------------------------------------------------------------------- */
/* Subroutine */ int abdyadic_(a, b, c__)
double *a, *b, *c__;
{
    long int idi, jdi, kdi, ldi;

/* ----------------------------------------------------------------------------- */



    /* Parameter adjustments */
    c__ -= 40;
    b -= 4;
    a -= 4;

    /* Function Body */
    for (idi = 1; idi <= 3; ++idi) {
	for (jdi = 1; jdi <= 3; ++jdi) {
	    for (kdi = 1; kdi <= 3; ++kdi) {
		for (ldi = 1; ldi <= 3; ++ldi) {
		    c__[idi + (jdi + (kdi + ldi * 3) * 3) * 3] = a[idi + jdi *
			     3] * b[kdi + ldi * 3];
/* L70: */
		}
/* L80: */
	    }
/* L90: */
	}
/* L100: */
    }

    return 0;
} /* abdyadic_ */

/* ----------------------------------------------------------------------------- */
double inpro_(a, b, n)
double *a, *b;
long int *n;
{
    /* System generated locals */
    long int i__1;
    double ret_val;

    /* Local variables */
    long int i__;

/* ------------------------------------------------------------------------------ */


    /* Parameter adjustments */
    --b;
    --a;

    /* Function Body */
    ret_val = 0.;
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	ret_val += a[i__] * b[i__];
/* L100: */
    }

    return ret_val;
} /* inpro_ */

