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
#include "tn_error.h"
#include "run_context.h"

static void materi_stress_null( long int element, long int gr,
  double sig[], double ddsdde[] );

#define EPS_H 1.e-8

// C80.1 (2026-10-16): physical shape-function derivatives of the bilinear
// quad4 / trilinear hex8 at the element centroid (iso 0), the centroid
// Jacobian determinant and the centroid coordinates. Same conventions as
// the shear SRI blocks of materi(): local node coordinates derived from
// the index (row-major from the bottom, polynom.cc), the transpose
// Jacobian of pol(). dndx[inol*ndim+idim] = dN_inol/dx_idim. Returns 0
// for a degenerate centroid Jacobian.
static long int sri_centroid_derivatives( long int name, long int nnol,
  const double old_coord[], double dndx[], double &detj_c,
  double coord_c[] )

{
  auto &ini = tn::current_run().init;
  long int inol=0, idim=0, jdim=0;
  double p[MNOL*MDIM], jac[MDIM*MDIM], invjac[MDIM*MDIM];

  for ( inol=0; inol<nnol; inol++ ) {
    // quad4: dN/dxi = xi_i/4 ; hex8: dN/dxi = xi_i/8 (i.e. xi_i/nnol)
    p[inol*ini.ndim+0] = ( (inol%2) ? 1. : -1. ) / (double) nnol;
    p[inol*ini.ndim+1] = ( ((inol/2)%2) ? 1. : -1. ) / (double) nnol;
    if ( ini.ndim==3 ) p[inol*ini.ndim+2] = ( (inol/4) ? 1. : -1. ) / (double) nnol;
  }
  array_set( jac, 0., MDIM*MDIM );
  for ( idim=0; idim<ini.ndim; idim++ ) coord_c[idim] = 0.;
  for ( inol=0; inol<nnol; inol++ ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      for ( jdim=0; jdim<ini.ndim; jdim++ )
        jac[idim*ini.ndim+jdim] += p[inol*ini.ndim+idim] * old_coord[inol*ini.ndim+jdim];
      coord_c[idim] += old_coord[inol*ini.ndim+idim] / (double) nnol;
    }
  }
  if ( ini.ndim==2 ) {
    detj_c = jac[0]*jac[3] - jac[1]*jac[2];
    if ( scalar_dabs(detj_c)<TINY ) return 0;
    invjac[0] =  jac[3]/detj_c; invjac[1] = -jac[1]/detj_c;
    invjac[2] = -jac[2]/detj_c; invjac[3] =  jac[0]/detj_c;
  }
  else {
    detj_c = jac[0]*( jac[4]*jac[8] - jac[5]*jac[7] )
           - jac[1]*( jac[3]*jac[8] - jac[5]*jac[6] )
           + jac[2]*( jac[3]*jac[7] - jac[4]*jac[6] );
    if ( scalar_dabs(detj_c)<TINY ||
         !matrix_inverse( jac, invjac, detj_c, 3 ) ) return 0;
  }
  for ( inol=0; inol<nnol; inol++ ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      dndx[inol*ini.ndim+idim] = 0.;
      for ( jdim=0; jdim<ini.ndim; jdim++ )
        dndx[inol*ini.ndim+idim] += invjac[idim*ini.ndim+jdim] * p[inol*ini.ndim+jdim];
    }
  }
  return 1;
}

// Mobilized friction angle phi_mob in degrees (manual Professional 4.26):
// the root of f = 0.5(s2-s0) + 0.5(s2+s0) sin(phi) - c cos(phi), with s0
// / s2 the smallest / largest principal stress (tension positive) and c
// the cohesion of group_materi_plasti_mohr_coul or _mohr_coul_direct
// (other laws: 0, as the Professional 02-08-2026). Of the two roots in
// [-90, 90] degrees the one with the smallest absolute value; 90 when f
// has no root (Professional probes t3/c3: 5.3956 elastic with c 1,
// -18.6186 in tension with c 0, phi itself at yield).
double materi_plasti_phimob_value( long int element, long int gr,
  double unknowns[], double sig[] )
{
  long int ldum=0, iroot=0;
  double data[DATA_ITEM_SIZE], prival[MDIM], c=0., s0=0., s2=0., a=0.,
    b=0., r=0., delta=0., ratio=0., root=0., best=0., found=0.;

  if ( get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL, gr, element, unknowns,
         data, ldum, GET_IF_EXISTS ) ||
       get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT, gr, element,
         unknowns, data, ldum, GET_IF_EXISTS ) )
    c = data[1];
  else
    return 0.;
  matrix_eigenvalues( sig, prival );
  s0 = scalar_dmin( prival[0], scalar_dmin( prival[1], prival[2] ) );
  s2 = scalar_dmax( prival[0], scalar_dmax( prival[1], prival[2] ) );
  a = 0.5 * ( s2 - s0 );
  b = 0.5 * ( s2 + s0 );
  // b sin(phi) - c cos(phi) = r sin(phi - delta)
  r = sqrt( b*b + c*c );
  if ( r==0. ) return 0.;
  ratio = -a / r;
  if ( ratio<-1. ) return 90.;
  delta = atan2( c, b );
  for ( iroot=0; iroot<2; iroot++ ) {
    root = ( iroot==0 ) ? delta + asin( ratio ) : delta + PIRAD - asin( ratio );
    while ( root>PIRAD ) root -= 2.*PIRAD;
    while ( root<=-PIRAD ) root += 2.*PIRAD;
    if ( root>=-PIRAD/2.-1.e-12 && root<=PIRAD/2.+1.e-12 &&
         ( !found || scalar_dabs(root)<scalar_dabs(best) ) ) {
      best = root; found = 1.;
    }
  }
  if ( !found ) return 90.;
  return best * 180. / PIRAD;
}

// Pore pressure acting on the skeleton at an integration point (C177,
// 2026-12-10): the total pressure of groundflow_phreatic_coord {head minus
// rho*g*z, capped by groundflow_total_pressure_limit; or the static level
// pressure} is evaluated at the element NODES {node coordinates at t+dt,
// node dofs} and interpolated with the shape functions h, as the
// Professional 02-08-2026. Evaluating it at the integration point
// coordinate capped it per point: an element crossing the phreatic level
// carried less pore pressure (probe c97b/min m14, test
// groundflow_pore_pressure_nodal1). Away from the cap both are equal.
// any_level: 1 when a node found a phreatic level {level_source 1}.
static double materi_pore_pressure_nodal( long int nnol, long int nodes[],
  double new_coord[], double new_dof[], double h[], long int &any_level )

{
  auto &ini = tn::current_run().init;
  long int inol=0, level_source=0;
  double pres=0., total=0., stat=0., loc=0.;

  any_level = 0;
  for ( inol=0; inol<nnol; inol++ ) {
    total = stat = loc = 0.;
    level_source = 0;
    groundflow_phreatic_coord( nodes[inol], &new_coord[inol*ini.ndim],
      &new_dof[inol*ini.nuknwn], total, stat, loc, &level_source );
    if ( level_source==1 ) any_level = 1;
    pres += h[inol] * total;
  }
  return pres;
}

void materi( long int element, long int gr, long int name, long int nnol, 
  long int npoint, long int nodes[], long int plasti_on_boundary,
  double coord_ip[], double old_coord[], double new_coord[], long int ipoint,
  double new_dof[], double h[], double new_d[], double new_b[],
  double volume, double old_unknowns[], 
  double new_unknowns[], double old_grad_old_unknowns[], 
  double old_grad_new_unknowns[], double new_grad_new_unknowns[],
  double element_lhside[], double element_matrix[],
  double element_rhside[], double element_residue[], 
  double tendon_element_rhside[])

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().serial.materi;
  long int i=0, j=0, idim=0, jdim=0, kdim=0, recovery_birth=-1,
    strain_recovery_birth=-1,
    inol=0, jnol=0, m=0, n=0, indx=0, ipuknwn=0, iuknwn=0, jpuknwn=0, 
    swit=0, indxi=0, indxj=0, indx1=0, indx2=0, memory=-UPDATED, 
    ind_ddsdde=0, ldum=0, 
    sri=-NO, sri_on=0, sri_req=0,
    undr_active=0, undr_apply=-YES, undr_icontrol=0, undr_len=0, undr_len2=0, undr_k=0,
    dam_eff=0, dam_eff_len=0;
  double rdum=0., dens=0., dtime=0., materi_expansion_linear=0., 
    materi_expansion_volume=0., temp=0., tmp=0., damping=0., fac=0, 
    plasti_heatgeneration=0., viscosity_heatgeneration=0.,
    viscosity=0., old_damage=0., new_damage=0., old_kappa=0., new_kappa=0., 
    old_kapsh=0., new_kapsh=0., 
    old_cap1pc=0., new_cap1pc=0., old_cap1_stored=0.,
    old_f=0., new_f=0., void_fraction=0., new_pres=0., old_substeps=0., new_substeps=0.,
    softvar_nonl=0, softvar_l=0, 
    md_factor=1., disp_primary_factor=1., // materi_dynamic/control_materi_dynamic momentum factor
    total_pressure=0.,
    J=0., mc_normal[MDIM], ten_normal[MDIM], *force_gravity=NULL, 
    undr_p=0., undr_C=0., undr_buf[MPOINT],
    activation_factor=1., activation_stiff=1.,
    sri_g=0., sri_g2=0., sri_g3=0., sri_volfac=1., sri_detj_weight=0.,
    sri_coord_center[MDIM], sri_kappa=0., sri_detj_vol=0.,
    sri_volfac_vol=1., sri_bdiv[MNOL*MDIM],
    old_sig_eff[MDIM*MDIM], new_sig_eff[MDIM*MDIM],
    dam_eff_buf[MPOINT*MSTRESS_EFF_SLOTS],
    *old_deften=NULL, *new_deften=NULL, *inv_deften=NULL,
    *old_epe=NULL, *inc_epe=NULL, *new_epe=NULL,
    *old_epp=NULL, *inc_epp=NULL, 
    *old_ept=NULL, *inc_ept=NULL, *new_ept=NULL,
    *old_rot=NULL, *inc_rot=NULL, *new_rot=NULL, 
    *inv_rot=NULL, *old_sig=NULL, *rot=NULL, 
    *new_sig=NULL, *total_new_sig=NULL, 
    *rotated_old_sig=NULL, *rotated_new_sig=NULL, 
    *rotated_old_epi=NULL, *rotated_new_epi=NULL, 
    *rotated_old_rho=NULL, *rotated_new_rho=NULL, 
    *rotated_old_msig=NULL, *rotated_new_msig=NULL, 
    *old_msig=NULL, *new_msig=NULL,
    *old_rho=NULL, *new_rho=NULL, 
    *old_epi=NULL, *new_epi=NULL, 
    *old_hisv=NULL, *new_hisv=NULL,
    *ddsdde=NULL, *ddsdde_tendon=NULL,
    *ddsdde_total=NULL, *sigvec=NULL,
    *work=NULL, *stiffness=NULL, *force=NULL,
    *stiffness_shear=NULL, *b_shear=NULL,
    *dbl_array=NULL,
    *new_sig_nonrot=NULL;

  swit = set_swit(element,-1,"materi");
  if ( swit ) pri( "In routine MATERI." );

  n = nnol*MDIM*nnol*MDIM +
    nnol*ini.ndim*nnol*ini.ndim + nnol*ini.ndim +
    MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    MDIM*MDIM + MDIM*MDIM +
    ini.materi_maxwell_stress*MDIM*MDIM + ini.materi_maxwell_stress*MDIM*MDIM +
    ini.materi_maxwell_stress*MDIM*MDIM + ini.materi_maxwell_stress*MDIM*MDIM + MDIM*MDIM + MDIM*MDIM +
    ini.nuknwn + ini.nuknwn + MSTRAIN*MSTRAIN + MSTRAIN*MSTRAIN +
    MSTRAIN*MSTRAIN + MSTRAIN*MSTRAIN +
    nnol*MDIM*nnol*MDIM + nnol*ini.ndim*nnol*ini.ndim + nnol*ini.ndim + MDIM*MDIM +
    nnol*ini.ndim*nnol*ini.ndim + nnol*ini.ndim;
  dbl_array = get_new<double>(n);
  assert( indx<=n );
 
  indx = 0;
  work = &dbl_array[indx]; indx += nnol*MDIM*nnol*MDIM;
  stiffness_shear = &dbl_array[indx]; indx += nnol*ini.ndim*nnol*ini.ndim;
  b_shear = &dbl_array[indx]; indx += nnol*ini.ndim;
  force = &dbl_array[indx]; indx += nnol*ini.ndim;
  force_gravity = &dbl_array[indx]; indx += MDIM;
  old_deften = &dbl_array[indx]; indx += MDIM*MDIM;
  new_deften = &dbl_array[indx]; indx += MDIM*MDIM;
  inv_deften = &dbl_array[indx]; indx += MDIM*MDIM;
  old_epe = &dbl_array[indx]; indx += MDIM*MDIM;
  inc_epe = &dbl_array[indx]; indx += MDIM*MDIM;
  new_epe = &dbl_array[indx]; indx += MDIM*MDIM;
  old_epp = &dbl_array[indx]; indx += MDIM*MDIM;
  inc_epp = &dbl_array[indx]; indx += MDIM*MDIM;
  old_ept = &dbl_array[indx]; indx += MDIM*MDIM;
  inc_ept = &dbl_array[indx]; indx += MDIM*MDIM;
  new_ept = &dbl_array[indx]; indx += MDIM*MDIM;
  old_rot = &dbl_array[indx]; indx += MDIM*MDIM;
  inc_rot = &dbl_array[indx]; indx += MDIM*MDIM;
  new_rot = &dbl_array[indx]; indx += MDIM*MDIM;
  inv_rot = &dbl_array[indx]; indx += MDIM*MDIM;
  old_sig = &dbl_array[indx]; indx += MDIM*MDIM;
  rot = &dbl_array[indx]; indx += MDIM*MDIM;
  new_sig = &dbl_array[indx]; indx += MDIM*MDIM;
  total_new_sig = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_old_sig = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_new_sig = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_old_epi = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_new_epi = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_old_rho = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_new_rho = &dbl_array[indx]; indx += MDIM*MDIM;
  rotated_old_msig = &dbl_array[indx]; indx += ini.materi_maxwell_stress*MDIM*MDIM;
  rotated_new_msig = &dbl_array[indx]; indx += ini.materi_maxwell_stress*MDIM*MDIM;
  old_msig = &dbl_array[indx]; indx += ini.materi_maxwell_stress*MDIM*MDIM;
  new_msig = &dbl_array[indx]; indx += ini.materi_maxwell_stress*MDIM*MDIM;
  old_rho = &dbl_array[indx]; indx += MDIM*MDIM;
  new_rho = &dbl_array[indx]; indx += MDIM*MDIM;
  old_epi = &dbl_array[indx]; indx += MDIM*MDIM;
  new_epi = &dbl_array[indx]; indx += MDIM*MDIM;
  old_hisv = &dbl_array[indx]; indx += ini.nuknwn;
  new_hisv = &dbl_array[indx]; indx += ini.nuknwn;
  ddsdde = &dbl_array[indx]; indx += MSTRAIN*MSTRAIN;
  ddsdde_tendon = &dbl_array[indx]; indx += MSTRAIN*MSTRAIN;
  ddsdde_total = &dbl_array[indx]; indx += MSTRAIN*MSTRAIN;
  sigvec = &dbl_array[indx]; indx += MSTRAIN*MSTRAIN;
  work = &dbl_array[indx]; indx += nnol*MDIM*nnol*MDIM;
  stiffness = &dbl_array[indx]; indx += nnol*ini.ndim*nnol*ini.ndim;
  force = &dbl_array[indx]; indx += nnol*ini.ndim;
  new_sig_nonrot = &dbl_array[indx]; indx += MDIM*MDIM;
  assert( indx<=n );

  array_set( inc_epe, 0., MDIM*MDIM );
  array_set( old_ept, 0., MDIM*MDIM );
  array_set( old_epp, 0., MDIM*MDIM );
  array_set( old_epe, 0., MDIM*MDIM );
  array_set( old_epi, 0., MDIM*MDIM );
  array_set( old_rot, 0., MDIM*MDIM );
  array_set( old_sig, 0., MDIM*MDIM );
  array_set( new_sig, 0., MDIM*MDIM );
  array_set( new_sig_nonrot, 0., MDIM*MDIM );
  array_set( old_rho, 0., MDIM*MDIM );
  array_set( old_deften, 0., MDIM*MDIM );
  array_set( old_hisv, 0., ini.nuknwn );
  array_set( new_hisv, 0., ini.nuknwn );
  array_set( old_msig, 0., ini.materi_maxwell_stress*MDIM*MDIM );

  db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );
  get_group_data( GROUP_MATERI_DAMPING, gr, element, new_unknowns, 
    &damping, ldum, GET_IF_EXISTS );
  get_group_data( GROUP_MATERI_PLASTI_HEATGENERATION, gr, element,
    new_unknowns, &plasti_heatgeneration, ldum, GET_IF_EXISTS );
  // group_materi_plasti_heat_generation (manual Professional 6.703):
  // the Professional name (with underscores) of the legacy GNU keyword
  // group_materi_plasti_heatgeneration. Dual read at the consumption
  // point (get_group_data is allocation-free here): the Professional
  // name wins when both exist.
  get_group_data( GROUP_MATERI_PLASTI_HEAT_GENERATION, gr, element,
    new_unknowns, &plasti_heatgeneration, ldum, GET_IF_EXISTS );
  memory = materi_memory_default();
  db_get_if_exists( GROUP_MATERI_MEMORY, gr, &memory, ldum );
  // Keep the elastic stress and tangent in the reference configuration for
  // the f=0 displacement-primary map. solve() marks the temporary f=1
  // auxiliary pass explicitly, so it uses this same operator.
  disp_primary_factor = materi_dynamic_effective( NULL );
  if ( tn::current_run().serial.general.disp_primary_reference==-YES ||
       ( ini.materi_velocity && ini.materi_displacement &&
         disp_primary_factor>=0. && disp_primary_factor<1. ) ) {
    memory = -TOTAL_LINEAR;
  }
  dens = get_materi_density( element, gr, nnol, nodes, new_unknowns );
  force_gravity_calculate( force_gravity );

  // group_element_selective_reduced_integration (SRI, Hughes):
  // opt-in fix for the shear locking of the bilinear quad4 (2D) and
  // the trilinear hex8 (3D) in bending. When -yes, the shear part of
  // the constitutive matrix (gamma_xy for the quad4; gamma_xy, gamma_xz
  // and gamma_yz for the hex8) is integrated with 1 Gauss point at the
  // element centroid while the normal/volumetric part keeps the full
  // rule - which for the SRI group becomes the classic Gauss rule
  // (2x2 / 2x2x2; pol() switches it; the codebase default Lobatto
  // corner rule would cap the benefit at ~0.35x of the exact section
  // moment, measured). The scope decision is in sri_active()
  // (miscel.cc): LINEAR ELASTICITY only, because the split
  // D = D_norm + D_shear is exact only when the tangent is constant
  // over the element (the reduced point has no material state of its
  // own); plasticity, damage, maxwell, large displacement and
  // axisymmetric groups ignore the keyword with a one-time warning.
  // WARNING (measured 2026-08-29): the hex8 SRI retains zero-energy
  // modes (3 twist modes of the isolated element; section-warping
  // modes of a mesh), so LOADED hex8 configurations assemble a
  // singular momentum matrix - see sri_active() and the developer
  // manual. The patch tests (constant states) and the rigid modes
  // stay exact.
  db_get_if_exists( GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION, gr, &sri, ldum );
  sri_on = sri_active( element, gr, name, nnol );
  // C80.1/C80.2: requested mode mask (-yes shear, -volumetric,
  // -lambda); the volumetric / lambda bit is dropped by sri_active()
  // for membrane groups.
  sri_req = 0;
  if ( sri==-YES ) sri_req |= SRI_SHEAR;
  if ( sri==-VOLUMETRIC ) sri_req |= SRI_VOLUMETRIC;
  if ( sri==-LAMBDA ) sri_req |= SRI_LAMBDA;
  if ( sri_req && ini.materi_stress && sri_on!=sri_req && !st.sri_warning_done ) {
    if ( sri==-YES )
      pri( "Warning: group_element_selective_reduced_integration ignored: "
        "only linear elastic 2D quad4 / 3D hex8 groups are supported (no "
        "axisymmetry, no materi_displacement, no plasticity/damage/maxwell)." );
    else
      pri( "Warning: group_element_selective_reduced_integration "
        "-volumetric/-lambda ignored: only linear elastic 2D "
        "plane-strain quad4 / 3D hex8 groups are supported (no plane "
        "stress / membrane, no axisymmetry, no materi_displacement, "
        "no plasticity/damage/maxwell)." );
    st.sri_warning_done = 1;
  }

  // mesh_activate_gravity_time: the gravity is gradually activated for the
  // element (bottom-to-top interpolation). With method 2 the element stays
  // active (reduced stiffness) but without gravity until activation.
  activation_factor = mesh_activate_gravity_factor( element, gr, nnol, nodes,
    &activation_stiff );
  for ( idim=0; idim<ini.ndim; idim++ )
    force_gravity[idim] *= activation_factor;
  // force_gravity_geometry (manual 6.499): elements outside get none
  if ( !force_gravity_element_inside( element ) )
    array_set( force_gravity, 0., ini.ndim );

  if ( ini.condif_temperature ) {
    get_group_data( GROUP_MATERI_EXPANSION_VOLUME, gr, element, new_unknowns, 
      &materi_expansion_volume, ldum, GET_IF_EXISTS );
    get_group_data( GROUP_MATERI_EXPANSION_LINEAR, gr, element, new_unknowns, 
      &materi_expansion_linear, ldum, GET_IF_EXISTS );
    temp = new_unknowns[ini.temp_indx];
    dens = (1.-materi_expansion_volume*temp) * dens;
  }

    // get old stresses, etc.
  for ( idim=0; idim<MDIM; idim++ ) {
    for ( jdim=0; jdim<MDIM; jdim++ ) {
      indx = idim*MDIM + jdim;
      if ( ini.materi_stress ) {
       tmp = old_unknowns[ini.stres_indx+stress_indx(idim,jdim)*ini.nder];
       old_sig[indx] = tmp;
       new_sig[indx] = tmp;
      }
      if ( ini.materi_strain_elasti ) old_epe[indx] =
        old_unknowns[ini.epe_indx+stress_indx(idim,jdim)*ini.nder];
      if ( ini.materi_strain_total ) old_ept[indx] = 
        old_unknowns[ini.ept_indx+stress_indx(idim,jdim)*ini.nder];
      // C68d: the chain loop must not overwrite indx, which the
      // rho / epi / epp reads below still use (two or more chains read
      // the wrong slots and overran these 9-entry arrays).
      for ( m=0; m<ini.materi_maxwell_stress; m++ ) {
        old_msig[m*MDIM*MDIM+indx] = old_unknowns[ini.mstres_indx+
          (m*6+stress_indx(idim,jdim))*ini.nder];
      }
      if ( ini.materi_plasti_rho ) old_rho[indx] =
        old_unknowns[ini.rho_indx+stress_indx(idim,jdim)*ini.nder];
      if ( ini.materi_strain_intergranular ) old_epi[indx] =
        old_unknowns[ini.epi_indx+stress_indx(idim,jdim)*ini.nder];
      if ( ini.materi_strain_plasti ) old_epp[indx] =
        old_unknowns[ini.epp_indx+stress_indx(idim,jdim)*ini.nder];
    }
  }

  // C229: with the integration-point states on (-yes) old_hisv is the
  // stored point value and new_unknowns the value interpolated from the
  // nodes; a variable that no routine writes must keep old_hisv, otherwise
  // every element evaluation adds (node - point) to the node. The slot of
  // variable i is hisv_indx + i*nder, as in the write below.
  if ( ini.materi_history_variables ) {
    for ( i=0; i<ini.materi_history_variables; i++ ) {
      iuknwn = ini.hisv_indx + i*ini.nder;
      old_hisv[i] = old_unknowns[iuknwn];
      new_hisv[i] = ( ini.options_element_dof==-YES ) ? old_hisv[i] :
        new_unknowns[iuknwn];
    }
  }
  if ( ini.materi_plasti_kappa ) {
    iuknwn = ini.kap_indx;
    old_kappa = old_unknowns[iuknwn];
    new_kappa = new_unknowns[iuknwn];
  }
  if ( ini.materi_plasti_kappa_shear ) {
    iuknwn = ini.kapsh_indx;
    old_kapsh = old_unknowns[iuknwn];
    new_kapsh = new_unknowns[iuknwn];
  }
  if ( ini.materi_plasti_cap1_history ) {
    iuknwn = ini.cap1_indx;
    // C68b: the stored c1his is <= 0 (Professional 02-08-2026), the
    // initial value is read sign-insensitive; the update works on the
    // positive pc = |c1his|.
    old_cap1_stored = old_unknowns[iuknwn];
    old_cap1pc = scalar_dabs( old_unknowns[iuknwn] );
    new_cap1pc = scalar_dabs( new_unknowns[iuknwn] );
  }
  if ( ini.materi_damage ) {
    iuknwn = ini.dam_indx;
    old_damage = old_unknowns[iuknwn];
    new_damage = new_unknowns[iuknwn];
  }

  // damage effective stress (manual Professional 2.2.5: sigma_damaged =
  // (1-d) sigma_undamaged). The stress dofs hold the DAMAGED stress; the
  // constitutive update (set_stress) runs on the EFFECTIVE (undamaged)
  // stress, which is carried per integration point in the internal
  // record element_intpnt_materi_stress_effective (MSTRESS_EFF_SLOTS
  // per integration point: a flag 1 and the 6 stresses in stress_indx
  // order; VERSION_NORMAL holds the converged previous step, VERSION_NEW
  // the current iterate, the step-end version copy promotes it). Without
  // a stored value (flag 0: first step, new element) the effective
  // stress starts from the stress dofs (d is 0 at the start). The damaged
  // stress is never divided by (1-d). In a step with the damage gated off
  // (materi_damage_apply / control_materi_damage_apply -no, see
  // set_stress) the update runs on the damaged stress itself, as without
  // damage data, and that stress is stored as the effective one.
  array_set( old_sig_eff, 0., MDIM*MDIM );
  array_set( new_sig_eff, 0., MDIM*MDIM );
  if ( ini.materi_damage && ini.materi_stress && ipoint<MPOINT ) {
    dam_eff = 1;
    array_move( old_sig, old_sig_eff, MDIM*MDIM );
    dam_eff_len = 0;
    if ( !materi_apply_gate_off( MATERI_DAMAGE_APPLY,
         CONTROL_MATERI_DAMAGE_APPLY ) &&
         db_get_if_exists( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, element,
        dam_eff_buf, dam_eff_len ) &&
        (ipoint+1)*MSTRESS_EFF_SLOTS<=dam_eff_len &&
        dam_eff_buf[ipoint*MSTRESS_EFF_SLOTS]>0.5 ) {
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) {
          old_sig_eff[idim*MDIM+jdim] =
            dam_eff_buf[ipoint*MSTRESS_EFF_SLOTS+1+stress_indx(idim,jdim)];
        }
      }
    }
      // stress-dependent material data in set_stress see the effective
      // stress too
    array_move( old_sig_eff, new_sig, MDIM*MDIM );
  }
  if ( ini.materi_plasti_f ) {
    iuknwn = ini.f_indx;
    old_f = old_unknowns[iuknwn];
  }
  if ( ini.materi_plasti_incremental_substeps ) {
    iuknwn = ini.substeps_indx;
    old_substeps = old_unknowns[iuknwn];
  }
  if ( ini.materi_plasti_softvar_nonlocal ) {
    iuknwn = ini.svnonloc_indx;
    softvar_nonl = new_unknowns[iuknwn];
  }
  if ( ini.materi_plasti_softvar_local ) {
    iuknwn = ini.svloc_indx;
    softvar_l = new_unknowns[iuknwn];
  }
  
  set_deften_etc( element, gr, nnol, h, old_coord, old_unknowns, 
    new_unknowns, old_grad_old_unknowns, old_grad_new_unknowns, 
    old_deften, new_deften, old_ept, inc_ept, new_ept, 
    old_rot, inc_rot, new_rot );

  // strain_volume_* (F5 T5 U8): the stress sees the strain minus a third
  // of the prescribed volume strain in xx, yy and zz; the element keeps
  // its actual volume increase for post_strain_volume_absolute.
  double sv_inc_ept[MDIM*MDIM], sv_new_ept[MDIM*MDIM],
    *stress_inc_ept=inc_ept, *stress_new_ept=new_ept;
  {
    double sv_old=0., sv_new=0., sv_vol=0.;
    if ( strain_volume_eigen( element, gr, sv_old, sv_new ) ) {
      array_move( inc_ept, sv_inc_ept, MDIM*MDIM );
      array_move( new_ept, sv_new_ept, MDIM*MDIM );
      for ( idim=0; idim<MDIM; idim++ ) {
        sv_inc_ept[idim*MDIM+idim] -= ( sv_new - sv_old ) / 3.;
        sv_new_ept[idim*MDIM+idim] -= sv_new / 3.;
      }
      stress_inc_ept = sv_inc_ept;
      stress_new_ept = sv_new_ept;
      sv_vol = volume * ( new_deften[0] + new_deften[4] + new_deften[8] - 3. );
      if ( ipoint>0 && db_active_index( ELEMENT_STRAIN_VOLUME, element,
           VERSION_NORMAL ) ) {
        double sv_prev = 0.;
        db_get( ELEMENT_STRAIN_VOLUME, element, &sv_prev, ldum );
        sv_vol += sv_prev;
      }
      ldum = 1;
      db_put( ELEMENT_STRAIN_VOLUME, element, &sv_vol, ldum );
    }
  }

  // group_materi_undrained_capacity (manual Professional 6.760 + theory
  // 2.2.7): UNDRAINED groundwater analysis WITHOUT the groundwater dof
  // in the system matrix. When the element group carries the capacity C
  // (and control_materi_undrained_apply, 6.153, is not -no), the total
  // groundwater pressure change of the element follows from the
  // groundflow storage equation without permeability, solved on the
  // element level: C * p_dot = div(v_material). Per integration point
  // the pressure increment of this step is the volumetric strain
  // increment divided by C, accumulated over the steps in the record
  // element_intpnt_materi_undrained_pressure (6.441, one value per
  // integration point; the record lives in both db versions like
  // ELEMENT_INTPNT_DOF, so VERSION_NORMAL holds the converged value of the
  // previous step and VERSION_NEW the current iterate - the step-end
  // version copy promotes it). The pressure acts isotropically on the
  // skeleton: the TOTAL stress for the momentum equilibrium is the
  // effective constitutive stress plus (groundflow total pressure +
  // undrained pressure)*I (manual 2.2.7: "the fixed total pressure from
  // the hydraulic pressure heads plus the excessive undrained pressure
  // ... as the full total pressure"), while the stress DOFs keep the
  // EFFECTIVE value. The momentum stiffness gains the volumetric term
  // dt/C*(div w)*(div v) so the linear system carries the undrained
  // stiffness (drained + 1/C, measured on undrained2 of the corpus:
  // sigma = E*eps + eps/C balances the applied force).
  undr_active = 0;
  if ( !ini.find_local_softvar &&
       db_active_index( GROUP_MATERI_UNDRAINED_CAPACITY, gr,
         VERSION_NORMAL ) ) {
    undr_C = db_dbl( GROUP_MATERI_UNDRAINED_CAPACITY, gr,
      VERSION_NORMAL )[0];
    if ( undr_C>0. && ini.materi_stress ) {
      db_get( ICONTROL, 0, &undr_icontrol, ldum );
      db_get_if_exists( CONTROL_MATERI_UNDRAINED_APPLY, undr_icontrol, &undr_apply, ldum );
      if ( undr_apply!=-NO ) {
        undr_active = 1;
        undr_p = 0.;
        undr_len = 0;
        // p_old basis of THIS integration point: the value at the step
        // start (VERSION_NORMAL; VERSION_NEW already holds the current
        // iterate of the other integration points of this element pass)
        if ( db_get_if_exists( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, element,
            undr_buf, undr_len ) &&
            ipoint<undr_len )
          undr_p = undr_buf[ipoint];
        undr_p += ( inc_ept[0*MDIM+0] + inc_ept[1*MDIM+1] +
          inc_ept[2*MDIM+2] ) / undr_C;
        // store the iterate: the record is read-modify-written per
        // integration point, so the buffer must preserve the slots
        // written by the other integration points of this element pass
        // (VERSION_NEW) and only the current slot is replaced (the
        // step-end version copy promotes the converged values of the
        // last iteration to VERSION_NORMAL).
        undr_len2 = 0;
        if ( db_get_if_exists( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, element,
            undr_buf, undr_len2, VERSION_NEW ) ) {
          for ( undr_k=0; undr_k<npoint && undr_k<MPOINT; undr_k++ ) {
            if ( undr_k==ipoint ) undr_buf[undr_k] = undr_p;
            else if ( undr_k>=(long int)undr_len2 ) undr_buf[undr_k] = 0.;
          }
          db_put( ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE, element,
            undr_buf, npoint, VERSION_NEW );
        }
      }
    }
  }

    // back rotate to old configuration
  if      ( memory==-TOTAL || memory==-TOTAL_PIOLA ) {
    if ( !matrix_inverse( old_rot, inv_rot, rdum, MDIM ) ) {
      pri ("Error detected for element ", element );
      pri ("Probably too large distortions." );
      exit_tn_on_error();
    }                     
    if ( ini.materi_stress ) {
      if ( memory==-TOTAL_PIOLA ) {
        if ( !matrix_inverse( old_deften, inv_deften, rdum, MDIM ) ) {
          pri ("Error detected for element ", element );
          pri ("Probably too large distortions." );
          exit_tn_on_error();
        }                     
        J = matrix_determinant( old_deften, MDIM );
        matrix_abat( inv_deften, old_sig, rotated_old_sig, work, MDIM);
        array_multiply( rotated_old_sig, rotated_old_sig, J, MDIM*MDIM );
      }
      else
        matrix_abat( inv_rot, old_sig, rotated_old_sig, work, MDIM );
    }
    if ( ini.materi_plasti_rho ) {
      matrix_abat( inv_rot, old_rho, rotated_old_rho, work, MDIM );
      if ( swit ) pri( "rotated_old_rho", rotated_old_rho, MDIM, MDIM );
    }
    if ( ini.materi_strain_intergranular ) {
      matrix_abat( inv_rot, old_epi, rotated_old_epi, work, MDIM );
      if ( swit ) pri( "rotated_old_epi", rotated_old_epi, MDIM, MDIM );
    }
    if ( ini.materi_maxwell_stress ) {
      for ( m=0; m<ini.materi_maxwell_stress; m++ ) {
        indx = m*MDIM*MDIM;
        matrix_abat( inv_rot, &old_msig[indx], &rotated_old_msig[indx], work, MDIM );
      }
    }
  }
  else if ( memory==-UPDATED || memory==-TOTAL_LINEAR ||
      memory==-UPDATED_WITHOUT_ROTATION || memory==-UPDATED_LINEAR ||
      memory==-UPDATED_AREA || memory==-UPDATED_JAUMANN ) {
    if ( ini.materi_stress )
      array_move( old_sig, rotated_old_sig, MDIM*MDIM );
    if ( ini.materi_plasti_rho ) 
      array_move( old_rho, rotated_old_rho, MDIM*MDIM );
    if ( ini.materi_strain_intergranular ) 
      array_move( old_epi, rotated_old_epi, MDIM*MDIM );
    if ( ini.materi_maxwell_stress )
      array_move( old_msig, rotated_old_msig, ini.materi_maxwell_stress*MDIM*MDIM );
  }
  else {
    array_set( rotated_old_sig, 0., MDIM*MDIM );
  }
    // damage: set_stress updates the EFFECTIVE stress, rotated like the
    // stress itself
  if ( dam_eff ) {
    if      ( memory==-TOTAL_PIOLA ) {
      matrix_abat( inv_deften, old_sig_eff, rotated_old_sig, work, MDIM );
      array_multiply( rotated_old_sig, rotated_old_sig, J, MDIM*MDIM );
    }
    else if ( memory==-TOTAL )
      matrix_abat( inv_rot, old_sig_eff, rotated_old_sig, work, MDIM );
    else if ( memory==-UPDATED || memory==-TOTAL_LINEAR ||
        memory==-UPDATED_WITHOUT_ROTATION || memory==-UPDATED_LINEAR ||
        memory==-UPDATED_AREA || memory==-UPDATED_JAUMANN )
      array_move( old_sig_eff, rotated_old_sig, MDIM*MDIM );
  }
  if ( swit ) {
    if ( ini.materi_stress ) pri( "rotated_old_sig", rotated_old_sig, MDIM, MDIM );
  }

    // set stress, strain
  if ( ini.materi_stress ) {
    // direct-normal planes (group_materi_plasti_*_direct_normal[_automatic]),
    // one per law (manual Professional 6.727/6.739; verified against the
    // Professional 02-08-2026: the tension and the Mohr-Coulomb laws cut
    // on their own planes). Each law takes its explicit normal from the
    // keyword, else the element normal element_normal when its own
    // _normal_automatic is switched -yes (manual 6.445/6.728/6.740:
    // inward normal with respect to the mesh boundary, generated before
    // the element loop by element_normal_set, area.cc). A zero element
    // normal in a group switched -yes is an input error raised there (the
    // Professional aborts with an assertion), so it never reaches this
    // point. A law without a normal (or switched -no) keeps a zero normal:
    // the tension law then caps the principal stresses, the Mohr-Coulomb
    // law takes the full principal-stress cut-off (set_stress).
    direct_normal_get( element, gr, GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL,
      GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC, mc_normal );
    direct_normal_get( element, gr, GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL,
      GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC, ten_normal );
      // ISA state (hypoplas.cc): the new values start from the old ones, a
      // group without the ISA extension keeps them unchanged
    if ( ini.materi_strain_isa_c ) {
      for ( i=0; i<6; i++ ) new_unknowns[ini.isac_indx+i*ini.nder] =
        old_unknowns[ini.isac_indx+i*ini.nder];
    }
    if ( ini.materi_strain_isa_eacc ) new_unknowns[ini.isaeacc_indx] =
      old_unknowns[ini.isaeacc_indx];
    // hshis: set_stress() raises it in a hardsoil group only
    set_stress( element, gr, plasti_on_boundary, coord_ip,
      old_unknowns, new_unknowns,
      old_grad_old_unknowns, new_grad_new_unknowns, 
      rotated_old_sig, new_sig, new_sig_eff,
      rotated_old_msig, new_msig, stress_inc_ept, stress_new_ept,
      old_epe, inc_epe, old_epp, inc_epp, old_rho, new_rho, 
      old_epi, new_epi, old_hisv, new_hisv, 
      old_damage, new_damage, old_kappa, new_kappa, old_kapsh, new_kapsh,
      old_cap1pc, new_cap1pc,
      new_f, new_substeps,
      old_deften, new_deften, inc_rot,
      ddsdde, viscosity, viscosity_heatgeneration, softvar_nonl, softvar_l,
      mc_normal, ten_normal);
    materi_stress_null( element, gr, new_sig, ddsdde );
    // group_materi_history_variable_user -yes (manual Professional 6.671)
    {
      long int history_user=-NO, nparameters=0;
      double parameters[DATA_ITEM_SIZE];
      db_get_if_exists( GROUP_MATERI_HISTORY_VARIABLE_USER, gr, &history_user,
        ldum );
      if ( history_user==-YES ) {
        array_set( parameters, 0., DATA_ITEM_SIZE );
        db_get_if_exists( GROUP_MATERI_HISTORY_VARIABLE_USER_PARAMETERS, gr,
          parameters, nparameters );
        user_materi_history_variable( parameters, nparameters, new_unknowns,
          old_hisv, new_hisv, new_sig );
      }
    }
    // mesh_activate_gravity -method2: an element that is not activated yet
    // stays in the calculation with a REDUCED STIFFNESS (activation_stiff,
    // mesh_activate_gravity_stiffness_factor): the material tangent and
    // the stress increment are both scaled, as for a material with the
    // reduced stiffness. The old code scaled the whole element matrix
    // only: the internal force (and the stress-projection rows) no longer
    // matched it, the Newton update was 1/factor too large, and the soft
    // elements above the activation front stored full-stiffness stresses
    // (F4 T8, Professional mesh_activate1).
    if ( activation_stiff!=1. ) {
      for ( idim=0; idim<MDIM*MDIM; idim++ )
        new_sig[idim] = rotated_old_sig[idim] +
          activation_stiff * ( new_sig[idim] - rotated_old_sig[idim] );
      array_multiply( ddsdde, ddsdde, activation_stiff, MSTRAIN*MSTRAIN );
    }
    tendons( element, gr, nnol, npoint, volume, new_d, old_unknowns, new_unknowns,
      new_rot, inc_ept, tendon_element_rhside, ddsdde_tendon );
    array_add( ddsdde, ddsdde_tendon, ddsdde_total, MSTRAIN*MSTRAIN );
    if ( swit ) pri( "ddsdde_total", ddsdde_total, MSTRAIN, MSTRAIN );
  }

  if(ini.find_local_softvar) {
  for ( inol=0; inol<nnol; inol++ ) {
    if ( scalar_dabs(h[inol])>EPS_H ) {
     if ( ini.materi_plasti_softvar_nonlocal && ini.materi_plasti_softvar_local ) {
       		//added for options_element_dof
       if(ini.options_element_dof==-YES) new_unknowns[ini.svloc_indx/ini.nder] = softvar_l;
     }
    }
   }
  }

  //Not used when searching for local values of softening variable 
  if(!ini.find_local_softvar) {

  array_move( new_sig, new_sig_nonrot, MDIM*MDIM );
    // rotate to new configuration
    // -updated_linear and -updated_area neglect rigid body rotations
    // (manual Professional 2.2.1: extra stresses are added to the previous
    // stresses, no rotation by R). inc_rot is NOT the identity for them
    // (set_deften_u_rot overwrites it), so they must stay out of this list.
    // -updated_jaumann rotates the previous stress plus the extra stress
    // with its first-order increment R = I + 0.5(F-F^T) (set_deften_etc).
  if ( memory==-UPDATED || memory==-UPDATED_JAUMANN ||
       memory==-TOTAL || memory==-TOTAL_PIOLA ) {
    if      ( memory==-UPDATED || memory==-UPDATED_JAUMANN )
      array_move( inc_rot, rot, MDIM*MDIM );
    else {
      assert( memory==-TOTAL || memory==-TOTAL_PIOLA );
      array_move( new_rot, rot, MDIM*MDIM );
    }
    if ( ini.materi_stress ) {
      if (  memory==-TOTAL_PIOLA ) {
        matrix_abat( new_deften, new_sig, rotated_new_sig, work, MDIM );
        J = matrix_determinant( new_deften, MDIM );
        if ( J<=0. ) {
          pri ("Error detected for element ", element );
          pri ("Non-positive jacobian." );
          pri ("Probably too large distortions." );
          exit_tn_on_error();
        }                     
        array_multiply( rotated_new_sig, rotated_new_sig, 1./J, MDIM*MDIM );
      }
      else
        matrix_abat( rot, new_sig, rotated_new_sig, work, MDIM );
      array_move( rotated_new_sig, new_sig, MDIM*MDIM );
      if ( swit ) pri( "new_sig", new_sig, MDIM, MDIM );
    }
    if ( ini.materi_plasti_rho ) {
      matrix_abat( rot, new_rho, rotated_new_rho, work, MDIM );
      array_move( rotated_new_rho, new_rho, MDIM*MDIM );
    }
    if ( ini.materi_strain_intergranular ) {
      matrix_abat( rot, new_epi, rotated_new_epi, work, MDIM );
      array_move( rotated_new_epi, new_epi, MDIM*MDIM );
    }
    if ( ini.materi_maxwell_stress ) {
      for ( m=0; m<ini.materi_maxwell_stress; m++ ) {
        indx = m*MDIM*MDIM;
        matrix_abat( rot, &new_msig[indx], &rotated_new_msig[indx], work, MDIM );
      }
      array_move( rotated_new_msig, new_msig, ini.materi_maxwell_stress*MDIM*MDIM );
    }
    if ( dam_eff ) {
      if ( memory==-TOTAL_PIOLA ) {
        matrix_abat( new_deften, new_sig_eff, rotated_new_sig, work, MDIM );
        array_multiply( rotated_new_sig, rotated_new_sig, 1./J, MDIM*MDIM );
      }
      else
        matrix_abat( rot, new_sig_eff, rotated_new_sig, work, MDIM );
      array_move( rotated_new_sig, new_sig_eff, MDIM*MDIM );
    }
  }

    // damage: store the effective stress of this integration point
    // (read-modify-write of the VERSION_NEW record: the slots of the
    // other integration points of this element pass are preserved; the
    // record is pre-allocated in top(), no allocation here)
  if ( dam_eff ) {
    dam_eff_len = 0;
    if ( db_get_if_exists( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, element,
        dam_eff_buf, dam_eff_len, VERSION_NEW ) &&
        (ipoint+1)*MSTRESS_EFF_SLOTS<=dam_eff_len ) {
      dam_eff_buf[ipoint*MSTRESS_EFF_SLOTS] = 1.;
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=idim; jdim<MDIM; jdim++ ) {
          dam_eff_buf[ipoint*MSTRESS_EFF_SLOTS+1+stress_indx(idim,jdim)] =
            new_sig_eff[idim*MDIM+jdim];
        }
      }
      db_put( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, element,
        dam_eff_buf, dam_eff_len, VERSION_NEW );
    }
  }

    // forces on nodes
  if ( ini.materi_stress ) {
    array_move( new_sig, total_new_sig, MDIM*MDIM );
    // only groups with -groundflow in group_type carry the pore pressure
    // (GF-PORE-PRESSURE-GROUPS, manual Professional 2.4, Professional
    // 02-08-2026: a -materi group next to groundflow groups gets none)
    if ( ini.groundflow_pressure && group_type_has_groundflow( gr ) ) {
      double gpf = 1.;
      db_get_if_exists( GROUNDFLOW_PRESSURE_FACTOR, 0, &gpf, ldum );
      // group_time_fill (manual 6.770): the total pressure is scaled
      // with the filling factor like the density (Professional 02-08-2026)
      gpf *= group_time_fill_factor( gr );
      new_pres = new_unknowns[ini.pres_indx];
      // The pore pressure acting on the skeleton is the TOTAL pressure
      // p_total = h - rho*g*z of groundflow_phreatic_coord (capped to
      // groundflow_total_pressure_limit): the pres dof is the head h
      // (K09), never a pressure itself, with or without phreatic levels
      // (single or multiple). Measured on ground11_nonsaturated against
      // the Professional 25-10-2023: with the raw dof the skeleton
      // carries the full saturated weight while the reset stress covers
      // only the buoyant part (veliy -0.39 at t=1 vs ~0 in the
      // Professional).
      long int any_level_np = 0;
      new_pres = materi_pore_pressure_nodal( nnol, nodes, new_coord,
        new_dof, h, any_level_np );
      // group_groundflow_total_pressure_tension: if the largest eigenvalue of
      // materi_strain_plastic_tension exceeds plastic_tension_minimum, use the
      // static water pore pressure determined from water_height (when it is
      // larger in absolute value than the pore pressure from the groundflow
      // equation). Takes care that in cracks in concrete the largest water
      // pressure from an environment is used.
      if ( db_active_index( GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION, gr,
          VERSION_NORMAL ) ) {
        double gptt[2], epp_princ[3], epp_t[MDIM*MDIM], dens_water=0.;
        db_get( GROUP_GROUNDFLOW_TOTAL_PRESSURE_TENSION, gr, gptt, ldum );
        db_get_if_exists( GROUNDFLOW_DENSITY, 0, &dens_water, ldum );
        for ( idim=0; idim<MDIM; idim++ ) {
          for ( jdim=0; jdim<MDIM; jdim++ ) {
            if ( ini.materi_strain_plasti )
              epp_t[idim*MDIM+jdim] =
                new_unknowns[ini.epp_indx+stress_indx(idim,jdim)*ini.nder];
            else
              epp_t[idim*MDIM+jdim] = 0.;
          }
        }
        matrix_eigenvalues( epp_t, epp_princ );
        tmp = epp_princ[0];
        if ( epp_princ[1] > tmp ) tmp = epp_princ[1];
        if ( epp_princ[2] > tmp ) tmp = epp_princ[2];
        if ( tmp > gptt[0] ) {
          double static_pres =
            force_gravity[ini.ndim-1] * dens_water * ( gptt[1] - coord_ip[ini.ndim-1] );
          if ( scalar_dabs(static_pres) > scalar_dabs(new_pres) ) new_pres = static_pres;
        }
      }
      new_pres *= gpf;
      for ( idim=0; idim<MDIM; idim++ ) total_new_sig[idim*MDIM+idim] += new_pres;
    }
    else if ( groundflow_static_pressure_group( gr ) ) {
      // Mechanics-only static groundflow (manual Professional 6.574
      // groundflow_phreatic_level_static -yes, group_type -groundflow,
      // no groundflow_pressure unknown): the pore pressure acting on the
      // skeleton is the static total pressure of the phreatic level at
      // the integration point, rho_w*g*(z_level - z), clamped to the
      // atmospheric pressure above the level (groundflow_phreatic_coord).
      // It is a prescribed load: no pressure unknown, so no coupling
      // term in the element matrix. The stress dofs keep the effective
      // value. Checked on ground18 of the corpus against the
      // Professional 02-08-2026 (bottom sigyy -1247.5, the same as the
      // pressure-dof twin ground4); without it the column carried no
      // buoyancy (-1995).
      double gpf = 1.;
      db_get_if_exists( GROUNDFLOW_PRESSURE_FACTOR, 0, &gpf, ldum );
      // group_time_fill (manual 6.770): the total pressure is scaled
      // with the filling factor like the density (Professional 02-08-2026)
      gpf *= group_time_fill_factor( gr );
      long int any_level_np = 0;
      total_pressure = materi_pore_pressure_nodal( nnol, nodes, new_coord,
        new_dof, h, any_level_np );
      if ( any_level_np ) {
        new_pres = gpf * total_pressure;
        for ( idim=0; idim<MDIM; idim++ ) total_new_sig[idim*MDIM+idim] += new_pres;
      }
    }
    if ( undr_active ) {
      // undrained capacity: the excessive undrained pressure of this
      // step joins the fixed groundflow pressure as the full total
      // pressure acting on the skeleton (manual 2.2.7); the stress DOFs
      // keep the effective value (they are written from new_sig below).
      for ( idim=0; idim<MDIM; idim++ )
        total_new_sig[idim*MDIM+idim] += undr_p;
    }
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=idim; jdim<MDIM; jdim++ ) {
        indx = stress_indx(idim,jdim);
        sigvec[indx] = total_new_sig[idim*MDIM+jdim];
      }
    }
    if ( sri_on ) {
      // SRI: D = D_norm + D_shear. The shear diagonal entries of D
      // (the engineering-shear moduli G: index stress_indx(0,1)=1 for
      // gamma_xy, (0,2)=2 for gamma_xz and (1,2)=4 for gamma_yz in 3D;
      // index 1 only in 2D) are excluded from the full integration and
      // added back with 1 point at the centroid below. For linear
      // elasticity the tangent is constant over the element, so the
      // shear moduli captured here are exact for the reduced point
      // (isotropic: the shear rows of D are decoupled, so zeroing the
      // diagonal is the exact D_norm).
      // Element-consistent momentum feedback (DIAG lot C/D, fix D-c):
      // the shear part of the feedback stress must use the SAME reduced
      // integration as the momentum matrix (1 point at the centroid),
      // otherwise the full-rule shear re-enters the right-hand side and
      // the staggered fixed point converges to K_full*u = P (the locked
      // state) instead of K_elem*u = P (the element solution) - the SRI
      // benefit is cancelled at equilibrium. The current-iterate shear
      // increments of the feedback stress are zeroed here (the old
      // shear prestresses are kept) and the reduced 1-point shear
      // internal force -dt*K_shear*v is added to the momentum RHS in
      // the velocity block below. NOTE the strain indexing: inc_ept is
      // the MDIMxMDIM TENSOR strain (inc_ept[idim*MDIM+jdim]), while
      // sigvec is Voigt-indexed (stress_indx). In 2D the indices
      // coincide; in 3D the yz entry differs (tensor 1*MDIM+2 = 5 vs
      // Voigt stress_indx(1,2) = 4), so the strain MUST use the tensor
      // index idim*MDIM+jdim.
      if ( !( sri_on & SRI_SHEAR ) ) {
        // C80.1 -volumetric: no shear split
      }
      else if ( name==-QUAD4 ) {
        sri_g = ddsdde_total[1*MSTRAIN+1];
        sigvec[stress_indx(0,1)] -= 2. * sri_g * inc_ept[stress_indx(0,1)];
        ddsdde_total[1*MSTRAIN+1] = 0.;
      }
      else {
        assert( name==-HEX8 );
        sri_g  = ddsdde_total[1*MSTRAIN+1];   // G for gamma_xy
        sri_g2 = ddsdde_total[2*MSTRAIN+2];   // G for gamma_xz
        sri_g3 = ddsdde_total[4*MSTRAIN+4];   // G for gamma_yz
        sigvec[stress_indx(0,1)] -= 2.*sri_g *inc_ept[0*MDIM+1];
        sigvec[stress_indx(0,2)] -= 2.*sri_g2*inc_ept[0*MDIM+2];
        sigvec[stress_indx(1,2)] -= 2.*sri_g3*inc_ept[1*MDIM+2];
        ddsdde_total[1*MSTRAIN+1] = 0.;
        ddsdde_total[2*MSTRAIN+2] = 0.;
        ddsdde_total[4*MSTRAIN+4] = 0.;
      }
      if ( sri_on & ( SRI_VOLUMETRIC | SRI_LAMBDA ) ) {
        // C80.1 (2026-10-16) selective volumetric reduced integration
        // (Hughes 1980 selective integration / B-bar with the centroid
        // dilatation): D = D_dev + kappa*m*m^T with m = (1,1,1,0,0,0)
        // (Voigt indices stress_indx 0, 3, 5) and kappa = m^T*D*m/9
        // (the bulk modulus lambda+2G/3 for isotropic elasticity). The
        // deviatoric part D_dev keeps the full Gauss rule; the
        // volumetric part is integrated with 1 point at the centroid:
        //   K_vol = kappa * volfac * W * detJ_c * b_div*b_div^T,
        //   b_div[inol*ndim+idim] = dN_inol/dx_idim at the centroid,
        // W = 4 (quad4) / 8 (hex8). In plane strain eps_zz = 0, so the
        // dilatation is eps_xx+eps_yy and sigma_zz carries kappa*theta
        // plus its deviatoric part. Same element-consistent momentum
        // feedback as the shear (fix D-c): the current-iterate
        // volumetric increment kappa*m*tr(inc_ept) of the IP is removed
        // from the feedback stress and -dt*K_vol*v is added to the RHS
        // (stiffness_shear carries the whole reduced stiffness). The
        // STORED stress (new_sig: recovery, element_dof, next-step old
        // stress) is the B-bar stress: the IP volumetric increment is
        // replaced by the centroid one, kappa*dt*b_div^T*v, so the
        // pressure is constant per element (no checkerboard from the
        // IP dilatations).
        double theta_ip = inc_ept[0*MDIM+0] + inc_ept[1*MDIM+1] +
          inc_ept[2*MDIM+2], theta_c = 0.;
        long int vol_ix[3] = { 0, 3, 5 }, a=0, b=0;
        sri_kappa = 0.;
        if ( sri_on & SRI_LAMBDA ) {
          // C80.2 (2026-10-16) -lambda: the Hughes 1977 lambda/mu split
          // of the isotropic D = 2*mu*I + lambda*m*m^T (I with 1/2 on
          // the shear entries). Only lambda*m*m^T
          // goes to the centroid point (the coefficient below replaces
          // kappa in the machinery above, nothing else changes); the
          // 2*mu part keeps the full Gauss rule, including its
          // volumetric component 2*mu/3*(tr eps)^2, which does not lock
          // because mu stays bounded as nu -> 0.5. lambda is the
          // off-diagonal entry of the normal block of the tangent; it
          // is only defined for an ISOTROPIC tangent (equal diagonal,
          // equal off-diagonal entries), anything else is refused
          // (-volumetric needs no isotropy).
          double d_diag = ddsdde_total[0*MSTRAIN+0], d_max = 0.,
            d_dev = 0.;
          for ( a=0; a<3; a++ )
            for ( b=0; b<3; b++ ) {
              double d_ab = ddsdde_total[vol_ix[a]*MSTRAIN+vol_ix[b]];
              d_max = scalar_dmax( d_max, scalar_dabs(d_ab) );
              if ( a!=b ) sri_kappa += d_ab / 6.;
            }
          for ( a=0; a<3; a++ )
            for ( b=0; b<3; b++ ) {
              double d_ab = ddsdde_total[vol_ix[a]*MSTRAIN+vol_ix[b]];
              d_dev = scalar_dmax( d_dev, scalar_dabs( d_ab -
                ( a==b ? d_diag : sri_kappa ) ) );
            }
          if ( d_dev>1.e-6*d_max ) {
            pri( "Error: group_element_selective_reduced_integration "
              "-lambda needs an isotropic elastic material (the normal "
              "block of the constitutive matrix must have equal diagonal "
              "and equal off-diagonal entries); use -volumetric for "
              "this group. Element ", element );
            tn::fatal(TN_EXIT_STATUS);
          }
        }
        else {
          for ( a=0; a<3; a++ )
            for ( b=0; b<3; b++ )
              sri_kappa += ddsdde_total[vol_ix[a]*MSTRAIN+vol_ix[b]];
          sri_kappa /= 9.;
        }
        if ( sri_centroid_derivatives( name, nnol, old_coord, sri_bdiv,
             sri_detj_vol, sri_coord_center ) ) {
          for ( jnol=0; jnol<nnol; jnol++ )
            for ( jdim=0; jdim<ini.ndim; jdim++ )
              theta_c += sri_bdiv[jnol*ini.ndim+jdim] *
                new_dof[jnol*ini.nuknwn + ini.vel_indx + jdim*ini.nder];
          theta_c *= dtime;
          sri_volfac_vol = 1.;
          volume_factor( gr, sri_coord_center, sri_volfac_vol );
        }
        else {
          array_set( sri_bdiv, 0., nnol*ini.ndim );
          sri_detj_vol = 0.;
        }
        for ( a=0; a<3; a++ ) {
          sigvec[vol_ix[a]] -= sri_kappa * theta_ip;
          new_sig[a*MDIM+a] += sri_kappa * ( theta_c - theta_ip );
          for ( b=0; b<3; b++ )
            ddsdde_total[vol_ix[a]*MSTRAIN+vol_ix[b]] -= sri_kappa;
        }
      }
    }
    // materi_dynamic (manual Professional 6.800) / control_materi_dynamic
    // (6.141): blend the stress at time t (old_sig, previous converged
    // step at this integration point) with the stress at time t+dt
    // (sigvec of the current iterate): sigma = (1-factor)*sigma_t +
    // factor*sigma_{t+dt}. Default factor = 1 (fully implicit, the
    // historic GNU scheme). A factor < 1 makes the scheme less
    // implicit and thus reduces numerical damping (dynamics); factor 0
    // freezes the internal force at the old stress (forward-Euler-like
    // momentum). The momentum stiffness is scaled by the same factor
    // (the tangent of factor*sigma_{t+dt}).
    {
      double materi_dynamic_factor = materi_dynamic_effective( NULL );
      md_factor = materi_dynamic_factor;
      if ( materi_dynamic_factor<1. ) {
        if ( materi_dynamic_factor<0. || materi_dynamic_factor>1. )
          db_error( MATERI_DYNAMIC, 0 );
        for ( idim=0; idim<MDIM; idim++ ) {
          for ( jdim=idim; jdim<MDIM; jdim++ ) {
            long int indx_md = stress_indx(idim,jdim);
            sigvec[indx_md] = (1.-materi_dynamic_factor) *
              old_sig[idim*MDIM+jdim] +
              materi_dynamic_factor * sigvec[indx_md];
          }
        }
      }
    }
    matrix_atb( new_b, sigvec, force, MSTRAIN, nnol*ini.ndim, 1 );
    matrix_atba( new_b, ddsdde_total, stiffness, work, MSTRAIN, nnol*ini.ndim );
    if ( swit ) {
      pri( "force", force, nnol*ini.ndim );
      pri( "stiffness", stiffness, nnol*ini.ndim, nnol*ini.ndim );
      pri( "sigvec", sigvec, MSTRAIN );
    }
    if ( sri_on ) {
      // SRI: stiffness of the shear term integrated with 1 Gauss point
      // at the element centroid. For the bilinear quad4 the local
      // derivatives at iso (0,0) are dN/dxi = xi_i/4 and
      // dN/deta = eta_i/4 with the LOCAL node coordinates (xi_i,
      // eta_i) = ((2*(i%2)-1), (2*(i/2)-1)) - the row-major-from-
      // bottom convention that polynom.cc uses (node 0 = (-1,-1),
      // 1 = (+1,-1), 2 = (-1,+1), 3 = (+1,+1); NOT the textbook
      // counter-clockwise order). For the trilinear hex8 the local
      // derivatives at iso (0,0,0) are dN/dxi = xi_i/8 etc. with
      // (xi_i, eta_i, zeta_i) = ((2*(i%2)-1), (2*((i/2)%2)-1),
      // (2*(i/4)-1)). Deriving them from the index (instead of
      // hardcoding) keeps the centroid B consistent with the B
      // matrices of pol() for ANY physical node numbering; the
      // Jacobian at the centroid handles distorted elements exactly.
      // The 1x1 / 1x1x1 Gauss weight on [-1,1]^2 / [-1,1]^3 is 4 / 8.
      if ( !( sri_on & SRI_SHEAR ) ) {
        // C80.1 -volumetric: no reduced shear stiffness
        array_set( stiffness_shear, 0., nnol*ini.ndim*nnol*ini.ndim );
      }
      else if ( name==-QUAD4 ) {
        double jac[4], invjac[4], dnxi[4], dnet[4], detj_center=0.;
        for ( inol=0; inol<nnol; inol++ ) {
          dnxi[inol] = 0.25 * ( (inol%2) ? 1. : -1. );
          dnet[inol] = 0.25 * ( (inol/2) ? 1. : -1. );
        }
        for ( idim=0; idim<ini.ndim; idim++ ) sri_coord_center[idim] = 0.;
        array_set( jac, 0., 4 );
        for ( inol=0; inol<nnol; inol++ ) {
          jac[0] += dnxi[inol] * old_coord[inol*ini.ndim+0];
          jac[1] += dnxi[inol] * old_coord[inol*ini.ndim+1];
          jac[2] += dnet[inol] * old_coord[inol*ini.ndim+0];
          jac[3] += dnet[inol] * old_coord[inol*ini.ndim+1];
          for ( idim=0; idim<ini.ndim; idim++ )
            sri_coord_center[idim] += 0.25 * old_coord[inol*ini.ndim+idim];
        }
        detj_center = jac[0]*jac[3] - jac[1]*jac[2];
        if ( scalar_dabs(detj_center)<TINY ) {
          array_set( stiffness_shear, 0., nnol*ini.ndim*nnol*ini.ndim );
        }
        else {
          invjac[0] =  jac[3]/detj_center; invjac[1] = -jac[1]/detj_center;
          invjac[2] = -jac[2]/detj_center; invjac[3] =  jac[0]/detj_center;
          for ( inol=0; inol<nnol; inol++ ) {
            // dN/dy and dN/dx at the centroid
            b_shear[inol*ini.ndim+0] = invjac[2]*dnxi[inol] + invjac[3]*dnet[inol];
            b_shear[inol*ini.ndim+1] = invjac[0]*dnxi[inol] + invjac[1]*dnet[inol];
          }
          sri_volfac = 1.;
          volume_factor( gr, sri_coord_center, sri_volfac );
          sri_detj_weight = 4. * detj_center;
          for ( i=0; i<nnol*ini.ndim; i++ )
            for ( j=0; j<nnol*ini.ndim; j++ )
              stiffness_shear[i*nnol*ini.ndim+j] = sri_g * sri_volfac *
                sri_detj_weight * b_shear[i] * b_shear[j];
        }
        if ( swit ) pri( "stiffness_shear", stiffness_shear, nnol*ini.ndim, nnol*ini.ndim );
      }
      else {
        assert( name==-HEX8 );
        // 3D: the three engineering shear rows of B at the centroid:
        //   gamma_xy: [dN/dy, dN/dx, 0]
        //   gamma_xz: [dN/dz, 0, dN/dx]
        //   gamma_yz: [0, dN/dz, dN/dy]
        // (the polynom.cc:549-599 B convention; the local derivatives
        // from the index, the physical dN/dx_idim = sum_jdim
        // invjac[idim][jdim]*dN/dxi_jdim with the transpose Jacobian
        // convention of pol()/calcul_force.cc).
        double jac3[9], invjac3[9], dnxi[8], dnet[8], dnzt[8],
          b_xy[24], b_xz[24], b_yz[24], detj_center=0.;
        for ( inol=0; inol<nnol; inol++ ) {
          dnxi[inol] = 0.125 * ( 2.*(inol%2) - 1. );
          dnet[inol] = 0.125 * ( 2.*((inol/2)%2) - 1. );
          dnzt[inol] = 0.125 * ( 2.*(inol/4) - 1. );
        }
        for ( idim=0; idim<ini.ndim; idim++ ) sri_coord_center[idim] = 0.;
        array_set( jac3, 0., 9 );
        for ( inol=0; inol<nnol; inol++ ) {
          jac3[0] += dnxi[inol]*old_coord[inol*ini.ndim+0];
          jac3[1] += dnxi[inol]*old_coord[inol*ini.ndim+1];
          jac3[2] += dnxi[inol]*old_coord[inol*ini.ndim+2];
          jac3[3] += dnet[inol]*old_coord[inol*ini.ndim+0];
          jac3[4] += dnet[inol]*old_coord[inol*ini.ndim+1];
          jac3[5] += dnet[inol]*old_coord[inol*ini.ndim+2];
          jac3[6] += dnzt[inol]*old_coord[inol*ini.ndim+0];
          jac3[7] += dnzt[inol]*old_coord[inol*ini.ndim+1];
          jac3[8] += dnzt[inol]*old_coord[inol*ini.ndim+2];
          for ( idim=0; idim<ini.ndim; idim++ )
            sri_coord_center[idim] += 0.125 * old_coord[inol*ini.ndim+idim];
        }
        detj_center = jac3[0]*( jac3[4]*jac3[8] - jac3[5]*jac3[7] )
                    - jac3[1]*( jac3[3]*jac3[8] - jac3[5]*jac3[6] )
                    + jac3[2]*( jac3[3]*jac3[7] - jac3[4]*jac3[6] );
        if ( scalar_dabs(detj_center)<TINY ||
             !matrix_inverse( jac3, invjac3, detj_center, 3 ) ) {
          array_set( stiffness_shear, 0., nnol*ini.ndim*nnol*ini.ndim );
        }
        else {
          for ( inol=0; inol<nnol; inol++ ) {
            // physical derivatives dN/dx_idim = sum_jdim
            // invjac3[idim][jdim] * (dN/dxi_jdim at the centroid)
            double p3[3], dnx=0., dny=0., dnz=0.;
            p3[0] = dnxi[inol]; p3[1] = dnet[inol]; p3[2] = dnzt[inol];
            for ( jdim=0; jdim<3; jdim++ ) {
              dnx += invjac3[0*3+jdim]*p3[jdim];
              dny += invjac3[1*3+jdim]*p3[jdim];
              dnz += invjac3[2*3+jdim]*p3[jdim];
            }
            b_xy[inol*3+0] = dny;  b_xy[inol*3+1] = dnx;  b_xy[inol*3+2] = 0.;
            b_xz[inol*3+0] = dnz;  b_xz[inol*3+1] = 0.;   b_xz[inol*3+2] = dnx;
            b_yz[inol*3+0] = 0.;   b_yz[inol*3+1] = dnz;  b_yz[inol*3+2] = dny;
          }
          sri_volfac = 1.;
          volume_factor( gr, sri_coord_center, sri_volfac );
          sri_detj_weight = 8. * detj_center;
          for ( i=0; i<nnol*ini.ndim; i++ )
            for ( j=0; j<nnol*ini.ndim; j++ )
              stiffness_shear[i*nnol*ini.ndim+j] = sri_volfac *
                sri_detj_weight * ( sri_g *b_xy[i]*b_xy[j] +
                  sri_g2*b_xz[i]*b_xz[j] + sri_g3*b_yz[i]*b_yz[j] );
        }
        if ( swit ) pri( "stiffness_shear", stiffness_shear, nnol*ini.ndim, nnol*ini.ndim );
      }
      if ( sri_on & ( SRI_VOLUMETRIC | SRI_LAMBDA ) ) {
        // C80.1: the reduced volumetric stiffness (C80.2 -lambda: the
        // lambda*m*m^T part, sri_kappa = lambda), 1 point at the
        // centroid, joins the reduced shear stiffness; the momentum
        // matrix and the D-c feedback below use their sum.
        double w_c = ( ini.ndim==2 ? 4. : 8. ) * sri_detj_vol *
          sri_volfac_vol * sri_kappa;
        for ( i=0; i<nnol*ini.ndim; i++ )
          for ( j=0; j<nnol*ini.ndim; j++ )
            stiffness_shear[i*nnol*ini.ndim+j] += w_c * sri_bdiv[i] *
              sri_bdiv[j];
        if ( swit ) pri( "stiffness_reduced", stiffness_shear, nnol*ini.ndim,
          nnol*ini.ndim );
      }
    }
  }

    // new elastic strains
  array_add( old_epe, inc_epe, new_epe, MDIM*MDIM );

    // add to right hand side and left hand side
  fac = ((double)nnol)/2.;
  for ( inol=0; inol<nnol; inol++ ) {

      // velocity
    // Stress-only pass (stress_recovery_post_pass): the momentum/damping/
    // gravity/stiffness assembly is skipped so the pass contributes ONLY the
    // stress recovery entries below.
    if ( !stress_recovery_post_pass ) {
    for ( idim=0; idim<ini.ndim; idim++ ) {
      ipuknwn = ini.vel_indx/ini.nder+idim;
      indx = inol*ini.npuknwn + ipuknwn;
      indxi = inol*ini.npuknwn + ipuknwn;
      iuknwn = ini.vel_indx + idim*ini.nder;
        // damping
      tmp = - h[inol] * damping * new_grad_new_unknowns[idim*ini.nuknwn+iuknwn];
      element_rhside[indx] += volume * tmp;
      if ( ini.residue ) element_residue[indx] -= tmp;
      for ( jnol=0; jnol<nnol; jnol++ ) {
        indxj = jnol*ini.npuknwn + ipuknwn;
        tmp = volume * h[inol] * damping * new_d[idim*nnol+jnol];
        element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
        if ( jnol==inol ) element_lhside[indx] += tmp;
      }
        // force_gravity
      tmp = h[inol] * dens * force_gravity[idim];
      element_rhside[indx] += volume * tmp;
      if ( ini.residue ) element_residue[indx] -= tmp;
      if ( ini.materi_stress ) {
          // stress gradient (rhside with green partial integration)
        tmp = force[inol*ini.ndim+idim];
        element_rhside[indx] -= volume * tmp;
        if ( sri_on ) {
          // Element-consistent momentum feedback (DIAG lot C/D, fix D-c,
          // second half): the reduced 1-point shear internal force
          // -dt*K_shear*v of the current iterate. Together with the
          // zeroed full-rule shear increment of the feedback stress
          // (see the sigvec block above) the momentum right-hand side
          // carries the ELEMENT internal force B^T*sigma_old +
          // dt*K_SRI*v, so the staggered fixed point solves
          // K_SRI*u = P - B^T*sigma_old (the element solution) and the
          // iteration converges in one pass for linear elasticity.
          double v_shear = 0.;
          for ( jnol=0; jnol<nnol; jnol++ ) {
            for ( jdim=0; jdim<ini.ndim; jdim++ ) {
              v_shear += stiffness_shear[(inol*ini.ndim+idim)*nnol*ini.ndim +
                jnol*ini.ndim+jdim] *
                new_dof[jnol*ini.nuknwn + ini.vel_indx + jdim*ini.nder];
            }
          }
          element_rhside[indx] -= dtime * v_shear / npoint * md_factor;
        }
        for ( jdim=0; jdim<ini.ndim; jdim++ ) {
          iuknwn = ini.stres_indx+stress_indx(idim,jdim)*ini.nder;
          if ( ini.residue ) element_residue[indx] += h[inol] *
            new_grad_new_unknowns[jdim*ini.nuknwn+iuknwn];
        }
        for ( jnol=0; jnol<nnol; jnol++ ) {
            // groundflow
          if ( ini.groundflow_pressure ) {
            jpuknwn = ini.pres_indx/ini.nder;
            indxj = jnol*ini.npuknwn + jpuknwn;
            tmp = volume * new_d[idim*nnol+inol] * h[jnol];
            element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
          }
              // temperature stiffness
          if ( ini.condif_temperature ) {
            for ( kdim=0; kdim<ini.ndim; kdim++ ) {
              jpuknwn = ini.temp_indx/ini.nder;
              indxj = jnol*ini.npuknwn + jpuknwn;
              i = stress_indx(idim,idim);
              j = stress_indx(kdim,kdim);
              ind_ddsdde = i*MSTRAIN+j;
              tmp = volume * materi_expansion_linear * new_d[idim*nnol+inol] *
                 -h[jnol] * ddsdde[ind_ddsdde];
              element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
            }
          }
          for ( jdim=0; jdim<ini.ndim; jdim++ ) {
              // stiffness
            indx1 = inol*ini.ndim + idim;
            indx2 = jnol*ini.ndim + jdim;
            jpuknwn = ini.vel_indx/ini.nder + jdim;
            indxj = jnol*ini.npuknwn + jpuknwn;
            tmp = volume * dtime * stiffness[indx1*nnol*ini.ndim+indx2] * md_factor;
            element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
            if ( indxi==indxj ) element_lhside[indx] += fac * tmp;
            // undrained capacity volumetric stiffness: the excessive
            // pressure p = p_old + (div u)/C depends on the displacement
            // of the iterate, so the momentum tangent gains
            // dt/C * (dN_i/dx_idim)*(dN_j/dx_jdim) (measured: the total
            // response is drained stiffness + 1/C on the volumetric
            // part, undrained1/undrained2 of the corpus).
            if ( undr_active ) {
              tmp = volume * dtime * (1./undr_C) *
                new_d[idim*nnol+inol] * new_d[jdim*nnol+jnol] * md_factor;
              element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
              if ( indxi==indxj ) element_lhside[indx] += fac * tmp;
            }
            if ( sri_on ) {
              // SRI: the reduced-integrated shear stiffness (1x1 at the
              // centroid) is added scaled by 1/npoint because materi()
              // is called once per integration point; the npoint calls
              // sum exactly to the full reduced integral.
              tmp = dtime * stiffness_shear[indx1*nnol*ini.ndim+indx2] / npoint
                * md_factor;
              element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
              if ( indxi==indxj ) element_lhside[indx] += fac * tmp;
            }
              // viscosity
            jpuknwn = ini.vel_indx/ini.nder + jdim;
            indxj = jnol*ini.npuknwn + jpuknwn;
            tmp = volume * new_d[jdim*nnol+inol] * viscosity * new_d[idim*nnol+jnol];
            element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
            if ( idim==jdim && inol==jnol ) element_lhside[indx] += fac * tmp;
            jpuknwn = ini.vel_indx/ini.nder + idim;
            indxj = jnol*ini.npuknwn + jpuknwn;
            tmp = volume * new_d[jdim*nnol+inol] * viscosity * new_d[jdim*nnol+jnol];
            element_matrix[indxi*nnol*ini.npuknwn+indxj] += tmp;
            if ( idim==jdim && inol==jnol ) element_lhside[indx] += fac * tmp;
          }
        }
      }
    }
    }
    // C66 phase 2 (F4 T6f, 2026-10-16): the lumped weight of the
    // h-weighted state dofs below; the tria6 HRZ weight of pol() (the same
    // weight as the general.cc denominator), h for every other element.
    double h_lump = lumped_hrz_active ? lumped_hrz_weight[inol] : h[inol];
    if ( !stress_recovery_post_pass && scalar_dabs(h[inol])>EPS_H ) {

      if ( ini.materi_history_variables ) {
        for ( i=0; i<ini.materi_history_variables; i++ ) {
          ipuknwn = ini.hisv_indx/ini.nder + i;
          indx = inol*ini.npuknwn + ipuknwn;
          tmp = volume * h_lump * ( new_hisv[i] - old_hisv[i] ) / dtime;
          element_rhside[indx] += tmp;
		//added for options_element_dof
          if(ini.options_element_dof==-YES) new_unknowns[ini.hisv_indx + i*ini.nder] = new_hisv[i];
          ipuknwn++;
        }
      }

    }
    // Stress recovery (2026-09-13, Professional alignment): the recovery
    // weights are NON-zero at (node,point) pairs where the shape function
    // h vanishes (the mid-edge/face nodes of quad9/hex27 at the interior
    // Gauss points; the linear least-squares operator is dense), so the
    // stress block must run for those pairs too. Every other block under
    // the h>EPS_H guard multiplies by h[inol] and therefore contributes
    // zero for such pairs, so only the stress block is taken out.
    if ( ini.materi_stress &&
         ( scalar_dabs(h[inol])>EPS_H || stress_recovery_gauss ) ) {
        ipuknwn = ini.stres_indx/ini.nder;
        if ( recovery_birth<0 ) recovery_birth = stress_recovery_absolute ?
          0 : element_recovery_birth( element, gr );
        // Nodal stress recovery weight (2026-09-13, Professional
        // alignment): sri_stress_recovery_weight returns the per-element
        // least-squares fit identified against the Professional binary,
        // divided by the point volume (the lumped equation multiplies by
        // the volume again), applied to ALL stress components exactly as
        // the Professional's element_dof does. For the node-containing
        // Lobatto rules and the non-tensor elements it reduces to h. The
        // SRI feature (GNU-specific) keeps its own recovery: Lagrange for
        // the normal (diagonal) components, h for the shear. The momentum
        // feedback does NOT read these dofs (it uses the fresh
        // constitutive stress), so this changes only the OUTPUT stress
        // field used by the section-force integration and the prints.
        double weight_normal = h[inol], weight_shear = h[inol];
        if ( sri_on ) {
          weight_normal = sri_stress_recovery_weight( 1, name, nnol, inol,
            npoint, ipoint, h[inol], volume, gr, nodes );
        }
        else {
          weight_normal = weight_shear = sri_stress_recovery_weight( 0,
            name, nnol, inol, npoint, ipoint, h[inol], volume, gr, nodes );
        }
        for ( idim=0; idim<MDIM; idim++ ) {
          for ( jdim=idim; jdim<MDIM; jdim++ ) {
            indx = inol*ini.npuknwn + ipuknwn;
            // Absolute weighted average (2026-09-15, Professional
            // alignment): the numerator is volume*weight*new_sig and the
            // denominator is volume*weight, both assembled per
            // (element,node,ipoint). dof.cc then ASSIGNS
            // node_dof = node_rhside/node_lhside, so the reported node
            // stress is the absolute weighted average of the current
            // constitutive stress (the Professional's element_dof), not
            // an accumulation of stress increments. A currently deleted
            // element contributes neither term (elem.cc zeroes both).
            double rec_w = (idim==jdim) ? weight_normal : weight_shear;
            if ( stress_recovery_absolute ) {
              // Absolute weighted average: numerator volume*weight*new_sig
              // and denominator volume*weight; dof.cc assigns the ratio.
              tmp = volume * rec_w * new_sig[idim*MDIM+jdim];
              element_lhside[indx] += volume * rec_w;
            }
            else if ( recovery_birth || node_recovery_death( nodes[inol] ) ) {
              // (a neighbour leaving the calculation in this step,
              // node_recovery_death(), takes the same absolute form)
              // STRESS-RECOVERY-BIRTH: an element entering the
              // calculation in this step brings its whole stress (its
              // past nodal value is 0 in general.cc), so the shared node
              // ends at the absolute weighted average, as the Professional
              tmp = volume * rec_w * new_sig[idim*MDIM+jdim] / dtime;
            }
            else {
              // Convected stress dof: keep the historic increment; the
              // denominator/inertia come from general().
              tmp = volume * rec_w *
                ( new_sig[idim*MDIM+jdim] - old_sig[idim*MDIM+jdim] ) / dtime;
            }
            element_rhside[indx] += tmp;
            if ( jdim==1 && idim==1 ) {
            }
            if ( jdim==0 && idim==0 ) {
            }
		//added for options_element_dof
            // NOTE (measured 2026-08-29, the ELEMENT_INTPNT_DOF zero-stress
            // mystery of the 3D `derivatives` models): the write index
            // must be the SLOT stres_indx + j*nder (the value slot of
            // the j-th stress component), NOT the unknown-number index
            // stres_indx/nder + j. For nder=1 both coincide (the 2D
            // default); for nder>1 (3D with `derivatives`, nder=5) the
            // old index landed the constitutive stress inside the
            // displacement block, so the elem.cc ELEMENT_INTPNT_DOF write
            // (which reads the stres slots) never saw it and the
            // element integration-point stresses stayed zero. Same
            // fix for the materi_history_variables write above.
            if(ini.options_element_dof==-YES) new_unknowns[ini.stres_indx + (ipuknwn - ini.stres_indx/ini.nder)*ini.nder] = new_sig[idim*MDIM+jdim];// new_sig_nonrot[idim*MDIM+jdim];
            // C93: the -no integration-point stress store (polynom.cc)
            else if ( materi_ip_stress!=NULL &&
                      element<materi_ip_stress_nelem && ipoint<MPOINT &&
                      !ini.find_local_softvar && !stress_recovery_post_pass )
              materi_ip_stress[(element*MPOINT+ipoint)*6 +
                ( ipuknwn - ini.stres_indx/ini.nder )] = new_sig[idim*MDIM+jdim];
            // VG-SUCTION-DOF: the constitutive stress of this point for
            // the other equations of the same point (groundda.cc,
            // group_groundflow_permeability_vertical_stress)
            if ( !ini.find_local_softvar && !stress_recovery_post_pass ) {
              materi_ip_stress_current[ ipuknwn - ini.stres_indx/ini.nder ] =
                new_sig[idim*MDIM+jdim];
              materi_ip_stress_current_valid = 1;
            }
            ipuknwn++;
          }
        }
      }
    // Stress-only pass: the stress recovery above is the ONLY assembly; skip
    // every other dof block below.
    if ( stress_recovery_post_pass ) continue;
    // Nodal recovery of the strain tensors (K11, 2026-10-06): total,
    // elastic and plastic strain use the SAME recovery weight as the
    // stress (sri_stress_recovery_weight, the Professional per-element
    // least-squares fit; h for the Lobatto/non-tensor elements and for
    // SRI elements), in the incremental lumped form whose denominator
    // and inertia term general.cc builds with the same weight
    // (strain_recovery_weight). Before, the strain kept the h weight:
    // Professional tslv_part clamped edge eptyy 0, GNU -2.35e-6.
    if ( ini.materi_strain_total || ini.materi_strain_elasti || ini.materi_strain_plasti ||
         ini.materi_strain_plasti_camclay || ini.materi_strain_plasti_mohr_coul ||
         ini.materi_strain_plasti_tension || ini.materi_strain_plasti_vonmises ||
         ini.materi_strain_plasti_hardsoil || ini.materi_strain_plasti_cap ||
         ini.materi_strain_plasti_compression || ini.materi_strain_plasti_diprisco ||
         ini.materi_strain_plasti_druckprag || ini.materi_strain_plasti_gencam_bonded ) {
      double w_rec = strain_recovery_weight( sri_on, name, nnol, inol,
        npoint, ipoint, h[inol], volume, gr, nodes );
      if ( scalar_dabs(w_rec)>EPS_H || scalar_dabs(h[inol])>EPS_H ) {
        // STRAIN-RECOVERY-BIRTH (2026-12-06): an element entering the
        // calculation in this step, or every surviving element at a node
        // whose neighbour leaves it, assembles the whole point strain
        // (old + increment; general.cc takes the past nodal value 0), so
        // the node gets the weighted average of the current point
        // strains, as the stress and as the Professional 02-08-2026
        if ( strain_recovery_birth<0 )
          strain_recovery_birth = element_recovery_birth( element, gr );
        long int strain_abs = strain_recovery_birth ||
          node_recovery_death( nodes[inol] );
        long int iblk=0, blk_indx=0;
        double *blk_old=NULL, *blk_inc=NULL;
        for ( iblk=0; iblk<3; iblk++ ) {
          if      ( iblk==0 && ini.materi_strain_elasti ) {
            blk_indx = ini.epe_indx; blk_old = old_epe; blk_inc = inc_epe;
          }
          else if ( iblk==1 && ini.materi_strain_plasti ) {
            blk_indx = ini.epp_indx; blk_old = old_epp; blk_inc = inc_epp;
          }
          else if ( iblk==2 && ini.materi_strain_total ) {
            blk_indx = ini.ept_indx; blk_old = old_ept; blk_inc = inc_ept;
          }
          else continue;
          ipuknwn = blk_indx/ini.nder;
          for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ ) {
              indx = inol*ini.npuknwn + ipuknwn;
              tmp = volume * w_rec * ( blk_inc[idim*MDIM+jdim] +
                ( strain_abs ? blk_old[idim*MDIM+jdim] : 0. ) ) / dtime;
              element_rhside[indx] += tmp;
              // added for options_element_dof
              if ( ini.options_element_dof==-YES )
                new_unknowns[ipuknwn] = blk_old[idim*MDIM+jdim] +
                  blk_inc[idim*MDIM+jdim];
              ipuknwn++;
            }
          }
        }
        // materi_strain_plasti_<model> (manual Professional 4.34-4.43,
        // F5 T2 V7, C107): the plastic strain "specifically for" that
        // model. Filled only in element groups that use the model (the
        // Professional keeps a per-model dof at 0 under another model,
        // e.g. druckprag under von Mises) with the plastic strain
        // increment and the recovery of materi_strain_plasti, so with a
        // single model it equals epp. The other groups keep 0.
        if ( ini.materi_strain_plasti_camclay || ini.materi_strain_plasti_mohr_coul ||
             ini.materi_strain_plasti_tension || ini.materi_strain_plasti_vonmises ||
             ini.materi_strain_plasti_hardsoil || ini.materi_strain_plasti_cap ||
             ini.materi_strain_plasti_compression ||
             ini.materi_strain_plasti_diprisco || ini.materi_strain_plasti_druckprag ||
             ini.materi_strain_plasti_gencam_bonded ) {
          const long int pm_count = 10;
          long int pm_on[pm_count], pm_indx[pm_count], pm=0, pm_n=0;
          double pm_ddum[DATA_ITEM_SIZE];
          pm_on[0] = ini.materi_strain_plasti_camclay && (
            get_group_data( GROUP_MATERI_PLASTI_CAMCLAY, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_CAMCLAY_INCREMENTAL, gr,
              element, new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[1] = ini.materi_strain_plasti_mohr_coul && (
            get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[2] = ini.materi_strain_plasti_tension && (
            get_group_data( GROUP_MATERI_PLASTI_TENSION, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_TENSION_DIRECT, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[3] = ini.materi_strain_plasti_vonmises &&
            get_group_data( GROUP_MATERI_PLASTI_VONMISES, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS );
          pm_on[4] = ini.materi_strain_plasti_hardsoil &&
            get_group_data( GROUP_MATERI_PLASTI_HARDSOIL, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS );
          pm_on[5] = ini.materi_strain_plasti_cap && (
            get_group_data( GROUP_MATERI_PLASTI_CAP, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_CAP1, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[6] = ini.materi_strain_plasti_compression && (
            get_group_data( GROUP_MATERI_PLASTI_COMPRESSION, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_COMPRESSION_DIRECT, gr,
              element, new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[7] = ini.materi_strain_plasti_diprisco && (
            get_group_data( GROUP_MATERI_PLASTI_DIPRISCO, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) ||
            get_group_data( GROUP_MATERI_PLASTI_DIPRISCO_DENSITY, gr,
              element, new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS ) );
          pm_on[8] = ini.materi_strain_plasti_druckprag &&
            get_group_data( GROUP_MATERI_PLASTI_DRUCKPRAG, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS );
          pm_indx[0] = ini.camepp_indx; pm_indx[1] = ini.mcepp_indx;
          pm_indx[2] = ini.tnepp_indx; pm_indx[3] = ini.vmepp_indx;
          pm_indx[4] = ini.hsepp_indx; pm_indx[5] = ini.capepp_indx;
          pm_indx[6] = ini.cepp_indx; pm_indx[7] = ini.depp_indx;
          pm_indx[8] = ini.dpepp_indx;
          pm_on[9] = ini.materi_strain_plasti_gencam_bonded &&
            get_group_data( GROUP_MATERI_PLASTI_GENCAM_BONDED, gr, element,
              new_unknowns, pm_ddum, pm_n, GET_IF_EXISTS );
          pm_indx[9] = ini.gencamepp_indx;
          for ( pm=0; pm<pm_count; pm++ ) {
            if ( !pm_on[pm] ) continue;
            ipuknwn = pm_indx[pm]/ini.nder;
            for ( idim=0; idim<MDIM; idim++ ) {
              for ( jdim=idim; jdim<MDIM; jdim++ ) {
                indx = inol*ini.npuknwn + ipuknwn;
                // whole point value for the absolute form: a born
                // element takes 0 and a surviving one the
                // integration-point materi_strain_plasti (= the per-model
                // strain in a group with that model); without
                // materi_strain_plasti the per-model old_unknowns is kept:
                // the nodal interpolation, except the hardsoil one, which
                // elem.cc restores as an integration-point state under
                // options_element_dof -yes (HSHIS-SHARED-NODE)
                double pm_old = strain_recovery_birth ? 0. :
                  ( ini.materi_strain_plasti ? old_epp[idim*MDIM+jdim] :
                    old_unknowns[ipuknwn*ini.nder] );
                element_rhside[indx] += volume * w_rec *
                  ( inc_epp[idim*MDIM+jdim] +
                    ( strain_abs ? pm_old : 0. ) ) / dtime;
                if ( ini.options_element_dof==-YES )
                  new_unknowns[ipuknwn*ini.nder] = old_unknowns[ipuknwn*ini.nder] +
                    inc_epp[idim*MDIM+jdim];
                ipuknwn++;
              }
            }
          }
        }
      }
    }
    // Hardening parameter kappa (F4 T6f WU2, 2026-10-11): an
    // integration-point state (manual materi_plasti_kappa). The IP value
    // is stored in ELEMENT_INTPNT_DOF (elem.cc reads it back as old_kappa)
    // instead of the h-lumped nodal value interpolated back to the point,
    // and its nodal (output) value uses the strain recovery weight, whose
    // lumped denominator general.cc builds with the same weight. Outside
    // the h guard because that weight is non-zero where h vanishes
    // (quad9/hex27/tet10 least squares), as for the strain tensors.
    if ( ini.materi_plasti_kappa ) {
      double w_rec = strain_recovery_weight( sri_on, name, nnol, inol,
        npoint, ipoint, h[inol], volume, gr, nodes );
      if ( scalar_dabs(w_rec)>EPS_H || scalar_dabs(h[inol])>EPS_H ) {
        ipuknwn = ini.kap_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        // K15 (2026-11-28): ABSOLUTE weighted average of the IP kappa,
        // as the stress (stress_recovery_absolute): numerator
        // volume*w_rec*new_kappa, denominator volume*w_rec; general.cc
        // skips the incremental lumped term and dof.cc assigns the ratio
        // and clamps it at 0. The former increment (new - old)/dtime,
        // clamped at 0 every step in dof.cc, accumulated the clipped
        // negative undershoots of the least-squares extrapolation at the
        // edge of the plastic zone (validation_3: nodal kap up to 15 %
        // above the Professional 02-08-2026, which recovers without bias
        // and shows 0 where the recovery is negative).
        tmp = volume * w_rec * new_kappa;
        element_rhside[indx] += tmp;
        element_lhside[indx] += volume * w_rec;
        if ( ini.options_element_dof==-YES ) new_unknowns[ini.kap_indx] = new_kappa;
      }
    }
    // Total strain kappas (manual Professional 4.45-4.48, F5 T2 V7): the
    // history maximum of a measure of the total strain new_ept, kept as an
    // integration-point state like kappa (elem.cc masks, recovery weight
    // in general.cc). Size measure as materi_plasti_kappa:
    //   kappa             max sqrt(0.5 eps:eps)
    //   shear_kappa       max sqrt(0.5 dev(eps):dev(eps))
    //   compression_kappa min( smallest principal strain, 0 ), signed
    //   tension_kappa     max(  largest principal strain, 0 )
    // The Professional 02-08-2026 (C108) gives the same kappa and the same
    // negative compression sign, but current (not history) compression and
    // shear values and a tension value of 0; GNU follows the manual
    // ("as occurred in history", DIVERGENCES STRAIN-KAPPA-HISTORY).
    if ( ini.materi_strain_total_kappa || ini.materi_strain_total_compression_kappa ||
         ini.materi_strain_total_shear_kappa || ini.materi_strain_total_tension_kappa ) {
      double w_rec = strain_recovery_weight( sri_on, name, nnol, inol,
        npoint, ipoint, h[inol], volume, gr, nodes );
      if ( scalar_dabs(w_rec)>EPS_H || scalar_dabs(h[inol])>EPS_H ) {
        double ept_dev[MDIM*MDIM], ept_sym[MDIM*MDIM], ept_eig[MDIM],
          ept_mean=0., ept_meas[4];
        long int ept_kidx[4], ept_kon[4], ik=0;
        for ( idim=0; idim<MDIM; idim++ ) {
          for ( jdim=0; jdim<MDIM; jdim++ )
            ept_sym[idim*MDIM+jdim] = 0.5 * ( new_ept[idim*MDIM+jdim] +
              new_ept[jdim*MDIM+idim] );
        }
        array_move( ept_sym, ept_dev, MDIM*MDIM );
        for ( idim=0; idim<MDIM; idim++ ) ept_mean += ept_dev[idim*MDIM+idim];
        ept_mean /= MDIM;
        for ( idim=0; idim<MDIM; idim++ ) ept_dev[idim*MDIM+idim] -= ept_mean;
        matrix_eigenvalues( ept_sym, ept_eig );
        double eig_min = ept_eig[0], eig_max = ept_eig[0];
        for ( idim=1; idim<MDIM; idim++ ) {
          if ( ept_eig[idim]<eig_min ) eig_min = ept_eig[idim];
          if ( ept_eig[idim]>eig_max ) eig_max = ept_eig[idim];
        }
        ept_meas[0] = sqrt( 0.5 * array_inproduct( ept_sym, ept_sym, MDIM*MDIM ) );
        ept_meas[1] = scalar_dmin( eig_min, 0. );
        ept_meas[2] = sqrt( 0.5 * array_inproduct( ept_dev, ept_dev, MDIM*MDIM ) );
        ept_meas[3] = scalar_dmax( eig_max, 0. );
        ept_kon[0] = ini.materi_strain_total_kappa; ept_kidx[0] = ini.eptk_indx;
        ept_kon[1] = ini.materi_strain_total_compression_kappa; ept_kidx[1] = ini.eptkc_indx;
        ept_kon[2] = ini.materi_strain_total_shear_kappa; ept_kidx[2] = ini.eptks_indx;
        ept_kon[3] = ini.materi_strain_total_tension_kappa; ept_kidx[3] = ini.eptkt_indx;
        for ( ik=0; ik<4; ik++ ) {
          if ( !ept_kon[ik] ) continue;
          double old_k = old_unknowns[ept_kidx[ik]];
          double new_k = ik==1 ? scalar_dmin( old_k, ept_meas[ik] ) :
            scalar_dmax( old_k, ept_meas[ik] );
          indx = inol*ini.npuknwn + ept_kidx[ik]/ini.nder;
          element_rhside[indx] += volume * w_rec * ( new_k - old_k ) / dtime;
          if ( ini.options_element_dof==-YES ) new_unknowns[ept_kidx[ik]] = new_k;
        }
      }
    }
    // Other integration-point states (C68, F4 T6f): kappa_shear, the cap1
    // pc, the damage d, the kinematic hardening rho and the Maxwell
    // stresses are read back by the constitutive update (old_kapsh,
    // old_cap1pc, old_damage, old_rho, old_msig), so, as kappa, their IP
    // value is stored in ELEMENT_INTPNT_DOF (elem.cc masks) and their nodal
    // (output) value is the lumped recovery with the strain recovery
    // weight, whose denominator general.cc builds with the same weight.
    // The ELEMENT_INTPNT_DOF slot of component k is <indx> + k*nder.
    // HSHIS-NON-HARDSOIL (2026-12-18): materi_plasti_hardsoil_history is
    // an integration-point state, as in the Professional 02-08-2026.
    // set_stress() raises it to the largest estimated |p| of the
    // E50/Eur decision, only in a group with group_materi_elasti_hardsoil;
    // elem.cc restores it from ELEMENT_INTPNT_DOF (previous iteration of
    // the step). Elsewhere its increment is 0, so a node of elastic
    // elements only keeps its initial value and a shared node gets the
    // recovered mean of the adjacent elements.
    double old_hshis=0., new_hshis=0.;
    if ( ini.materi_plasti_hardsoil_history ) {
      old_hshis = old_unknowns[ini.hshis_indx];
      new_hshis = new_unknowns[ini.hshis_indx];
    }
    if ( ini.materi_plasti_kappa_shear || ini.materi_plasti_cap1_history ||
         ini.materi_plasti_hardsoil_history ||
         ini.materi_damage || ini.materi_plasti_rho || ini.materi_maxwell_stress ) {
      double w_rec = strain_recovery_weight( sri_on, name, nnol, inol,
        npoint, ipoint, h[inol], volume, gr, nodes );
      if ( scalar_dabs(w_rec)>EPS_H || scalar_dabs(h[inol])>EPS_H ) {
        long int kcomp=0;
        if ( ini.materi_plasti_kappa_shear ) {
          indx = inol*ini.npuknwn + ini.kapsh_indx/ini.nder;
          element_rhside[indx] += volume * w_rec * ( new_kapsh - old_kapsh ) / dtime;
          if ( ini.options_element_dof==-YES ) new_unknowns[ini.kapsh_indx] = new_kapsh;
        }
        if ( ini.materi_plasti_cap1_history ) {
          indx = inol*ini.npuknwn + ini.cap1_indx/ini.nder;
          // C68b: stored value -pc; the increment is taken from the
          // stored old value, so a positive initial value flips sign.
          element_rhside[indx] += volume * w_rec * ( -new_cap1pc - old_cap1_stored ) / dtime;
          if ( ini.options_element_dof==-YES ) new_unknowns[ini.cap1_indx] = -new_cap1pc;
        }
        if ( ini.materi_plasti_hardsoil_history ) {
          indx = inol*ini.npuknwn + ini.hshis_indx/ini.nder;
          element_rhside[indx] += volume * w_rec * ( new_hshis - old_hshis ) / dtime;
          if ( ini.options_element_dof==-YES ) new_unknowns[ini.hshis_indx] = new_hshis;
        }
        if ( ini.materi_damage ) {
          indx = inol*ini.npuknwn + ini.dam_indx/ini.nder;
          element_rhside[indx] += volume * w_rec * ( new_damage - old_damage ) / dtime;
          if ( ini.options_element_dof==-YES ) new_unknowns[ini.dam_indx] = new_damage;
        }
        if ( ini.materi_plasti_rho ) {
          for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ ) {
              kcomp = stress_indx(idim,jdim);
              indx = inol*ini.npuknwn + ini.rho_indx/ini.nder + kcomp;
              element_rhside[indx] += volume * w_rec * ( new_rho[idim*MDIM+jdim] -
                old_rho[idim*MDIM+jdim] ) / dtime;
              if ( ini.options_element_dof==-YES )
                new_unknowns[ini.rho_indx+kcomp*ini.nder] = new_rho[idim*MDIM+jdim];
            }
          }
        }
        for ( m=0; m<ini.materi_maxwell_stress; m++ ) {
          for ( idim=0; idim<MDIM; idim++ ) {
            for ( jdim=idim; jdim<MDIM; jdim++ ) {
              kcomp = m*6 + stress_indx(idim,jdim);
              indx = inol*ini.npuknwn + ini.mstres_indx/ini.nder + kcomp;
              element_rhside[indx] += volume * w_rec *
                ( new_msig[m*MDIM*MDIM+idim*MDIM+jdim] -
                  old_msig[m*MDIM*MDIM+idim*MDIM+jdim] ) / dtime;
              if ( ini.options_element_dof==-YES )
                new_unknowns[ini.mstres_indx+kcomp*ini.nder] =
                  new_msig[m*MDIM*MDIM+idim*MDIM+jdim];
            }
          }
        }
      }
    }
    // f and work: integration-point states (DOF-ELEMENT-DOF-SET,
    // 2026-11-25), recovered to the nodes with the recovery weight of the
    // other states (kappa, damage), as the Professional 02-08-2026 (probes
    // des w1-w3); general.cc uses the same weight in the denominator.
    if ( ini.materi_plasti_f || ini.materi_work ) {
      double w_rec = strain_recovery_weight( sri_on, name, nnol, inol,
        npoint, ipoint, h[inol], volume, gr, nodes );
      if ( scalar_dabs(w_rec)>EPS_H || scalar_dabs(h[inol])>EPS_H ) {
        if ( ini.materi_plasti_f ) {
          indx = inol*ini.npuknwn + ini.f_indx/ini.nder;
          // an element without a yield law reports f = 0, not the internal
          // NO_YIELD_F = -1e10 (K13 follow-up, measured on the Professional
          // 02-08-2026: tension_direct1 with materi_plasti_f gives f 0 at
          // the nodes of the elastic element; the GNU averaged -1e10 in)
          element_rhside[indx] += volume * w_rec *
            ( ( new_f==NO_YIELD_F ? 0. : new_f ) - old_f ) / dtime;
        }
        if ( ini.materi_work ) {
          // material second order work of the step (manual GNU 3.0 6.25)
          indx = inol*ini.npuknwn + ini.work_indx/ini.nder;
          array_subtract( new_sig, old_sig, work, MDIM*MDIM );
          tmp = array_inproduct( work, inc_ept, MDIM*MDIM );
          element_rhside[indx] += volume * w_rec *
            ( tmp - old_unknowns[ini.work_indx] ) / dtime;
        }
      }
    }
    if ( scalar_dabs(h[inol])>EPS_H ) {

      if ( ini.materi_plasti_incremental_substeps ) {
        ipuknwn = ini.substeps_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = volume * h_lump * ( new_substeps - old_substeps ) / dtime;
        element_rhside[indx] += tmp;
      }

      if ( ini.materi_plasti_softvar_local ) {
        ipuknwn = ini.svloc_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = volume * h_lump * ( new_unknowns[ipuknwn] - old_unknowns[ipuknwn] ) / dtime;
        element_rhside[indx] += tmp;
      }
      if ( ini.materi_plasti_softvar_nonlocal ) {
        ipuknwn = ini.svnonloc_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = volume * h_lump * ( new_unknowns[ipuknwn] - old_unknowns[ipuknwn] ) / dtime;
        element_rhside[indx] += tmp;
      }
      if ( ini.materi_plasti_phimob ) {
        ipuknwn = ini.phimob_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = materi_plasti_phimob_value( element, gr, new_unknowns, new_sig );
        tmp = volume * h_lump * ( tmp - old_unknowns[ini.phimob_indx] ) / dtime;
        element_rhside[indx] += tmp;
      }
      if ( ini.materi_strainenergy ) {
        ipuknwn = ini.ener_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = 0.5 * array_inproduct( new_sig, new_epe, MDIM*MDIM );
        tmp = volume * h_lump * ( tmp - old_unknowns[ini.ener_indx] ) / dtime;
        element_rhside[indx] += tmp;
      }

      if ( ini.materi_strain_intergranular ) {
        ipuknwn = ini.epi_indx/ini.nder;
        for ( idim=0; idim<MDIM; idim++ ) {
          for ( jdim=idim; jdim<MDIM; jdim++ ) {
            indx = inol*ini.npuknwn + ipuknwn;
            tmp = volume * h_lump * ( new_epi[idim*MDIM+jdim] - 
              old_epi[idim*MDIM+jdim] ) / dtime;
            element_rhside[indx] += tmp;
		//added for options_element_dof
            if(ini.options_element_dof==-YES) 
	      new_unknowns[ipuknwn] = new_epi[idim*MDIM+jdim];
            ipuknwn++;
          }
        }
      }
        // ISA back strain c and accumulated strain (new values set by
        // hypoplasticity in new_unknowns)
      if ( ini.materi_strain_isa_c ) {
        for ( i=0; i<6; i++ ) {
          iuknwn = ini.isac_indx + i*ini.nder;
          indx = inol*ini.npuknwn + iuknwn/ini.nder;
          element_rhside[indx] += volume * h_lump *
            ( new_unknowns[iuknwn] - old_unknowns[iuknwn] ) / dtime;
        }
      }
      if ( ini.materi_strain_isa_eacc ) {
        indx = inol*ini.npuknwn + ini.isaeacc_indx/ini.nder;
        element_rhside[indx] += volume * h_lump *
          ( new_unknowns[ini.isaeacc_indx] - old_unknowns[ini.isaeacc_indx] ) / dtime;
      }

      if ( ini.materi_strain_plasti ) {
        if ( ini.condif_temperature ) {
          ipuknwn = ini.temp_indx/ini.nder;
          indx = inol*ini.npuknwn + ipuknwn;
          tmp = plasti_heatgeneration * h[inol] *
            array_inproduct( new_sig, inc_epp, MDIM*MDIM ) / dtime;
          element_rhside[indx] += tmp;
          element_residue[indx] -= tmp;
        }
      }

      if ( ini.condif_temperature ) {
        ipuknwn = ini.temp_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        tmp = viscosity_heatgeneration * h[inol];
        element_rhside[indx] += tmp;
        element_residue[indx] -= tmp;
      }                    

      if ( ini.materi_void_fraction && ini.materi_strain_plasti ) {
        ipuknwn = ini.void_indx/ini.nder;
        indx = inol*ini.npuknwn + ipuknwn;
        void_fraction = new_unknowns[ini.void_indx];
        tmp = volume * h_lump * ( 1 - void_fraction ) * void_fraction * 
          ( inc_epp[0*MDIM+0] + inc_epp[1*MDIM+1] + inc_epp[2*MDIM+2] );
        element_rhside[indx] += tmp;
      }

    }
      // f and work are remembered in the integration point, as the other
      // material state dofs (kappa, damage, stress): before, the slots kept
      // the node values of the previous iteration interpolated back
      // (smoothed twice, one iteration behind), and old_f / old_work of
      // the next step were those smoothed values. = Professional 02-08-2026
      // (probes des w1-w3: f = law value on the stress, work = the step
      // increment (new_sig-old_sig):inc_ept; dof_element_dof -yes),
      // DIVERGENCES DOF-ELEMENT-DOF-SET, owner 2026-11-25.
    if ( ini.options_element_dof==-YES ) {
      if ( ini.materi_plasti_f )
        new_unknowns[ini.f_indx] = ( new_f==NO_YIELD_F ? 0. : new_f );
      if ( ini.materi_work ) {
        array_subtract( new_sig, old_sig, work, MDIM*MDIM );
        new_unknowns[ini.work_indx] = array_inproduct( work, inc_ept, MDIM*MDIM );
      }
    }
    }//Not used when searching for local values of softening variable -- end
  }

  if ( swit ) {
    pri( "tendon_element_rhside", tendon_element_rhside, nnol, ini.npuknwn );
    pri( "element_lhside", element_lhside, nnol, ini.npuknwn );
    pri( "element_rhside", element_rhside, nnol, ini.npuknwn );
    if ( ini.residue ) pri( "element_residue", element_residue, nnol, ini.npuknwn );
  }

  delete[] dbl_array;

  if ( swit ) pri( "Out function MATERI" );

}

// strain_settlement_creep - strain_settlement_parameters (Carril B T2).
//
// Extra vertical settlement creep strain (soil dumping). The vertical creep
// strain of a soil particle is assumed to be (saturating power law, decided
// 2026-08-18; the manual OCR is ambiguous):
//
//   eps_zz(t) = Ar * (t/t_tr)^n / (t_plus + (t/t_tr)^n)
//
// with Ar = reference_creep_strain_rate, t_plus = time_plus, t_tr =
// reference_time, n = power_n, and t = the time elapsed after the material
// has become active (dumping). The horizontal creep strains are
// eps_xx = eps_yy = lateral_factor * eps_zz. The creep starts when the
// global time reaches time_global_start. Applied in set_deften_etc by adding
// the creep strain increment to inc_ept.
void strain_settlement_creep( long int element, long int gr, long int nnol,
  double inc_ept[], double dtime )

{
  auto &ini = tn::current_run().init;
  long int i=0, length=0, ldum=0, apply=0,
    *el=NULL, *nodes=NULL, *gr_list=NULL;
  double time_global_start=0., time_plus=0., ar=0., t_ref=0., n=0.,
    lateral=0., t_total=0., t_active=0., t_creep=0., t_creep_old=0.,
    eps=0., eps_old=0., deps=0., *par=NULL, time_current=0.;

  if ( !db_active_index( STRAIN_SETTLEMENT_PARAMETERS, 0, VERSION_NORMAL ) )
    return;
  // element group selection (strain_settlement_element_group or -all)
  length = 0;
  apply = 0;
  if ( db_active_index( STRAIN_SETTLEMENT_ELEMENT_GROUP, 0, VERSION_NORMAL ) ) {
    gr_list = db_int( STRAIN_SETTLEMENT_ELEMENT_GROUP, 0, VERSION_NORMAL );
    length = db_len( STRAIN_SETTLEMENT_ELEMENT_GROUP, 0, VERSION_NORMAL );
    for ( i=0; i<length; i++ )
      if ( gr_list[i]==gr ) { apply = 1; break; }
  }
  else apply = 1;

  if ( !apply ) return;

  // parameters: time_global_start time_plus Ar t_ref n lateral
  par = db_dbl( STRAIN_SETTLEMENT_PARAMETERS, 0, VERSION_NORMAL );
  time_global_start = par[0];
  time_plus = par[1];
  ar = par[2];
  t_ref = par[3];
  n = par[4];
  lateral = par[5];
  if ( ar==0. || t_ref<=0. ) return;

  // strain_settlement_diagram: a parameter (1=time_plus, 2=Ar, 3=t_ref,
  // 4=n, 5=lateral) can depend on a dof value (strain_settlement_diagram_dof)
  // via the strain_settlement_diagram table. The dof is read at the first
  // node of the element.
  if ( db_active_index( STRAIN_SETTLEMENT_DIAGRAM, 0, VERSION_NORMAL ) ) {
    long int idof = 0, number = 0;
    db_get_if_exists( STRAIN_SETTLEMENT_DIAGRAM_DOF, 0, &idof, ldum );
    db_get_if_exists( STRAIN_SETTLEMENT_DIAGRAM_NUMBER, 0, &number, ldum );
    if ( idof!=0 && number>0 ) {
      el = get_new<long int>(MAXIMUM_NODE+1);
      nodes = get_new<long int>(MAXIMUM_NODE);
      db_get( ELEMENT, element, el, length );
      long int nnol2 = length - 1;
      array_move( &el[1], nodes, nnol2 );
      long int inod0 = nodes[0];
      double *ndof = db_dbl( NODE_DOF, inod0, VERSION_NORMAL );
      long int ndof_len = db_len( NODE_DOF, inod0, VERSION_NORMAL );
      long int idx = idof;
      if ( idx<0 ) {
        long int *dof_label = get_new<long int>(MUKNWN);
        db_get_if_exists( DOF_LABEL, 0, dof_label, ldum );
        array_member( dof_label, idx, ini.nuknwn, idx );
        if ( ndof_len==ini.npuknwn ) idx /= ini.nder;
        delete[] dof_label;
      }
      if ( idx>=0 && idx<ndof_len ) {
        double val = ndof[idx];
        double *diagram = db_dbl( STRAIN_SETTLEMENT_DIAGRAM, 0, VERSION_NORMAL );
        long int ndiag = db_len( STRAIN_SETTLEMENT_DIAGRAM, 0, VERSION_NORMAL );
        double dval = 0.;
        table_xy( diagram, "STRAIN_SETTLEMENT_DIAGRAM", ndiag, val, dval );
        if      ( number==1 ) time_plus = dval;
        else if ( number==2 ) ar = dval;
        else if ( number==3 ) t_ref = dval;
        else if ( number==4 ) n = dval;
        else if ( number==5 ) lateral = dval;
      }
      delete[] el;
      delete[] nodes;
    }
  }

  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  t_total = time_current + dtime;
  if ( t_total < time_global_start ) return;

  // time of activation (dumping): the element activation time from
  // mesh_activate_gravity_time, or the global start if not used
  t_active = time_global_start;
  if ( db_active_index( MESH_ACTIVATE_GRAVITY_TIME, 0, VERSION_NORMAL ) ) {
    // element lowest-coordinate interpolation (reuse the activation factor
    // machinery: recompute the element start time here)
    el = get_new<long int>(MAXIMUM_NODE+1);
    nodes = get_new<long int>(MAXIMUM_NODE);
    db_get( ELEMENT, element, el, length );
    nnol = length - 1;
    array_move( &el[1], nodes, nnol );
    double ts=0., gravity_time[2];
    db_get( MESH_ACTIVATE_GRAVITY_TIME, 0, gravity_time, ldum );
    ts = gravity_time[0];
    // activation starts at ts for the lowest element; here we use ts as the
    // element activation time (single-element simplification)
    t_active = ts;
    delete[] el;
    delete[] nodes;
  }

  t_creep = t_total - t_active;
  t_creep_old = t_creep - dtime;
  if ( t_creep <= 0. ) return;
  if ( t_creep_old < 0. ) t_creep_old = 0.;

  double tn = pow( t_creep / t_ref, n );
  double tn_old = pow( t_creep_old / t_ref, n );
  eps = ar * tn / ( time_plus + tn );
  eps_old = ar * tn_old / ( time_plus + tn_old );
  deps = eps - eps_old;
  if ( deps==0. ) return;

  // add the creep increment once to the vertical component (y in 2D, z in
  // 3D) and the lateral factor to the horizontal ones (x; x and y in 3D)
  long int vc = ( ini.ndim==3 ) ? 8 : 4;   // vertical index in 3x3 row-major
  inc_ept[vc] += deps;
  inc_ept[0] += lateral * deps;                             // xx
  if ( ini.ndim==3 ) inc_ept[4] += lateral * deps;          // yy (3D horizontal)
}

// strain_volume_* (manual Professional 6.1062-6.1066, F5 T5 U8).
// Measured on the Professional 02-08-2026: the prescribed volume strain
// eps_v is a third in xx, yy and zz (zz also in plane strain) that the
// stress does not see (stress = D (eps - eps_v/3 I)); its value is the
// table at the time point, not accumulated. Relative tables give
// eps_v = value/100; absolute tables eps_v = value / the initial volume of
// the selected elements. Without strain_volume_element, _element_group or
// _geometry every isoparametric element is selected; _geometry selects the
// elements with all nodes inside. GNU follows the manual where the
// Professional does not: every element of strain_volume_element is used
// (DIVERGENCES STRAIN-VOLUME-ELEMENT-LIST) and giving both tables in one
// index is an error (STRAIN-VOLUME-BOTH-TABLES). When an element is in
// several indices the last one wins, as in the Professional.

static long int strain_volume_index_max( void )

{
  long int imax=-1, jmax=-1;

  db_max_index( STRAIN_VOLUME_RELATIVE_TIME, imax, VERSION_NORMAL, GET );
  db_max_index( STRAIN_VOLUME_ABSOLUTE_TIME, jmax, VERSION_NORMAL, GET );
  if ( jmax>imax ) imax = jmax;
  db_max_index( STRAIN_VOLUME_ELEMENT, jmax, VERSION_NORMAL, GET );
  if ( jmax>imax ) imax = jmax;
  db_max_index( STRAIN_VOLUME_ELEMENT_GROUP, jmax, VERSION_NORMAL, GET );
  if ( jmax>imax ) imax = jmax;
  db_max_index( STRAIN_VOLUME_GEOMETRY, jmax, VERSION_NORMAL, GET );
  if ( jmax>imax ) imax = jmax;
  return imax;
}

// 1 when the element can carry a volume strain: an isoparametric element
// of a -materi group (no structural, spring or interface element).
static long int strain_volume_candidate( long int element, long int name,
  long int element_group )

{
  long int i=0, length=0, materi_type=0, types[DATA_ITEM_SIZE];

  if ( name==-BEAM || name==-CONTACTSPRING || name==-SPRING1 ||
       name==-SPRING2 || name==-TRUSS || name==-TRUSSBEAM ) return 0;
  if ( db_active_index( GROUP_INTERFACE, element_group, VERSION_NORMAL ) )
    return 0;
  if ( !db_get_if_exists( GROUP_TYPE, element_group, types, length ) ) return 0;
  for ( i=0; i<length; i++ ) if ( types[i]==-MATERI ) materi_type = 1;
  return materi_type && element>=0;
}

// 1 when the element belongs to the set of strain_volume index ind. The
// given selectors are combined as an intersection: the element must be in
// the element list, in one of the element groups and inside the geometry,
// for each of those that is given (Professional 02-08-2026: element 1 with
// groups 0 1 selects element 1 only; element 2 with a geometry holding
// element 1 selects nothing). No selector = every element.
long int strain_volume_in_set( long int ind, long int element,
  long int element_group )

{
  long int i=0, length=0, found=0, *list=NULL;

  if ( db_active_index( STRAIN_VOLUME_ELEMENT, ind, VERSION_NORMAL ) ) {
    list = db_int( STRAIN_VOLUME_ELEMENT, ind, VERSION_NORMAL );
    length = db_len( STRAIN_VOLUME_ELEMENT, ind, VERSION_NORMAL );
    for ( i=0, found=0; i<length; i++ ) if ( list[i]==element ) found = 1;
    if ( !found ) return 0;
  }
  if ( db_active_index( STRAIN_VOLUME_ELEMENT_GROUP, ind, VERSION_NORMAL ) ) {
    list = db_int( STRAIN_VOLUME_ELEMENT_GROUP, ind, VERSION_NORMAL );
    length = db_len( STRAIN_VOLUME_ELEMENT_GROUP, ind, VERSION_NORMAL );
    for ( i=0, found=0; i<length; i++ ) if ( list[i]==element_group ) found = 1;
    if ( !found ) return 0;
  }
  if ( db_active_index( STRAIN_VOLUME_GEOMETRY, ind, VERSION_NORMAL ) ) {
    list = db_int( STRAIN_VOLUME_GEOMETRY, ind, VERSION_NORMAL );
    long int node_type = NODE, max_start = -1;
    db_max_index( NODE_START_REFINED, max_start, VERSION_NORMAL, GET );
    if ( max_start>=0 ) node_type = NODE_START_REFINED;
    if ( !element_in_geometry( element, list, -ALL, node_type,
         PROJECT_EXACT, NULL, VERSION_NORMAL ) ) return 0;
  }
  return 1;
}

// Before the calculation: checks the tables and stores the initial volume
// of each set in post_strain_volume_initial (needed by the absolute
// tables from the first step on).
void strain_volume_setup( void )

{
  auto &ini = tn::current_run().init;
  long int ind=0, imax=0, element=0, max_element=0, element_group=0,
    name=0, nnol=0, npoint=0, inol=0, idim=0, ipoint=0, length=0, ldum=1,
    idum[1], el[1+MNOL];
  double result=0., ddum[MDIM], coord[MNOL*MDIM], h[MPOINT*MNOL],
    old_d[MPOINT*MDIM*MNOL], new_d[MPOINT*MDIM*MNOL],
    new_b[MPOINT*MSTRAIN*MNOL*MDIM], volume[MPOINT];

  imax = strain_volume_index_max();
  if ( imax<0 ) return;
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( ind=0; ind<=imax; ind++ ) {
    if ( db_active_index( STRAIN_VOLUME_RELATIVE_TIME, ind, VERSION_NORMAL ) &&
         db_active_index( STRAIN_VOLUME_ABSOLUTE_TIME, ind, VERSION_NORMAL ) ) {
      pri( "Error: give either strain_volume_relative_time or "
        "strain_volume_absolute_time for index ", ind );
      db_error( STRAIN_VOLUME_ABSOLUTE_TIME, ind );
    }
    if ( !db_active_index( STRAIN_VOLUME_RELATIVE_TIME, ind, VERSION_NORMAL ) &&
         !db_active_index( STRAIN_VOLUME_ABSOLUTE_TIME, ind, VERSION_NORMAL ) &&
         !db_active_index( STRAIN_VOLUME_ELEMENT, ind, VERSION_NORMAL ) &&
         !db_active_index( STRAIN_VOLUME_ELEMENT_GROUP, ind, VERSION_NORMAL ) &&
         !db_active_index( STRAIN_VOLUME_GEOMETRY, ind, VERSION_NORMAL ) )
      continue;
    result = 0.;
    for ( element=0; element<=max_element; element++ ) {
      if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
      db_get( ELEMENT, element, el, length );
      name = el[0];
      nnol = length - 1;
      element_group = 0;
      db_get_if_exists( ELEMENT_GROUP, element, &element_group, ldum );
      if ( !strain_volume_candidate( element, name, element_group ) ||
           !strain_volume_in_set( ind, element, element_group ) ) continue;
      // manual 6.1063: "presently available only for small deformation
      // analysis"; a large deformation memory is an input error (owner
      // 2026-11-23, STRAIN-VOLUME-LARGE-DEFORMATION; the Professional
      // 02-08-2026 runs: -total gives initial 12.61, -updated absolute 0)
      long int memory = materi_memory_default();
      db_get_if_exists( GROUP_MATERI_MEMORY, element_group, &memory, ldum );
      if ( memory==-UPDATED || memory==-UPDATED_WITHOUT_ROTATION ||
           memory==-TOTAL || memory==-TOTAL_PIOLA ) {
        pri( "Error: strain_volume needs a small deformation memory "
          "(-total_linear or -updated_linear) in element group ", element_group );
        db_error( GROUP_MATERI_MEMORY, element_group );
      }
      for ( inol=0; inol<nnol; inol++ ) {
        db( NODE, el[1+inol], idum, ddum, ldum, VERSION_NORMAL, GET );
        for ( idim=0; idim<ini.ndim; idim++ ) coord[inol*ini.ndim+idim] = ddum[idim];
      }
      pol( element, element_group, name, nnol, coord, coord, npoint, h,
        old_d, new_d, new_b, volume );
      for ( ipoint=0; ipoint<npoint; ipoint++ ) result += volume[ipoint];
    }
    ldum = 1;
    db_put( POST_STRAIN_VOLUME_INITIAL, ind, &result, ldum );
  }
}

// The volume strain of the element at the start (eigen_old) and the end
// (eigen_new) of the step; returns 1 when the element is in a set.
long int strain_volume_eigen( long int element, long int element_group,
  double &eigen_old, double &eigen_new )

{
  long int ind=0, imax=0, length=0, selected=0, ldum=0;
  double time_current=0., dtime=0., initial=0., value_old=0., value_new=0.,
    factor=0., *table=NULL;

  eigen_old = eigen_new = 0.;
  imax = strain_volume_index_max();
  if ( imax<0 ) return 0;
  db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
  db_get_if_exists( DTIME, 0, &dtime, ldum, VERSION_NEW );
  for ( ind=0; ind<=imax; ind++ ) {
    long int idat = 0;
    if ( db_active_index( STRAIN_VOLUME_RELATIVE_TIME, ind, VERSION_NORMAL ) )
      idat = STRAIN_VOLUME_RELATIVE_TIME;
    else if ( db_active_index( STRAIN_VOLUME_ABSOLUTE_TIME, ind,
         VERSION_NORMAL ) )
      idat = STRAIN_VOLUME_ABSOLUTE_TIME;
    else continue;
    if ( !strain_volume_in_set( ind, element, element_group ) ) continue;
    if ( idat==STRAIN_VOLUME_RELATIVE_TIME ) factor = 0.01;
    else {
      initial = 0.;
      db_get_if_exists( POST_STRAIN_VOLUME_INITIAL, ind, &initial, ldum );
      if ( initial<=0. ) continue;
      factor = 1. / initial;
    }
    table = db_dbl( idat, ind, VERSION_NORMAL );
    length = db_len( idat, ind, VERSION_NORMAL );
    table_xy( table, db_name(idat), length, time_current, value_old );
    table_xy( table, db_name(idat), length, time_current+dtime, value_new );
    eigen_old = factor * value_old;
    eigen_new = factor * value_new;
    selected = 1;
  }
  return selected;
}

void set_deften_etc( long int element, long int gr, long int nnol, double h[], 
  double old_coord[], double old_unknowns[], double new_unknowns[], 
  double old_grad_old_unknowns[], double old_grad_new_unknowns[], 
  double old_deften[], double new_deften[], 
  double old_ept[], double inc_ept[], double new_ept[], 
  double old_rot[], double inc_rot[], double new_rot[] )

{
  auto &ini = tn::current_run().init;
  long int idim=0, jdim=0, indx=0, swit=0, memory=-UPDATED, 
    axisymmetric=-NO, ind=0, ldum=0;
  double dtime=0., radius=0., 
    uTu[MDIM*MDIM], old_u[MDIM*MDIM], new_u[MDIM*MDIM], 
    inc_u[MDIM*MDIM], inc_deften[MDIM*MDIM], coord_ip[MDIM];

  swit = set_swit(element,-1,"set_deften_etc");
  if ( swit ) pri( "In routine SET_DEFTEN_ETC." );

    // initialize
  db_get( DTIME, 0, &dtime, ldum, VERSION_NEW );
  memory = materi_memory_default();
  db_get_if_exists( GROUP_MATERI_MEMORY, gr, &memory, ldum );
  db_get_if_exists( GROUP_AXISYMMETRIC, gr, &axisymmetric, ldum );
  array_set( old_deften, 0., MDIM*MDIM ); 
  array_set( new_deften, 0., MDIM*MDIM ); 
  array_set( inc_deften, 0., MDIM*MDIM ); 
  array_set( old_rot, 0., MDIM*MDIM ); 
  array_set( new_rot, 0., MDIM*MDIM ); 
  array_set( inc_rot, 0., MDIM*MDIM ); 
  array_set( inc_ept, 0., MDIM*MDIM ); 
  array_set( new_ept, 0., MDIM*MDIM ); 

    // deformation tensors
  if ( ini.materi_displacement || ini.materi_velocity_integrated ) {
    old_deften[0] = old_deften[4] = old_deften[8] = 1.;
    new_deften[0] = new_deften[4] = new_deften[8] = 1.;
    for ( idim=0; idim<ini.ndim; idim++ ) {
      for ( jdim=0; jdim<ini.ndim; jdim++ ) {
        indx = idim*MDIM+jdim;
        old_deften[indx] +=
          old_grad_old_unknowns[jdim*ini.nuknwn+ini.dis_indx+idim*ini.nder];
        new_deften[indx] += 
          old_grad_new_unknowns[jdim*ini.nuknwn+ini.dis_indx+idim*ini.nder];
      }
    }
  }
  inc_deften[0] = inc_deften[4] = inc_deften[8] = 1.;
  // Velocity gradient on the current geometry for every memory option,
  // -UPDATED_LINEAR included (manual Professional 2.2.1: the updated
  // memories integrate on the current configuration).
  for ( idim=0; idim<ini.ndim; idim++ ) {
    for ( jdim=0; jdim<ini.ndim; jdim++ ) {
      indx = idim*MDIM+jdim;
      ind = jdim*ini.nuknwn+ini.vel_indx+idim*ini.nder;
      inc_deften[indx] += old_grad_new_unknowns[ind]*dtime;
    }
  }
  if ( axisymmetric==-YES ) {
    matrix_ab( h, old_coord, coord_ip, 1, nnol, ini.ndim );
    radius = scalar_dabs(coord_ip[0]);
    if ( radius!=0. ) {
      if      ( ini.materi_displacement ) {
        ind = ini.dis_indx;
        old_deften[8] += old_unknowns[ind]/radius;
        new_deften[8] += new_unknowns[ind]/radius;
      }
      else if ( ini.materi_velocity_integrated ) {
        ind = ini.veli_indx;
        old_deften[8] += old_unknowns[ind]/radius;
        new_deften[8] += new_unknowns[ind]/radius;
      }
      ind = ini.vel_indx;
      inc_deften[8] += new_unknowns[ind]*dtime/radius;              
    }
  }

    // rotation matrices
  if      ( memory==-UPDATED_WITHOUT_ROTATION || memory==-UPDATED_LINEAR ||
            memory==-UPDATED_AREA || memory==-TOTAL_LINEAR ||
            memory==-UPDATED_JAUMANN ) {
    for ( idim=0; idim<MDIM; idim++ ) {
      old_rot[idim*MDIM+idim] = 1.;
      new_rot[idim*MDIM+idim] = 1.;
      inc_rot[idim*MDIM+idim] = 1.;
    }
  }
  else if ( ini.materi_displacement || ini.materi_velocity_integrated ) {
    set_deften_u_rot( old_deften, old_u, old_rot );
    set_deften_u_rot( new_deften, new_u, new_rot );
  }
  if ( memory==-UPDATED_JAUMANN ) {
      // manual Professional 2.2.1: R = 0.5(F-F^T) + I, the first-order
      // (Jaumann) rotation of the incremental deformation tensor F
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) inc_rot[idim*MDIM+jdim] =
        0.5*(inc_deften[idim*MDIM+jdim]-inc_deften[jdim*MDIM+idim]);
      inc_rot[idim*MDIM+idim] += 1.;
    }
  }
  else
    set_deften_u_rot( inc_deften, inc_u, inc_rot );

      // strain matrices
  if ( memory==-UPDATED_WITHOUT_ROTATION || memory==-UPDATED_LINEAR ||
       memory==-UPDATED_AREA || memory==-UPDATED_JAUMANN ) {
      // linear engineering strains
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) inc_ept[idim*MDIM+jdim] = 
        0.5*(inc_deften[idim*MDIM+jdim]+inc_deften[jdim*MDIM+idim]);
    }
    for ( idim=0; idim<MDIM; idim++ ) inc_ept[idim*MDIM+idim] -= 1.;
    array_add( old_ept, inc_ept, new_ept, MDIM*MDIM );
  }
  else if ( memory==-UPDATED ) {
      // U from incremental polar decomposition
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) inc_ept[idim*MDIM+jdim] = 
        0.5*(inc_u[idim*MDIM+jdim]+inc_u[jdim*MDIM+idim]);
    }
    for ( idim=0; idim<MDIM; idim++ ) inc_ept[idim*MDIM+idim] -= 1.;
    array_add( old_ept, inc_ept, new_ept, MDIM*MDIM );
  }
  else if ( memory==-TOTAL ) {
      // U from total polar decomposition
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) new_ept[idim*MDIM+jdim] = 
        0.5*(new_u[idim*MDIM+jdim]+new_u[jdim*MDIM+idim]);
    }
    for ( idim=0; idim<MDIM; idim++ ) new_ept[idim*MDIM+idim] -= 1.;
    array_subtract( new_ept, old_ept, inc_ept, MDIM*MDIM );
  }
  else if ( memory==-TOTAL_LINEAR ) {
      // linear engineering strains (manual Professional 2.2.1): the total
      // deformation gradient F refers to time 0 and the incremental strain
      // is the difference of the linear engineering strains at the two time
      // points. old_ept is only loaded from the solved dof when
      // materi_strain_total is present; without it old_ept stays zero and
      // inc_ept would collapse to the TOTAL strain. Derive the old total
      // strain from the old deformation gradient so inc_ept is a true
      // increment (this is what makes the incremental stress update of
      // -total_linear consistent with the TOTAL recomputation).
    // C178 (2026-12-10): always, also with materi_strain_total. The
    // Professional 02-08-2026 measures the old total strain from the old
    // displacement field: after control_reset_dof -disx -disy the next step
    // stays in equilibrium (probe c97b/min r1: disy 0, the GNU re-applied
    // the whole gravity settlement because the ept dof kept the strain of
    // the reset displacement; tutorial_3 disx equal to 1e-11 afterwards).
    // Exception: strain_settlement_parameters adds a creep strain that
    // is kept in the ept dof only, so its old strain stays the dof value.
    if ( !ini.materi_strain_total ||
         !db_active_index( STRAIN_SETTLEMENT_PARAMETERS, 0, VERSION_NORMAL ) ) {
      for ( idim=0; idim<MDIM; idim++ ) {
        for ( jdim=0; jdim<MDIM; jdim++ ) old_ept[idim*MDIM+jdim] =
          0.5*(old_deften[idim*MDIM+jdim]+old_deften[jdim*MDIM+idim]);
      }
      for ( idim=0; idim<MDIM; idim++ ) old_ept[idim*MDIM+idim] -= 1.;
    }
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) new_ept[idim*MDIM+jdim] = 
        0.5*(new_deften[idim*MDIM+jdim]+new_deften[jdim*MDIM+idim]);
    }
    for ( idim=0; idim<MDIM; idim++ ) new_ept[idim*MDIM+idim] -= 1.;
    array_subtract( new_ept, old_ept, inc_ept, MDIM*MDIM );
  }
  else if ( memory==-TOTAL_PIOLA ) {
      // Green-Lagrange strains
    matrix_atb( new_deften, new_deften, uTu, MDIM, MDIM, MDIM );
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) {
        new_ept[idim*MDIM+jdim] += 0.5*uTu[idim*MDIM+jdim];
        if ( idim==jdim ) new_ept[idim*MDIM+jdim] -= 0.5;
      }
    }
    array_subtract( new_ept, old_ept, inc_ept, MDIM*MDIM );
  }
  else
    db_error( GROUP_MATERI_MEMORY, gr );

  // strain_settlement_parameters: extra vertical settlement creep strain
  // (soil dumping). Adds the creep strain increment to inc_ept and updates
  // new_ept accordingly.
  strain_settlement_creep( element, gr, nnol, inc_ept, dtime );
  array_add( old_ept, inc_ept, new_ept, MDIM*MDIM );

  if ( swit ) {
    pri( "old_deften", old_deften, MDIM, MDIM );
    pri( "new_deften", new_deften, MDIM, MDIM );
    pri( "inc_deften", inc_deften, MDIM, MDIM );
    pri( "old_rot", old_rot, MDIM, MDIM );
    pri( "inc_rot", inc_rot, MDIM, MDIM );
    pri( "new_rot", new_rot, MDIM, MDIM );
    pri( "inc_ept", inc_ept, MDIM, MDIM );
    pri( "new_ept", new_ept, MDIM, MDIM );
  }

  if ( swit ) pri( "Out function SET_DEFTEN_ETC" );
}

void set_deften_u_rot( double deften[], double u[], double rot[] )

{
  long int idim=0, jdim=0, kdim=0, indx=0, idum[1];
  double rdum=0., uTu[MDIM*MDIM], val[MDIM], dir[MDIM*MDIM], work[MDIM*MDIM];

  matrix_atb( deften, deften, uTu, MDIM, MDIM, MDIM );
  matrix_jacobi( uTu, MDIM, val, dir, idum );
  for ( idim=0; idim<MDIM; idim++ ) {
    for ( jdim=0; jdim<MDIM; jdim++ ) {
      indx = idim*MDIM+jdim;
      u[indx] = 0.;
      for ( kdim=0; kdim<MDIM; kdim++ ) u[indx] += 
        sqrt(scalar_dabs(val[kdim]))*dir[idim*MDIM+kdim]*dir[jdim*MDIM+kdim];
    }
  }
  if ( matrix_inverse( u, work, rdum, MDIM ) ) {
    matrix_ab( deften, work, rot, MDIM, MDIM, MDIM );
  }
  else {
    for ( idim=0; idim<MDIM; idim++ ) {
      for ( jdim=0; jdim<MDIM; jdim++ ) {
        u[idim*MDIM+jdim] = 0.5*(deften[idim*MDIM+jdim]+deften[jdim*MDIM+idim]);
        if ( jdim==idim )
          rot[idim*MDIM+idim] = 1.;
        else
          rot[idim*MDIM+idim] = 0.;
      }
    }
  }

}

double get_materi_density( long int element, long int element_group, long int nnol, long int nodes[],
  double new_unknowns[] )

{
  auto &ini = tn::current_run().init;

  long int ldum=0, all_below=0, node_phreaticlevel=0, inol=0, inod=0;
  double materi_dens = 0., group_materi_density_groundflow[2];

  if      ( ini.materi_density ) {
    materi_dens = new_unknowns[ini.dens_indx];
    if ( materi_dens<0. ) materi_dens = 0.;
  }             
  else if ( db_active_index( GROUP_MATERI_DENSITY_GROUNDFLOW, element_group, VERSION_NORMAL ) ) {
    db_get_if_exists( GROUP_MATERI_DENSITY_GROUNDFLOW, element_group, 
      group_materi_density_groundflow, ldum );
    // Wet/dry selection of the groundflow density pair (manual
    // Professional 6.641: "If the element is filled with groundwater the
    // density_wet will be used and otherwise the density_dry"). When total
    // pressures are available (groundflow_pressure on: the pore pressure
    // acting on the skeleton of materi.cc, i.e. the groundflow_phreatic_coord
    // total = pres_dof + static, atmospheric-clamped at 0) the element is
    // wet when its representative total pressure is negative (submerged:
    // below the phreatic line / below the static-pressure-height reference
    // / below the implicit phreatic of a no-reference model) and dry when
    // the total is zero (drained zone, pressure clamped to the
    // atmospheric). Measured against the Professional 25-10-2023 on
    // ground11 (cycling water line): the reference keeps the DRY density
    // above the phreatic line while the GNU used the wet density there
    // (NODE_PHREATICLEVEL is only written by
    // groundflow_phreaticlevel_bounda, absent in the ground11 family), so
    // the drained zone of the GNU carried an extra
    // (rho_wet - rho_dry)*g*h of effective stress and over-settled on
    // drying and rebounded on re-wetting. The per-node totals are averaged
    // over the element nodes like the -to_pres dependency monitor of
    // group.cc (element representative value).
    // The same rule serves the mechanics-only static groundflow
    // (groundflow_phreatic_level_static -yes, group_type -groundflow, no
    // pressure unknown; manual Professional 6.574): groundflow_phreatic_coord
    // then returns the static total pressure of the level. The
    // NODE_PHREATICLEVEL branch below cannot serve these models (its
    // record needs the pressure unknown), so it chose the wet density
    // over the whole column (ground18 of the corpus: bottom sigyy -1995
    // vs -1247.5 in the Professional 02-08-2026).
    if ( ini.groundflow_pressure || groundflow_static_pressure_group( element_group ) ) {
      double total_dens = 0., static_dens = 0., location_dens = 0.,
        coord_dens[MDIM], sum_dens = 0.;
      double *node_dof_dens = NULL, *coord_db_dens = NULL;
      for ( inol=0; inol<nnol; inol++ ) {
        inod = nodes[inol];
        node_dof_dens = db_dbl( NODE_DOF, inod, VERSION_NEW );
        coord_db_dens = db_dbl( NODE, inod, VERSION_NORMAL );
        for ( long int idim_dens=0; idim_dens<ini.ndim; idim_dens++ )
          coord_dens[idim_dens] = coord_db_dens[idim_dens];
        total_dens = static_dens = location_dens = 0.;
        groundflow_phreatic_coord( inod, coord_dens, node_dof_dens,
          total_dens, static_dens, location_dens, NULL );
        sum_dens += total_dens;
      }
      if ( sum_dens/(double)nnol < 0. ) materi_dens = group_materi_density_groundflow[0]; // wet
      else                            materi_dens = group_materi_density_groundflow[1]; // dry
    }
    else {
      all_below = 1;
      for ( inol=0; inol<nnol; inol++ ) {
        inod = nodes[inol];
        node_phreaticlevel = -BELOW;
        db_get_if_exists( NODE_PHREATICLEVEL, inod, &node_phreaticlevel, 
          ldum );
        if ( node_phreaticlevel==-ABOVE ) all_below = 0;
      }
      if ( all_below ) 
        materi_dens = group_materi_density_groundflow[0]; // wet
      else 
        materi_dens = group_materi_density_groundflow[1]; // dry
    }
  }
  else {
    get_group_data( GROUP_MATERI_DENSITY, element_group, element, new_unknowns, 
      &materi_dens, ldum, GET_IF_EXISTS );
  }
  // group_time_fill (manual 6.770): the element is slowly filled
  return materi_dens * group_time_fill_factor( element_group );

}

static void materi_stress_null( long int element, long int gr,
  double sig[], double ddsdde[] )

  // group_materi_stress_null (manual Professional 6.753-6.755): the listed
  // components of the final stress in the local frame {rows of
  // group_materi_stress_null_direction, else the element normal as local
  // x with group_materi_stress_null_direction_automatic -yes, else the
  // global frame} are set to zero, after plasticity {as the Professional
  // 02-08-2026}. The same projection is applied to every strain column
  // of the material tangent ddsdde.

{
  long int i=0, j=0, k=0, n=0, idim=0, jdim=0, ldum=0, swit=-NO,
    comp[DATA_ITEM_SIZE], pair[MDIM*MDIM][2], npair=0;
  double frame[MDIM*MDIM], normal[MDIM], tmp=0., a[MDIM],
    work[MDIM*MDIM], col[MSTRAIN];

  if ( !db_get_if_exists( GROUP_MATERI_STRESS_NULL, gr, comp, n ) ) return;
  for ( k=0; k<n; k++ ) {
    long int c = labs( comp[k] );
    if      ( c==X ) { pair[npair][0] = 0; pair[npair][1] = 0; }
    else if ( c==Y ) { pair[npair][0] = 1; pair[npair][1] = 1; }
    else if ( c==Z ) { pair[npair][0] = 2; pair[npair][1] = 2; }
    else if ( c==XY ) { pair[npair][0] = 0; pair[npair][1] = 1; }
    else if ( c==XZ ) { pair[npair][0] = 0; pair[npair][1] = 2; }
    else if ( c==YZ ) { pair[npair][0] = 1; pair[npair][1] = 2; }
    else {
      pri( "Error: group_materi_stress_null accepts -x -y -z -xy -xz -yz." );
      tn::fatal(TN_EXIT_STATUS);
    }
    npair++;
  }

    // local frame: row i is the local direction i
  array_set( frame, 0., MDIM*MDIM );
  for ( i=0; i<MDIM; i++ ) frame[i*MDIM+i] = 1.;
  if ( db_get_if_exists( GROUP_MATERI_STRESS_NULL_DIRECTION, gr, work, ldum ) ) {
      // each axis is normalized, as the Professional 02-08-2026
    array_move( work, frame, MDIM*MDIM );
    for ( i=0; i<MDIM; i++ ) {
      if ( !array_normalize( &frame[i*MDIM], MDIM ) ) {
        pri( "Error: group_materi_stress_null_direction has a zero direction." );
        tn::fatal(TN_EXIT_STATUS);
      }
    }
  }
  else if ( db_get_if_exists( GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC, gr, &swit, ldum ) && swit==-YES ) {
    array_set( normal, 0., MDIM );
    db_get_if_exists( ELEMENT_NORMAL, element, normal, ldum );
    if ( array_normalize( normal, MDIM ) ) {
        // local x = normal; local y = the global axis least aligned with
        // the normal, made perpendicular; local z = x cross y
      k = 0;
      for ( i=1; i<MDIM; i++ )
        if ( scalar_dabs(normal[i])<scalar_dabs(normal[k]) ) k = i;
      array_set( a, 0., MDIM ); a[k] = 1.;
      tmp = array_inproduct( a, normal, MDIM );
      for ( i=0; i<MDIM; i++ ) a[i] -= tmp * normal[i];
      array_normalize( a, MDIM );
      for ( i=0; i<MDIM; i++ ) {
        frame[0*MDIM+i] = normal[i];
        frame[1*MDIM+i] = a[i];
      }
      frame[2*MDIM+0] = normal[1]*a[2] - normal[2]*a[1];
      frame[2*MDIM+1] = normal[2]*a[0] - normal[0]*a[2];
      frame[2*MDIM+2] = normal[0]*a[1] - normal[1]*a[0];
    }
  }

    // projection of a symmetric tensor t {in place}
  auto project = [&]( double t[] ) {
    double loc[MDIM*MDIM], d[MDIM*MDIM];
    long int p=0, q=0, r=0, s=0;
    for ( p=0; p<MDIM; p++ )
      for ( q=0; q<MDIM; q++ ) {
        loc[p*MDIM+q] = 0.;
        for ( r=0; r<MDIM; r++ )
          for ( s=0; s<MDIM; s++ )
            loc[p*MDIM+q] += frame[p*MDIM+r] * t[r*MDIM+s] * frame[q*MDIM+s];
      }
    array_set( d, 0., MDIM*MDIM );
    for ( k=0; k<npair; k++ ) {
      long int u = pair[k][0], v = pair[k][1];
      for ( r=0; r<MDIM; r++ )
        for ( s=0; s<MDIM; s++ ) {
          d[r*MDIM+s] += loc[u*MDIM+v] * frame[u*MDIM+r] * frame[v*MDIM+s];
          if ( u!=v )
            d[r*MDIM+s] += loc[v*MDIM+u] * frame[v*MDIM+r] * frame[u*MDIM+s];
        }
    }
    for ( r=0; r<MDIM*MDIM; r++ ) t[r] -= d[r];
  };

  project( sig );
  for ( j=0; j<MSTRAIN; j++ ) {
    for ( i=0; i<MSTRAIN; i++ ) col[i] = ddsdde[i*MSTRAIN+j];
    for ( idim=0; idim<MDIM; idim++ )
      for ( jdim=0; jdim<MDIM; jdim++ )
        work[idim*MDIM+jdim] = col[stress_indx(idim,jdim)];
    project( work );
    for ( idim=0; idim<MDIM; idim++ )
      for ( jdim=idim; jdim<MDIM; jdim++ )
        ddsdde[stress_indx(idim,jdim)*MSTRAIN+j] = work[idim*MDIM+jdim];
  }
}

void direct_normal_get( long int element, long int gr, long int explicit_key,
  long int automatic_key, double normal[] )

  // plane normal of ONE direct plasticity law of group gr (explicit_key:
  // group_materi_plasti_mohr_coul_direct_normal or _tension_direct_normal;
  // automatic_key: the matching _normal_automatic switch). The explicit
  // normal wins; otherwise the element normal when the switch is -yes;
  // otherwise zero (no plane: principal-stress cut-off).

{
  long int swit=-NO, ldum=0;

  array_set( normal, 0., MDIM );
  if ( db_active_index( explicit_key, gr, VERSION_NORMAL ) ) {
    db_get( explicit_key, gr, normal, ldum );
  }
  else if ( db_active_index( automatic_key, gr, VERSION_NORMAL ) ) {
    db_get( automatic_key, gr, &swit, ldum );
    if ( swit==-YES )
      db_get_if_exists( ELEMENT_NORMAL, element, normal, ldum );
  }
}
