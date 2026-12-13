/*
    Copyright (C) 2000  Dennis Roddeman
    FEAT, Finite Element Application Technology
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

#define LENGTH_LOWANGLES 10
#define LENGTH_WOLFERSDORFF 8
#define MAX_DATA_LENGTH 10
#define LENGTH_INTERGRANULARSTRAIN 6

extern "C" __thread long int hypo_substepping_off, hypo_minimum_void_ratio_on,
  hypo_void_ratio_exact, hypo_niemunis_on, hypo_substepping_second;
extern "C" __thread double hypo_niemunis_nu, hypo_niemunis_z;
extern "C" __thread double hypo_minimum_void_ratio;
extern "C" __thread long int hypo_isa_on;
extern "C" __thread double hypo_post_phimob, hypo_post_msize,
  hypo_post_sigstart[9];
extern "C" __thread double hypo_isa_chimax, hypo_isa_ca, hypo_isa_rho,
  *hypo_isa_c, *hypo_isa_eacc;
extern "C" int niemunis_visco_peplus( double *t, double *data,
  double *peplus );
extern long int step_first_of_control;

extern "C" 
  int hypo_( double *stress, double *Mmat, double *new_hisv,
    double *inc_ept, double *time, double *dtime, long int *nhis, 
    double *data, long int *ndata, double *cohesion,
    double *epi_R, double *epi_mr, double *epi_mt, 
    double *epi_betar, double *epi_chi,
    double *old_epi, double *new_epi,
    long int *use_pres, long int *use_epi, long int *hypo_type,
    double *softvar_nonloc, double *softvar_loc,
    long int *find_local_sv, long int *options_nonlocal );

extern "C" 
  void masin_umat( double *stress, double *statev, double *ddsdde,
    double *dstran, double dtime, double *props, int nprops, int testing,
    int *error );

extern "C"
  void masin_basic_umat( double *stress, double *statev, double *ddsdde,
    double *dstran, double dtime, double *props, int nprops, int testing,
    int *error );

extern "C" 
  void masin_visco_umat( double *stress, double *statev, double *ddsdde,
    double *dstran, double dtime, double *props, int nprops, int testing,
    int *error );

extern "C" 
  void masin_niemunis_visco_umat( double *stress, double *statev,
    double *ddsdde, double *dstran, double dtime, double *props, int nprops,
    int testing, int *error );

extern "C" 
  void sanisand_umat( double *stress, double *statev, double *ddsdde,
    double *dstran, double dtime, double *props, int nprops, int testing,
    int *error );

  // Fixed number of Runge-Kutta substeps of masin_basic.c mb_integrate()
  // (nsub there; keep both equal). Reported in hyhis1.
#define MASIN_BASIC_NSUB 32.

  // Size sqrt(Mijkl Mijkl) of a 6x6 Voigt tangent [11,22,33,12,13,23]:
  // M_ijkl = ddsdde[ij][kl] * (kl shear ? shear_column_factor : 1); every
  // shear row/column stands for two tensor components.
static double hypo_masin_stiffness_size( const double ddsdde[36],
  double shear_column_factor )

{
  long int i=0, j=0;
  double m=0., w=0., sum=0.;

  for ( i=0; i<6; i++ ) {
    for ( j=0; j<6; j++ ) {
      m = ddsdde[i*6+j] * ( j>=3 ? shear_column_factor : 1. );
      w = ( i>=3 ? 2. : 1. ) * ( j>=3 ? 2. : 1. );
      sum += w*m*m;
    }
  }
  return sqrt(sum);
}

void hypoplasticity( long int element, long int gr,
  long int formulation, double old_hisv[], double new_hisv[], 
  double old_unknowns[], double new_unknowns[], 
  double inc_ept[], double old_epi[], double new_epi[], 
  double rotated_old_sig[], double new_sig[], 
  double *Chypo, double softvar_nonl, double &softvar_l )

  /* Interface routine to hypoplasticity routine. */

{

  long int i=0, j=0, k=0, l=0, ldum=0, hypo_wolfersdorff=0, hypo_lowangles=0,
    hypo_niemunis_visco=0,
    length_lowangles=0, length_wolfersdorff=0, length_intergranularstrain=0, 
    pressure_dependent_void_ratio=0, idum[1],
    ndata[1], nhis[1], use_epi[1], use_pres[1], hypo_type[1];
  long int find_local_sv[1], options_nonlocal[1];
  double ddum[1], cohesion[1], epi_R[1], epi_mr[1], 
    epi_mt[1], epi_betar[1], epi_chi[1], time[1], dtime[1],
    softvar_nonloc[1], softvar_loc[1],
    stress[MDIM*MDIM], data[MAX_DATA_LENGTH], 
    hypo_intergranularstrain[LENGTH_INTERGRANULARSTRAIN],
    isa_c[MDIM*MDIM], isa_eacc=0.,
    Mmat[MDIM*MDIM*MDIM*MDIM];

  // F5 T3 C1: substepping switch (manual 6.803 global, 6.149 per
  // timestep index, default -yes) and minimum void ratio (6.715)
  hypo_substepping_off = materi_apply_gate_off( MATERI_PLASTI_HYPO_SUBSTEPPING,
    CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING );
  // materi_plasti_hypo_substepping_order (GNU extension, feature
  // hypo-step-doubling T6): -first (default) or -second
  {
    long int order=-FIRST;
    db( MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER, 0, &order, ddum, ldum,
      VERSION_NORMAL, GET_IF_EXISTS );
    if ( order!=-FIRST && order!=-SECOND ) {
      pri( "\nError in data part." );
      pri( "materi_plasti_hypo_substepping_order must be -first or -second." );
      exit(TN_EXIT_STATUS);
    }
    hypo_substepping_second = ( order==-SECOND );
  }
  hypo_minimum_void_ratio_on = db( GROUP_MATERI_PLASTI_HYPO_MINIMUM_VOID_RATIO,
    gr, idum, &hypo_minimum_void_ratio, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  // group_materi_plasti_hypo_void_ratio_linear (manual 6.722, default -yes)
  {
    long int void_ratio_linear=-YES;
    db( GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR, gr, &void_ratio_linear,
      ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
    hypo_void_ratio_exact = ( void_ratio_linear==-NO );
  }
  // group_materi_plasti_hypo_wolffersdorff_niemunis nu z (manual 6.719)
  {
    double niemunis[2];
    hypo_niemunis_on = db( GROUP_MATERI_PLASTI_HYPO_WOLFFERSDORFF_NIEMUNIS,
      gr, idum, niemunis, ldum, VERSION_NORMAL, GET_IF_EXISTS );
    if ( hypo_niemunis_on ) {
      hypo_niemunis_nu = niemunis[0];
      hypo_niemunis_z = niemunis[1];
      if ( hypo_niemunis_nu<=-1. || hypo_niemunis_nu>=0.5 ) {
        pri( "Error: nu in group_materi_plasti_hypo_wolffersdorff_niemunis "
          "should be larger than -1 and smaller than 0.5." );
        exit(TN_EXIT_STATUS);
      }
    }
  }

    if(db_active_index( GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF, gr, VERSION_NORMAL )) hypo_wolfersdorff=1; 
    else if(db_active_index( GROUP_MATERI_PLASTI_HYPO_LOWANGLES, gr, VERSION_NORMAL )) hypo_lowangles=1;
    else if(db_active_index( GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO, gr, VERSION_NORMAL )) hypo_niemunis_visco=1;
    // the ISA extension exists only for the von Wolffersdorff law; with any
    // other law it would be ignored
  if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA, gr, VERSION_NORMAL ) &&
       !hypo_wolfersdorff ) {
    pri( "Error: group_materi_plasti_hypo_strain_isa is only available "
      "with group_materi_plasti_hypo_wolffersdorff." );
    exit(TN_EXIT_STATUS);
  }

  if ( hypo_wolfersdorff || hypo_lowangles || hypo_niemunis_visco || 
       db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN, gr, VERSION_NORMAL ) ) {

#if !HYPO_USE
    pri( "Error: HYPO_USE is not set to 1 in tnhypo.h" );
    pri( "Look in tochnog/src/makefile how to compile." );
    exit(TN_EXIT_STATUS);
#endif

    if ( formulation==TOTAL ) {
      pri( "Error: hypoplasticity not available for this group_materi_memory.");
      exit(TN_EXIT_STATUS);
    }

    if ( hypo_wolfersdorff || hypo_lowangles || hypo_niemunis_visco ) {

    length_lowangles = LENGTH_LOWANGLES;
    length_wolfersdorff = LENGTH_WOLFERSDORFF;
    length_intergranularstrain = LENGTH_INTERGRANULARSTRAIN;

    if( hypo_wolfersdorff) {
      db( GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF, gr, idum, data, length_wolfersdorff, 
        VERSION_NORMAL, GET_AND_CHECK );
      ndata[0] = length_wolfersdorff;
      hypo_type[0] = 0;
    }
    else if( hypo_lowangles) {
      db( GROUP_MATERI_PLASTI_HYPO_LOWANGLES, gr, idum, data, length_lowangles, 
        VERSION_NORMAL, GET_AND_CHECK );
      ndata[0] = length_lowangles;
      hypo_type[0] = 1;
    }
    else if ( hypo_niemunis_visco ) {
        // phi nu Dr Iv ee0 pe0 lambda betaR kappa (manual 6.720)
      long int length_visco = 9;
      db( GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO, gr, idum, data, length_visco,
        VERSION_NORMAL, GET_AND_CHECK );
      ndata[0] = length_visco;
      hypo_type[0] = 2;
      if ( data[0]<=0. || data[0]>=90. || data[1]<=-1. || data[2]<0. || data[3]<=0. || 
           data[5]<=0. || data[6]<=0. || data[7]<=0. || data[8]<=0. ) 
        db_error( GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO, gr );
        // manual: the b2 equation only holds for a non-negative right-hand
        // side, which limits phi and nu (the Professional uses b2 < 0)
      double sinphi = sin( data[0]*PIRAD/180. ),
        a = sqrt(3.)*( 3. - sinphi )/( 2.*sqrt(2.)*sinphi ),
        b2 = ( 1. + a*a/3. )*( 1. - 2.*data[1] )/( 1. + data[1] ) - 1.;
      if ( b2<0. ) {
        pri( "Error: phi and nu in group_materi_plasti_hypo_niemunis_visco "
          "give a negative b2 = (1+a^2/3)(1-2nu)/(1+nu)-1." );
        exit(TN_EXIT_STATUS);
      }
    }
    if ( materi_history_variables<4 ) {
      pri( "Error: materi_history_variables should be 4 for GROUP_MATERI_PLASTI_HYPO_WOLFERSDORFF" );
      exit(TN_EXIT_STATUS);
    }

    use_epi[0] = 0;
    epi_R[0] = epi_mr[0] = epi_mt[0] = epi_betar[0] = epi_chi[0] = 0.;
    if ( materi_strain_intergranular ) {
      // The record is variable-length (manual 6.715 6-value form R mR mT
      // beta_r chi theta; the Professional corpus omits theta -> 5
      // values). GET returns the stored length in
      // length_intergranularstrain; theta has no dedicated kernel slot
      // (the kernel evaluates the rho^theta term with chi), so the first
      // five values are all the consumer needs.
      db( GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN, gr, idum,
        hypo_intergranularstrain, length_intergranularstrain, 
        VERSION_NORMAL, GET );
      use_epi[0] = 1;
      epi_R[0] = hypo_intergranularstrain[0];
      epi_mr[0] = hypo_intergranularstrain[1];
      epi_mt[0] = hypo_intergranularstrain[2];
      epi_betar[0] = hypo_intergranularstrain[3];
      epi_chi[0] = hypo_intergranularstrain[4];
      if ( epi_R[0]<=0. ) {
        pri( "Error: R in GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN should be positive." );
        exit(TN_EXIT_STATUS);
      }
    }

      // group_materi_plasti_hypo_strain_isa chi_max Ca: ISA extension of the
      // intergranular strain (hypo.c hypo_isa_substep). The back strain c
      // and the accumulated strain are integration-point dofs.
    hypo_isa_on = 0;
    hypo_isa_rho = 0.;
    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA, gr,
        VERSION_NORMAL ) ) {
      double isa[2];
      long int isa_length = 2;
      if ( !materi_strain_intergranular || !materi_strain_isa_c ||
           !materi_strain_isa_eacc ) {
        pri( "Error: group_materi_plasti_hypo_strain_isa needs "
          "materi_strain_intergranular, materi_strain_isa_c and "
          "materi_strain_isa_eacc." );
        exit(TN_EXIT_STATUS);
      }
      db( GROUP_MATERI_PLASTI_HYPO_STRAIN_ISA, gr, idum, isa, isa_length,
        VERSION_NORMAL, GET );
      hypo_isa_on = 1;
      hypo_isa_chimax = isa[0];
      hypo_isa_ca = isa[1];
      for ( i=0; i<MDIM; i++ ) {
        for ( j=0; j<MDIM; j++ ) isa_c[i*MDIM+j] =
          old_unknowns[isac_indx+stress_indx(i,j)*nder];
      }
      isa_eacc = old_unknowns[isaeacc_indx];
      hypo_isa_c = isa_c;
      hypo_isa_eacc = &isa_eacc;
    }

    use_pres[0] = 0;
    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO, 
         gr, VERSION_NORMAL ) ) {
      db( GROUP_MATERI_PLASTI_HYPO_PRESSUREDEPENDENTVOIDRATIO, gr,
        &pressure_dependent_void_ratio, ddum, ldum, 
        VERSION_NORMAL, GET );
      if ( pressure_dependent_void_ratio==-YES ) use_pres[0] = 1;
    }
      // the pressure dependent correction uses the von Wolffersdorff data
    if ( hypo_niemunis_visco ) use_pres[0] = 0;

    cohesion[0] = 0.;
    db( GROUP_MATERI_PLASTI_HYPO_COHESION, gr, idum, cohesion, ldum, 
      VERSION_NORMAL, GET_IF_EXISTS );

      // data

    db( DTIME, 0, idum, dtime, ldum, VERSION_NEW, GET );
    db( TIME_CURRENT, 0, idum, time, ldum, VERSION_NORMAL, GET );

    nhis[0] = materi_history_variables;
    array_move( old_hisv, new_hisv, nhis[0] );
    array_move( rotated_old_sig, stress, MDIM*MDIM );

      // group_materi_plasti_hypo_niemunis_visco_ocr (manual 6.721), applied
      // by control_materi_plasti_hypo_niemunis_visco_ocr_apply -yes (6.148)
      // once, in the first timestep of that control index (measured on the
      // Professional 02-08-2026): pe = OCR pe+ of the current stress and
      // e0 = (1 + ee0) (pe/pe0)^-lambda - 1 in hyhis0
    if ( hypo_niemunis_visco && step_first_of_control ) {
      long int icontrol=0, ocr_apply=-NO;
      double ocr=0., peplus=0., pe=0.;
      db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
      db( CONTROL_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR_APPLY, icontrol,
        &ocr_apply, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
      if ( ocr_apply==-YES && db( GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR, 
          gr, idum, &ocr, ldum, VERSION_NORMAL, GET_IF_EXISTS ) ) {
        if ( ocr<=0. ) db_error( GROUP_MATERI_PLASTI_HYPO_NIEMUNIS_VISCO_OCR, gr );
        if ( !niemunis_visco_peplus( stress, data, &peplus ) ) {
          pe = ocr * peplus;
          new_hisv[0] = ( 1. + data[4] ) * pow( pe/data[5], -data[6] ) - 1.;
        }
      }
    }
    array_set( &Mmat[0], 0., MDIM*MDIM*MDIM*MDIM );

    softvar_nonloc[0]=softvar_nonl;
    find_local_sv[0]=0;
    if(find_local_softvar) {
    	find_local_sv[0]=1;
        long int length_nei=1+npointmax*ndim+npointmax+2;
        // NONLOCAL_ELEMENT_INFO is a length_nei record (database.cc and all
        // other users: elem.cc, nonloc.cc, top.cc). Slot length_nei-2 is the
        // "element used for nonlocal calculation" flag (top.cc resets it at
        // step end; nonloc.cc reads it as jelem_nonloc). The local buffer
        // must therefore hold the full record (heap, same pattern as the
        // other NONLOCAL_ELEMENT_INFO users).
        double *nonloc_info = get_new_dbl(length_nei);
        array_set(nonloc_info, 0., length_nei);
        db( NONLOCAL_ELEMENT_INFO, element, idum, nonloc_info, length_nei, VERSION_NORMAL, GET );		
	nonloc_info[1+npointmax*ndim+npointmax]=1.;
        db( NONLOCAL_ELEMENT_INFO, element, idum, nonloc_info, length_nei, VERSION_NORMAL, PUT );		
        delete[] nonloc_info;
    }
    options_nonlocal[0]=0;	
    if (scalar_dabs(options_nonlocal_softvar)>TINY) options_nonlocal[0]=1;

      // stress contribution by hypoplasticity
      
#if HYPO_USE
    hypo_( stress, Mmat, new_hisv, inc_ept, time, dtime,
      nhis, data, ndata, cohesion, epi_R, epi_mr, epi_mt, 
      epi_betar, epi_chi, old_epi, new_epi, use_pres, use_epi, hypo_type,
      softvar_nonloc, softvar_loc, find_local_sv, options_nonlocal);
#endif
    if(find_local_softvar) softvar_l=softvar_loc[0];
      // Post-processing slots of the hyhis layout (manual Professional
      // 4.23), as the Professional 02-08-2026 (AUDIT K14): von
      // Wolffersdorff hyhis2 = mobilized friction angle of the midpoint
      // stress of the last substep, hyhis3 = size sqrt(Mijkl Mijkl) of its
      // tangent (the kernel leaves the relative void ratio re there),
      // hyhis6 = density index (ec-e)/(ec-ed) at the end of the step; with intergranular strain hyhis7 =
      // rho = |delta|/R of the new intergranular strain, at most 1 like
      // the rho the kernel uses (its midpoint rule can leave |delta|
      // slightly above R; the ISA kernel writes its own rho). None of
      // them is read back by the kernel.
    if ( materi_plasti_hypo_history && nhis[0]>=8 && !find_local_softvar ) {
      if ( hypo_type[0]==0 ) {
          // hyhis6 = density index (ec-e)/(ec-ed) of the end-of-step
          // stress and void ratio, as the Professional hypo_law (decoded,
          // 02-08-2026): p3 = max(-tr T, 0), ec, ed = (ec0, ed0)
          // exp(-(p3/hs)^n), 0 when |ec-ed| < 1e-11, no clamp.
        double p3 = -( stress[0] + stress[4] + stress[8] ), f = 0., ec = 0., ed = 0.;
        if ( p3<0. ) p3 = 0.;
        f = exp( -pow( p3/data[1], data[2] ) );
        ec = data[3]*f;
        ed = data[4]*f;
        new_hisv[2] = hypo_post_phimob;
        new_hisv[3] = hypo_post_msize;
        new_hisv[6] = fabs(ec-ed)<1.e-11 ? 0. : ( ec - new_hisv[0] )/( ec - ed );
      }
      if ( use_epi[0] && !hypo_isa_on && new_epi!=NULL ) {
        double h2 = 0.;
        for ( i=0; i<MDIM*MDIM; i++ ) h2 += new_epi[i]*new_epi[i];
        new_hisv[7] = sqrt(h2)/epi_R[0];
        if ( new_hisv[7]>1. ) new_hisv[7] = 1.;
      }
    }
    if ( hypo_isa_on ) {
        // new ISA state into the integration-point unknowns (materi.cc
        // assembles it into the nodal dofs)
      for ( i=0; i<MDIM; i++ ) {
        for ( j=i; j<MDIM; j++ ) new_unknowns[isac_indx+stress_indx(i,j)*nder] =
          0.5*( isa_c[i*MDIM+j] + isa_c[j*MDIM+i] );
      }
      new_unknowns[isaeacc_indx] = isa_eacc;
      hypo_isa_on = 0;
    }

      // from fortran to c
    for ( i=0; i<MDIM; i++ ) {
       for ( j=0; j<MDIM; j++ ) {
          for ( k=0; k<MDIM; k++ ) {
             for ( l=0; l<MDIM; l++ ) {
                Chypo[l*MDIM*MDIM*MDIM+k*MDIM*MDIM+j*MDIM+i] = 
                   Mmat[i*MDIM*MDIM*MDIM+j*MDIM*MDIM+k*MDIM+l];
             }
          }
       }
    }
    array_add( new_sig, stress, new_sig, MDIM*MDIM );
    array_subtract( new_sig, rotated_old_sig, new_sig, MDIM*MDIM );

    }   /* end wolfersdorff / lowangles block */

  }   /* end hypoplasticity dispatch */

  if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN, gr, VERSION_NORMAL ) ||
       db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY, gr, VERSION_NORMAL ) ) {

      // Masin hypoplasticity.  The _clay route uses masin.c (HCEA); the
      // five-parameter basic route uses masin_basic.c (Mašín 2005 Appendix C).
      // ------------------------------------------------------------------
      // Conventions:
      //   tochnog stores 3x3 tensors row-major (sig[i*MDIM+j]); masin uses
      //   Voigt6 [11,22,33,12,13,23]. Compression negative in both.
      //   tochnog history hisv[] (materi_history_variables, >= 8):
      //     hisv[0..5] = intergranular strain delta (continuum -> Voigt)
      //     hisv[6]    = void ratio e
      //     hisv[7]    = sensitivity s
      //   masin statev[16] maps: [0..5]=delta, 6=e, 12=dtsub, 13=sensitivity.
      // ------------------------------------------------------------------
    long int mhis[8];
    double mstress[6], mdstran[6], mstatev[16], mddsdde[36], mprops[29];
    double ocr=0., e0=0., mdt=0.;
    int merror=0, mtesting=0, i2, j2;
    long int ocr_apply=-NO, hypo_masin_clay=0, hypo_masin_visco=0, diri=0, struct_active=0;
    long int hypo_masin_visco_jm=0;
      // basic law through hypo_ (see the kernel call below)
    long int masin_via_hypo=0;
    double masin_h=0., masin_M[MDIM*MDIM*MDIM*MDIM];

    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY, gr, VERSION_NORMAL ) )
      hypo_masin_clay = 1;
    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO, gr, VERSION_NORMAL ) )
      hypo_masin_visco = 1;
    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM, gr, VERSION_NORMAL ) )
      hypo_masin_visco_jm = 1;

    if ( materi_history_variables<8 ) {
      pri( "Error: materi_history_variables should be at least 8 for GROUP_MATERI_PLASTI_HYPO_MASIN(_CLAY)." );
      pri( "   hisv[0..5] = intergranular strain, hisv[6] = void ratio e, hisv[7] = sensitivity." );
      exit(TN_EXIT_STATUS);
    }

    if ( formulation==TOTAL ) {
      pri( "Error: hypoplasticity not available for this group_materi_memory.");
      exit(TN_EXIT_STATUS);
    }

      // material parameters.  The basic route receives r in props[5]; the
      // HCEA/clay route retains its raw umat_hcea.for layout.
      // group_materi_plasti_hypo_masin        = phi_c lambda* kappa* N r
      // group_materi_plasti_hypo_masin_clay   = phi_c lambda* kappa* N nu_pp
      //   -> props[0]=phi_c, props[2]=lambda*, props[3]=kappa*,
      //      props[4]=N, props[5]=r/nu_pp
      //   props[1]=p_t is kept 0 (no cohesion shift)
    for ( i=0; i<29; i++ ) mprops[i] = 0.;
    length_wolfersdorff = 5;
    {
      double mpar[5];
      if ( hypo_masin_clay )
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY, gr, idum, mpar, length_wolfersdorff, VERSION_NORMAL, GET_AND_CHECK );
      else
        db( GROUP_MATERI_PLASTI_HYPO_MASIN, gr, idum, mpar, length_wolfersdorff, VERSION_NORMAL, GET_AND_CHECK );
      mprops[0] = mpar[0];   // phi_c [deg]
      mprops[2] = mpar[1];   // lambda*
      mprops[3] = mpar[2];   // kappa*
      mprops[4] = mpar[3];   // N
      mprops[5] = mpar[4];   // r / nu_pp
    }
    mprops[1] = 0.;                       // p_t (shift due to cohesion)
    mprops[6] = 1.;                       // alpha_G (isotropic by default)
    mprops[9] = 1.;                       // s_f (1 => no structure effect)
    mprops[13] = 0.;                      // A_g (0 => intergranular strain off)
    mprops[17] = 3.;                      // vertical direction (z in 3D)
    mprops[22] = 0.;                      // ay (0 => 0.30 default in kernel)
    mprops[23] = 0.;                      // oc (0 => 2.0 default in kernel)

    if ( hypo_masin_clay ) {
        // advanced parameters: alpha_G alpha_f ay oc
      if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS, gr, VERSION_NORMAL ) ) {
        length_intergranularstrain = 4;
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_ADVANCED_PARAMETERS, gr, idum, &mprops[6], length_intergranularstrain, VERSION_NORMAL, GET_AND_CHECK );
          // mprops[6]=alpha_G, [20]=alpha_f, [22]=ay, [23]=oc
      }
        // direction diri: 0=1D(x), 1=2D(y), 2=3D(z) -> props[17]=diri+1
      if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION, gr, VERSION_NORMAL ) ) {
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_AVANCED_DIRECTION, gr, &diri, ddum, ldum, VERSION_NORMAL, GET_AND_CHECK );
        if ( diri>=0 && diri<=2 ) mprops[17] = diri + 1.;
      }
        // structure: k A s_f
      if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE, gr, VERSION_NORMAL ) ) {
        length_intergranularstrain = 3;
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE, gr, idum, &mprops[7], length_intergranularstrain, VERSION_NORMAL, GET_AND_CHECK );
        }
        if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_STRUCTURE, gr, VERSION_NORMAL ) )
          struct_active = 1;
    }
    else {
        // basic model: optional structure
      if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE, gr, VERSION_NORMAL ) ) {
        length_intergranularstrain = 3;
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE, gr, idum, &mprops[7], length_intergranularstrain, VERSION_NORMAL, GET_AND_CHECK );
          // mprops[7,8,9] = k, A, s_f
        }
        if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_MASIN_STRUCTURE, gr, VERSION_NORMAL ) )
          struct_active = 1;
    }
      // intergranular strain masin clay: R Ag ng mrat beta_r chi [theta]
      //   -> props[10]=R, [13]=A_g(G0), [14]=n_g, [15]=m_rat,
      //      [11]=beta_r, [12]=chi. theta has no direct slot (kernel uses chi).
    if ( db_active_index( GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY, gr, VERSION_NORMAL ) ) {
      double mgr[7];
      length_wolfersdorff = 7;
      db( GROUP_MATERI_PLASTI_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY, gr, idum, mgr, length_wolfersdorff, VERSION_NORMAL, GET_AND_CHECK );
      mprops[10] = mgr[0];   // R
      mprops[13] = mgr[1];   // A_g
      mprops[14] = mgr[2];   // n_g
      mprops[15] = mgr[3];   // m_rat
      mprops[11] = mgr[4];   // beta_r
      mprops[12] = mgr[5];   // chi
    }
      // intergranular strain on the basic law (Niemunis & Herle,
      // masin_basic.c mb_rate_igs): R mR mT beta_r chi [theta] ->
      // props[10..14], props[15] = 1 switches it on. The delta is the
      // epi dof (hyhis layout) or hisv[0..5] (legacy layout).
    long int masin_basic_igs = 0;
    if ( !hypo_masin_clay && !hypo_masin_visco && !hypo_masin_visco_jm &&
         db_active_index( GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN, gr, VERSION_NORMAL ) ) {
      double migs[LENGTH_INTERGRANULARSTRAIN];
      long int migs_length = LENGTH_INTERGRANULARSTRAIN;
      db( GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN, gr, idum, migs,
        migs_length, VERSION_NORMAL, GET );
      if ( migs[0]<=0. ) {
        pri( "Error: R in GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN should be positive." );
        exit(TN_EXIT_STATUS);
      }
      for ( i=0; i<5; i++ ) mprops[10+i] = migs[i];
      mprops[15] = 1.;
      masin_basic_igs = 1;
    }
      // initial void ratio / OCR: props[21] = e0, or OCR+10 if > 10.
      // History layout (manual Professional 4.23): with the
      // materi_plasti_hypo_history initia the 8 slots are hyhis0..7
      // (e, substep, mobilized friction, stiffness, structure s, OCR,
      // density index, intergranular rho); the legacy materi_history_
      // variables layout puts e at hisv[6] and the sensitivity at
      // hisv[7] (hisv[0..5] = intergranular strain delta).
    {
      long int e_slot = materi_plasti_hypo_history ? 0 : 6;
      long int s_slot = materi_plasti_hypo_history ? 4 : 7;
      e0 = new_hisv[e_slot];
      if ( e0>0.001 ) mprops[21] = e0;
      if ( hypo_masin_clay ) {
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR, gr, idum, &ocr, ldum, VERSION_NORMAL, GET_IF_EXISTS );
        // control_materi_plasti_hypo_masin_clay_ocr_apply (manual
        // 6.147): per-timestep switch indexed by ICONTROL; the OCR
        // record is APPLIED by default and -no at the current control
        // index turns it off.
        ocr_apply = -YES;
        if ( control_materi_gate_off( CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY ) )
          ocr_apply = -NO;
      }
      else {
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_OCR, gr, idum, &ocr, ldum, VERSION_NORMAL, GET_IF_EXISTS );
        ocr_apply = -YES;
        if ( control_materi_gate_off( CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY ) )
          ocr_apply = -NO;
      }
      if ( ocr_apply==-YES && ocr>0. ) mprops[21] = ocr + 10.;

      // visco parameters:
      //   _clay_visco (Dr Iv)     -> props[25]=Dr, props[26]=Iv  (Niemunis law)
      //   _clay_visco_jm (Dref)   -> props[21]=ocparam, [22]=beta_deg, [23]=ksi,
      //                              [24]=gama_deg, [25]=Dref (Jerman-Masin)
      //   e0/OCR goes to props[27] for the visco kernels.
      if ( hypo_masin_visco ) {
        double mvisco[2];
        length_wolfersdorff = 2;
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO, gr, idum, mvisco,
          length_wolfersdorff, VERSION_NORMAL, GET_AND_CHECK );
        mprops[25] = mvisco[0];   // Dr
        mprops[26] = mvisco[1];   // Iv
        mprops[27] = e0;
        if ( ocr_apply==-YES && ocr>0. ) mprops[27] = ocr + 10.;
      }
      if ( hypo_masin_visco_jm ) {
        double mvisco[5];
        length_wolfersdorff = 5;
        db( GROUP_MATERI_PLASTI_HYPO_MASIN_CLAY_VISCO_JM, gr, idum, mvisco,
          length_wolfersdorff, VERSION_NORMAL, GET_AND_CHECK );
        mprops[21] = mvisco[0];   // ocparam
        mprops[22] = mvisco[1];   // beta_deg
        mprops[23] = mvisco[2];   // ksi
        mprops[24] = mvisco[3];   // gama_deg
        mprops[25] = mvisco[4];   // Dref
        mprops[27] = e0;
        if ( ocr_apply==-YES && ocr>0. ) mprops[27] = ocr + 10.;
      }

      // strain increment: 3x3 (row-major) -> Voigt6
      mdstran[0] = inc_ept[0*MDIM+0];
      mdstran[1] = inc_ept[1*MDIM+1];
      mdstran[2] = inc_ept[2*MDIM+2];
      mdstran[3] = inc_ept[0*MDIM+1];
      mdstran[4] = inc_ept[0*MDIM+2];
      mdstran[5] = inc_ept[1*MDIM+2];
      // stress: 3x3 (row-major) -> Voigt6
      mstress[0] = rotated_old_sig[0*MDIM+0];
      mstress[1] = rotated_old_sig[1*MDIM+1];
      mstress[2] = rotated_old_sig[2*MDIM+2];
      mstress[3] = rotated_old_sig[0*MDIM+1];
      mstress[4] = rotated_old_sig[0*MDIM+2];
      mstress[5] = rotated_old_sig[1*MDIM+2];

      // history: hisv -> statev (layout of umat_hcea.for)
      // NOTE: the Fortran reference defines move_asv_hcea (which negates the
      // intergranular strain) but NEVER calls it in the integration path:
      // iniy_hcea copies asv -> y(6+i) directly. So no sign flip here.
      for ( i=0; i<16; i++ ) mstatev[i] = 0.;
      // intergranular strain delta for the masin kernels: statev[0..5]
      // (Voigt6). With the hyhis layout the delta lives in the epi dof
      // (materi_strain_intergranular), not in the history slots.
          if ( materi_plasti_hypo_history && materi_strain_intergranular ) {
            // hyhis layout (hyhis0..7 = e, substep, ..., structure, ...):
            // the delta lives in the epi dof (materi_strain_intergranular).
            if ( old_epi ) {
              mstatev[0] = old_epi[0*MDIM+0];
              mstatev[1] = old_epi[1*MDIM+1];
              mstatev[2] = old_epi[2*MDIM+2];
              mstatev[3] = old_epi[0*MDIM+1];
              mstatev[4] = old_epi[0*MDIM+2];
              mstatev[5] = old_epi[1*MDIM+2];
            }
          }
          else if ( materi_plasti_hypo_history ) {
            // hyhis layout without intergranular dofs: there is no delta
            // slot (hyhis0 is the void ratio, not delta[0]); intergranular
            // strains are off for these groups (A_g=0).
            for ( i=0; i<6; i++ ) mstatev[i] = 0.;
          }
          else {
            // legacy materi_history_variables layout: hisv[0..5] = delta,
            // hisv[6] = e, hisv[7] = sensitivity.
            for ( i=0; i<6; i++ ) mstatev[i] = old_hisv[i];
          }
          mstatev[6]  = old_hisv[e_slot];   // void ratio
          mstatev[7]  = 0.;                 // excess pore pressure
          mstatev[12] = 0.;                 // dtsub (suggested substep, recomputed)
          mstatev[13] = struct_active ? old_hisv[s_slot] : 0.;   // sensitivity / structure
          mstatev[15] = 0.;

      db( DTIME, 0, idum, &mdt, ldum, VERSION_NEW, GET );
      // The basic law with the hyhis layout is integrated by hypo_ as the
      // Professional 02-08-2026 does (hypo_law step doubling around the
      // rate law, per-step void ratio, intergranular strain once per step,
      // structure s per substep; hypo.c masin_basic_ln). The kernel then
      // only serves the post-processing tangent below. The legacy layout,
      // an unset void ratio and the HCEA / visco kernels keep masin*.c.
      // The HCEA clay law (alone, with its intergranular strain, its
      // visco record or its structure record) likewise (hypo.c ihypotype
      // 4, masin.c masin_clay_rate; structure: feature hypo-step-doubling
      // T10). The Jerman-Masin visco law keeps its kernel: the
      // Professional 02-08-2026 has no such record ("I do not know").
      // Clay visco with clay intergranular strain keeps the kernels too
      // (the Professional rejects that combination).
      long int masin_clay_igs = hypo_masin_clay && mprops[13]>0.5;
      if ( !hypo_masin_clay )
        masin_via_hypo = !hypo_masin_visco && !hypo_masin_visco_jm &&
          ( !masin_basic_igs || ( materi_strain_intergranular && old_epi && new_epi ) );
      else
        masin_via_hypo = !hypo_masin_visco_jm &&
          !( hypo_masin_visco && masin_clay_igs ) &&
          ( !masin_clay_igs || ( materi_strain_intergranular && old_epi && new_epi ) );
      if ( !materi_plasti_hypo_history || materi_history_variables<8 ||
           old_hisv[e_slot]<=0. ) masin_via_hypo = 0;
      // stress contribution by Masin hypoplasticity
      if ( masin_via_hypo ) {
        double hs[MDIM*MDIM], hdata[31], htime[1], hdtime[1], hcoh[1],
          hR[1], hmr[1], hmt[1], hbr[1], hchi[1], hsv_nl[1], hsv_l[1];
        long int hnhis[1], hndata[1], hpres[1], hepi[1], htype[1],
          hfind[1], hopt[1];
        hdata[0] = mprops[0]; hdata[1] = mprops[2]; hdata[2] = mprops[3];
        hdata[3] = mprops[4]; hdata[4] = mprops[5];
        hdata[5] = mprops[7]; hdata[6] = mprops[8]; hdata[7] = mprops[9];
        hdata[8] = struct_active ? 1. : 0.;
        hndata[0] = 9; hnhis[0] = materi_history_variables;
        hpres[0] = 0; htype[0] = 3; hfind[0] = 0; hopt[0] = 0;
        hsv_nl[0] = hsv_l[0] = 0.; hcoh[0] = 0.;
        hepi[0] = masin_basic_igs ? 1 : 0;
        hR[0] = mprops[10]; hmr[0] = mprops[11]; hmt[0] = mprops[12];
        hbr[0] = mprops[13]; hchi[0] = mprops[14];
        if ( hypo_masin_clay ) {
            // the masin_umat props (R at 10, beta_r at 11, chi at 12) and
            // the visco switch at 29, the structure switch at 30; m_R
            // and m_T come from get_tan
          for ( i=0; i<29; i++ ) hdata[i] = mprops[i];
          hdata[29] = hypo_masin_visco ? 1. : 0.;
          hdata[30] = struct_active ? 1. : 0.;
          hndata[0] = 31; htype[0] = 4;
          hepi[0] = masin_clay_igs ? 1 : 0;
          hR[0] = mprops[10]; hbr[0] = mprops[11]; hchi[0] = mprops[12];
          hmr[0] = hmt[0] = 0.;
        }
        hdtime[0] = mdt;
        db( TIME_CURRENT, 0, idum, htime, ldum, VERSION_NORMAL, GET );
        array_move( old_hisv, new_hisv, materi_history_variables );
        array_move( rotated_old_sig, hs, MDIM*MDIM );
        array_set( masin_M, 0., MDIM*MDIM*MDIM*MDIM );
        for ( i=0; i<36; i++ ) mddsdde[i] = 0.;
        hypo_isa_on = 0;
#if HYPO_USE
        hypo_( hs, masin_M, new_hisv, inc_ept, htime, hdtime, hnhis, hdata,
          hndata, hcoh, hR, hmr, hmt, hbr, hchi, old_epi, new_epi, hpres,
          hepi, htype, hsv_nl, hsv_l, hfind, hopt );
#endif
        masin_h = new_hisv[1];
          // back to the kernel layout for the shared code below
        mstress[0] = hs[0*MDIM+0]; mstress[1] = hs[1*MDIM+1];
        mstress[2] = hs[2*MDIM+2]; mstress[3] = hs[0*MDIM+1];
        mstress[4] = hs[0*MDIM+2]; mstress[5] = hs[1*MDIM+2];
        mstatev[6] = new_hisv[e_slot];
        if ( struct_active ) mstatev[13] = new_hisv[s_slot];
        if ( masin_basic_igs || masin_clay_igs ) {
          mstatev[0] = new_epi[0*MDIM+0]; mstatev[1] = new_epi[1*MDIM+1];
          mstatev[2] = new_epi[2*MDIM+2]; mstatev[3] = new_epi[0*MDIM+1];
          mstatev[4] = new_epi[0*MDIM+2]; mstatev[5] = new_epi[1*MDIM+2];
        }
      }
      else if ( hypo_masin_visco )
        masin_niemunis_visco_umat( mstress, mstatev, mddsdde, mdstran, mdt,
          mprops, 29, mtesting, &merror );
      else if ( hypo_masin_visco_jm )
        masin_visco_umat( mstress, mstatev, mddsdde, mdstran, mdt, mprops, 29,
          mtesting, &merror );
      else if ( !hypo_masin_clay )
        masin_basic_umat( mstress, mstatev, mddsdde, mdstran, mdt, mprops, 29,
          mtesting, &merror );
      else
        masin_umat( mstress, mstatev, mddsdde, mdstran, mdt, mprops, 29,
          mtesting, &merror );
      if ( merror==10 ) {
        pri( "Error: severe error in Masin hypoplasticity." );
        exit(TN_EXIT_STATUS);
      }

      // statev -> hisv (only e and s; the delta stays in the epi dof)
      new_hisv[e_slot] = mstatev[6];
      if ( hypo_minimum_void_ratio_on &&
           new_hisv[e_slot]<hypo_minimum_void_ratio )
        new_hisv[e_slot] = hypo_minimum_void_ratio;
          if ( struct_active )
            new_hisv[s_slot] = mstatev[13];
          // write the integrated intergranular strain delta back to the dof
          // the kernel input came from, so the (new-old)/dtime rate assembly
          // and the next increment see the evolved delta (previously the
          // kernel-returned delta was discarded and the epi dof stayed at its
          // initial value forever).
          if ( materi_plasti_hypo_history && materi_strain_intergranular ) {
            // hyhis layout: write the integrated delta back to the epi dof.
            if ( new_epi ) {
              new_epi[0*MDIM+0] = mstatev[0];
              new_epi[1*MDIM+1] = mstatev[1];
              new_epi[2*MDIM+2] = mstatev[2];
              new_epi[0*MDIM+1] = mstatev[3];
              new_epi[1*MDIM+0] = mstatev[3];
              new_epi[0*MDIM+2] = mstatev[4];
              new_epi[2*MDIM+0] = mstatev[4];
              new_epi[1*MDIM+2] = mstatev[5];
              new_epi[2*MDIM+1] = mstatev[5];
            }
          }
          else if ( !materi_plasti_hypo_history ) {
            // legacy layout: delta lives in hisv[0..5].
            for ( i=0; i<6; i++ ) new_hisv[i] = mstatev[i];
          }
          // Post-processing history slots of the hyhis layout (manual
          // Professional 4.23, K14a): hyhis1 substep size, hyhis2
          // mobilized friction angle, hyhis3 stiffness size
          // sqrt(Mijkl Mijkl), hyhis5 OCR, hyhis7 intergranular rho
          // (hyhis0 = e and hyhis4 = s are written above; hyhis6, the
          // density index, belongs to von Wolffersdorff). None of them is
          // read back by the kernels.
          if ( materi_plasti_hypo_history ) {
            if ( masin_via_hypo && hypo_masin_clay ) {
                // Through hypo_ (Professional 02-08-2026, hypo12-13): as
                // the basic law, phi_mob (calc_statev formula) and the
                // OCR p_e/p of the start stress of the last half step
                // (hypo_post_sigstart) with the new e, the stiffness the
                // size of the tangent M of that half step, rho of the new
                // intergranular strain (at most 1).
              double g[9], cI1=0., cI2=0., cI3=0., cx=0., csin2=0., h2=0.;
              for ( i=0; i<9; i++ ) g[i] = hypo_post_sigstart[i];
              cI1 = g[0] + g[4] + g[8];
              for ( i=0; i<9; i++ ) cI2 += g[i]*g[i];
              cI2 = 0.5*( cI2 - cI1*cI1 );
              cI3 = g[0]*( g[4]*g[8] - g[5]*g[7] ) - g[3]*( g[1]*g[8] - g[7]*g[2] ) +
                g[6]*( g[1]*g[5] - g[4]*g[2] );
              if ( cI3!=0. ) {
                cx = cI1*cI2/cI3;
                if ( 1.+cx!=0. ) csin2 = ( 9.+cx )/( 1.+cx );
              }
              if ( csin2<0. ) csin2 = 0.;
              if ( csin2>1. ) csin2 = 1.;
              new_hisv[1] = masin_h;
              new_hisv[2] = asin(sqrt(csin2))*180./PIRAD;
              new_hisv[3] = hypo_post_msize;
              new_hisv[5] = ( cI1<0. ) ?
                -exp( ( mprops[4] - log( 1.+mstatev[6] ) )/mprops[2] )/( cI1/3. ) : 0.;
                // with the structure record the OCR takes s (p_e of N +
                // lambda* ln s, as calc_statev; other/hypo12 with its
                // structure record, feature hypo-step-doubling T10)
              if ( struct_active && mstatev[13]>=1. ) new_hisv[5] *= mstatev[13];
              new_hisv[7] = 0.;
              if ( masin_clay_igs ) {
                for ( i=0; i<MDIM*MDIM; i++ ) h2 += new_epi[i]*new_epi[i];
                new_hisv[7] = sqrt(h2)/mprops[10];
                if ( new_hisv[7]>1. ) new_hisv[7] = 1.;
              }
            }
            else if ( hypo_masin_visco || hypo_masin_visco_jm || hypo_masin_clay ) {
                // HCEA kernels (masin.c calc_statev): statev 10 phi_mob,
                // 11 rho, 12 suggested substep (time), 14 OCR; ddsdde is
                // the hypoplastic L (m_R L with intergranular strains) in
                // the engineering-shear Voigt form: M_ij12 = D[ij][3].
              new_hisv[1] = mstatev[12];
              new_hisv[2] = mstatev[10];
                // hyhis3: the returned ddsdde is m_R L with intergranular
                // strain (the elastic stiffness of a reversal); the
                // Professional reports the tangent of the stress update
                // (hypo12 74297, m_R L 157632). Central differences of the
                // kernel update at the new state, columns per engineering
                // shear like ddsdde (no intergranular strain: = ddsdde,
                // hypo13 24308).
              {
                double hs[6], hv[16], hd[36], hdp[6], sp[6], sm[6], nd[36];
                const double heps = 1.e-8;
                int he=0, jj, ii, sg;
                for ( jj=0; jj<6; jj++ ) {
                  for ( sg=0; sg<2; sg++ ) {
                    for ( ii=0; ii<6; ii++ ) { hs[ii] = mstress[ii]; hdp[ii] = 0.; }
                    for ( ii=0; ii<16; ii++ ) hv[ii] = mstatev[ii];
                    hdp[jj] = sg ? -heps : heps;
                    if ( hypo_masin_visco )
                      masin_niemunis_visco_umat( hs, hv, hd, hdp, mdt, mprops, 29, mtesting, &he );
                    else if ( hypo_masin_visco_jm )
                      masin_visco_umat( hs, hv, hd, hdp, mdt, mprops, 29, mtesting, &he );
                    else
                      masin_umat( hs, hv, hd, hdp, mdt, mprops, 29, mtesting, &he );
                    for ( ii=0; ii<6; ii++ ) {
                      if ( sg ) sm[ii] = hs[ii];
                      else sp[ii] = hs[ii];
                    }
                  }
                  for ( ii=0; ii<6; ii++ ) nd[ii*6+jj] = ( sp[ii]-sm[ii] )/( 2.*heps );
                }
                new_hisv[3] = he==10 ? hypo_masin_stiffness_size( mddsdde, 1.0 ) :
                  hypo_masin_stiffness_size( nd, 1.0 );
              }
              new_hisv[5] = mstatev[14];
              new_hisv[7] = mstatev[11];
            }
            else {
                // basic Masin kernel (masin_basic.c): fixed Runge-Kutta
                // substeps, no post-processing statev. phi_mob as in
                // masin.c calc_statev (p_t = 0) on the new state; OCR =
                // p_e/p WITHOUT the structure factor s (the Professional
                // 02-08-2026: hypo8 1.31766 = p_e/p; with s it would be
                // 2.12; its HCEA clay law does include s, hypo12); the
                // stiffness from the kernel tangent at a zero strain
                // increment (central differences of the |D| term cancel:
                // L of the new state). Its shear columns are per tensorial
                // strain (both eps_12 and eps_21): M_ij12 = D[ij][3]/2.
                // Through hypo_ (Professional 02-08-2026, hypo7-9): phi_mob
                // and the OCR of the start stress of the last half step
                // (hypo_post_sigstart) with the new e, the stiffness the
                // size of the tangent of that half step (hypo_post_msize,
                // with the intergranular strain factors).
              double mI1=0., mI2=0., mI3=0., mx=0., msin2=0.;
              double mstress0[6], mstatev0[16], mddsdde0[36], mdstran0[6];
              double mpost[6];
              int merror0=0;
              for ( i=0; i<6; i++ ) mpost[i] = mstress[i];
              if ( masin_via_hypo ) {
                mpost[0] = hypo_post_sigstart[0]; mpost[1] = hypo_post_sigstart[4];
                mpost[2] = hypo_post_sigstart[8]; mpost[3] = hypo_post_sigstart[3];
                mpost[4] = hypo_post_sigstart[6]; mpost[5] = hypo_post_sigstart[7];
              }
              mI1 = mpost[0] + mpost[1] + mpost[2];
              mI2 = 0.5*( mpost[0]*mpost[0] + mpost[1]*mpost[1] +
                mpost[2]*mpost[2] + 2.*( mpost[3]*mpost[3] +
                mpost[4]*mpost[4] + mpost[5]*mpost[5] ) - mI1*mI1 );
              mI3 = mpost[0]*( mpost[1]*mpost[2] - mpost[5]*mpost[5] ) -
                mpost[3]*( mpost[3]*mpost[2] - mpost[5]*mpost[4] ) +
                mpost[4]*( mpost[3]*mpost[5] - mpost[4]*mpost[1] );
              if ( mI3!=0. ) {
                mx = mI1*mI2/mI3;
                if ( 1.+mx!=0. ) msin2 = ( 9.+mx )/( 1.+mx );
              }
              if ( msin2<0. ) msin2 = 0.;
              if ( msin2>1. ) msin2 = 1.;
              new_hisv[1] = masin_via_hypo ? masin_h : mdt/MASIN_BASIC_NSUB;
              new_hisv[2] = asin(sqrt(msin2))*180./PIRAD;
              new_hisv[5] = ( mI1<0. ) ? -
                exp( ( mprops[4] - log( 1.+mstatev[6] ) )/mprops[2] )/( mI1/3. ) : 0.;
              new_hisv[7] = 0.;
              if ( masin_basic_igs ) {
                  // rho = |delta|/R of the integrated delta (tensorial)
                double mh2 = mstatev[0]*mstatev[0] + mstatev[1]*mstatev[1] +
                  mstatev[2]*mstatev[2] + 2.*( mstatev[3]*mstatev[3] +
                  mstatev[4]*mstatev[4] + mstatev[5]*mstatev[5] );
                new_hisv[7] = sqrt(mh2)/mprops[10];
              }
              if ( masin_via_hypo ) new_hisv[3] = hypo_post_msize;
              else {
                for ( i=0; i<6; i++ ) {
                  mstress0[i] = mstress[i];
                  mdstran0[i] = 0.;
                }
                for ( i=0; i<16; i++ ) mstatev0[i] = mstatev[i];
                for ( i=0; i<36; i++ ) mddsdde0[i] = 0.;
                masin_basic_umat( mstress0, mstatev0, mddsdde0, mdstran0, mdt,
                  mprops, 29, mtesting, &merror0 );
                new_hisv[3] = merror0 ? 0. :
                  hypo_masin_stiffness_size( mddsdde0, 0.5 );
              }
            }
          }
    }

      // Voigt6 -> 3x3 (row-major), symmetric
    for ( i2=0; i2<3; i2++ )
      for ( j2=0; j2<3; j2++ ) {
        if      ( i2==0 && j2==0 ) stress[0] = mstress[0];
        else if ( i2==1 && j2==1 ) stress[4] = mstress[1];
        else if ( i2==2 && j2==2 ) stress[8] = mstress[2];
        else if ( (i2==0&&j2==1)||(i2==1&&j2==0) ) stress[i2*MDIM+j2] = mstress[3];
        else if ( (i2==0&&j2==2)||(i2==2&&j2==0) ) stress[i2*MDIM+j2] = mstress[4];
        else if ( (i2==1&&j2==2)||(i2==2&&j2==1) ) stress[i2*MDIM+j2] = mstress[5];
      }

      // tangent ddsdde (Voigt6) -> Chypo (3x3x3x3, row-major)
    {
      int vi[3][3];
      vi[0][0]=0; vi[1][1]=1; vi[2][2]=2;
      vi[0][1]=3; vi[1][0]=3; vi[0][2]=4; vi[2][0]=4; vi[1][2]=5; vi[2][1]=5;
      for ( i=0; i<MDIM; i++ )
        for ( j=0; j<MDIM; j++ )
          for ( k=0; k<MDIM; k++ )
            for ( l=0; l<MDIM; l++ )
              Chypo[i*MDIM*MDIM*MDIM + j*MDIM*MDIM + k*MDIM + l] =
                mddsdde[ vi[i][j]*6 + vi[k][l] ];
    }
      // hypo_ route: the tangent of its last substep (from fortran to c)
    if ( masin_via_hypo ) {
      for ( i=0; i<MDIM; i++ )
        for ( j=0; j<MDIM; j++ )
          for ( k=0; k<MDIM; k++ )
            for ( l=0; l<MDIM; l++ )
              Chypo[l*MDIM*MDIM*MDIM+k*MDIM*MDIM+j*MDIM+i] =
                masin_M[i*MDIM*MDIM*MDIM+j*MDIM*MDIM+k*MDIM+l];
    }

    array_add( new_sig, stress, new_sig, MDIM*MDIM );
    array_subtract( new_sig, rotated_old_sig, new_sig, MDIM*MDIM );



    (void)mhis;

    (void)mhis;
  }

  if ( db_active_index( GROUP_MATERI_PLASTI_SANISAND, gr, VERSION_NORMAL ) ) {

      // SANISAND (Dafalias & Manzari 2004), port of the reference UMAT.
      // ------------------------------------------------------------------
      // Conventions: SANISAND uses SOIL mechanics (compression positive),
      // tochnog uses Abaqus-like (tension positive). The kernel does its own
      // sign conversion (move_sig/move_eps negate), so we pass the raw
      // tensors. History: statev[0..35] is stored in hisv (36 slots).
      //   hisv[0..5]  = back stress alpha
      //   hisv[6]     = void ratio e
      //   hisv[7..12] = fabric tensor z
      //   hisv[14..19]= alpha at stress reversal
      //   hisv[28..33]= pore, p', q, cos3t, dtsub, nfev
      //   (the kernel reads/writes all 36 through the statev array)
      // ------------------------------------------------------------------
    double sstress[6], sstatev[36], sddsdde[36], sdstran[6], sprops[19];
    double mdt2=0.;
    int serror=0, stesting=0, i2b, j2b;

    if ( materi_history_variables<36 ) {
      pri( "Error: materi_history_variables should be at least 36 for GROUP_MATERI_PLASTI_SANISAND." );
      pri( "   hisv[0..5]=alpha, hisv[6]=e, hisv[7..12]=z, hisv[14..19]=alpha_sr." );
      exit(TN_EXIT_STATUS);
    }
    if ( formulation==TOTAL ) {
      pri( "Error: hypoplasticity not available for this group_materi_memory.");
      exit(TN_EXIT_STATUS);
    }

      // material parameters (19)
    for ( i=0; i<19; i++ ) sprops[i] = 0.;
    length_wolfersdorff = 19;
    db( GROUP_MATERI_PLASTI_SANISAND, gr, idum, sprops, length_wolfersdorff,
      VERSION_NORMAL, GET_AND_CHECK );

      // state: hisv -> statev (36)
    for ( i=0; i<36; i++ ) sstatev[i] = new_hisv[i];

      // stress/strain: pass raw tensors (kernel converts sign)
    sstress[0] = rotated_old_sig[0*MDIM+0];
    sstress[1] = rotated_old_sig[1*MDIM+1];
    sstress[2] = rotated_old_sig[2*MDIM+2];
    sstress[3] = rotated_old_sig[0*MDIM+1];
    sstress[4] = rotated_old_sig[0*MDIM+2];
    sstress[5] = rotated_old_sig[1*MDIM+2];
    sdstran[0] = inc_ept[0*MDIM+0];
    sdstran[1] = inc_ept[1*MDIM+1];
    sdstran[2] = inc_ept[2*MDIM+2];
    sdstran[3] = inc_ept[0*MDIM+1];
    sdstran[4] = inc_ept[0*MDIM+2];
    sdstran[5] = inc_ept[1*MDIM+2];

    db( DTIME, 0, idum, &mdt2, ldum, VERSION_NEW, GET );

    sanisand_umat( sstress, sstatev, sddsdde, sdstran, mdt2, sprops, 19,
      stesting, &serror );
    if ( serror==10 ) {
      pri( "Error: severe error in SANISAND." );
      exit(TN_EXIT_STATUS);
    }

      // statev -> hisv
    for ( i=0; i<36; i++ ) new_hisv[i] = sstatev[i];

      // stress: kernel returns Abaqus-convention (tension positive) stress
    stress[0*MDIM+0] = sstress[0];
    stress[1*MDIM+1] = sstress[1];
    stress[2*MDIM+2] = sstress[2];
    stress[0*MDIM+1] = sstress[3];  stress[1*MDIM+0] = sstress[3];
    stress[0*MDIM+2] = sstress[4];  stress[2*MDIM+0] = sstress[4];
    stress[1*MDIM+2] = sstress[5];  stress[2*MDIM+1] = sstress[5];

      // tangent: Voigt6 -> Chypo
    {
      int vi[3][3];
      vi[0][0]=0; vi[1][1]=1; vi[2][2]=2;
      vi[0][1]=3; vi[1][0]=3; vi[0][2]=4; vi[2][0]=4; vi[1][2]=5; vi[2][1]=5;
      for ( i=0; i<MDIM; i++ )
        for ( j=0; j<MDIM; j++ )
          for ( k=0; k<MDIM; k++ )
            for ( l=0; l<MDIM; l++ )
              Chypo[i*MDIM*MDIM*MDIM + j*MDIM*MDIM + k*MDIM + l] =
                sddsdde[ vi[i][j]*6 + vi[k][l] ];
    }

    array_add( new_sig, stress, new_sig, MDIM*MDIM );
    array_subtract( new_sig, rotated_old_sig, new_sig, MDIM*MDIM );

    (void)i2b; (void)j2b;
  }

}
