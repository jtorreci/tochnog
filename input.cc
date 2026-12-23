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
#include <fstream>
#include "tn_format.h"

#define MCHAR_WORDS 60
#define MSTRING 800
#define MDEFINE 200
#define MARITHMETIC 500
#define MLENGTH 10000

static_assert( MDEFINE == tn::InputState::define_count, "define capacity mismatch" );
static_assert( MARITHMETIC == tn::InputState::arithmetic_count, "arithmetic capacity mismatch" );
static_assert( MSTRING == tn::InputState::string_count, "string capacity mismatch" );

// Reads one whitespace-delimited word of at most MCHAR-1 characters into
// str (BACKLOG C56: a plain `in >> str` wrote past the MCHAR buffer for a
// longer word). Returns 0 at the end of the input, as `in >> str` did.
// A longer word is split: the rest stays in the stream and is read as the
// next word. That is harmless inside a comment (the parenthesis counting
// of input_skip_comment() sees every character), so a word that starts a
// comment (first character '(') or is read inside one (in_comment) may
// be long; any other over-long word is an input error.
static long int input_word( std::istream &in, char str[], long int in_comment )

{
  long int length=0;
  int c=0;

  if ( !(in >> std::setw(MCHAR) >> str) ) return 0;
  if ( in_comment || str[0]=='(' || in.eof() ) return 1;
  c = in.rdbuf()->sgetc();
  if ( c!=EOF && !isspace(c) ) {
    pri( "\nError in input file." );
    pri( "Word too long, it starts with ", str );
    length = MCHAR-1; pri( "maximum allowed length is ", length );
    tn::fatal(TN_EXIT_STATUS);
  }
  return 1;
}

// Reads the positive integer value of the initialization keyword name
// (mrange, mstring); compiled_max is the largest value the GNU buffers
// hold and constant names the constant to raise above it.
static long int input_initia_limit( const char *name, long int compiled_max,
  const char *constant )
{
  long int value=0;
  char str[MCHAR];
  if ( !input_word( cin, str, 0 ) || !string_isinteger( str ) ) {
    pri( "\nError in initialization part." );
    pri( "An integer value is expected after ", name );
    tn::fatal(TN_EXIT_STATUS);
  }
  value = atoi( str );
  if ( value<1 ) {
    pri( "\nError in initialization part." );
    pri( "The value should be larger than 0 for ", name );
    tn::fatal(TN_EXIT_STATUS);
  }
  if ( value>compiled_max ) {
    tn::out() << "\nError in initialization part: " << name << " " << value
         << " exceeds the compiled maximum " << compiled_max << ".\n";
    tn::out() << "Else, increase " << constant << " and recompile.\n";
    tn::fatal(TN_EXIT_STATUS);
  }
  return value;
}

// Index range length against mrange (Professional 02-08-2026: "Error:
// mrange exceeded."); only checked when mrange is specified, the
// compiled MRANGE limit is checked in range.cc.
static void input_mrange_check( long int length )
{
  auto &st = tn::current_run().input;
  auto &mrange_limit = st.mrange_limit;
  auto &mrange_given = st.mrange_given;
  if ( mrange_given && length>mrange_limit ) {
    pri( "\nError: mrange exceeded." );
    pri( "Increase it in the initialisation part." );
    tn::fatal(TN_EXIT_STATUS);
  }
}

void input( )

{
  auto &ini = tn::current_run().init;
  auto &st = tn::current_run().input;
  auto &using_define = st.using_define;
  auto &idefine = st.idefine;
  auto &ndefine = st.ndefine;
  auto &istring = st.istring;
  auto &define_nstring = st.define_nstring;
  auto &input_abaqus_switch_global = st.input_abaqus_switch_global;
  auto &define_words = st.define_words;
  auto &define_strings = st.define_strings;
  auto &using_arithmetic = st.using_arithmetic;
  auto &iarithmetic = st.iarithmetic;
  auto &narithmetic = st.narithmetic;
  auto &using_if = st.using_if;
  auto &arithmetic_values = st.arithmetic_values;
  auto &arithmetic_words = st.arithmetic_words;
  auto &saved_first_value = st.saved_first_value;
  auto &has_saved_first_value = st.has_saved_first_value;
  auto &mrange_limit = st.mrange_limit;
  auto &mrange_given = st.mrange_given;
  auto &mstring_limit = st.mstring_limit;
  auto &mstring_given = st.mstring_given;
  auto &mrange_run_limit = st.mrange_run_limit;
  long int in_value_range=0,
    i=0, j=0, n=0, iv=0, length=0, max=0, idat=0, itmp=0, idim=0,
    ready=0, d_is_set=0, index=0, range_length=0, last_data_value=0,
    unknown_indx=0, ninitia=0, istr=0, nstr=0,
    print_define=-NO, print_arithmetic=-NO,
    ldum=0, 
    *ival=NULL, *dof_label=NULL, *dof_type=NULL, 
    *dof_principal=NULL, *dof_scal_vec_mat=NULL, 
    *dof_amount=NULL, *initialization_values=NULL;
  double d=0., *dval=NULL;
  char str_total[MCHAR], str[MCHAR], str_tmp[MCHAR];
  long int mlength = MLENGTH;

  // C209 T5: index range buffers grow with the range (no MRANGE buffers)
  std::vector<long int> integer_range, range( 1, 0 );
  ival = get_new<long int>(MLENGTH);
  dof_label = get_new<long int>(DATA_ITEM_SIZE);
  dof_type = get_new<long int>(MUKNWN);
  dof_principal = get_new<long int>(MUKNWN);
  dof_scal_vec_mat = get_new<long int>(MUKNWN);
  dof_amount = get_new<long int>(MUKNWN);
  initialization_values = get_new<long int>(MUKNWN);
  dval = get_new<double>(MLENGTH);

  for ( idefine=0; idefine<MDEFINE; idefine++ ) {
    st.define_word_storage[idefine].reset( new char[MCHAR_WORDS] );
    define_words[idefine] = st.define_word_storage[idefine].get();
    define_strings[idefine].clear();
  }
  for ( iarithmetic=0; iarithmetic<MARITHMETIC; iarithmetic++ ) {
    st.arithmetic_word_storage[iarithmetic].reset( new char[MCHAR_WORDS] );
    arithmetic_words[iarithmetic] = st.arithmetic_word_storage[iarithmetic].get();
  }
  
  array_set( initialization_values, -EMPTY, DATA_ITEM_SIZE );
  array_set( dof_principal, -NO, MUKNWN );
  array_set( define_nstring, 0, MDEFINE );
  array_set( dof_amount, 0, MUKNWN );

  ofstream out( "tn.log", ios::app );
  out << "\n\nCalculation with data file " << ini.data_file << " starts.";
  out.close();

  if ( freopen( ini.data_file, "r", stdin ) == NULL ) {
    pri( "\nError: cannot open ", ini.data_file );
    tn::fatal(TN_EXIT_STATUS);
  }

    /* read initialization part */
  strcpy(str,"");
  while( strcmp(str,"end_initia") ) {
    ini.npuknwn += n; 
    ini.nuknwn = ini.npuknwn*ini.nder;
    if ( ini.npuknwn>MPUKNWN ) {
      pri( "\nError: MPUKNWN too small. Increase it in tochnog.h and recompile.\n" );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( ini.nuknwn>MUKNWN ) {
      pri( "\nError: MUKNWN too small. Increase it in tochnog.h and recompile.\n" );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( ini.nprinc>MPRINC ) {
      pri( "\nError: MPRINC too small. Increase it in tochnog.h and recompile.\n" );
      tn::fatal(TN_EXIT_STATUS);
    }
    unknown_indx += n * ini.nder;
    if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in initialization part." );
      tn::fatal(TN_EXIT_STATUS);
    }
    input_skip_comment( str ); if ( ini.echo ) tn::out() << str << " ";
    // Professional 2026 manual names of initialization records (4.14,
    // 4.28): normalised to the GNU name before it is stored, so every
    // check on the GNU name keeps working
    if ( !strcmp(str,"materi_history_variable") )
      strcpy( str, "materi_history_variables" );
    else if ( !strcmp(str,"materi_strain_energy") )
      strcpy( str, "materi_strainenergy" );
    ninitia++; 
    if ( ninitia>DATA_ITEM_SIZE ) {
      pri( "\nError in initialization part. DATA_ITEM_SIZE too small." );
      tn::fatal(TN_EXIT_STATUS);
    }
    strcpy(ini.initialization_names[ninitia-1],str);
    n = 0;
    if      ( !strcmp(str,"echo") ) {
      if ( ninitia!=1 ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( !input_word( cin, str_tmp, 0 ) ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      input_skip_comment( str_tmp );
      if ( !strcmp(str_tmp,"-yes") ) {
        ini.echo = 1;
        initialization_values[ninitia-1] = -YES;
        tn::out() << "echo -yes";
      }
      else {
        if ( strcmp(str_tmp,"-no") ) {
          pri( "\nError in initialization part." );
          tn::fatal(TN_EXIT_STATUS);
        }
        initialization_values[ninitia-1] = -NO;
      }
    }
    else if ( !strcmp(str,"number_of_space_dimensions") || !strcmp(str,"ndim")) {
      if ( ninitia!=2 ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( !(cin >> ini.ndim) ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( ini.echo ) tn::out() << ini.ndim;
      initialization_values[ninitia-1] = ini.ndim;
      if ( ini.ndim<=0 || ini.ndim>MDIM ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
    }
    else if ( !strcmp(str,"derivatives") ) {
      if ( ninitia!=3 ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      ini.derivatives = 1;
      ini.nder = 1 + ini.ndim + 1;
    }
    else if ( !strcmp(str,"beam_rotation") ) {
      ini.beam_rotation = 1;
      ini.rot_indx = unknown_indx;
      if ( ini.ndim==2 ) {
        n = 1;
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
      else {
        n = 3;
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
      array_set( &dof_type[ini.rot_indx], -BEAM_ROTATION, n*ini.nder );
      for ( idim=0; idim<n; idim++ ) {
        array_set( &dof_principal[ini.rot_indx+idim*ini.nder], ini.nprinc, ini.nder );
        ini.nprinc += 1;
      }
    }
    else if ( !strcmp(str,"condif_temperature") ) {
      ini.condif_temperature = 1;
      ini.temp_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.temp_indx], -CONDIF_TEMPERATURE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      array_set( &dof_principal[ini.temp_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }
    else if ( !strcmp(str,"groundflow_pressure") ) {
      ini.groundflow_pressure = 1;
      ini.pres_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.pres_indx], -GROUNDFLOW_PRESSURE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      array_set( &dof_principal[ini.pres_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }
    else if ( !strcmp(str,"groundflow_velocity") ) {
      ini.groundflow_velocity = 1;
      ini.gvel_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.gvel_indx], -GROUNDFLOW_VELOCITY, n*ini.nder );
      array_set( &dof_scal_vec_mat[ini.gvel_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"groundflow_saturation") ) {
      ini.groundflow_saturation = 1;
      ini.gsat_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.gsat_indx], -GROUNDFLOW_SATURATION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"groundflow_pressure_gradient") ) {
      // manual Professional 4.7: the gradient of the hydraulic pressure
      // head dh/dx dh/dy dh/dz is added to the node_dof records (names
      // pres_gradx..). The groundflow element (groundfl.cc) computes the
      // pressure gradient at the integration points; the dof is filled
      // there by recovery when declared.
      ini.groundflow_pressure_gradient = 1;
      ini.pres_grad_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.pres_grad_indx], -GROUNDFLOW_PRESSURE_GRADIENT,
        n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_damage") ) {
      ini.materi_damage = 1;
      ini.dam_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.dam_indx], -MATERI_DAMAGE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_density") ) {
      ini.materi_density = 1;
      ini.dens_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.dens_indx], -MATERI_DENSITY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_diffusion") ) {
      ini.materi_diffusion = 1;
      ini.diff_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.diff_indx], -MATERI_DIFFUSION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }             
    else if ( !strcmp(str,"materi_displacement") ) {
      ini.materi_displacement = 1;
      ini.dis_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.dis_indx], -MATERI_DISPLACEMENT, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_displacement_relative") ) {
      ini.materi_displacement_relative = 1;
      ini.dis_rel_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.dis_rel_indx], -MATERI_DISPLACEMENT_RELATIVE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_history_variables") ||
              !strcmp(str,"materi_plasti_diprisco_history") ||
              !strcmp(str,"materi_plasti_hypo_history") ||
              !strcmp(str,"materi_plasti_camclay_history") ||
              !strcmp(str,"materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history") ) {
      // all these names share the one hisv dof block: a second history
      // declaration would overwrite hisv_indx, so the bonded-soil Cam clay
      // history (manual Professional 4.21) is exclusive
      if ( ini.hisv_indx>=0 && ( ini.materi_plasti_gencam_bonded_history ||
           !strcmp(str,"materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history") ) ) {
        pri( "\nError: materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history"
             " cannot be combined with another history initialisation"
             " (materi_history_variables or materi_plasti_*_history)." );
        tn::fatal(TN_EXIT_STATUS);
      }
      // materi_plasti_diprisco_history (manual Professional 4.18) is
      // the per-model name of materi_history_variables: same mechanism,
      // same shared hisv dof (basenames hisv0..hisv(n-1)). The manual
      // prescribes n = 11 for group_materi_plasti_diprisco and n = 12
      // for group_materi_plasti_diprisco_density.
      //
      // materi_plasti_hypo_history (manual Professional 4.23) declares
      // EIGHT hypoplasticity history variables named hyhis0..hyhis7
      // (void ratio, substep size, mobilized friction angle, stiffness
      // measure, structure s, OCR, density index, intergranular rho).
      // It uses the same shared hisv dof mechanism but with the hyhis
      // basename so target/print names match the Professional.
      if ( !strcmp(str,"materi_plasti_diprisco_history") )
        ini.materi_plasti_diprisco_history = 1;
      if ( !strcmp(str,"materi_plasti_hypo_history") )
        ini.materi_plasti_hypo_history = 1;
      if ( !strcmp(str,"materi_plasti_camclay_history") )
        ini.materi_plasti_camclay_history = 1;
      if ( !strcmp(str,"materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history") ) {
        // manual Professional 4.21: two fixed history variables of the
        // bonded-soil Cam clay, gencamhis0 = p_s and gencamhis1 = p_m
        ini.materi_plasti_gencam_bonded_history = 1;
        ini.materi_history_variables = 2;
        if ( ini.echo ) tn::out() << ini.materi_history_variables;
        initialization_values[ninitia-1] = ini.materi_history_variables;
        ini.hisv_indx = unknown_indx;
        n = ini.materi_history_variables;
        array_set( &dof_type[ini.hisv_indx], -MATERI_PLASTI_GENCAM_BONDED_HISTORY,
          ini.materi_history_variables*ini.nder );
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
      else if ( ini.materi_plasti_camclay_history ) {
        // materi_plasti_camclay_history (manual Professional 4.16): the
        // history variables e0 (void ratio) and p0 (preconsolidation
        // pressure) of the camclay model are added to the node_dof
        // records with the basenames cchis0/cchis1. Two fixed history
        // variables; no number follows the keyword. The camclay law
        // (plasti.cc/stress.cc) reads them through the shared hisv
        // mechanism (hisv_indx = this dof, like the hypo hyhis dofs).
        ini.materi_plasti_camclay_history = 1;
        ini.materi_history_variables = 2;
        if ( ini.echo ) tn::out() << ini.materi_history_variables;
        initialization_values[ninitia-1] = ini.materi_history_variables;
        ini.hisv_indx = unknown_indx;
        n = ini.materi_history_variables;
        array_set( &dof_type[ini.hisv_indx], -MATERI_PLASTI_CAMCLAY_HISTORY,
          ini.materi_history_variables*ini.nder );
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
      else if ( ini.materi_plasti_hypo_history ) {
        // fixed 8 history variables, no number follows the keyword
        ini.materi_history_variables = 8;
        if ( ini.echo ) tn::out() << ini.materi_history_variables;
        initialization_values[ninitia-1] = ini.materi_history_variables;
        ini.hisv_indx = unknown_indx;
        n = ini.materi_history_variables;
        array_set( &dof_type[ini.hisv_indx], -MATERI_PLASTI_HYPO_HISTORY,
          ini.materi_history_variables*ini.nder );
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
      else {
        if ( !(cin >> ini.materi_history_variables) ) {
          pri( "\nError in initialization part." );
          tn::fatal(TN_EXIT_STATUS);
        }
        assert( ini.materi_history_variables>0 );
        if ( ini.echo ) tn::out() << ini.materi_history_variables;
        initialization_values[ninitia-1] = ini.materi_history_variables;
        ini.hisv_indx = unknown_indx;
        n = ini.materi_history_variables;
        array_set( &dof_type[ini.hisv_indx], -MATERI_HISTORY_VARIABLES,
          ini.materi_history_variables*ini.nder );
        array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      }
    }
    else if ( !strcmp(str,"materi_plasti_kappa_shear") ) {
      // manual Professional 4.25: the size of the shear part of the
      // plastic strain kappa_shear is added to the node_dof records.
      ini.materi_plasti_kappa_shear = 1;
      ini.kapsh_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.kapsh_indx], -MATERI_PLASTI_KAPPA_SHEAR, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_maxwell_stress") ) {
      if ( !(cin >> ini.materi_maxwell_stress) ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      assert( ini.materi_maxwell_stress>0 );
      assert( ini.materi_maxwell_stress<MMAXWELL );
      if ( ini.echo ) tn::out() << ini.materi_maxwell_stress;
      initialization_values[ninitia-1] = ini.materi_maxwell_stress;
      ini.mstres_indx = unknown_indx;
      n = 6 * ini.materi_maxwell_stress;
      array_set( &dof_type[ini.mstres_indx], -MATERI_MAXWELL_STRESS, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_f") ) {
      ini.materi_plasti_f = 1;
      ini.f_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.f_indx], -MATERI_PLASTI_F, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_f_nonlocal") ) {
      ini.materi_plasti_f_nonlocal = 1;
      ini.fn_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.fn_indx], -MATERI_PLASTI_F_NONLOCAL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_intergranular") ) {
      ini.materi_strain_intergranular = 1;
      ini.epi_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.epi_indx], 
        -MATERI_STRAIN_INTERGRANULAR, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_isa_c") ) {
      // ISA back strain c: six symmetric components (hypo.c ISA)
      ini.materi_strain_isa_c = 1;
      ini.isac_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[unknown_indx], -MATERI_STRAIN_ISA_C, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_isa_eacc") ) {
      // ISA accumulated strain eacc (hypo.c ISA)
      ini.materi_strain_isa_eacc = 1;
      ini.isaeacc_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[unknown_indx], -MATERI_STRAIN_ISA_EACC, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_incremental_substeps") ) {
      ini.materi_plasti_incremental_substeps = 1;
      ini.substeps_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.substeps_indx], -MATERI_PLASTI_INCREMENTAL_SUBSTEPS, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_kappa") ) {
      ini.materi_plasti_kappa = 1;
      ini.kap_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.kap_indx], -MATERI_PLASTI_KAPPA, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_cap1_history") ) {
      ini.materi_plasti_cap1_history = 1;
      ini.cap1_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.cap1_indx], -MATERI_PLASTI_CAP1_HISTORY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_hardsoil_history") ) {
      // manual Professional 4.22: the history variable abs(p) (maximum
      // pressure history) for the hardsoil model. Same concept as
      // materi_stress_pressure_history (4.50), but its own dof (C171:
      // with both records the Professional keeps two dofs, each with
      // its own consumer). The loading/unloading switch of
      // group_materi_elasti_hardsoil (E50 vs Eur) reads this dof
      // (old_unknowns[hshis_indx]).
      ini.materi_plasti_hardsoil_history = 1;
      ini.hshis_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.hshis_indx], -MATERI_PLASTI_HARDSOIL_HISTORY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_rho") ) {
      ini.materi_plasti_rho = 1;
      ini.rho_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.rho_indx], -MATERI_PLASTI_RHO, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_softvar_local") ) {
      ini.materi_plasti_softvar_local = 1;
      ini.svloc_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.svloc_indx], -MATERI_PLASTI_SOFTVAR_LOCAL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_softvar_nonlocal") ) {
      ini.materi_plasti_softvar_nonlocal = 1;
      ini.svnonloc_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.svnonloc_indx], -MATERI_PLASTI_SOFTVAR_NONLOCAL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_plasti_phimob") ) {
      // F5 T3 C3: mobilized friction angle (manual Professional 4.26)
      ini.materi_plasti_phimob = 1;
      ini.phimob_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.phimob_indx], -MATERI_PLASTI_PHIMOB, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strainenergy") ) {
      ini.materi_strainenergy = 1;
      ini.ener_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.ener_indx], -MATERI_STRAINENERGY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_elasti") ) {
      ini.materi_strain_elasti = 1;
      ini.epe_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.epe_indx], -MATERI_STRAIN_ELASTI, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti") ) {
      ini.materi_strain_plasti = 1;
      ini.epp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.epp_indx], -MATERI_STRAIN_PLASTI, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_hardsoil") ) {
      // manual Professional 4.40: the plastic strain specifically for
      // the hardsoil model, added to the node_dof records (same
      // 6-component layout as materi_strain_plasti, dedicated dof).
      // Filled like materi_strain_plasti: the dof integrates the
      // plastic strain increment (RHS in materi.cc).
      ini.materi_strain_plasti_hardsoil = 1;
      ini.hsepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.hsepp_indx], -MATERI_STRAIN_PLASTI_HARDSOIL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_cap") ) {
      // manual Professional 4.35: the plastic strain specifically for
      // cap models, added to the node_dof records. Same mechanism as
      // materi_strain_plasti_hardsoil: dedicated dof, filled with the
      // plastic strain increment (RHS in materi.cc, consolidated block).
      ini.materi_strain_plasti_cap = 1;
      ini.capepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.capepp_indx], -MATERI_STRAIN_PLASTI_CAP, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_compression") ) {
      // manual Professional 4.36: idem for the compression model.
      ini.materi_strain_plasti_compression = 1;
      ini.cepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.cepp_indx], -MATERI_STRAIN_PLASTI_COMPRESSION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_diprisco") ) {
      // manual Professional 4.37: idem for the di Prisco model.
      ini.materi_strain_plasti_diprisco = 1;
      ini.depp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.depp_indx], -MATERI_STRAIN_PLASTI_DIPRISCO, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_druckprag") ) {
      // manual Professional 4.39: idem for the drucker-prager model.
      ini.materi_strain_plasti_druckprag = 1;
      ini.dpepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.dpepp_indx], -MATERI_STRAIN_PLASTI_DRUCKPRAG, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils") ) {
      // manual Professional 4.38: idem for the bonded-soil Cam clay model
      ini.materi_strain_plasti_gencam_bonded = 1;
      ini.gencamepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.gencamepp_indx], -MATERI_STRAIN_PLASTI_GENCAM_BONDED, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_camclay") ) {
      // manual Professional 4.34: idem for the camclay model (F5 T2 V7).
      ini.materi_strain_plasti_camclay = 1;
      ini.camepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.camepp_indx], -MATERI_STRAIN_PLASTI_CAMCLAY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_mohr_coul") ) {
      // manual Professional 4.41: idem for the mohr-coulomb model (F5 T2 V7).
      ini.materi_strain_plasti_mohr_coul = 1;
      ini.mcepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.mcepp_indx], -MATERI_STRAIN_PLASTI_MOHR_COUL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_tension") ) {
      // manual Professional 4.42: idem for the tension model (F5 T2 V7).
      ini.materi_strain_plasti_tension = 1;
      ini.tnepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.tnepp_indx], -MATERI_STRAIN_PLASTI_TENSION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_plasti_vonmises") ) {
      // manual Professional 4.43: idem for the von Mises model (F5 T2 V7).
      ini.materi_strain_plasti_vonmises = 1;
      ini.vmepp_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.vmepp_indx], -MATERI_STRAIN_PLASTI_VONMISES, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_total_kappa") ) {
      // manual Professional 4.45: history maximum of a total strain
      // measure, added to the node_dof records (F5 T2 V7, materi.cc).
      ini.materi_strain_total_kappa = 1;
      ini.eptk_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.eptk_indx], -MATERI_STRAIN_TOTAL_KAPPA, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_total_compression_kappa") ) {
      // manual Professional 4.46: history maximum of a total strain
      // measure, added to the node_dof records (F5 T2 V7, materi.cc).
      ini.materi_strain_total_compression_kappa = 1;
      ini.eptkc_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.eptkc_indx], -MATERI_STRAIN_TOTAL_COMPRESSION_KAPPA, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_total_shear_kappa") ) {
      // manual Professional 4.47: history maximum of a total strain
      // measure, added to the node_dof records (F5 T2 V7, materi.cc).
      ini.materi_strain_total_shear_kappa = 1;
      ini.eptks_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.eptks_indx], -MATERI_STRAIN_TOTAL_SHEAR_KAPPA, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_total_tension_kappa") ) {
      // manual Professional 4.48: history maximum of a total strain
      // measure, added to the node_dof records (F5 T2 V7, materi.cc).
      ini.materi_strain_total_tension_kappa = 1;
      ini.eptkt_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.eptkt_indx], -MATERI_STRAIN_TOTAL_TENSION_KAPPA, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_strain_total") ) {
      ini.materi_strain_total = 1;
      ini.ept_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.ept_indx], -MATERI_STRAIN_TOTAL, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_stress") ) {
      ini.materi_stress = 1;
      ini.stres_indx = unknown_indx;
      n = 6;
      array_set( &dof_type[ini.stres_indx], -MATERI_STRESS, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -MATRIX, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_stress_pressure_history") ) {
      // manual Professional 4.50: the maximum of the absolute value of
      // the pressure over time is stored in the node_dof records (see
      // group_materi_elasti_stress_pressure_history_factor, manual 6.655).
      ini.materi_stress_pressure_history = 1;
      ini.sph_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.sph_indx], -MATERI_STRESS_PRESSURE_HISTORY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_acceleration") ) {
      // manual Professional 4.11: the accelerations are added to the
      // node_dof records. The GNU dynamics scheme solves velocities;
      // the acceleration dofs are derived records updated at the end of
      // each step as a = (v_new - v_old)/dt (parallel_new_dof_diagonal
      // in dof.cc). Prescribing -accx in bounda_dof imposes the
      // velocity bound v_new = v_old + a*dt (bounda.cc).
      ini.materi_acceleration = 1;
      ini.acc_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.acc_indx], -MATERI_ACCELERATION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_velocity") ) {
      ini.materi_velocity = 1;
      ini.vel_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.vel_indx], -MATERI_VELOCITY, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
      for ( idim=0; idim<ini.ndim; idim++ ) {
        array_set( &dof_principal[ini.vel_indx+idim*ini.nder], ini.nprinc, ini.nder );
        ini.nprinc += 1;
      }
    }
    else if ( !strcmp(str,"materi_velocity_integrated") ) {
      ini.materi_velocity_integrated = 1;
      ini.veli_indx = unknown_indx;
      n = ini.ndim;
      array_set( &dof_type[ini.veli_indx], -MATERI_VELOCITY_INTEGRATED, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_void_fraction") ) {
      ini.materi_void_fraction = 1;
      ini.void_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.void_indx], -MATERI_VOID_FRACTION, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"materi_work") ) {
      ini.materi_work = 1;
      ini.work_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.work_indx], -MATERI_WORK, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"maxwell_e") ) {
      ini.maxwell_e = 1;
      ini.maxe_indx = unknown_indx;
      n = MDIM;
      array_set( &dof_type[ini.maxe_indx], -MAXWELL_E, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
    }                      
    else if ( !strcmp(str,"maxwell_fe") ) {
      ini.maxwell_fe = 1;
      ini.maxfe_indx = unknown_indx;
      n = MDIM;
      array_set( &dof_type[ini.maxfe_indx], -MAXWELL_FE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
      array_set( &dof_principal[unknown_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }                      
    else if ( !strcmp(str,"maxwell_er") ) {
      ini.maxwell_er = 1;
      ini.maxer_indx = unknown_indx;
      n = MDIM;
      array_set( &dof_type[ini.maxer_indx], -MAXWELL_ER, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
      array_set( &dof_principal[unknown_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }                      
    else if ( !strcmp(str,"maxwell_ei") ) {
      ini.maxwell_ei = 1;
      ini.maxei_indx = unknown_indx;
      n = MDIM;
      array_set( &dof_type[ini.maxei_indx], -MAXWELL_EI, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -VECTOR, n*ini.nder );
      array_set( &dof_principal[unknown_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }                      
    else if ( !strcmp(str,"residue") ) {
      ini.residue = 1;
      ini.res_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.res_indx], -RESIDUE, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"wave_scalar") ) {
      ini.wave_scalar = 1;
      ini.scal_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.scal_indx], -WAVE_SCALAR, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
    }
    else if ( !strcmp(str,"wave_fscalar") ) {
      ini.wave_fscalar = 1;
      ini.fscal_indx = unknown_indx;
      n = 1;
      array_set( &dof_type[ini.fscal_indx], -WAVE_FSCALAR, n*ini.nder );
      array_set( &dof_scal_vec_mat[unknown_indx], -SCALAR, n*ini.nder );
      array_set( &dof_principal[ini.fscal_indx], ini.nprinc, n*ini.nder );
      ini.nprinc += n;
    }
    else if ( !strcmp(str,"mrange") ) {
      mrange_limit = input_initia_limit( "mrange", MRANGE,
        "MRANGE in tochnog.h" );
      mrange_given = 1;
      mrange_run_limit = mrange_limit;
      if ( ini.echo ) tn::out() << mrange_limit;
      initialization_values[ninitia-1] = mrange_limit;
    }
    else if ( !strcmp(str,"mstring") ) {
      mstring_limit = input_initia_limit( "mstring", MSTRING-1,
        "MSTRING in input.cc" );
      mstring_given = 1;
      if ( ini.echo ) tn::out() << mstring_limit;
      initialization_values[ninitia-1] = mstring_limit;
    }
    else if ( !strcmp(str,"number_of_integration_points") ) {
      if ( !(cin >> ini.npointmax) ) {
        pri( "\nError in initialization part." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( ini.echo ) tn::out() << ini.ndim;
    }
    else if ( strcmp(str,"end_initia") ) {
      pri( "\nError in initialization part." );
      tn::fatal(TN_EXIT_STATUS);
    }
    array_set( &dof_amount[unknown_indx], n, n*ini.nder );
    if ( ini.echo ) tn::out() << "\n";
  }
  ini.nuknwn = ini.npuknwn * ini.nder;
  if ( ini.ndim<0 || ini.ndim>MDIM ) {
    pri( "\nError: number_of_space_dimensions is not correct." );
    tn::fatal(TN_EXIT_STATUS);
  }

  db_initialize( dof_type, dof_label );
  tn::current_run().print.print_gid_error_db_ready = 1;
  db_put( INITIALIZATION_VALUES, 0, initialization_values, 
    ninitia );
  // ERROR-EXIT-PRINT (2026-12-19): the dof records the GiD print reads,
  // stored as soon as the initialisation part is known, so that a stop in
  // the data part writes the GiD error files; stored again (same values)
  // at the end of the input with the other dof records
  if ( ini.nuknwn>0 ) {
    db_put( DOF_AMOUNT, 0, dof_amount, ini.nuknwn );
    db_put( DOF_LABEL, 0, dof_label, ini.nuknwn );
    db_put( DOF_TYPE, 0, dof_type, ini.nuknwn );
    db_put( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ini.nuknwn );
  }

    /* check initialization part */
  if ( ini.residue ) 
    check_unknown( "derivatives", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_damage )  {
    check_unknown( "materi_strain_elasti", YES, CHECK_USAGE_AND_ERROR );
    check_unknown( "materi_stress", YES, CHECK_USAGE_AND_ERROR );
  }
  if ( ini.materi_displacement ) 
    check_unknown( "materi_velocity", YES, CHECK_USAGE_AND_ERROR );
  // F5 T2 V7: the total strain kappas are history maxima of the total
  // strain dof (materi.cc), which therefore needs to exist
  if ( ini.materi_strain_total_kappa || ini.materi_strain_total_compression_kappa ||
       ini.materi_strain_total_shear_kappa || ini.materi_strain_total_tension_kappa )
    check_unknown( "materi_strain_total", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_displacement_relative ) {
    check_unknown( "materi_displacement", YES, CHECK_USAGE_AND_ERROR );
    check_unknown( "materi_velocity", YES, CHECK_USAGE_AND_ERROR );
    check_unknown( "materi_velocity_integrated", YES, CHECK_USAGE_AND_ERROR );
  }
  if ( ini.materi_work ) {
    check_unknown( "materi_stress", YES, CHECK_USAGE_AND_ERROR );
    check_unknown( "materi_velocity", YES, CHECK_USAGE_AND_ERROR );
  }
  if ( ini.materi_plasti_f ) 
    check_unknown( "materi_stress", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_plasti_f_nonlocal ) 
    check_unknown( "materi_plasti_f", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.maxwell_er )
    check_unknown( "maxwell_ei", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.maxwell_ei )
    check_unknown( "maxwell_er", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.maxwell_e )
    check_unknown( "maxwell_fe", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.maxwell_fe )
    check_unknown( "maxwell_e", YES, CHECK_USAGE_AND_ERROR );   
  if ( ini.wave_fscalar ) 
    check_unknown( "wave_scalar", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.wave_scalar ) 
    check_unknown( "wave_fscalar", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_diffusion ) 
    check_unknown( "materi_density", NO, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_density ) 
    check_unknown( "materi_diffusion", NO, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_plasti_phimob )
    check_unknown( "materi_stress", YES, CHECK_USAGE_AND_ERROR );
  if ( ini.materi_strainenergy ) {
    check_unknown( "materi_stress", YES, CHECK_USAGE_AND_ERROR );
    check_unknown( "materi_strain_elasti", YES, CHECK_USAGE_AND_ERROR );
  }


    /* read data part */
  input_read_string( ini.echo, str, d, d_is_set );
  input_skip_comment( str );
  while ( strcmp(str,"end_data") ) {

      // data item name
    input_skip_comment( str );
    if ( ini.echo ) tn::out() << str << " ";
    idat = db_number( str );
    if ( idat<0 ) {
      pri( "\nError in data part." );
      pri( "I do not know ", str );
      tn::fatal(TN_EXIT_STATUS);
    }

    // data_ignore (manual Professional 6.401): skip every record with
    // the listed item name. The record loop condition re-tests str, so
    // after consuming the ignored values 'continue' processes the next
    // keyword and "end_data" exits the loop naturally.
    if ( db_active_index( DATA_IGNORE, 0, VERSION_NORMAL ) ) {
      long int iign=0, max_ign=0, ign_item=0, skipping=0, ldum2=0;
      db_max_index( DATA_IGNORE, max_ign, VERSION_NORMAL, GET );
      for ( iign=0; iign<=max_ign; iign++ ) {
        if ( db_active_index( DATA_IGNORE, iign, VERSION_NORMAL ) ) {
          ign_item = -1;
          db_get( DATA_IGNORE, iign, &ign_item, ldum2 );
          if ( ign_item==-idat || ign_item==idat ) skipping = 1;
        }
      }
      if ( skipping ) {
        if ( ini.echo ) tn::out() << "\n";
        while ( strcmp(str,"end_data") ) {
          input_read_string( ini.echo, str, d, d_is_set );
          input_skip_comment( str );
          if ( d_is_set ) continue;
          if ( db_number(str)>=0 || !strcmp(str,"end_data") ) break;
        }
        continue;
      }
    }

    // import an abaqus mesh (generates tochnog_abaqus.dat)
    if ( idat==INPUT_ABAQUS ) {
      long int input_abaqus_switch=0;
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      if ( ini.echo ) tn::out() << " " << str << " ";
      if ( str[0]=='-' ) {
        itmp = db_number( &str[1] );
        if ( itmp<0 ) {
          pri( "\nError in data part." );
          pri( "I do not know ", str );
          tn::fatal(TN_EXIT_STATUS);
        }
        input_abaqus_switch = -itmp;
      }
      input_abaqus_switch_global = input_abaqus_switch;
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      continue;
    }

    // after all input_abaqus_* sub-options, generate tochnog_abaqus.dat
    if ( idat==INPUT_ABAQUS_CONTINUE ) {
      long int input_abaqus_continue=0;
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      if ( ini.echo ) tn::out() << " " << str << " ";
      if ( str[0]=='-' ) {
        itmp = db_number( &str[1] );
        if ( itmp<0 ) {
          pri( "\nError in data part." );
          pri( "I do not know ", str );
          tn::fatal(TN_EXIT_STATUS);
        }
        input_abaqus_continue = -itmp;
      }
      if ( input_abaqus_switch_global==-YES && input_abaqus_continue==-YES )
        input_abaqus_read();
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      continue;
    }

    // import a feflow mesh
    if ( idat==INPUT_FEFLOW_MESH ) {
      long int input_feflow_switch=0;
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      if ( ini.echo ) tn::out() << " " << str << " ";
      if ( str[0]=='-' ) {
        itmp = db_number( &str[1] );
        if ( itmp<0 ) {
          pri( "\nError in data part." );
          pri( "I do not know ", str );
          tn::fatal(TN_EXIT_STATUS);
        }
        input_feflow_switch = -itmp;
      }
      if ( input_feflow_switch==-YES ) input_feflow_read();
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      continue;
    }

    // import a gmsh mesh
    if ( idat==INPUT_GMSH ) {
      long int input_gmsh_switch=0;
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      if ( ini.echo ) tn::out() << " " << str << " ";
      if ( str[0]=='-' ) {
        itmp = db_number( &str[1] );
        if ( itmp<0 ) {
          pri( "\nError in data part." );
          pri( "I do not know ", str );
          tn::fatal(TN_EXIT_STATUS);
        }
        input_gmsh_switch = -itmp;
      }
      if ( input_gmsh_switch==-YES ) input_gmsh_read();
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment( str );
      continue;
    }

    // include: handled inside input_read_string (C129)

    check( idat, CHECK_USAGE_AND_ERROR );

      // index
    if ( db_no_index(idat ) )
      range.assign( 1, 0 );
    else {
      input_read_string( ini.echo, str, d, d_is_set );
      input_skip_comment(str);
      if ( ini.echo ) tn::out() << " " << str << " ";
      if ( !strcmp(str,"-ra") ) {
         range_scan( ini.echo, d, d_is_set, range, range_length );
         // the words of the range with its two -ra markers (Professional
         // 02-08-2026: a 3-entry index range needs mrange 5)
         input_mrange_check( range_length );
      }
      else {
        if ( !string_isinteger(str) ) {
          // Professional spelling "axisymmetric -yes/-no" WITHOUT an
          // index (manual 6.17: the switch makes the whole calculation
          // axi-symmetrical; a per-group group_axisymmetric overrules
          // it). The GNU data model is per-group: the switch is stored
          // on group 0 (the default group of the elements). The -yes/-no
          // token becomes the first data value of the record.
          if ( idat==GROUP_AXISYMMETRIC && str[0]=='-' ) {
            strcpy( saved_first_value, str );
            has_saved_first_value = 1;
            range.assign( 1, 0 );
          }
          else {
            pri( "\nError in data part." );
            pri( "Illegal index ", str );
            tn::fatal(TN_EXIT_STATUS);
          }
        }
        else
          range.assign( 1, atoi(str) );
      }
    }


      // data item values
    length = last_data_value = istr = nstr = in_value_range = 0;
    for ( iv=0; !last_data_value; iv++ ) {
      if ( istr>=nstr ) {
        if ( has_saved_first_value && iv==0 ) {
          // re-inject the index-position token (axisymmetric -yes/-no)
          strcpy( str_total, saved_first_value );
          has_saved_first_value = 0;
        }
        else
          input_read_string( ini.echo, str_total, d, d_is_set );
        istr = 0;
        nstr = strlen(str_total);
      }
      ready = 0;
      while ( !ready ) {
        for ( j=0, i=istr; !ready; i++ ) {
          if ( str_total[i]==',' )
            ready = 1;
          else {
            str[j] = str_total[i];
            str[j+1] = '\0';
          }
          istr = i+1;
          j++;
          if ( istr==nstr ) ready = 1;
        }
      }
      if ( !d_is_set ) input_skip_comment( str );
      if      ( db_fixed_length(idat) ) {
        last_data_value = ( iv==(db_data_length(idat)) );
      }
      else if ( !strcmp(str,"end_data") )
        last_data_value = 1;
      else if ( !strcmp(str,"start_if") || !strcmp(str,"start_if_not") ||
                !strcmp(str,"end_if") || !strcmp(str,"end_if_not") )
        last_data_value = 1;
      else if ( !d_is_set ) 
       last_data_value = ( db_number(str)>=0 );
      if ( !last_data_value ) {
        if ( ini.echo ) {
          if ( d_is_set ) tn::out() << " " << d << " ";
          else tn::out() << " " << str << " ";
        }
        if ( idat==POST_CALCUL_LABEL ) {
            // post_calcul_label (manual Professional 6.904) is an output
            // record (print_db.cc writes the item names of post_calcul):
            // its names are read and ignored, so a database file holding
            // the record can be read back
          ival[iv] = 0;
        }
        else if ( db_type(idat)==INTEGER ) {
          if ( !d_is_set && str[0]=='-' &&
               idat==CONTROL_MESH_EXTRUDE_ELEMENT_GROUP_NEW &&
               str[1]!='\0' && string_isinteger( &str[1] ) ) {
            // manual Professional 6.184: a negative new element group
            // drops the extruded elements (other/extrude1: 1 1 -1)
            ival[iv] = -atoi( &str[1] );
          }
          else if ( str[0]=='-' ) {
            itmp = db_number( &str[1] );
            if ( itmp<0 && idat==GROUP_ELEMENT_SELECTIVE_REDUCED_INTEGRATION &&
                 !strcmp(str,"-both") ) {
              // C80.2 (2026-10-16): the C80.1 value -both (shear terms
              // and volumetric part at the centroid point) was removed
              // (never better than -volumetric, too soft in coarse
              // bending).
              pri( "\nError in data part." );
              pri( "group_element_selective_reduced_integration -both was "
                "removed; use -lambda (elastic, bending-dominated) or "
                "-volumetric (general) instead." );
              tn::fatal(TN_EXIT_STATUS);
            }
            // a post_calcul item name (-va0_sig) as the item of a
            // target_item / control_print_node (C139, = Professional)
            long int calcul_code = -1;
            if ( itmp<0 && ( idat==TARGET_ITEM || idat==CONTROL_PRINT_NODE ) &&
                 iv>0 )
              calcul_code = db_calcul_name_code( &str[1] );
            if ( calcul_code>=0 )
              ival[iv] = -calcul_code;
            else {
              if ( itmp<0 ) {
                pri( "\nError in data part." );
                pri( "I do not know ", str );
                tn::fatal(TN_EXIT_STATUS);
              }
              check( itmp, CHECK_USAGE_AND_ERROR );
              ival[iv] = -itmp;
            }
            if ( calcul_code<0 && itmp==RA ) {
              // mrange of a value range: checked on its EXPANDED length
              // when it is used (range_expand, C95), as the Professional
              // 02-08-2026 does (-from 4 -to 8 -step 4 passes mrange 2; a
              // geometry_set range is not checked)
              in_value_range = !in_value_range;
            }
          }
          else {
            if ( d_is_set )
              ival[iv] = (long int) d;
            else {
                // a number in a value range -ra ... -ra must be an
                // integer (Professional: 9.0 is rejected; F4 T6f)
              if ( ( in_value_range && !string_isinteger(str) ) ||
                   ( !string_isinteger(str) && !string_isdouble(str) ) ) {
                pri( "\n\nError in data part." );
                pri( "Problem reading ", db_name(idat) );
                pri( "I don't know what to do with ", str );
                if ( db_fixed_length(idat) )
                  pri( "Number of data values expected ", db_data_length(idat) );
                tn::fatal(TN_EXIT_STATUS);
              }
              ival[iv] = atoi(str);
            }
          }
        }
        else if ( db_type(idat)==DOUBLE_PRECISION ) {
          if ( d_is_set )
            dval[iv] = d;
          else {
            if ( !string_isdouble(str) ) {
              // force_element_edge_water (manual Professional 6.489):
              // the Professional record is a pure switch
              // (force_edge_water index -yes). A DOUBLE record cannot
              // hold the token through the generic path: store the
              // negative YES/NO enum as the single value, the layout
              // discriminator used by area() (legacy GNU: rho g dirs).
              if ( idat==FORCE_ELEMENT_EDGE_WATER && str[0]=='-' ) {
                long int swit_word = db_number( &str[1] );
                if ( swit_word==YES || swit_word==NO ) {
                  dval[iv] = -(double)swit_word;
                }
                else {
                  pri( "\n\nError in data part." );
                  pri( "Problem reading ", db_name(idat) );
                  pri( "I don't know what to do with ", str );
                  tn::fatal(TN_EXIT_STATUS);
                }
              }
              else {
                pri( "\n\nError in data part." );
                pri( "Problem reading ", db_name(idat) );
                pri( "I don't know what to do with ", str );
                if ( db_fixed_length(idat) )
                  pri( "Number of data values expected ", db_data_length(idat) );
                tn::fatal(TN_EXIT_STATUS);
              }
            }
            else
              dval[iv] = atof(str);
          }
        }
        length = iv + 1;
        if ( length>mlength-1 ) {
          // C129: grow the record buffers (a bounda_time table may hold
          // any number of values, as in the Professional)
          long int new_mlength = 2*mlength;
          long int *new_ival = get_new<long int>( new_mlength );
          double *new_dval = get_new<double>( new_mlength );
          array_move( ival, new_ival, mlength );
          array_move( dval, new_dval, mlength );
          delete[] ival; delete[] dval;
          ival = new_ival; dval = new_dval;
          mlength = new_mlength;
        }
      }
    }
    if ( ini.echo ) tn::out() << "\n";

      // post_element_force (manual Professional 6.927, C84): the record
      // length depends on the space dimensions, 3D 12 values, 2D 6
      // (dir_normal_x dir_normal_y dir_shear0_x dir_shear0_y middle_x
      // middle_y), 1D 2 (dir_normal_x middle_x); the Professional
      // 02-08-2026 rejects any other count in the data part
    if ( idat==POST_ELEMENT_FORCE ) {
      long int pef_expected = ( ini.ndim==3 ? 12 : ( ini.ndim==2 ? 6 : 2 ) );
      if ( length!=pef_expected ) {
        pri( "\n\nError in data part." );
        pri( "Problem reading ", db_name(idat) );
        pri( "Number of data values expected ", pef_expected );
        pri( "Number of data values found ", length );
        tn::fatal(TN_EXIT_STATUS);
      }
    }

      // store
    if ( range[0]==-RA ) {
      range_expand( range.data(), integer_range, ldum, range_length );
      input_mrange_check( range_length );
    }
    db_max_index( idat, max, VERSION_NORMAL, GET );
    if ( idat==NODE_DOF ) {
    }
      // post_calcul_label is not stored (output record, see above)
    for ( i=0, ready=(idat==POST_CALCUL_LABEL); !ready; i++) {
      if ( range[0]==-RA ) 
        index = integer_range[i];
      else 
        index = range[0];
      if ( db_active_index(idat,index,VERSION_NORMAL) ) db_error( idat, index );
      db( idat, index, ival, dval, length, VERSION_NORMAL, PUT );
      if ( range[0]==-RA ) 
        ready = ( (i+1)==range_length );
      else 
        ready = 1;
    }
  }
  if ( ini.echo ) tn::out() << "end_data" << "\n\n";

  // groundflow_phreatic_only -yes: drop the groundflow data of the groups
  // without a multiple phreatic level, before the calculation starts.
  groundflow_phreatic_only_apply();

  // strain_volume_*: table checks and initial volumes of the sets.
  strain_volume_setup();

  // check that elements do not have duplicate nodes (check_element_node)
  {
    long int check_element_node_switch=-YES;
    db_get_if_exists( CHECK_ELEMENT_NODE, 0, &check_element_node_switch, ldum );
    check_element_node( check_element_node_switch );
  }

  // -updated_linear with materi_displacement: warning (F3-ULDISP, class A)
  check_updated_linear_displacement();
  check_bounda_time_until_value();
  check_elasti_poisson();

  if ( using_define ) {
    pri( "\n\nError: start_define not closed." );
    tn::fatal(TN_EXIT_STATUS);
  }
  if ( using_arithmetic ) {
    pri( "\n\nError: start_arithmetic not closed." );
    tn::fatal(TN_EXIT_STATUS);
  }
  if ( using_if ) {
    pri( "\n\nError: start_if not closed." );
    tn::fatal(TN_EXIT_STATUS);
  }

  // the records given in the input: candidates for the 3D input of a
  // control_mesh_rotate sweep (rotate3d.cc)
  rotate3d_mark_input();

  if ( ini.nuknwn>0 ) {
    db_put( DOF_AMOUNT, 0, dof_amount, ini.nuknwn );
    db_put( DOF_LABEL, 0, dof_label, ini.nuknwn );
    db_put( DOF_TYPE, 0, dof_type, ini.nuknwn );
    db_put( DOF_SCAL_VEC_MAT, 0, dof_scal_vec_mat, ini.nuknwn );
    db_put( DOF_PRINCIPAL, 0, dof_principal, ini.nuknwn );
    // dof_element_dof (manual Professional 6.409, print only): -yes for the
    // dofs an element remembers in its integration points by default
    // (non-continuous field: the element_intpnt_dof restore set of elem.cc,
    // integration-point states of the constitutive update), -no for the
    // continuous fields (principal dofs, displacement and every dof that
    // elem.cc interpolates from the nodes). The record shows the default
    // classification; global_element_dof_apply -no does not change it (as
    // the Professional 02-08-2026, probes f5/v5b a_no).
    long int *dof_element_dof = get_new<long int>( ini.nuknwn );
    for ( long int iu=0; iu<ini.nuknwn; iu++ ) {
      long int t = -dof_type[iu];
      dof_element_dof[iu] = ( t==MATERI_STRESS || t==MATERI_STRAIN_ELASTI ||
        t==MATERI_STRAIN_PLASTI || t==MATERI_STRAIN_TOTAL ||
        t==MATERI_STRAIN_INTERGRANULAR || t==MATERI_HISTORY_VARIABLES ||
        t==MATERI_STRAIN_ISA_C || t==MATERI_STRAIN_ISA_EACC ||
        t==MATERI_PLASTI_CAMCLAY_HISTORY || t==MATERI_PLASTI_HYPO_HISTORY ||
        t==MATERI_PLASTI_GENCAM_BONDED_HISTORY ||
        t==MATERI_PLASTI_KAPPA || t==MATERI_PLASTI_KAPPA_SHEAR ||
        t==MATERI_PLASTI_CAP1_HISTORY || t==MATERI_DAMAGE ||
        t==MATERI_PLASTI_HARDSOIL_HISTORY ||
        t==MATERI_PLASTI_RHO || t==MATERI_MAXWELL_STRESS ||
        t==MATERI_PLASTI_SOFTVAR_LOCAL || t==MATERI_PLASTI_SOFTVAR_NONLOCAL ||
        // f and work: integration-point states since DOF-ELEMENT-DOF-SET
        // (2026-11-25, = Professional probes g_w, g_f)
        t==MATERI_PLASTI_F || t==MATERI_WORK ) ?
        -YES : -NO;
    }
    db_put( DOF_ELEMENT_DOF, 0, dof_element_dof, ini.nuknwn );
    delete[] dof_element_dof;
  }

  db_get_if_exists( PRINT_ARITHMETIC, 0, &print_arithmetic, ldum );
  if ( print_arithmetic==-YES && narithmetic>0 ) {
    tn::out() << "\nArithmetic:\n";
    for ( iarithmetic=0; iarithmetic<narithmetic; iarithmetic++ ) {
      tn::out() << arithmetic_words[iarithmetic] << " ";
      tn::out() << arithmetic_values[iarithmetic] << "\n";
    }
    tn::out() << "\n";
  }

  db_get_if_exists( PRINT_DEFINE, 0, &print_define, ldum );
  if ( print_define==-YES && ndefine>0 ) {
    tn::out() << "\nDefine:\n";
    for ( idefine=0; idefine<ndefine; idefine++ ) {
      tn::out() << define_words[idefine] << " ";
      for ( istring=0; istring<define_nstring[idefine]; istring++ ) {
        tn::out() << define_strings[idefine][istring] << " ";
      }
      tn::out() << "\n";
    }
    tn::out() << "\n";
  }

  input_check_required();

    // de-allocate

  for ( idefine=0; idefine<MDEFINE; idefine++ ) {
    st.define_word_storage[idefine].reset();
    define_strings[idefine].clear();
  }

  if ( ini.echo ) date();

  delete[] ival;
  delete[] dof_label;
  delete[] dof_type;
  delete[] dof_principal;
  delete[] dof_scal_vec_mat;
  delete[] dof_amount;
  delete[] initialization_values;
  delete[] dval;

}

void input_read_string( long int echo, char str[], double &d, long int &d_is_set )

{
  auto &st = tn::current_run().input;
  auto &counter_a = st.counter_a;
  auto &counter_b = st.counter_b;
  auto &counter_c = st.counter_c;
  auto &counter_d = st.counter_d;
  auto &reading_define = st.reading_define;
  auto &using_define = st.using_define;
  auto &idefine = st.idefine;
  auto &ndefine = st.ndefine;
  auto &istring = st.istring;
  auto &define_nstring = st.define_nstring;
  auto &include_file_stream = st.include_file_stream;
  auto &include_reading = st.include_reading;
  auto &define_words = st.define_words;
  auto &define_strings = st.define_strings;
  auto &reading_arithmetic = st.reading_arithmetic;
  auto &iarithmetic = st.iarithmetic;
  auto &narithmetic = st.narithmetic;
  auto &using_if = st.using_if;
  auto &using_if_not = st.using_if_not;
  auto &arithmetic_values = st.arithmetic_values;
  auto &arithmetic_words = st.arithmetic_words;
  auto &mstring_limit = st.mstring_limit;
  auto &mstring_given = st.mstring_given;

  long int i=0, length=0, ready=0, found=0, minus=0, plus=0, multiply=0, divide=0,
    apply_if=0;
  double d_new=0.;
  char *s, str_tmp[MCHAR];

  start_of_input_read_string:
  d_is_set = 0;

  if ( !using_define ) {
    if ( include_reading ) {
      if ( !input_word( include_file_stream, str, 0 ) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of include file detected." );
        tn::fatal(TN_EXIT_STATUS);
      }
    }
    else if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input detected (internal location a)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    string_convert_to_lower_case( str );

      // C129: include is transparent, as in the Professional 02-08-2026:
      // the words of the included file are read as if typed in place,
      // also inside a record (bounda_time 40 include acc.txt), and its
      // end_data returns to the main input, whose remaining records are
      // read (before, the end_data of an included file ended the data
      // part and the records after the include were lost)
    if ( include_reading && !strcmp(str,"end_data") ) {
      include_file_stream.close();
      include_reading = 0;
      goto start_of_input_read_string;
    }
    if ( !strcmp(str,"include") ) {
      if ( include_reading ) {
        pri( "\nError in data part." );
        pri( "include files cannot contain an include." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( !input_word( cin, str, 0 ) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of input detected after include." );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( echo ) tn::out() << "\ninclude " << str << "\n";
      include_file_stream.open( str );
      if ( !include_file_stream ) {
        pri( "\nError in data part." );
        pri( "Cannot open include file ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
      include_reading = 1;
      goto start_of_input_read_string;
    }
  }

  if ( !strcmp(str,"start_define") ) {
    if ( echo ) tn::out() << "\nstart_define\n";
    if( ndefine==MDEFINE ) {
      tn::out() << "\nError: maximal number of defines is " << MDEFINE << "\n";
      pri( "Increase MDEFINE in input.cc" );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( reading_define ) {
      pri( "\nError in data part." );
      pri( "Error detected for define: ", define_words[ndefine] );
      pri( "You cannot start a define inside a define block." );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( reading_arithmetic ) {
      pri( "\nError in data part." );
      pri( "Error detected for define: ", define_words[ndefine] );
      pri( "You cannot start a define inside an arithmetic block." );
      tn::fatal(TN_EXIT_STATUS);
    }
    reading_define = 1;
      // read word
    if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input (internal location b)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    string_convert_to_lower_case( str );
    input_skip_comment( str );
    if ( echo ) tn::out() << str << " ";
    if ( strlen(str)>MCHAR_WORDS-1 ) {
      pri( "Word to long ", str );
      length = MCHAR_WORDS-1; pri( "maximum allowed length is ", length );
      tn::fatal(TN_EXIT_STATUS);
    }
    for ( idefine=0; idefine<ndefine; idefine++ ) {
      if ( !strcmp(str,define_words[idefine]) ) {
        pri( "\nDefined word already exists ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
    }
    strcpy( define_words[ndefine], str );
      // read strings
    ready = 0;
    do {
      if ( !input_word( cin, str, 0 ) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of input (internal location c)." );
        pri( "Last word read ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
      string_convert_to_lower_case( str );
      input_skip_comment( str );
      if      ( !strcmp("end_arithmetic",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for define: ", define_words[ndefine] );
        pri( "You cannot close a start_define with an end_arithmetic." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( !strcmp("start_define",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for define: ", define_words[ndefine] );
        pri( "You cannot start a define inside a define block." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( !strcmp("start_arithmetic",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for define: ", define_words[ndefine] );
        pri( "You cannot start an arithmetic inside a define block." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( strcmp("end_define",str) ) {
        if ( echo ) tn::out() << " " << str << " ";
        if ( !strcmp(str,"plus") || !strcmp(str,"minus") ||
           !strcmp(str,"multiply") || !strcmp(str,"divide") ) {
          pri( "\nError in data part. Do you want start_arithmetic ..  end_arithmetic?" );
          tn::fatal(TN_EXIT_STATUS);
        }
        istring = define_nstring[ndefine];
        if ( istring==mstring_limit ) {
          tn::out() << "\nError: maximal number of strings is "
               << ( mstring_given ? mstring_limit : MSTRING ) << "\n";
          pri( "Error detected for define: ", define_words[ndefine] );
          pri( "Maybe the define is not correct." );
          if ( mstring_given )
            pri( "Else, increase mstring in the initialisation part." );
          else
            pri( "Else, increase MSTRING in input.cc and recompile." );
          tn::fatal(TN_EXIT_STATUS);
        }
        define_strings[ndefine].push_back( str );
        istring++;
        define_nstring[ndefine] = istring;
      }
      else {
        if ( define_nstring[ndefine]==0 ) {
          pri( "\n\nError: no strings defined for define block.\n\n" );
          tn::fatal(TN_EXIT_STATUS);
        }
        if ( echo ) tn::out() << "\nend_define\n";
        reading_define = 0;
        ready = 1;
      }
    }
    while ( !ready );
    ndefine++;
    goto start_of_input_read_string;
  }
  else if ( !strcmp(str,"start_arithmetic") ) {
    if ( echo ) tn::out() << str << "\n";
    if ( reading_define ) {
      pri( "\nError in data part." );
      pri( "Error detected for arithmetic: ", arithmetic_words[narithmetic] );
      pri( "You cannot start an arithmetic inside a define block." );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( reading_arithmetic ) {
      pri( "\nError in data part." );
      pri( "Error detected for arithmetic: ", arithmetic_words[narithmetic] );
      pri( "You cannot start an arithmetic inside an arithmetic block." );
      tn::fatal(TN_EXIT_STATUS);
    }
    reading_arithmetic = 1;
    if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input (internal location d)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    string_convert_to_lower_case( str );
    input_skip_comment( str );         
    if ( echo ) tn::out() << " " << str << " ";
    if ( strlen(str)>MCHAR_WORDS-1 ) {
      pri( "Word to long ", str );
      length = MCHAR_WORDS-1; pri( "maximum allowed length is ", length );
      tn::fatal(TN_EXIT_STATUS);
    }
    for ( iarithmetic=0; iarithmetic<narithmetic; iarithmetic++ ) {
      if ( !strcmp(str,arithmetic_words[iarithmetic]) ) {
        pri( "\nArithmetic word already exists ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
    }
    strcpy( arithmetic_words[narithmetic], str );
    if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input (internal location e)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }            
    string_convert_to_lower_case( str );
    input_skip_comment( str );         
    if ( echo ) tn::out() << " " << str << " ";
    found = 0;
    for ( i=0; i<narithmetic; i++ ) {
      if ( !strcmp( arithmetic_words[i], str ) ) {
        d = arithmetic_values[i];
        found = 1;
      }
    }             
    if ( !found ) {
      if ( !string_isdouble(str) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of input (internal location f)." );
        pri( "Last word read ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
      d = atof(str);
    }
    ready = 0;
    do {
      if ( !input_word( cin, str, 0 ) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of input (internal location g)." );
        pri( "Last word read ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
      string_convert_to_lower_case( str );
      input_skip_comment( str );         
      if      ( !strcmp("end_define",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for arithmetic: ", arithmetic_words[narithmetic] );
        pri( "You cannot close a start_arithmetic with an end_define." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( !strcmp("start_define",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for arithmetic: ", arithmetic_words[narithmetic] );
        pri( "You cannot start a define inside a arithmetic block." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( !strcmp("start_arithmetic",str) ) {
        pri( "\nError in data part." );
        pri( "Error detected for arithmetic: ", arithmetic_words[narithmetic] );
        pri( "You cannot start a arithmetic inside a define block." );
        tn::fatal(TN_EXIT_STATUS);
      }
      else if ( !strcmp("end_arithmetic",str) ) {
        if ( echo ) tn::out() << "\n" << str << "\n";
        arithmetic_values[narithmetic] = d;
        reading_arithmetic = 0;
        ready = 1;
      }     
      else {                               
        if ( echo ) tn::out() << " " << str << " ";
        if      ( !strcmp(str,"plus") ) 
          plus = 1;
        else if ( !strcmp(str,"minus") ) 
          minus = 1;
        else if ( !strcmp(str,"multiply") ) 
          multiply = 1;
        else if ( !strcmp(str,"divide") ) 
          divide = 1;
        else {
          found = 0;
          for ( i=0; i<narithmetic; i++ ) {
            if ( !strcmp( arithmetic_words[i], str ) ) {
              d_new = arithmetic_values[i];
              found = 1;
            }
          }
          if ( !found ) {
            if ( !string_isdouble(str) ) {
              pri( "\nError in data part." );
              pri( "I don't know what to do with ", str );
              tn::fatal(TN_EXIT_STATUS);
            }
            d_new = atof(str);
          }                   
          if      ( plus )
            d += d_new;
          else if ( minus )
            d -= d_new;
          else if ( multiply )
            d *= d_new;
          else {
            if ( !divide ) {
              pri( "Error in arithmetic." );
              tn::fatal(TN_EXIT_STATUS);
            }
            d /= d_new;
          }
          plus = minus = multiply = divide = 0;
        }
      }
    }
    while ( !ready );
    narithmetic++;                                  
    if ( narithmetic>MARITHMETIC-1 ) {
      pri( "Error: MARITHMETIC in input.cc too small. Increase it." );
      tn::fatal(TN_EXIT_STATUS);
    }
    goto start_of_input_read_string;
  }
  else if ( !strcmp(str,"start_if") || !strcmp(str,"start_if_not") ) {
    // conditional blocks start_if ... end_if and
    // start_if_not ... end_if_not (manual Professional 5.x): the
    // records of the block are applied only when the start_define
    // word is set to true (start_if) or false (start_if_not).
    if ( using_if ) {
      pri( "Error, start_if cannot be nested." );
      tn::fatal(TN_EXIT_STATUS);
    }
    using_if = 1;
    using_if_not = ( str[9]=='n' );
    if ( !input_word( cin, str, 0 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input (internal location g)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    string_convert_to_lower_case( str );
    s = str;
    if ( *s=='(' ) {
      pri( "Error, comment not allowed inside start_if ... end_if" );
      tn::fatal(TN_EXIT_STATUS);
    }
    found = apply_if = 0;
    for ( idefine=0; idefine<ndefine; idefine++ ) {
      if ( !strcmp( define_words[idefine], str ) ) {
        if      ( define_strings[idefine][0]=="true" ) {
          found = 1;
          apply_if = 1;
        }
        else if ( define_strings[idefine][0]=="false" ) {
          found = 1;
          apply_if = 0;
        }
        else {
          pri( "\n\nError, illegal value for ", str );
          pri( "Use either true or false." );
          tn::fatal(TN_EXIT_STATUS);
        }
      }
    }
    if ( !found ) {
      pri( "\n\nError, start_if cannot find", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    if ( using_if_not ) apply_if = !apply_if;
    if ( apply_if ) {
      input_read_string( echo, str, d, d_is_set );
      input_skip_comment( str );
    }
    else {
      loop_if:
      if ( !input_word( cin, str, 0 ) ) {
        pri( "\nError in data part." );
        pri( "Unexpected end of input (internal location g)." );
        pri( "Last word read ", str );
        tn::fatal(TN_EXIT_STATUS);
      }
      string_convert_to_lower_case( str );
      s = str;
      if ( *s=='(' ) {
        pri( "Error, comment not allowed inside start_if ... end_if" );
        tn::fatal(TN_EXIT_STATUS);
      }
      if ( strcmp(str,"end_if") && strcmp(str,"end_if_not") ) {
        goto loop_if;
      }
      else {
        using_if = 0;
        using_if_not = 0;
        input_read_string( echo, str, d, d_is_set );
        input_skip_comment( str );
      }
    }
  }
  else if ( ( !strcmp(str,"end_if") || !strcmp(str,"end_if_not") ) &&
            using_if ) {
    using_if = 0;
    using_if_not = 0;
    input_read_string( echo, str, d, d_is_set );
    input_skip_comment( str );
  }
  else {
    strcpy( str_tmp, &str[0] );          
    if ( !using_define ) {
      minus = 0;
      if      ( str[0]=='-' ) {
        minus = 1;
        strcpy( str_tmp, &str[1] );
      }
      for ( i=0; i<ndefine; i++ ) {
        if ( !strcmp( define_words[i], str_tmp ) ) {
          using_define = 1;
          idefine = i;
          istring = 0;
        }
      }
    }
    if ( using_define ) {
      if      ( minus )
        strcpy( str, "-" );
      else
        strcpy( str, "" );
      strcat( str, define_strings[idefine][istring].c_str() );           
      istring++;
      if ( istring==define_nstring[idefine] ) {
        using_define = 0;
        istring = 0;
      }
    }
    else {
      for ( i=0; i<narithmetic; i++ ) {
        if ( !strcmp( arithmetic_words[i], str ) ) {
          d = arithmetic_values[i];
          d_is_set = 1;
        }
      }                 
    }
  }
  if ( !strcmp(str,"counter_a") ) {
    itoa(counter_a,str);
    counter_a++;
  }
  if ( !strcmp(str,"counter_a_apply") ) {
    itoa(counter_a,str);
  }
  if ( !strcmp(str,"counter_b") ) {
    itoa(counter_b,str);
    counter_b++;
  }
  if ( !strcmp(str,"counter_b_apply") ) {
    itoa(counter_b,str);
  }
  if ( !strcmp(str,"counter_c") ) {
    itoa(counter_c,str);
    counter_c++;
  }
  if ( !strcmp(str,"counter_c_apply") ) {
    itoa(counter_c,str);
    counter_c++;
  }
  if ( !strcmp(str,"counter_d") ) {
    itoa(counter_d,str);
    counter_d++;
  }
  if ( !strcmp(str,"counter_d_apply") ) {
    itoa(counter_d,str);
  }

}

void input_skip_comment( char str[] )

{
  auto &st = tn::current_run().input;
  auto &counter_a = st.counter_a;
  auto &counter_b = st.counter_b;
  auto &counter_c = st.counter_c;
  auto &counter_d = st.counter_d;
  long int i=0, l=0, nleft=0, nright=0, d_is_set=0;
  char *s, tmp_str[MCHAR];
  double d=0.;

  s = str;

  if ( *s=='(' ) {
    loop_comment:
    l = strlen(str);
    if ( cin.eof() ) {
      pri( "\nError in data file. Comment not closed." );
      tn::fatal(TN_EXIT_STATUS);
    }
    for ( i=0; i<=l-1; i++ ) {
      if ( *(s+i)=='(' ) nleft++;
      else if ( *(s+i)==')' ) nright++;
      if ( nright==nleft ) {
        if ( i==l-1 ) {
          if ( cin.eof() ) {
            pri( "\nError in data file. Comment not closed." );
            tn::fatal(TN_EXIT_STATUS);
          }
          else {
            input_read_string( 0, str, d, d_is_set );
              /* new part also starts with comment? */
            if ( str[0]=='(' ) goto loop_comment;
            string_convert_to_lower_case( str );
            return;
          }
        }
        else {
          strcpy( tmp_str, str );
          strcpy( str, &tmp_str[i+1] );
            /* new part also starts with comment? */
          if ( str[0]=='(' ) goto loop_comment;
          string_convert_to_lower_case( str );
          return;
        }
      }
    }
    if ( !input_word( cin, str, 1 ) ) {
      pri( "\nError in data part." );
      pri( "Unexpected end of input (internal location h)." );
      pri( "Last word read ", str );
      tn::fatal(TN_EXIT_STATUS);
    }
    s = str;
    goto loop_comment;
  }

  string_convert_to_lower_case( str );
  if ( !strcmp(str,"counter_a") ) {
    itoa(counter_a,str);
    counter_a++;
  }
  if ( !strcmp(str,"counter_a_apply") ) {
    itoa(counter_a,str);
  }
  if ( !strcmp(str,"counter_b") ) {
    itoa(counter_b,str);
    counter_b++;
  }
  if ( !strcmp(str,"counter_b_apply") ) {
    itoa(counter_b,str);
  }
  if ( !strcmp(str,"counter_c") ) {
    itoa(counter_c,str);
    counter_c++;
  }
  if ( !strcmp(str,"counter_c_apply") ) {
    itoa(counter_c,str);
  }
  if ( !strcmp(str,"counter_d") ) {
    itoa(counter_d,str);
    counter_d++;
  }
  if ( !strcmp(str,"counter_d_apply") ) {
    itoa(counter_d,str);
  }


  return;

}

// Reads simple data records "name index values ... end_data" from in:
// no comments, defines, arithmetic or ranges (the reader of the runtime
// file and of control_input). strict 0 (runtime file): stop silently at
// the first word that does not fit, a record is stored as soon as it is
// complete. strict 1 (control_input, manual Professional 6.139): such a
// word is an error, as in the Professional 02-08-2026, and every record
// is checked as in the data part. mesh_read is set when a node or
// element record was read.
static void input_simple_records( std::istream &in, long int strict,
  long int &mesh_read )

{
  auto &ini = tn::current_run().init;
  long int iv=0, idat=0, index=0, length=0, itmp=0,
    last_data_value=0, ival[DATA_ITEM_SIZE];
  double dval[DATA_ITEM_SIZE];
  char str[MCHAR];

  strcpy( str, "" );
  if ( !input_word( in, str, 0 ) ) goto simple_records_error;
  string_convert_to_lower_case( str );
  while ( strcmp(str,"end_data" ) ) {
    idat = db_number( str ); 
    if ( idat<0 ) {
      goto simple_records_error;
    }
    if ( strict ) check( idat, CHECK_USAGE_AND_ERROR );
    if ( db_no_index(idat ) ) 
       index = 0;
    else if ( strict ) {
      if ( !input_word( in, str, 0 ) || !string_isinteger( str ) )
        goto simple_records_error;
      index = atoi( str );
    }
    else
       in >> index;
    length = last_data_value = 0;
    for ( iv=0; !last_data_value; iv++ ) {
      if ( !input_word( in, str, 0 ) ) {
        goto simple_records_error;
      }
      string_convert_to_lower_case( str );
      if      ( db_fixed_length(idat) ) {
        last_data_value = ( iv==(db_data_length(idat)) );
      }
      else if ( !strcmp(str,"end_data") )
        last_data_value = 1;
      else
        last_data_value = ( db_number(str)>=0 );
      if ( !last_data_value ) {
        if ( db_type(idat)==INTEGER ) {
          if ( str[0]=='-' ) {
            itmp = db_number( &str[1] );
            if ( itmp<0 ) {
              goto simple_records_error;
            }
            check( itmp, CHECK_USAGE_AND_ERROR );
            ival[iv] = -itmp;
          }
          else {
            if ( !string_isinteger(str) ) {
              goto simple_records_error;
            }
            ival[iv] = atoi(str);
          }
        }
        else if ( db_type(idat)==DOUBLE_PRECISION ) {
          if ( !string_isdouble(str) ) {
            goto simple_records_error;
          }
          dval[iv] = atof(str);
        }
        length = iv + 1;
        if ( length>DATA_ITEM_SIZE ) {
          goto simple_records_error;
        }
      }
    }
    db( idat, index, ival, dval, length, VERSION_NORMAL, PUT );
    if ( idat==NODE || idat==ELEMENT ) mesh_read = 1;
    if ( !strict ) ini.any_runtime = 1;
  }
  return;

  simple_records_error:
  if ( strict ) {
    pri( "\nError for control_input detected." );
    tn::out() << "Error detected near: " << str << "\n";
    tn::fatal(TN_EXIT_STATUS);
  }
}

void input_runtime( void ) 

  /* 
    Read the runtime file at the start of each step.
    This allows for changing of data on the fly.
    E.g. use a control_print_gid record if you want 
    to make a plot in some long taking calculation.
  */

{
  auto &ini = tn::current_run().init;
  long int mesh_read=0;
  std::string filename;
  ifstream in;

  set_swit(-1,-1,"input_runtime");
  filename = std::string( ini.data_file_base ) + ".run";
  in.open( filename.c_str() );
  if ( !in ) return;

  input_simple_records( in, 0, mesh_read );
  in.close();
}

// control_input index -yes (manual Professional 6.139): at the start of
// control index icontrol read the data records of the file
// <icontrol>.dat (no comments, defines, arithmetic or ranges; closed by
// end_data, the rest of the file is ignored). Measured on the
// Professional 02-08-2026: a record replaces an existing one with the
// same index, new records are added (also nodes and elements: the mesh
// is extended), a missing file is silently skipped.
void input_control_input( long int icontrol )

{
  auto &ini = tn::current_run().init;
  long int control_input=-NO, ldum=0, mesh_read=0, inod=0, max_node=-1,
    length=0;
  std::string filename;
  ifstream in;

  db_get_if_exists( CONTROL_INPUT, icontrol, &control_input, ldum );
  if ( control_input!=-YES ) return;
  filename = tn::legacy_long_to_a( icontrol ) + ".dat";
  in.open( filename.c_str() );
  if ( !in ) return;
  input_simple_records( in, 1, mesh_read );
  in.close();
  if ( mesh_read ) {
      // new nodes get zero dofs, as at the start of the calculation (top)
    if ( ini.nuknwn>0 ) {
      double *dwork = get_new<double>( ini.nuknwn );
      array_set( dwork, 0., ini.nuknwn );
      db_max_index( NODE, max_node, VERSION_NORMAL, GET );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        if ( !db_active_index( NODE_DOF, inod, VERSION_NORMAL ) )
          db_put( NODE_DOF, inod, dwork, ini.nuknwn );
          // the start records top() copies before the control loop
        if ( !db_active_index( NODE_START_REFINED, inod, VERSION_NORMAL ) ) {
          length = db_len( NODE, inod, VERSION_NORMAL );
          db_put( NODE_START_REFINED, inod,
            db_dbl( NODE, inod, VERSION_NORMAL ), length );
        }
        if ( !db_active_index( NODE_DOF_START_REFINED, inod, VERSION_NORMAL ) ) {
          length = db_len( NODE_DOF, inod, VERSION_NORMAL );
          db_put( NODE_DOF_START_REFINED, inod,
            db_dbl( NODE_DOF, inod, VERSION_NORMAL ), length );
        }
      }
      delete[] dwork;
        // new elements get the element records top() initializes
      long int ielem=0, max_elem=-1, zero=0, one=1,
        mnolnuknwn=ini.npointmax*ini.nuknwn, length_nei=1+ini.npointmax*ini.ndim+ini.npointmax+2;
      double *dworkmnol = get_new<double>( mnolnuknwn );
      double *dworknei = get_new<double>( length_nei );
      array_set( dworkmnol, 0., mnolnuknwn );
      array_set( dworknei, 0., length_nei );
      dworknei[length_nei-1] = 1;
      double time_current=0.;
      db_get_if_exists( TIME_CURRENT, 0, &time_current, ldum );
      db_max_index( ELEMENT, max_elem, VERSION_NORMAL, GET );
      for ( ielem=0; ielem<=max_elem; ielem++ ) {
        if ( !db_active_index( ELEMENT, ielem, VERSION_NORMAL ) ) continue;
        if ( !db_active_index( ELEMENT_INTPNT_DOF, ielem, VERSION_NORMAL ) )
          db_put( ELEMENT_INTPNT_DOF, ielem, dworkmnol, mnolnuknwn );
          // C96 (2026-12-08): a new element is new material and starts
          // with zero integration-point state (stress, strains, history),
          // as the Professional 02-08-2026, instead of interpolating the
          // node values (ELEMENT_DOF_INITIALISED 0, the rule of the mesh
          // operations, which refine existing material)
        if ( !db_active_index( ELEMENT_DOF_INITIALISED, ielem,
            VERSION_NORMAL ) ) {
          db_put( ELEMENT_DOF_INITIALISED, ielem,
            ini.options_element_dof==-YES ? &one : &zero, one );
            // and the incremental nodal recovery treats it as a birth
            // in its first step (absolute form, STRAIN-RECOVERY-BIRTH)
          if ( ini.options_element_dof==-YES )
            element_recovery_birth_control_input( tn::current_run().solver,
              ielem, time_current );
        }
        if ( !db_active_index( NONLOCAL_ELEMENT_INFO, ielem,
            VERSION_NORMAL ) )
          db_put( NONLOCAL_ELEMENT_INFO, ielem, dworknei, length_nei );
      }
      delete[] dworkmnol;
      delete[] dworknei;
    }
    else {
        // a model without dofs (a mesh-only run, e.g. the mesh_gid examples
        // of control_mesh_gid_batch) still needs the start coordinates
      db_max_index( NODE, max_node, VERSION_NORMAL, GET );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
        if ( !db_active_index( NODE_START_REFINED, inod, VERSION_NORMAL ) ) {
          length = db_len( NODE, inod, VERSION_NORMAL );
          db_put( NODE_START_REFINED, inod,
            db_dbl( NODE, inod, VERSION_NORMAL ), length );
        }
      }
    }
    mesh_has_changed( VERSION_NORMAL );
  }
}

void input_check_required( void ) 

{
  long int idat=0, jdat=0, index=0, max_index=0, check_combination=-YES, ldum=0;

  db_get_if_exists( CHECK_COMBINATION, 0, &check_combination, ldum );

  if (  check_combination==-YES ) {
    for ( idat=0; idat<MDAT; idat++ ) {
      jdat = db_data_required(idat);
      if ( jdat>=0 ) {
        db_max_index( idat, max_index, VERSION_NORMAL, GET );
        for ( index=0; index<=max_index; index++ ) {
          if ( db_active_index( idat, index, VERSION_NORMAL ) ) {
            if ( !db_active_index( jdat, index, VERSION_NORMAL ) ) {
              pri( "Error in data part" );
              pri( "Data item ", -idat );
              pri( "can only be used in combination with ", -jdat );
              pri( "To suppress this checking use CHECK_COMBINATION -NO in the data part" );
              tn::fatal(TN_EXIT_STATUS);
            }
          }
        }
      }
    }
  }

    // control_bounda_relax (manual 6.108) acts at a control index of
    // its own: the Professional 02-08-2026 rejects it on an index that
    // also holds a control_timestep.
  db_max_index( CONTROL_BOUNDA_RELAX, max_index, VERSION_NORMAL, GET );
  for ( index=0; index<=max_index; index++ ) {
    if ( db_active_index( CONTROL_BOUNDA_RELAX, index, VERSION_NORMAL ) &&
         db_active_index( CONTROL_TIMESTEP, index, VERSION_NORMAL ) ) {
      pri( "Error, CONTROL_BOUNDA_RELAX cannot be combined with CONTROL_TIMESTEP. Use another index." );
      tn::fatal(TN_EXIT_STATUS);
    }
  }
}

void input_gmsh_read( void )

{
  auto &ini = tn::current_run().init;
  // read the gmsh mesh file tochnog_in.msh (format 2.2)
  // only node, element and element_group are read.
  long int i=0, inode=0, ielem=0, nnode=0, nelem=0, ieltype=0, ntag=0,
    igeom=0, node_tag=0, nnol=0, inol=0, idum[1], 
    elem_data[1+MNOL];
  double xyz[MDIM];
  char str[MCHAR];
  std::string filename = "tochnog_in.msh";
  ifstream in;

  in.open( filename.c_str() );
  if ( !in ) {
    pri( "Error: cannot open gmsh file ", filename.c_str() );
    tn::fatal(TN_EXIT_STATUS);
  }

  // read MeshFormat section
  while ( input_word( in, str, 1 ) ) {   // skipped words may be long
    if ( !strcmp(str,"$Nodes") ) break;
  }
  in >> nnode;
  for ( inode=1; inode<=nnode; inode++ ) {
    in >> node_tag >> xyz[0] >> xyz[1] >> xyz[2];
    db_put( NODE, node_tag, xyz, ini.ndim );
  }

  // read Elements section
  while ( input_word( in, str, 1 ) ) {   // skipped words may be long
    if ( !strcmp(str,"$Elements") ) break;
  }
  in >> nelem;
  for ( ielem=1; ielem<=nelem; ielem++ ) {
    in >> igeom >> ieltype >> ntag;
    for ( i=0; i<ntag; i++ ) in >> idum[0];  // skip tags
    // element type -> tochnog element name and number of nodes
    if      ( ieltype==1 ) { elem_data[0] = -BAR2;  nnol = 2; }
    else if ( ieltype==8 ) { elem_data[0] = -BAR3;  nnol = 3; }
    else if ( ieltype==2 ) { elem_data[0] = -TRIA3; nnol = 3; }
    else if ( ieltype==9 ) { elem_data[0] = -TRIA6; nnol = 6; }
    else if ( ieltype==3 ) { elem_data[0] = -QUAD4; nnol = 4; }
    else if ( ieltype==10 ){ elem_data[0] = -QUAD9; nnol = 9; }
    else {
      tn::out() << "Error: gmsh element type " << ieltype << " not supported by tochnog.\n";
      tn::fatal(TN_EXIT_STATUS);
    }
    for ( inol=0; inol<nnol; inol++ ) in >> elem_data[1+inol];
    ntag = 1+nnol;
    db_put( ELEMENT, igeom, elem_data, ntag );
    // element group from gmsh physical group (first tag)
  }

  in.close();
  tn::out() << "Input from gmsh file " << filename << " read.\n";

}

void input_abaqus_read( void )

{
  auto &ini = tn::current_run().init;
  // read the abaqus input file abaqus.inp and generate tochnog_abaqus.dat
  // with node and element records. input_abaqus_name limits the element
  // types that are converted. input_abaqus_set limits the element numbers.
  // input_abaqus_group decides whether group_* records are written.
  long int i=0, inode=0, nnol=0, n1=0, n2=0, n3=0, n4=0, n5=0,
    n6=0, n7=0, n8=0, n9=0, elem_id=0, nn=0, *input_abaqus_name=NULL,
    *input_abaqus_set=NULL, nset_=0, in_set=0, j=0,
    input_abaqus_group=-YES, ldum=0;
  double xyz[MDIM];
  char line[MCHAR], *tok=NULL, eltype[MCHAR];
  std::string str2, filename = "abaqus.inp";
  ifstream in;
  ofstream out;
  long int in_nodes=0, in_elements=0, convert_ok=0, in_elastic=0;
  double young=0., poisson=0.;

  // element types to convert (input_abaqus_name); empty means all
  if ( db_active_index( INPUT_ABAQUS_NAME, 0, VERSION_NORMAL ) ) {
    nn = db_len( INPUT_ABAQUS_NAME, 0, VERSION_NORMAL );
    if ( nn>0 ) {
      input_abaqus_name = get_new<long int>(nn);
      db_get( INPUT_ABAQUS_NAME, 0, input_abaqus_name, nn );
    }
  }

  // element numbers to write (input_abaqus_set); empty means all
  if ( db_active_index( INPUT_ABAQUS_SET, 0, VERSION_NORMAL ) ) {
    nset_ = db_len( INPUT_ABAQUS_SET, 0, VERSION_NORMAL );
    if ( nset_>0 ) {
      input_abaqus_set = get_new<long int>(nset_);
      db_get( INPUT_ABAQUS_SET, 0, input_abaqus_set, nset_ );
    }
  }

  // whether group_* records are written
  db_get_if_exists( INPUT_ABAQUS_GROUP, 0, &input_abaqus_group, ldum );

  in.open( filename.c_str() );
  if ( !in ) {
    pri( "Error: cannot open abaqus file ", filename.c_str() );
    tn::fatal(TN_EXIT_STATUS);
  }
  out.open( "tochnog_abaqus.dat" );

  in_nodes = in_elements = 0;
  while ( in.getline(line,MCHAR) ) {
    string_convert_to_lower_case( line );
    // trim leading spaces
    char *p = line;
    while ( *p==' ' || *p=='\t' ) p++;
    if ( p[0]=='*' ) {
      in_nodes = in_elements = in_elastic = 0;
      // strip trailing comma of keyword
      char *q = p;
      while ( *q && *q!='\n' ) q++;
      *q = 0;
      // keyword
      if      ( !strncmp(p,"*node",5) ) in_nodes = 1;
      else if ( !strncmp(p,"*element",8) ) {
        in_elements = 1;
        strcpy(eltype,"");
        char *eq = strstr(p,"type=");
        if ( eq ) { strcpy(eltype, eq+5); char *c=strchr(eltype,','); if(c)*c=0; }
      }
      else if ( !strncmp(p,"*elastic",8) ) in_elastic = 1;
      continue;
    }
    // data line: split by commas
    if ( in_elastic ) {
      tok = strtok(p,",");
      if ( tok ) young = atof(tok);
      tok = strtok(NULL,",");
      if ( tok ) poisson = atof(tok);
    }
    else if ( in_nodes ) {
      tok = strtok(p,",");
      if ( !tok ) continue;
      inode = atoi(tok);
      xyz[0]=xyz[1]=xyz[2]=0.;
      i=0;
      tok = strtok(NULL,",");
      while ( tok && i<3 ) { xyz[i]=atof(tok); tok=strtok(NULL,","); i++; }
      out << "node  " << inode << "  " << xyz[0];
      if ( ini.ndim>=2 ) out << "  " << xyz[1];
      if ( ini.ndim==3 ) out << "  " << xyz[2];
      out << "\n";
    }
    else if ( in_elements ) {
      tok = strtok(p,",");
      if ( !tok ) continue;
      elem_id = atoi(tok);
      n1=n2=n3=n4=n5=n6=n7=n8=n9=0;
      if      ( !strncmp(eltype,"t2d2",4) || !strncmp(eltype,"t3d2",4) ) {
        str2 = "-bar2"; nnol=2;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
      }
      else if ( !strncmp(eltype,"t2d3",4) || !strncmp(eltype,"t3d3",4) ) {
        str2 = "-bar3"; nnol=3;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
        tok=strtok(NULL,","); n3=atoi(tok?tok:"");
      }
      else if ( !strncmp(eltype,"cps3",4) || !strncmp(eltype,"cpe3",4) ||
                !strncmp(eltype,"cax3",4) || !strncmp(eltype,"s3",2) ) {
        str2 = "-tria3"; nnol=3;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
        tok=strtok(NULL,","); n3=atoi(tok?tok:"");
      }
      else if ( !strncmp(eltype,"cps6",4) || !strncmp(eltype,"cpe6",4) ) {
        str2 = "-tria6"; nnol=6;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
        tok=strtok(NULL,","); n3=atoi(tok?tok:"");
        tok=strtok(NULL,","); n4=atoi(tok?tok:"");
        tok=strtok(NULL,","); n5=atoi(tok?tok:"");
        tok=strtok(NULL,","); n6=atoi(tok?tok:"");
      }
      else if ( !strncmp(eltype,"cps4",4) || !strncmp(eltype,"cpe4",4) ||
                !strncmp(eltype,"cax4",4) || !strncmp(eltype,"m3d4",4) ) {
        str2 = "-quad4"; nnol=4;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
        tok=strtok(NULL,","); n3=atoi(tok?tok:"");
        tok=strtok(NULL,","); n4=atoi(tok?tok:"");
      }
      else if ( !strncmp(eltype,"cps8",4) || !strncmp(eltype,"cpe8",4) ||
                !strncmp(eltype,"cax8",4) || !strncmp(eltype,"m3d8",4) ) {
        str2 = "-quad9"; nnol=8;
        tok=strtok(NULL,","); n1=atoi(tok?tok:"");
        tok=strtok(NULL,","); n2=atoi(tok?tok:"");
        tok=strtok(NULL,","); n3=atoi(tok?tok:"");
        tok=strtok(NULL,","); n4=atoi(tok?tok:"");
        tok=strtok(NULL,","); n5=atoi(tok?tok:"");
        tok=strtok(NULL,","); n6=atoi(tok?tok:"");
        tok=strtok(NULL,","); n7=atoi(tok?tok:"");
        tok=strtok(NULL,","); n8=atoi(tok?tok:"");
      }
      else {
        tn::out() << "Warning: abaqus element type " << eltype
             << " not converted to tochnog." << "\n";
        continue;
      }
      // filter element types by input_abaqus_name (if specified)
      convert_ok = 1;
      if ( input_abaqus_name ) {
        convert_ok = 0;
        for ( i=0; i<nn; i++ ) {
          if ( str2[0]=='-' && -input_abaqus_name[i]==db_number(str2.c_str()+1) )
            convert_ok = 1;
        }
      }
      // filter element numbers by input_abaqus_set (if specified)
      if ( convert_ok && input_abaqus_set ) {
        in_set = 0;
        for ( j=0; j<nset_; j++ ) {
          if ( input_abaqus_set[j]==elem_id ) in_set = 1;
        }
        if ( !in_set ) convert_ok = 0;
      }
      if ( !convert_ok ) continue;
      out << "element  " << elem_id << "  " << str2;
      out << "  " << n1 << "  " << n2;
      if ( nnol>=3 ) out << "  " << n3;
      if ( nnol>=4 ) out << "  " << n4;
      if ( nnol>=6 ) out << "  " << n5 << "  " << n6;
      if ( nnol>=8 ) out << "  " << n7 << "  " << n8;
      if ( nnol>=9 ) out << "  " << n9;
      out << "\n";
    }
  }

  // write group_* records from the abaqus material (if requested)
  if ( input_abaqus_group==-YES && young>0. ) {
    out << "group_type 0  -materi\n";
    out << "group_materi_elasti_young 0  " << young << "\n";
    if ( poisson>0. )
      out << "group_materi_elasti_poisson 0  " << poisson << "\n";
    out << "group_materi_memory 0  -updated_without_rotation\n";
  }

  out << "end_data\n";
  in.close();
  out.close();
  tn::out() << "Generated tochnog_abaqus.dat from abaqus.inp." << "\n";

}

void input_feflow_read( void )

{
  auto &ini = tn::current_run().init;
  // read the feflow mesh file feflow.fem (ASCII) and fill node and element.
  // If input_feflow_fem is set to -no, the mesh is read from feflow.dac.
  long int inode=0, ielem=0, nnol=0, n1=0, n2=0, n3=0, n4=0, n5=0,
    n6=0, n7=0, n8=0, n9=0, nn=0, i=0, input_feflow_fem=-YES,
    ldum=0;
  double xyz[MDIM];
  char line[MCHAR], *tok=NULL;
  std::string str2, filename;
  ifstream in;
  long int in_nodes=0, in_elements=0;

  db_get_if_exists( INPUT_FEFLOW_FEM, 0, &input_feflow_fem, ldum );
  if ( input_feflow_fem==-NO )
    filename = "feflow.dac";
  else
    filename = "feflow.fem";
  in.open( filename.c_str() );
  if ( !in ) {
    pri( "Error: cannot open feflow file ", filename.c_str() );
    tn::fatal(TN_EXIT_STATUS);
  }

  in_nodes = in_elements = 0;
  while ( in.getline(line,MCHAR) ) {
    string_convert_to_lower_case( line );
    char *p = line;
    while ( *p==' ' || *p=='\t' ) p++;
    if ( *p=='\0' ) continue;

    // section keywords
    if ( strstr(p,"coordinates") || strstr(p,"nodes") ) {
      in_nodes = 1; in_elements = 0; continue;
    }
    if ( strstr(p,"elements") ) {
      in_elements = 1; in_nodes = 0; continue;
    }
    // skip other headers/comments
    if ( strstr(p,"problem") || strstr(p,"dimension") || strstr(p,"version")
         || strstr(p,"feflow") || p[0]=='#' || p[0]=='*' || p[0]=='/' ) continue;

    if ( in_elements ) {
      // element: first token is element number, then node numbers
      str2.clear();
      tok = strtok(p," ,\t");
      if ( !tok ) continue;
      ielem = atoi(tok);
      nnol = 0; n1=n2=n3=n4=n5=n6=n7=n8=n9=0;
      tok = strtok(NULL," ,\t");
      while ( tok && nnol<9 ) {
        nnol++;
        if      ( nnol==1 ) n1=atoi(tok);
        else if ( nnol==2 ) n2=atoi(tok);
        else if ( nnol==3 ) n3=atoi(tok);
        else if ( nnol==4 ) n4=atoi(tok);
        else if ( nnol==5 ) n5=atoi(tok);
        else if ( nnol==6 ) n6=atoi(tok);
        else if ( nnol==7 ) n7=atoi(tok);
        else if ( nnol==8 ) n8=atoi(tok);
        else if ( nnol==9 ) n9=atoi(tok);
        tok = strtok(NULL," ,\t");
      }
      if      ( nnol==2 ) str2 = "-bar2";
      else if ( nnol==3 ) str2 = "-tria3";
      else if ( nnol==4 ) str2 = "-quad4";
      else if ( nnol==6 ) str2 = "-tria6";
      else if ( nnol==8 ) str2 = "-quad9";
      else continue;
      nn = 1+nnol;
      long int edata[1+9];
      edata[0] = -db_number( str2.c_str()+1 );
      edata[1]=n1; edata[2]=n2; edata[3]=n3; edata[4]=n4; edata[5]=n5;
      edata[6]=n6; edata[7]=n7; edata[8]=n8; edata[9]=n9;
      db_put( ELEMENT, ielem, edata, nn );
    }
    else if ( in_nodes ) {
      // node: first token is node number, then coordinates
      tok = strtok(p," ,\t");
      if ( !tok ) continue;
      inode = atoi(tok);
      xyz[0]=xyz[1]=xyz[2]=0.;
      i=0;
      tok = strtok(NULL," ,\t");
      while ( tok && i<3 ) { xyz[i]=atof(tok); tok=strtok(NULL," ,\t"); i++; }
      db_put( NODE, inode, xyz, ini.ndim );
    }
  }

  in.close();
  tn::out() << "Input from feflow file " << filename << " read." << "\n";

}
