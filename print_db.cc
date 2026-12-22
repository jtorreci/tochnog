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
#include "tn_format.h"

// C91/C150: force_element_edge_water stores its Professional switch
// (force_edge_water index -yes/-no) as the negative YES/NO enum in a
// DOUBLE record. Print the keyword, as the Professional .dbs does, so the
// file reads back and does not depend on the enum numbering.
static const char *print_db_double_keyword( long int idat, long int index,
  long int version, double value )
{
  if ( labs(idat)!=FORCE_ELEMENT_EDGE_WATER ) return NULL;
  if ( db_len( idat, index, version )!=1 ) return NULL;
  if ( value==-(double)YES ) return "-yes";
  if ( value==-(double)NO ) return "-no";
  return NULL;
}

void print_database( long int icontrol, long int version, long int data_number )

{
  auto &ini = tn::current_run().init;
  long int i=0, l=0, idat=0, total_size=0, printed_any_index=0, 
    length_print_filter_index=0, max=0, index=0, end_of_data=0, ready=0, 
    test=0, ninitia=0, size=0, print_filter_index[DATA_ITEM_SIZE],
    *ival=NULL;
  double *dval=NULL;
  std::string filename;
  auto &st = tn::current_run().print;

  set_swit(-1,-1,"print_database");

    // control_print_database -separate_index / -separate_sequential
    // (manual Professional 6.265; C146, 2026-12-03): the complete database
    // of -yes, in <base>_<index>.dbs (overwritten at every step of the
    // index) or <base>_<counter, 4 digits>.dbs (one file per print), as
    // the Professional 02-08-2026
  long int separate_task = 0;
  if ( data_number==-SEPARATE_INDEX || data_number==-SEPARATE_SEQUENTIAL ) {
    separate_task = data_number;
    data_number = -YES;
  }

    // element_intpnt_* records of the state being printed (the
    // Professional writes element_intpnt_detf / _dof_average of the final
    // state); the guard stops a recursion through an error exit; a run
    // without unknowns keeps the records of its last step_start
  if ( version==VERSION_NORMAL && !st.intpnt_set_active && ini.nuknwn>0 &&
      ( data_number==-YES || data_number==-EVERYTHING ||
        data_number==-PRINT_LASTDATABASE ) ) {
    tn::IntpntSetActiveGuard guard( st );
    element_intpnt_set();
  }

  std::vector<long int> initialization_values =
    db_get_vec_if_exists<long int>( INITIALIZATION_VALUES, 0 );
  ninitia = initialization_values.size();

  if ( separate_task==-SEPARATE_INDEX )
    filename = tn::capped( tn::format( "%s_%ld.dbs", ini.data_file_base,
      icontrol ), MCHAR );
  else if ( separate_task==-SEPARATE_SEQUENTIAL ) {
    filename = tn::capped( tn::format( "%s_%04ld.dbs", ini.data_file_base,
      st.dbs_sequential++ ), MCHAR );
  }
  else if ( data_number==-YES || data_number==-EVERYTHING || data_number==-SIZETOT ||
      data_number==-SIZE_TOT_LARGE ) {
    filename = ini.data_file_base;
    if ( icontrol!=-1 ) filename += tn::legacy_long_to_a( icontrol );
    filename += ".dbs";
  }
  else if ( data_number==-PRINT_LASTDATABASE ) {
    filename = "last.dbs";
  }
  else {
    filename = "tn.tmp";
  }
  ofstream out( filename.c_str() );
  out.precision(TN_PRECISION);

  print_filter_index[0] = -ALL; length_print_filter_index = 1;
  if ( icontrol!=-1 ) {
    if ( !db_get_if_exists( CONTROL_PRINT_FILTER, icontrol, print_filter_index, 
        length_print_filter_index ) ) {
    }
  }

  if ( data_number==-YES || data_number==-EVERYTHING || data_number==-PRINT_LASTDATABASE ) {
    for ( i=0; i<ninitia; i++ ) {
      out << ini.initialization_names[i];
      if      ( initialization_values[i]==-YES )
        out << " -yes";
      else if ( initialization_values[i]==-NO )
        out << " -no";
      else if ( initialization_values[i]!=-EMPTY )
        out << " " << initialization_values[i];
      out << "\n";
    }
    out << "\n";
  }


  while ( !ready ) {
    test = ( idat==labs(data_number) );
    test = test || ( data_number==-YES && db_external(idat) );
    test = test || ( data_number==-PRINT_LASTDATABASE && db_external(idat) );
    test = test || ( data_number==-EVERYTHING );
    test = test || ( data_number==-SIZETOT );
    test = test || ( data_number==-SIZE_TOT_LARGE );
    if ( test ) {
      if ( db_version(idat,version) ) {
        db_max_index( idat, max, version, GET );
        if ( data_number==-SIZETOT || data_number==-SIZE_TOT_LARGE ) {
          if ( max>=0 ) {
            size = max * db_data_length( idat );
            if ( db_type(idat)==INTEGER )
              size *= sizeof(long);
            else {
              assert( db_type(idat)==DOUBLE_PRECISION );
              size *= sizeof(double);
            }
            // -size_tot_large (manual Professional 6.266): only the
            // records larger than 1 Mb are printed.
            if ( data_number==-SIZE_TOT_LARGE && size<=1024*1024 )
              ;
            else {
              out << "Size of " <<  db_name(idat) << " is " << size << "\n";
              total_size += size;
            }
          }
        }
        else {
          index = printed_any_index = 0;
          do {
            test = ( filter( print_filter_index, length_print_filter_index,
              data_number, index, i, CHECK_INDEX ) );
            test = test || ( data_number==-YES );
            test = test || ( data_number==-PRINT_LASTDATABASE );
            test = test || ( data_number==-EVERYTHING );
            test = test && ( db_active_index(idat,index,version) );
            if ( test ) {
              if ( data_number==-YES || data_number==-EVERYTHING ||
                  data_number==-PRINT_LASTDATABASE ) {
                out << db_name(idat) << "  ";
                if ( !db_no_index(idat) ) out << index << " ";
              }
              else {
                tn::out() << db_name(idat) << "  ";
                if ( !db_no_index(idat) ) tn::out() << index << " ";
              }
              printed_any_index = 1;
              if ( db_type(idat)==INTEGER )
                ival = db_int( idat, index, version );
              else
                dval = db_dbl( idat, index, version );
              end_of_data = 0;
              for ( i=0; !end_of_data; i++ ) {
                test = ( filter( print_filter_index, length_print_filter_index,
                  data_number, index, i, CHECK_NUMBER ) );
                test = test || ( data_number==-YES );
                test = test || ( data_number==-PRINT_LASTDATABASE );
                test = test || ( data_number==-EVERYTHING );
                if ( test ) {
                  if ( db_type(idat)==INTEGER ) {
                    if ( ival[i]<0 && db_name_known(ival[i]) ) {
                      if ( data_number==-YES || data_number==-EVERYTHING ||
                          data_number==-PRINT_LASTDATABASE )
                        out  << " " << "-" << db_name(ival[i]);
                      else
                        tn::out() << " " << "-" << db_name(ival[i]);
                    }
                    else {
                      if ( data_number==-YES || data_number==-EVERYTHING ||
                          data_number==-PRINT_LASTDATABASE )
                        out  << " " << ival[i];
                      else
                        tn::out() << " " << ival[i];
                    }
                  }
                  else if ( db_type(idat)==DOUBLE_PRECISION ) {
                    const char *kw = print_db_double_keyword( idat, index,
                      version, dval[i] );
                    if ( data_number==-YES || data_number==-EVERYTHING ||
                        data_number==-PRINT_LASTDATABASE ) {
                      if ( kw ) out << " " << kw;
                      else out << " " << dval[i];
                    }
                    else {
                      if ( kw ) tn::out() << " " << kw;
                      else tn::out() << " " << dval[i];
                    }
                  }
                }
                l = db_len( idat, index, version );
                if ( (i+1)==l ) end_of_data = 1;
              }
              if ( data_number==-YES || data_number==-EVERYTHING ||
                  data_number==-PRINT_LASTDATABASE )
                out  << " \n";
              else
                tn::out() << " \n";
            }
            index++;
          }
          while ( index<=max );
          if ( printed_any_index ) {
            if ( data_number==-YES || data_number==-EVERYTHING ||
                data_number==-PRINT_LASTDATABASE )
              out  << " \n";
            else
              tn::out() << " \n";
          }
        }
      }
    }
    idat++;
    ready = ( idat==MDAT-1 );
  }

  if ( data_number==-SIZETOT || data_number==-SIZE_TOT_LARGE ) {
    // size of the system matrix (manual Professional 6.266): number of
    // equations of the last solve (same metric as the band solver report
    // in so.cc: "number of equations/size of matrix").
    out << "\nSize of the system matrix is " << ini.solve_nlocal << "\n";
    out << "\n\nTotal size is " << total_size << "\n";
  }

    // post_calcul_label (manual Professional 6.904): the names of the
    // items calculated by post_calcul, one per value in the
    // node_dof_calcul order (post_calcul_names, calcul.cc). An output
    // record only: the database cannot hold names, the input ignores it.
  if ( data_number==-YES || data_number==-EVERYTHING ||
       data_number==-PRINT_LASTDATABASE ) {
    long int ncalcul_label =
      db_get_vec_if_exists<long int>( POST_CALCUL_SCAL_VEC_MAT, 0 ).size();
    if ( ncalcul_label>0 ) {
      out << db_name(POST_CALCUL_LABEL) << " ";
      for ( i=0; i<ncalcul_label; i++ )
        out << " -" << post_calcul_name(i);
      out << " \n\n";
    }
  }

  if ( data_number==-YES || data_number==-EVERYTHING ||
      data_number==-PRINT_LASTDATABASE ) {
    out << "end_data\n";
    out.close();
  }
  else tn::out() << flush;

}

// print_partialname - control_print_partialname (manual Professional
// 6.337): like control_print, but every record whose name STARTS WITH one
// of the given data item names (prefix match) is printed. The prefixes
// are the registered names of the negative data item enums in ival[]
// (e.g. -element -> "element"). Output goes to stdout, like
// control_print. The control_print_filter record (same index) applies.
void print_partialname( long int icontrol, long int version, 
  long int ival[], long int nval )

{
  long int i=0, l=0, idat=0, iprefix=0, printed_any_index=0,
    length_print_filter_index=0, max=0, index=0, end_of_data=0, ready=0, 
    test=0, ninitia=0, print_filter_index[DATA_ITEM_SIZE],
    initialization_values[DATA_ITEM_SIZE], *int_data=NULL;
  double *dval=NULL;
  std::string prefix;

  set_swit(-1,-1,"print_partialname");

  db_get_if_exists( INITIALIZATION_VALUES, 0, initialization_values, 
    ninitia );

  print_filter_index[0] = -ALL; length_print_filter_index = 1;
  if ( icontrol!=-1 ) {
    db_get_if_exists( CONTROL_PRINT_FILTER, icontrol, print_filter_index, 
      length_print_filter_index );
  }

  while ( !ready ) {
    test = 0;
    for ( iprefix=0; iprefix<nval && !test; iprefix++ ) {
      if ( ival[iprefix]>=0 ) db_error( CONTROL_PRINT_PARTIALNAME, icontrol );
      prefix = db_name(labs(ival[iprefix]));
      test = ( !strncmp( db_name(idat), prefix.c_str(), prefix.size() ) );
    }
    if ( test ) {
      if ( db_version(idat,version) ) {
        db_max_index( idat, max, version, GET );
        index = printed_any_index = 0;
        do {
          test = ( filter( print_filter_index, length_print_filter_index,
            idat, index, i, CHECK_INDEX ) );
          test = test && ( db_active_index(idat,index,version) );
          if ( test ) {
            tn::out() << db_name(idat) << "  ";
            if ( !db_no_index(idat) ) tn::out() << index << " ";
            printed_any_index = 1;
            if ( db_type(idat)==INTEGER )
              int_data = db_int( idat, index, version );
            else
              dval = db_dbl( idat, index, version );
            end_of_data = 0;
            for ( i=0; !end_of_data; i++ ) {
              test = ( filter( print_filter_index, length_print_filter_index,
                idat, index, i, CHECK_NUMBER ) );
              if ( test ) {
                if ( db_type(idat)==INTEGER ) {
                  if ( int_data[i]<0 && db_name_known(int_data[i]) )
                    tn::out() << " " << "-" << db_name(int_data[i]);
                  else
                    tn::out() << " " << int_data[i];
                }
                else if ( db_type(idat)==DOUBLE_PRECISION ) {
                  const char *kw = print_db_double_keyword( idat, index,
                    version, dval[i] );
                  if ( kw ) tn::out() << " " << kw;
                  else tn::out() << " " << dval[i];
                }
              }
              l = db_len( idat, index, version );
              if ( (i+1)==l ) end_of_data = 1;
            }
            tn::out() << " \n";
          }
          index++;
        }
        while ( index<=max );
        if ( printed_any_index ) tn::out() << " \n";
      }
    }
    idat++;
    ready = ( idat==MDAT-1 );
  }

  tn::out() << flush;

}
