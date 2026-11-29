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

  // Manual 6.368 control_restart: the calculation restarts from the
  // initial state ("calculate some path dependent behavior completely
  // from the start"). The Professional deletes element_dof /
  // element_intpnt_dof on restart. The GNU keeps the integration-point
  // state in ELEMENT_INTPNT_DOF and only rebuilds it from the (reset) node dofs
  // when ELEMENT_DOF_INITIALISED is 0 (elem.cc, options_element_dof), so
  // clearing the flag gives a fresh integration-point state.
static void restart_reset_element_state( void )

{
  long int ielem=0, max_element=0, zero=0, one=1;
  double ddum[1];

  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  for ( ielem=0; ielem<=max_element; ielem++ ) {
    if ( !db_active_index( ELEMENT, ielem, VERSION_NORMAL ) ) continue;
    db( ELEMENT_DOF_INITIALISED, ielem, &zero, ddum, one, VERSION_NORMAL, PUT );
    if ( db_version( ELEMENT_DOF_INITIALISED, VERSION_NEW ) )
      db( ELEMENT_DOF_INITIALISED, ielem, &zero, ddum, one, VERSION_NEW, PUT );
      // damage effective stress (materi.cc): part of the integration-point
      // state, reset with it (C58, = Professional 02-08-2026); zeroed, not
      // deleted, because the record is pre-allocated outside the parallel
      // element loop
    if ( db_active_index( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, ielem,
        VERSION_NORMAL ) ) {
      long int eff_len = 0;
      double eff[MPOINT*MSTRESS_EFF_SLOTS];
      db( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, ielem, &zero, eff, eff_len,
        VERSION_NORMAL, GET );
      array_set( eff, 0., eff_len );
      db( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, ielem, &zero, eff, eff_len,
        VERSION_NORMAL, PUT );
      if ( db_version( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, VERSION_NEW ) &&
          db_active_index( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, ielem,
          VERSION_NEW ) )
        db( ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE, ielem, &zero, eff,
          eff_len, VERSION_NEW, PUT );
    }
  }
}

void restart( void )

{
  long int icontrol=0, control_restart=0, length=0, swit=0,
    ldum=0, idum[1];
  double start_time_current=0., ddum[1];

  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET );
  if ( db_active_index( CONTROL_RESTART, icontrol, VERSION_NORMAL ) ) {
    swit = set_swit(-1,-1,"restart");
    if ( swit ) pri( "In routine RESTART" );
    db( CONTROL_RESTART, icontrol, &control_restart, ddum, ldum, VERSION_NORMAL, GET );
    if ( control_restart==-YES ) {
      db( TIME_CURRENT, 0, idum, &start_time_current, length, VERSION_START, GET );
      db( TIME_CURRENT, 0, idum, &start_time_current, length, VERSION_NORMAL, PUT );
      db_copy( NODE_START_REFINED, NODE, VERSION_NORMAL );
      db_copy( NODE_DOF_START_REFINED, NODE_DOF, VERSION_NORMAL );
      restart_reset_element_state();
    }
    if ( swit ) pri( "Out routine RESTART" );
  }

}
