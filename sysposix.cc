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
#include "pthread.h"

pthread_mutex_t mutex;
long int inext=0;
pthread_t threads[MTHREAD];

// Persistent thread pool (F6, 2026-12-07). parallel_sys_routine() used to
// create and join nthread pthreads per call (once per BiCG iteration, per
// post point, per element sweep): most of the run time of a small model
// with many threads was spent in the kernel. The workers are now created
// once and woken per call. Each call still runs the routine once on each
// of nthread worker threads (never on the main thread), so the work split
// (parallel_sys_next_of_loop) and the results are those of the old code.
// The thread_local state of a worker now lives across calls: pol() resets
// its recovery flags on entry and elem() resets the material point state
// per element, so no routine depends on a fresh thread.
static pthread_mutex_t pool_mutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t pool_work = PTHREAD_COND_INITIALIZER;
static pthread_cond_t pool_done = PTHREAD_COND_INITIALIZER;
static void (*pool_routine)(void) = NULL;
static long int pool_size = 0, pool_nrun = 0, pool_remaining = 0,
  pool_generation = 0, pool_start_generation[MTHREAD];
// C165 (2026-12-08): set in the worker threads; a parallel_sys_routine()
// call from inside a worker (exit_tn() -> post() on an input error inside
// the element loop) runs the routine serially in that worker instead of
// waiting for itself. pool_serial_depth > 0: its loops get the whole range.
static thread_local long int pool_in_worker = 0, pool_serial_depth = 0;

static void *pool_worker( void *arg )

{
  long int id = (long int) arg, seen = 0, run = 0;
  void (*routine)(void) = NULL;

  // the generation before the call that created the worker (written
  // before pthread_create): the worker runs that call however late it
  // starts
  seen = pool_start_generation[id];
  pool_in_worker = 1;
  for ( ;; ) {
    pthread_mutex_lock( &pool_mutex );
    while ( pool_generation==seen )
      pthread_cond_wait( &pool_work, &pool_mutex );
    seen = pool_generation;
    run = ( id<pool_nrun );
    routine = pool_routine;
    pthread_mutex_unlock( &pool_mutex );
    if ( run ) {
      routine();
      pthread_mutex_lock( &pool_mutex );
      pool_remaining--;
      if ( pool_remaining==0 ) pthread_cond_signal( &pool_done );
      pthread_mutex_unlock( &pool_mutex );
    }
  }
  return NULL;
}

void parallel_sys_initialize( void )

{
  pthread_mutex_init( &mutex, NULL );
}

void parallel_sys_lock( void )

{
  pthread_mutex_lock( &mutex );
}

void parallel_sys_next_of_loop( long int next_of_loop[], long int max_loop,
  long int &nloop, long int &ithread )

{
  long int i=0, nthread=0, ldum=0;
  double ddum[1];

  // called directly, outside parallel_sys_routine (a routine that must
  // run serially, e.g. parallel_contact, F6 2026-12-07): the whole range
  if ( !parallel_active || pool_serial_depth>0 ) {
    nloop = max_loop + 1;
    for ( i=0; i<nloop; i++ ) next_of_loop[i] = i;
    ithread = 0;
    return;
  }

  db( OPTIONS_PROCESSORS, 0, &nthread, ddum, ldum, VERSION_NORMAL, GET );

  parallel_sys_lock();

  inext++; 

  nloop = 1 + max_loop/nthread;
  for ( i=0; i<nloop; i++ ) {
    assert( i<=max_loop );
    next_of_loop[i] = inext*nloop + i;
  }

  ithread = inext;

  parallel_sys_unlock();

}

void parallel_sys_routine( void (*routine)(void) )

{
  long int ithread=0, nthread=0, icheck=0, ldum=0;
  double ddum[1];

  if ( pool_in_worker ) {
    pool_serial_depth++;
    routine();
    pool_serial_depth--;
    return;
  }

  parallel_active = 1;
  inext = -1;

  db( OPTIONS_PROCESSORS, 0, &nthread, ddum, ldum, VERSION_NORMAL, GET );
  if ( nthread<1 ) nthread = 1;
  if ( nthread>MTHREAD ) nthread = MTHREAD;

  // workers are created on demand and kept (thread ids 0 .. pool_size-1)
  for ( ithread=pool_size; ithread<nthread; ithread++ ) {
    pool_start_generation[ithread] = pool_generation;
    icheck = pthread_create( &threads[ithread], NULL, pool_worker,
      (void *) ithread );
    if ( icheck!=0 ) {
      cout << "Error in creating threads.\n";
      exit(TN_EXIT_STATUS);
    }
    pool_size = ithread + 1;
  }

  pthread_mutex_lock( &pool_mutex );
  pool_routine = routine;
  pool_nrun = nthread;
  pool_remaining = nthread;
  pool_generation++;
  pthread_cond_broadcast( &pool_work );
  while ( pool_remaining>0 )
    pthread_cond_wait( &pool_done, &pool_mutex );
  pthread_mutex_unlock( &pool_mutex );

  parallel_active = 0;

}

void parallel_sys_unlock( void )

{
  pthread_mutex_unlock( &mutex );
}
