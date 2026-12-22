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

#define EPS_ISOP 1.e-3
#define EPS_SIZE 1.e-6
#define MITER 10000
#define DELTA 1.e-4

// prism15_shape: evaluate the 15 shape functions of the serendipity
// quadratic prism at the natural point (L1,L2,zeta) and return the
// interpolated element coordinate. The formulas and the node order
// (base corners 1-3, top corners 4-6, vertical-edge mids 7-9, base
// triangle edge mids 10-12, top triangle edge mids 13-15; zeta in
// [-1,1]) are identical to the pol() PRISM15 branch in polynom.cc and
// reproduce the Professional element_intpnt_h of the corpus
// prism15.dat (dev-checked). With nnol 6 it evaluates the linear prism6
// (base corners 1-3, top corners 4-6: Lk (1-zeta)/2, Lk (1+zeta)/2;
// F5 T4 U5b, BACKLOG C125).
// With nnol 18 it evaluates the prism18 (polynom.cc prism18_shape, F5 T4
// U9b), with nnol 12 the prism12 (polynom.cc prism12_shape, F5 T4 U9c).
static void prism15_shape( double L1, double L2, double zz,
  double coords[], long int nnol, double element_coord[] )
{
  auto &ini = tn::current_run().init;
  long int inol=0, idim=0;
  double L3 = 1. - L1 - L2, N[MNOL];

  for ( inol=0; inol<nnol; inol++ ) N[inol] = 0.;
  if ( nnol==18 ) {
    // prism18 (F5 T4 U9b): tria6 x 3-node line, polynom.cc prism18_shape
    double p18[3*18];
    prism18_shape( L1, L2, zz, N, p18 );
  }
  else if ( nnol==12 ) {
    // prism12 (F5 T4 U9c): tria6 x 2-node line, polynom.cc prism12_shape
    double p12[3*12];
    prism12_shape( L1, L2, zz, N, p12 );
  }
  else if ( nnol==6 ) {
    double Lk[3] = { L1, L2, L3 };
    for ( long int k=0; k<3; k++ ) {
      N[k] = 0.5*Lk[k]*(1.-zz);
      N[3+k] = 0.5*Lk[k]*(1.+zz);
    }
  }
  else {
    double Lk[3] = { L1, L2, L3 };
    for ( long int k=0; k<3; k++ )
      N[k] = 0.5*Lk[k]*(1.-zz)*(2.*Lk[k]-2.-zz);
    for ( long int k=0; k<3; k++ )
      N[3+k] = 0.5*Lk[k]*(1.+zz)*(2.*Lk[k]-2.+zz);
    for ( long int k=0; k<3; k++ )
      N[6+k] = Lk[k]*(1.-zz*zz);
    N[9] = 2.*L1*L2*(1.-zz);
    N[10] = 2.*L2*L3*(1.-zz);
    N[11] = 2.*L3*L1*(1.-zz);
    N[12] = 2.*L1*L2*(1.+zz);
    N[13] = 2.*L2*L3*(1.+zz);
    N[14] = 2.*L3*L1*(1.+zz);
  }

  array_set( element_coord, 0., ini.ndim );
  for ( inol=0; inol<nnol; inol++ ) {
    for ( idim=0; idim<ini.ndim; idim++ )
      element_coord[idim] += N[inol]*coords[inol*ini.ndim+idim];
  }
}

long int point_el( double point[], double coords[], double weight[],
  long int name, long int nnol, double eps_iso )

{
  auto &ini = tn::current_run().init;
  long int found=1, idim=0, inol=0, jnol=0, knol=0, lnol=0, i=0,
    inol_xi=0, inol_eta=0, inol_zeta=0, nnol_xi=1, nnol_eta=1, 
    nnol_zeta=1, iiso=0, iter=0, converged=0;
  double dist_high=0., dist_low=0., dist_old=0., dist_tmp=0.,
    element_largest_size=0.,
    tmp=0., step=1., point_distance=0., total=0.,
    L1=0., L2=0., L3=0., L4=0., h_xi[MNOL], h_eta[MNOL], 
    h_zeta[MNOL], element_coord[MDIM], 
    ddum[MPOINT*MDIM*MNOL], iso[MDIM], iso_old[MDIM], 
    iso_new[MDIM], iso_tmp[MDIM], work[MNOL];

  if ( name==-TRUSS || name==-BEAM || name==-TRUSSBEAM ||
    name==-SPRING1 || name==-SPRING2 || name==-CONTACTSPRING ) return 0;

  if      ( name==-TRIA3 || name==-TRIA6 ) {
    if ( name==-TRIA3 ) {
      inol = 0;
      jnol = 1;
      knol = 2;
    }
    else {
      assert( name==-TRIA6 );
      inol = 0;
      jnol = 2;
      knol = 5;
    }
    project_point_on_triangle( point, &coords[inol*ini.ndim], &coords[jnol*ini.ndim],
      &coords[knol*ini.ndim], work );
    L1 = work[0];
    L2 = work[1];
    L3 = work[2];
    if      ( L1<-eps_iso ) 
      found = 0;
    else if ( L2<-eps_iso ) 
      found = 0;
    else if ( L3<-eps_iso ) 
      found = 0;
    else if ( L1>(1.+eps_iso) ) 
      found = 0;
    else if ( L2>(1.+eps_iso) ) 
      found = 0;
    else if ( L3>(1.+eps_iso) ) 
      found = 0;
    else {
      if ( name==-TRIA3 ) {
        weight[0] = L1;
        weight[1] = L2;
        weight[2] = L3;
      }
      else {
        assert( name==-TRIA6 );
        weight[0] = (2.*L1-1.)*L1;
        weight[1] = 4.*L1*L2;
        weight[2] = (2.*L2-1.)*L2;
        weight[3] = 4.*L3*L1;
        weight[4] = 4.*L2*L3;
        weight[5] = (2.*L3-1.)*L3;
      }
    }
  }
  else if ( name==-TET4 || name==-TET10 ) {
    if ( name==-TET4 ) {
      inol = 0;
      jnol = 1;
      knol = 2;
      lnol = 3;
    }
    else {
      assert( name==-TET10 );
      inol = 0;
      jnol = 2;
      knol = 5;
      lnol = 9;
    }
    total = tetrahedron_volume( &coords[inol*ini.ndim], &coords[jnol*ini.ndim], 
      &coords[knol*ini.ndim], &coords[lnol*ini.ndim] ) ;
    if ( total<1.e-10 ) {
      found = 0;
    }
    else {
      tmp = tetrahedron_volume( &coords[jnol*ini.ndim], &coords[knol*ini.ndim],
        &coords[lnol*ini.ndim], point );
      L1 = tmp / total;
      tmp = tetrahedron_volume( &coords[inol*ini.ndim], &coords[knol*ini.ndim],
        &coords[lnol*ini.ndim], point );
      L2 = tmp / total;
      tmp = tetrahedron_volume( &coords[inol*ini.ndim], &coords[jnol*ini.ndim],
        &coords[lnol*ini.ndim], point );
      L3 = tmp / total;
      L4 = 1. - L1 - L2 -L3;
      if ( name==-TET4 ) {
        weight[0] = L1;
        weight[1] = L2;
        weight[2] = L3;
        weight[3] = 1. - L1 - L2 - L3;
      }
      else {
        assert( name==-TET10 );
        weight[0] = (2.*L1-1.)*L1;
        weight[1] = 4.*L1*L2;
        weight[2] = (2.*L2-1.)*L2;
        weight[3] = 4.*L3*L1;
        weight[4] = 4.*L2*L3;
        weight[5] = (2.*L3-1.)*L3;
        weight[6] = 4.*L1*L4;
        weight[7] = 4.*L2*L4;
        weight[8] = 4.*L3*L4;
        weight[9] = (2.*L4-1.)*L4;
      }
      for ( idim=0; idim<ini.ndim; idim++ ) {
        work[idim] = 0.;
        for ( i=0; i<nnol; i++ )
          work[idim] += weight[i] * coords[i*ini.ndim+idim];
      }
      if ( L1<-eps_iso || L1>(1.+eps_iso) ||
           L2<-eps_iso || L2>(1.+eps_iso) ||
           L3<-eps_iso || L3>(1.+eps_iso) ||
           L4<-eps_iso || L4>(1.+eps_iso) ||
           ( scalar_dabs(point[0]-work[0]) > EPS_SIZE ) ||
           ( scalar_dabs(point[1]-work[1]) > EPS_SIZE ) ||
           ( scalar_dabs(point[2]-work[2]) > EPS_SIZE )
         ) found = 0;
    }
  }
  else if ( name==-PRISM15 || name==-PRISM6 || name==-PRISM18 ||
            name==-PRISM12 ) {
    // parametric localization for the 15-node quadratic prism (and the
    // linear prism6, F5 T4 U5b): Newton
    // over the natural coordinates (L1, L2, zeta in [-1,1], L3 =
    // 1-L1-L2) minimizing the distance to the point. Mirrors the
    // generic hex/quad Newton of the branch below with the prism15
    // shape functions of prism15_shape().
    array_set( element_coord, 0., ini.ndim );
    for ( inol=0; inol<nnol; inol++ ) {
      for ( idim=0; idim<ini.ndim; idim++ )
        element_coord[idim] += coords[inol*ini.ndim+idim]/nnol;
    }
    element_largest_size = -1.;
    for ( inol=0; inol<nnol; inol++ ) {
      tmp = array_distance( element_coord, &coords[inol*ini.ndim], work, ini.ndim );
      if ( tmp>element_largest_size ) element_largest_size = tmp;
    }
    point_distance = array_distance( element_coord, point, work, ini.ndim );
    if ( point_distance>(1.+EPS_SIZE)*element_largest_size )
      found = 0;
    else {
      converged = 0;
      array_set( iso_old, 0., MDIM );
      array_set( iso_new, 0., MDIM );
      iso_old[0] = 1./3.;
      iso_old[1] = 1./3.;
      for ( iter=0; iter<=MITER; iter++ ) {
        prism15_shape( iso_old[0], iso_old[1], iso_old[2], coords, nnol,
          element_coord );
        if ( converged )
          break;
        else {
          dist_old = array_distance( element_coord, point, work, ini.ndim );
          // use new iso-parametric coordinates if distance decreases
          if ( iter>0 && dist_old>dist_tmp ) {
            step = step / 2.;
            dist_old = dist_tmp;
            array_move( iso_tmp, iso_old, ini.ndim );
          }
          else
            step = 1.;
          converged = 1;
          for ( iiso=0; iiso<ini.ndim; iiso++ ) {
            // central differences of the distance wrt the natural coord
            array_move( iso_old, iso, MDIM );
            iso[iiso] = iso_old[iiso] + DELTA;
            prism15_shape( iso[0], iso[1], iso[2], coords, nnol,
              element_coord );
            dist_high = array_distance( element_coord, point, work, ini.ndim );
            array_move( iso_old, iso, MDIM );
            iso[iiso] = iso_old[iiso] - DELTA;
            prism15_shape( iso[0], iso[1], iso[2], coords, nnol,
              element_coord );
            dist_low = array_distance( element_coord, point, work, ini.ndim );
            iso_new[iiso] = iso_old[iiso];
            if ( scalar_dabs(dist_high-dist_low)>
                EPS_SIZE*element_largest_size ) {
              tmp = step*dist_old*2.*DELTA/(ini.ndim*(dist_low-dist_high));
              iso_new[iiso] += tmp;
              if ( scalar_dabs(tmp)>EPS_SIZE ) converged = 0;
            }
          }
          dist_tmp = dist_old;
          array_move( iso_old, iso_tmp, MDIM );
          array_move( iso_new, iso_old, MDIM );
        }
      }
      L1 = iso_old[0];
      L2 = iso_old[1];
      L3 = 1. - L1 - L2;
      if ( L1<(-eps_iso) || L1>(1.+eps_iso) ||
           L2<(-eps_iso) || L2>(1.+eps_iso) ||
           L3<(-eps_iso) || L3>(1.+eps_iso) ||
           iso_old[2]<(-(1.+eps_iso)) || iso_old[2]>(1.+eps_iso) ||
           dist_old>element_largest_size*eps_iso || !converged )
        found = 0;
      else {
        // final shape values for the caller (dof interpolation)
        double Lk[3] = { L1, L2, L3 }, zz = iso_old[2];
        for ( inol=0; inol<nnol; inol++ ) weight[inol] = 0.;
        if ( name==-PRISM18 ) {
          double p18[3*18];
          prism18_shape( L1, L2, zz, weight, p18 );
        }
        else if ( name==-PRISM12 ) {
          double p12[3*12];
          prism12_shape( L1, L2, zz, weight, p12 );
        }
        else if ( name==-PRISM6 ) {
          for ( long int k=0; k<3; k++ ) {
            weight[k] = 0.5*Lk[k]*(1.-zz);
            weight[3+k] = 0.5*Lk[k]*(1.+zz);
          }
        }
        else {
        for ( long int k=0; k<3; k++ ) {
          weight[k] = 0.5*Lk[k]*(1.-zz)*(2.*Lk[k]-2.-zz);
          weight[3+k] = 0.5*Lk[k]*(1.+zz)*(2.*Lk[k]-2.+zz);
          weight[6+k] = Lk[k]*(1.-zz*zz);
        }
        weight[9] = 2.*L1*L2*(1.-zz);
        weight[10] = 2.*L2*L3*(1.-zz);
        weight[11] = 2.*L3*L1*(1.-zz);
        weight[12] = 2.*L1*L2*(1.+zz);
        weight[13] = 2.*L2*L3*(1.+zz);
        weight[14] = 2.*L3*L1*(1.+zz);
        }
      }
    }
  }
  else {
    if      ( name==-BAR2 ) 
      nnol_xi = 2;
    else if ( name==-BAR3 ) 
      nnol_xi = 3;
    else if ( name==-BAR4 ) 
      nnol_xi = 4;
    else if ( name==-QUAD4 ) {
      nnol_xi = 2;
      nnol_eta = 2;
    }
    else if ( name==-QUAD9) {
      nnol_xi = 3;
      nnol_eta = 3;
    }
    else if ( name==-QUAD6 ) {
      // continuum quad6: 3 nodes along xi, 2 along eta
      nnol_xi = 3;
      nnol_eta = 2;
    }
    else if ( name==-QUAD16 ) {
      nnol_xi = 4;
      nnol_eta = 4;
    }
    else if ( name==-HEX8 ) {
      nnol_xi = 2;
      nnol_eta = 2;
      nnol_zeta = 2;
    }
    else if ( name==-HEX27) {
      nnol_xi = 3;
      nnol_eta = 3;
      nnol_zeta = 3;
    }
    else {
      assert( name==-HEX64 );
      nnol_xi = 4;
      nnol_eta = 4;
      nnol_zeta = 4;
    }
      // average element coordinate
    array_set( element_coord, 0., ini.ndim );
    for ( inol=0; inol<nnol; inol++ ) {
      for ( idim=0; idim<ini.ndim; idim++ )
        element_coord[idim] += coords[inol*ini.ndim+idim]/nnol;
    }
      // maximum element size
    element_largest_size = -1.;
    for ( inol=0; inol<nnol; inol++ ) {
      tmp = array_distance( element_coord, &coords[inol*ini.ndim], work, 
        ini.ndim );
      if ( tmp>element_largest_size ) element_largest_size = tmp;
    }
    point_distance = array_distance( element_coord, point, 
      work, ini.ndim );
    if ( point_distance>(1.+EPS_SIZE)*element_largest_size )
      found = 0;
    else {
        /* iterate with the iso parametric coordinates such that these
           minimize the distance between the point and the element */
      converged=0; 
      array_set( iso_old, 0., MDIM ); 
      array_set( iso_new, 0., MDIM );
      for ( iter=0; iter<=MITER; iter++ ) {
        interpolation_polynomial( iso_old[0], nnol_xi, h_xi, ddum );
        interpolation_polynomial( iso_old[1], nnol_eta, h_eta, ddum );
        interpolation_polynomial( iso_old[2], nnol_zeta, h_zeta, ddum );
        inol = 0; array_set( element_coord, 0., ini.ndim );
        for ( inol_zeta=0; inol_zeta<nnol_zeta; inol_zeta++ ) {
          for ( inol_eta=0; inol_eta<nnol_eta; inol_eta++ ) {
            for ( inol_xi=0; inol_xi<nnol_xi; inol_xi++ ) {
              weight[inol] = h_xi[inol_xi]*h_eta[inol_eta]*
                h_zeta[inol_zeta];
              for ( idim=0; idim<ini.ndim; idim++ ) element_coord[idim] += 
                weight[inol] * coords[inol*ini.ndim+idim];
              inol++;
            }
          }
        }
        if ( converged )
          break;
        else {
          dist_old = array_distance( element_coord, point, work, ini.ndim );
              // use new iso-parametric coordinates if distance decreases
          if ( iter>0 && dist_old>dist_tmp ) {
            step = step / 2.;
            dist_old = dist_tmp;
            array_move( iso_tmp, iso_old, ini.ndim );
          }
          else
            step = 1.;
          converged = 1;
          for ( iiso=0; iiso<ini.ndim; iiso++ ) {
              /* central differences to determine derivative of
                 distance with respect to iso parametric coordinates */
            array_move( iso_old, iso, MDIM ); 
            iso[iiso] = iso_old[iiso] + DELTA;
            interpolation_polynomial( iso[0], nnol_xi, h_xi, ddum );
            interpolation_polynomial( iso[1], nnol_eta, h_eta, ddum );
            interpolation_polynomial( iso[2], nnol_zeta, h_zeta, ddum );
            inol = 0; array_set( element_coord, 0., ini.ndim );
            for ( inol_zeta=0; inol_zeta<nnol_zeta; inol_zeta++ ) {
              for ( inol_eta=0; inol_eta<nnol_eta; inol_eta++ ) {
                for ( inol_xi=0; inol_xi<nnol_xi; inol_xi++ ) {
                  weight[inol] = h_xi[inol_xi]*h_eta[inol_eta]*
                    h_zeta[inol_zeta];
                  for ( idim=0; idim<ini.ndim; idim++ ) 
                    element_coord[idim] += weight[inol] * 
                    coords[inol*ini.ndim+idim];
                  inol++;
                }
              }
            }
            dist_high = array_distance( element_coord, point, work, ini.ndim );
            array_move( iso_old, iso, MDIM ); 
            iso[iiso] = iso_old[iiso] - DELTA;
            interpolation_polynomial( iso[0], nnol_xi, h_xi, ddum );
            interpolation_polynomial( iso[1], nnol_eta, h_eta, ddum );
            interpolation_polynomial( iso[2], nnol_zeta, h_zeta, ddum );
            inol = 0; array_set( element_coord, 0., ini.ndim );
            for ( inol_zeta=0; inol_zeta<nnol_zeta; inol_zeta++ ) {
              for ( inol_eta=0; inol_eta<nnol_eta; inol_eta++ ) {
                for ( inol_xi=0; inol_xi<nnol_xi; inol_xi++ ) {
                  weight[inol] = h_xi[inol_xi]*h_eta[inol_eta]*
                    h_zeta[inol_zeta];
                  for ( idim=0; idim<ini.ndim; idim++ ) 
                    element_coord[idim] += 
                    weight[inol] * coords[inol*ini.ndim+idim];
                  inol++;
                }
              }
            }
            dist_low = array_distance( element_coord, point, work, ini.ndim );
            iso_new[iiso] = iso_old[iiso];
            if ( scalar_dabs(dist_high-dist_low)>
                EPS_SIZE*element_largest_size ) {
              tmp = step*dist_old*2.*DELTA/(ini.ndim*(dist_low-dist_high));
              iso_new[iiso] += tmp;
              if ( scalar_dabs(tmp)>EPS_SIZE ) converged = 0;
            }
          }
          dist_tmp = dist_old;
          array_move( iso_old, iso_tmp, MDIM );
          array_move( iso_new, iso_old, MDIM );
        }
      }
      if ( iso_old[0]<(-(1.+eps_iso)) || iso_old[0]>(1.+eps_iso) ||
           iso_old[1]<(-(1.+eps_iso)) || iso_old[1]>(1.+eps_iso) ||
           iso_old[2]<(-(1.+eps_iso)) || iso_old[2]>(1.+eps_iso) ||
           dist_old>element_largest_size*eps_iso || !converged ) found = 0;
    }
  }

  return found;
}
