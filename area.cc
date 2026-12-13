/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is element_edge in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.


    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software Foundation 
    59 Temple Place, Suite 330, Boston, MA, 02111-1307, USA
*/

#include "tochnog.h"

#define MTYPES 11

// companion items for the convection/radiation edge families
// (condif_convection_edge_normal / condif_radiation_edge_normal, the
// Professional names of the legacy condif_convection / condif_radiation).
// which: 0=_ELEMENT 1=_ELEMENT_GROUP 2=_ELEMENT_SIDE 3=_NODE
// 4=_ELEMENT_NODE
static long int conv_rad_companion( long int master, long int which )
{
  static long int convection[] = {
    CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT,
    CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_GROUP,
    CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_SIDE,
    CONDIF_CONVECTION_EDGE_NORMAL_NODE,
    CONDIF_CONVECTION_EDGE_NORMAL_ELEMENT_NODE };
  static long int radiation[] = {
    CONDIF_RADIATION_EDGE_NORMAL_ELEMENT,
    CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_GROUP,
    CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_SIDE,
    CONDIF_RADIATION_EDGE_NORMAL_NODE,
    CONDIF_RADIATION_EDGE_NORMAL_ELEMENT_NODE };
  return ( master==CONDIF_CONVECTION_EDGE_NORMAL ?
    convection[which] : radiation[which] );
}

static long int conv_rad_is_master( long int item )
{
  return item==CONDIF_CONVECTION_EDGE_NORMAL ||
    item==CONDIF_RADIATION_EDGE_NORMAL;
}

// companion items for the edge-normal flux families: the groundflow water
// flux (groundflow_flux_edge_normal) and the condif heat flux
// (condif_heat_edge_normal) share the same machinery. which selects:
// 0=_ELEMENT 1=_ELEMENT_GROUP 2=_ELEMENT_SIDE 3=_SINE 4=_TIME 5=_FACTOR
// 6=_NODE 7=_ELEMENT_NODE 8=_ELEMENT_NODE_FACTOR
static long int flux_edge_companion( long int master, long int which )
{
  static long int groundflow[] = {
    GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT,
    GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_GROUP,
    GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_SIDE,
    GROUNDFLOW_FLUX_EDGE_NORMAL_SINE,
    GROUNDFLOW_FLUX_EDGE_NORMAL_TIME,
    GROUNDFLOW_FLUX_EDGE_NORMAL_FACTOR,
    GROUNDFLOW_FLUX_EDGE_NORMAL_NODE,
    GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE,
    GROUNDFLOW_FLUX_EDGE_NORMAL_ELEMENT_NODE_FACTOR };
  static long int condif[] = {
    CONDIF_HEAT_EDGE_NORMAL_ELEMENT,
    CONDIF_HEAT_EDGE_NORMAL_ELEMENT_GROUP,
    CONDIF_HEAT_EDGE_NORMAL_ELEMENT_SIDE,
    CONDIF_HEAT_EDGE_NORMAL_SINE,
    CONDIF_HEAT_EDGE_NORMAL_TIME,
    CONDIF_HEAT_EDGE_NORMAL_FACTOR,
    CONDIF_HEAT_EDGE_NORMAL_NODE,
    CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE,
    CONDIF_HEAT_EDGE_NORMAL_ELEMENT_NODE_FACTOR };
  return ( master==GROUNDFLOW_FLUX_EDGE_NORMAL ? groundflow[which] : condif[which] );
}

static long int flux_edge_is_master( long int item )
{
  return item==GROUNDFLOW_FLUX_EDGE_NORMAL || item==CONDIF_HEAT_EDGE_NORMAL;
}

// companion items for the force_element_edge families (Professional
// force_edge_*): _ELEMENT _ELEMENT_GROUP _ELEMENT_SIDE _NODE
// _ELEMENT_NODE _NODE_FACTOR(DOUBLE, normal family only)
static long int force_edge_companion( long int master, long int which )
{
  static long int edge[] = {
    FORCE_ELEMENT_EDGE_ELEMENT,
    FORCE_ELEMENT_EDGE_ELEMENT_GROUP,
    FORCE_ELEMENT_EDGE_ELEMENT_SIDE,
    FORCE_ELEMENT_EDGE_NODE,
    FORCE_ELEMENT_EDGE_ELEMENT_NODE,
    -1 };
  static long int normal[] = {
    FORCE_ELEMENT_EDGE_NORMAL_ELEMENT,
    FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_GROUP,
    FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_SIDE,
    FORCE_ELEMENT_EDGE_NORMAL_NODE,
    FORCE_ELEMENT_EDGE_NORMAL_ELEMENT_NODE,
    FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR };
  static long int water[] = {
    FORCE_ELEMENT_EDGE_WATER_ELEMENT,
    FORCE_ELEMENT_EDGE_WATER_ELEMENT_GROUP,
    FORCE_ELEMENT_EDGE_WATER_ELEMENT_SIDE,
    FORCE_ELEMENT_EDGE_WATER_NODE,
    FORCE_ELEMENT_EDGE_WATER_ELEMENT_NODE,
    -1 };
  static long int projected[] = {
    FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT,
    FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_GROUP,
    FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_SIDE,
    FORCE_ELEMENT_EDGE_PROJECTED_NODE,
    FORCE_ELEMENT_EDGE_PROJECTED_ELEMENT_NODE,
    FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR };
  if ( master==FORCE_ELEMENT_EDGE ) return edge[which];
  if ( master==FORCE_ELEMENT_EDGE_NORMAL ) return normal[which];
  if ( master==FORCE_ELEMENT_EDGE_WATER ) return water[which];
  if ( master==FORCE_ELEMENT_EDGE_PROJECTED ) return projected[which];
  return -1;
}

// control_support_edge_normal_stiffness_freeze (manual 6.381, C38,
// measured on the Professional 02-08-2026): a -yes record at control index
// i has no effect during index i; at its END the support stiffness forces
// k u (normal and tangential, from the total displacements) are frozen at
// their present value and stay frozen in the following indices; a later
// -yes captures k u again at the end of its own index. A record at index 0
// (before the first time step) captures before the first step. The GNU
// keeps the record image of the displacements (the forces follow from k
// and the fixed side normal); while frozen the stiffness forces use them
// and the iteration matrix drops k*dt (damping and density stay).
// Class D (owner 2026-11-26, DIVERGENCES SUPPORT-FREEZE-NO): a -no record
// releases the forces at the end of its index; the Professional ignores
// -no and keeps them frozen.
static long int sen_freeze_active = 0, sen_freeze_last_icontrol = -1,
  sen_freeze_max_node = -1;
static double *sen_freeze_dis = NULL;

static void support_edge_normal_freeze_capture( void )
{
  long int inod=0, idim=0, max_node=-1;

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  if ( max_node<0 ) return;
  if ( sen_freeze_dis ) delete[] sen_freeze_dis;
  sen_freeze_dis = get_new_dbl( (1+max_node)*MDIM );
  array_set( sen_freeze_dis, 0., (1+max_node)*MDIM );
  sen_freeze_max_node = max_node;
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE_DOF, inod, VERSION_NORMAL ) ) continue;
    double *node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
    for ( idim=0; idim<ndim; idim++ )
      sen_freeze_dis[inod*MDIM+idim] = node_dof[dis_indx+idim*nder];
  }
}

// Called once per step from step_start() (single thread): when the control
// index changed, apply in ascending order the freeze records of the
// indices that ended (the previous one, and on the first call every index
// below the first one run, e.g. index 0).
void support_edge_normal_freeze_update( void )
{
  long int icontrol=0, ldum=0, from=0, to=0, j=0, sw=0;
  double ddum[1];

  db( ICONTROL, 0, &icontrol, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  if ( icontrol==sen_freeze_last_icontrol ) return;
  if ( sen_freeze_last_icontrol<0 ) { from = 0; to = icontrol-1; }
  else if ( icontrol>sen_freeze_last_icontrol ) {
    from = sen_freeze_last_icontrol; to = icontrol-1;
  }
  else { from = sen_freeze_last_icontrol; to = sen_freeze_last_icontrol; }
  sen_freeze_last_icontrol = icontrol;
  if ( !materi_displacement ) return;
  for ( j=from; j<=to; j++ ) {
    if ( !db_active_index( CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE, j,
         VERSION_NORMAL ) ) continue;
    db( CONTROL_SUPPORT_EDGE_NORMAL_STIFFNESS_FREEZE, j, &sw, ddum, ldum,
      VERSION_NORMAL, GET );
    if ( sw==-YES ) {
      support_edge_normal_freeze_capture();
      sen_freeze_active = 1;
    }
    else sen_freeze_active = 0;
  }
}

// Sprint 13 lot 1: the support_edge_normal family companions (same
// index): element / element_group / element_side (element-level) and
// node / element_node (node-level)
static long int support_edge_companion( long int which )
{
  static long int sup[] = {
    SUPPORT_EDGE_NORMAL_ELEMENT,
    SUPPORT_EDGE_NORMAL_ELEMENT_GROUP,
    SUPPORT_EDGE_NORMAL_ELEMENT_SIDE,
    SUPPORT_EDGE_NORMAL_NODE,
    SUPPORT_EDGE_NORMAL_ELEMENT_NODE,
    -1 };
  return sup[which];
}

static long int force_edge_is_master( long int item )
{
  return item==FORCE_ELEMENT_EDGE || item==FORCE_ELEMENT_EDGE_NORMAL ||
    item==FORCE_ELEMENT_EDGE_WATER || item==FORCE_ELEMENT_EDGE_PROJECTED;
}

// C39-UPD2: the spatial factor of force_edge and force_edge_normal
// (force_edge_factor / force_edge_normal_factor) is a distribution over
// the material, so it is evaluated at the reference coordinates
// (node_start_refined), not at the moved mesh. Measured on the
// Professional 02-08-2026 with a rigidly translating block (factor 1+y
// keeps its reference value) and Pro test update2 (an end moment
// 0.5-0.1y over the section: at the current y the moment turns into a
// net axial force -1e6*u and the solution diverges). Falls back to the
// current coordinates when the node has no reference record.
static double *edge_factor_coord( long int inod, double *current_coord )
{
  if ( db_active_index( NODE_START_REFINED, inod, VERSION_NORMAL ) )
    return db_dbl( NODE_START_REFINED, inod, VERSION_NORMAL );
  return current_coord;
}

// C135 / C154 (2026-11-29): consistent integration over a QUADRATIC side
// (a 3-node edge in 2D, the 9-node face of a -hex27). For side node k:
//   w[k]          = integral of N_k |J| over the side (4x4 Gauss points),
//   n[k*ndim..]   = unit vector of the integral of N_k n |J|, oriented
//                   outward (positive inner product with out_vec),
//   nvec_int[k*ndim..] = the integral of N_k n |J| itself (vector).
// A side load q then gives the nodal force q w[k] (fixed direction) or
// q nvec_int[k] (normal direction): the consistent vector load, whose
// resultant is exactly q times the projected area. The chord / flat
// corner face lost about 6.5 % of the load on a 36 degree ring sector
// (Professional other/map1). Measured on the Professional 02-08-2026:
// force_edge = the 4-point consistent loads to 1e-7 (quad9 edge and
// hex27 face). For force_edge_normal the Professional applies w[k]
// times a nodal normal, which overestimates the resultant on curved
// sides (hex27 dome: 1.027 instead of 1); GNU keeps the exact vector
// integral (owner decision 2026-11-29, DIVERGENCES C135-EDGE-NORMAL).
// n[] (unit) stays the direction of the normal supports. Linear
// sides keep the lumped scheme (the Professional lumps them: map1 -hex8
// phase equal to 1.6e-11). Side node order: along the edge (2D), lattice
// i fastest (hex27 face). Returns 0 when the side is not quadratic.
// C133: shape functions of the quadratic prism faces at (s,t): the tria6
// end face (s = L1, t = L2), the 3x3 lattice (prism18 lateral face), the
// 3x2 lattice (prism12 lateral face: quadratic along the tria6 edge,
// linear in zeta) and the 8-node serendipity face (prism15 lateral face,
// the 3x3 lattice without its centre).
enum { FACE_NONE=0, FACE_TRIA6, FACE_QUAD9, FACE_QUAD6, FACE_QUAD8 };

static void prism_face_shape( long int face, double s, double t,
  double N[], double dNs[], double dNt[] )
{
  long int i=0, j=0, k=0;
  double L[3], dL[3], M[3], dM[3];

  if ( face==FACE_TRIA6 ) {
    double h18[18], p18[3*18];
    prism18_shape( s, t, -1., h18, p18 );
    for ( k=0; k<6; k++ ) {
      N[k] = h18[k];
      dNs[k] = p18[0*18+k];
      dNt[k] = p18[1*18+k];
    }
    return;
  }
  if ( face==FACE_QUAD8 ) {
    const double si[8] = { -1., 0., 1., -1., 1., -1., 0., 1. };
    const double ti[8] = { -1., -1., -1., 0., 0., 1., 1., 1. };
    for ( k=0; k<8; k++ ) {
      if ( si[k]!=0. && ti[k]!=0. ) {
        N[k] = 0.25*(1.+si[k]*s)*(1.+ti[k]*t)*(si[k]*s+ti[k]*t-1.);
        dNs[k] = 0.25*si[k]*(1.+ti[k]*t)*(2.*si[k]*s+ti[k]*t);
        dNt[k] = 0.25*ti[k]*(1.+si[k]*s)*(si[k]*s+2.*ti[k]*t);
      }
      else if ( si[k]==0. ) {
        N[k] = 0.5*(1.-s*s)*(1.+ti[k]*t);
        dNs[k] = -s*(1.+ti[k]*t);
        dNt[k] = 0.5*(1.-s*s)*ti[k];
      }
      else {
        N[k] = 0.5*(1.+si[k]*s)*(1.-t*t);
        dNs[k] = 0.5*si[k]*(1.-t*t);
        dNt[k] = -t*(1.+si[k]*s);
      }
    }
    return;
  }
  L[0] = 0.5*s*(s-1.); L[1] = 1.-s*s; L[2] = 0.5*s*(s+1.);
  dL[0] = s-0.5; dL[1] = -2.*s; dL[2] = s+0.5;
  long int nj = ( face==FACE_QUAD6 ) ? 2 : 3;
  if ( nj==2 ) {
    M[0] = 0.5*(1.-t); M[1] = 0.5*(1.+t);
    dM[0] = -0.5; dM[1] = 0.5;
  }
  else {
    M[0] = 0.5*t*(t-1.); M[1] = 1.-t*t; M[2] = 0.5*t*(t+1.);
    dM[0] = t-0.5; dM[1] = -2.*t; dM[2] = t+0.5;
  }
  for ( j=0; j<nj; j++ )
    for ( i=0; i<3; i++ ) {
      N[j*3+i] = L[i]*M[j];
      dNs[j*3+i] = dL[i]*M[j];
      dNt[j*3+i] = L[i]*dM[j];
    }
}

// C133: the consistent integrals of quadratic_side_integrals() over one
// prism face (7-point Dunavant rule on the tria6 face, 4x4 Gauss points
// on the lateral faces). Same outputs as quadratic_side_integrals().
static void prism_face_integrals( long int face, long int nnol_side,
  long int side_nodes[], double coord[], double out_vec[], double w[],
  double n[], double nvec_int[] )
{
  const double gp[4] = { -0.861136311594052575, -0.339981043584856265,
    0.339981043584856265, 0.861136311594052575 };
  const double gw[4] = { 0.347854845137453857, 0.652145154862546143,
    0.652145154862546143, 0.347854845137453857 };
  double s15 = sqrt( 15. );
  double ta = (6.+s15)/21., tb = (9.-2.*s15)/21.;
  double tc = (6.-s15)/21., td = (9.+2.*s15)/21.;
  double wa = (155.+s15)/2400., wc = (155.-s15)/2400.;
  double tpt[7][2] = { {1./3.,1./3.}, {tb,ta}, {ta,tb}, {ta,ta}, {td,tc},
    {tc,td}, {tc,tc} };
  double twt[7] = { 9./80., wa, wa, wa, wc, wc, wc };
  long int k=0, ip=0, npt=0, idim=0;
  double N[9], dNs[9], dNt[9], acc[9*MDIM];

  npt = ( face==FACE_TRIA6 ) ? 7 : 16;
  for ( k=0; k<nnol_side; k++ ) w[k] = 0.;
  array_set( acc, 0., nnol_side*ndim );
  for ( ip=0; ip<npt; ip++ ) {
    double s=0., t=0., wt=0., a[MDIM], b[MDIM], nvec[MDIM], jac=0.;
    if ( face==FACE_TRIA6 ) {
      s = tpt[ip][0]; t = tpt[ip][1]; wt = twt[ip];
    }
    else {
      s = gp[ip%4]; t = gp[ip/4]; wt = gw[ip%4]*gw[ip/4];
    }
    prism_face_shape( face, s, t, N, dNs, dNt );
    array_set( a, 0., MDIM ); array_set( b, 0., MDIM );
    for ( k=0; k<nnol_side; k++ )
      for ( idim=0; idim<3; idim++ ) {
        double x = coord[side_nodes[k]*ndim+idim];
        a[idim] += dNs[k]*x;
        b[idim] += dNt[k]*x;
      }
    array_outproduct_3D( a, b, nvec );
    if ( array_inproduct( nvec, out_vec, ndim )<0. )
      array_multiply( nvec, nvec, -1., ndim );
    jac = array_size( nvec, ndim );
    for ( k=0; k<nnol_side; k++ ) {
      w[k] += N[k]*jac*wt;
      for ( idim=0; idim<ndim; idim++ )
        acc[k*ndim+idim] += N[k]*nvec[idim]*wt;
    }
  }
  for ( k=0; k<nnol_side; k++ ) {
    array_move( &acc[k*ndim], &nvec_int[k*ndim], ndim );
    array_move( &acc[k*ndim], &n[k*ndim], ndim );
    array_normalize( &n[k*ndim], ndim );
  }
}

static long int quadratic_side_integrals( long int name, long int nnol_side,
  long int side_nodes[], double coord[], double out_vec[], double w[],
  double n[], double nvec_int[] )
{
  const double gp[4] = { -0.861136311594052575, -0.339981043584856265,
    0.339981043584856265, 0.861136311594052575 };
  const double gw[4] = { 0.347854845137453857, 0.652145154862546143,
    0.652145154862546143, 0.347854845137453857 };
  long int k=0, i=0, j=0, ig=0, jg=0, idim=0;
  double L[3], dL[3], Lj[3], dLj[3], acc[27*MDIM];

  if ( !( (ndim==2 && nnol_side==3) ||
          (ndim==3 && name==-HEX27 && nnol_side==9) ) ) return 0;
  for ( k=0; k<nnol_side; k++ ) w[k] = 0.;
  array_set( acc, 0., nnol_side*ndim );
  for ( ig=0; ig<4; ig++ ) {
    double s = gp[ig];
    L[0] = 0.5*s*(s-1.); L[1] = 1.-s*s; L[2] = 0.5*s*(s+1.);
    dL[0] = s-0.5; dL[1] = -2.*s; dL[2] = s+0.5;
    for ( jg=0; jg<(ndim==2?1:4); jg++ ) {
      double gwt = gw[ig], nvec[MDIM], a[MDIM], b[MDIM], jac=0.;
      array_set( a, 0., MDIM ); array_set( b, 0., MDIM );
      if ( ndim==2 ) {
        for ( i=0; i<3; i++ )
          for ( idim=0; idim<2; idim++ )
            a[idim] += dL[i]*coord[side_nodes[i]*ndim+idim];
        nvec[0] = a[1]; nvec[1] = -a[0];
      }
      else {
        double t = gp[jg];
        gwt *= gw[jg];
        Lj[0] = 0.5*t*(t-1.); Lj[1] = 1.-t*t; Lj[2] = 0.5*t*(t+1.);
        dLj[0] = t-0.5; dLj[1] = -2.*t; dLj[2] = t+0.5;
        for ( j=0; j<3; j++ )
          for ( i=0; i<3; i++ )
            for ( idim=0; idim<3; idim++ ) {
              double x = coord[side_nodes[j*3+i]*ndim+idim];
              a[idim] += dL[i]*Lj[j]*x;
              b[idim] += L[i]*dLj[j]*x;
            }
        array_outproduct_3D( a, b, nvec );
      }
      if ( array_inproduct( nvec, out_vec, ndim )<0. )
        array_multiply( nvec, nvec, -1., ndim );
      jac = array_size( nvec, ndim );
      for ( j=0; j<(ndim==2?1:3); j++ ) {
        for ( i=0; i<3; i++ ) {
          double Nk = ( ndim==2 ) ? L[i] : L[i]*Lj[j];
          k = ( ndim==2 ) ? i : j*3+i;
          w[k] += Nk*jac*gwt;
          for ( idim=0; idim<ndim; idim++ )
            acc[k*ndim+idim] += Nk*nvec[idim]*gwt;
        }
      }
    }
  }
  for ( k=0; k<nnol_side; k++ ) {
    array_move( &acc[k*ndim], &nvec_int[k*ndim], ndim );
    array_move( &acc[k*ndim], &n[k*ndim], ndim );
    array_normalize( &n[k*ndim], ndim );
  }
  return 1;
}

// Side-level node restriction of the edge families (_node and
// _element_node companions). A side is selected only when ALL its nodes
// are in the list: the Professional 02-08-2026 applies the edge load to
// the sides whose nodes are all selected, like the _geometry rule "the
// total edge of an element must be inside the geometry" (measured for
// condif_heat_edge_normal, groundflow_flux_edge_normal,
// condif_convection_edge_normal, force_edge, force_edge_normal and
// support_edge_normal; Pro test condif7). Checking the nodes one by one
// also loaded the sides that share a single node with the list (the
// adjacent sides of a corner node), which doubled the condif7 flux.
static long int side_node_restriction_ok( long int master, long int ind,
  long int element, long int nodes[], long int sides[], long int iside,
  long int nnol_side )
{
  long int node_item=-1, element_node_item=-1, k=0, inol=0, ldum=0,
    list[DATA_ITEM_SIZE], length=0;
  double ddum[MDIM];

  if      ( flux_edge_is_master(master) ) {
    node_item = flux_edge_companion( master, 6 );
    element_node_item = flux_edge_companion( master, 7 );
  }
  else if ( force_edge_is_master(master) ) {
    node_item = force_edge_companion( master, 3 );
    element_node_item = force_edge_companion( master, 4 );
  }
  else if ( conv_rad_is_master(master) ) {
    node_item = conv_rad_companion( master, 3 );
    element_node_item = conv_rad_companion( master, 4 );
  }
  else if ( master==SUPPORT_EDGE_NORMAL ) {
    node_item = support_edge_companion( 3 );
    element_node_item = support_edge_companion( 4 );
  }

  if ( node_item>=0 && db_active_index( node_item, ind, VERSION_NORMAL ) ) {
    db( node_item, ind, list, ddum, length, VERSION_NORMAL, GET );
    for ( k=0; k<nnol_side; k++ ) {
      inol = sides[iside*nnol_side+k];
      if ( !array_member( list, nodes[inol], length, ldum ) ) return 0;
    }
  }
  if ( element_node_item>=0 &&
       db_active_index( element_node_item, ind, VERSION_NORMAL ) ) {
    // list[0]=element, list[1..]=local node numbers
    db( element_node_item, ind, list, ddum, length, VERSION_NORMAL, GET );
    if ( list[0]!=element ) return 0;
    for ( k=0; k<nnol_side; k++ ) {
      inol = sides[iside*nnol_side+k];
      if ( !array_member( &list[1], inol, length-1, ldum ) ) return 0;
    }
  }
  return 1;
}

static long int border_nodes_tria3[] = {
    0, 1,
    1, 2,
    2, 0};

static long int border_nodes_tria6[] =  {
    0, 1, 2,
    2, 4, 5,
    5, 3, 0};

static long int border_nodes_quad4[] =  {
    0, 1,
    1, 3,
    3, 2,
    2, 0};

static long int border_nodes_quad9[] =  {
    0, 1, 2,
    2, 5, 8,
    8, 7, 6,
    6, 3, 0};

static long int border_nodes_quad16[] =  {
     0,  1,  2,  3,
     3,  7, 11, 15,
    15, 14, 13, 12,
    12,  8,  4,  0};

// continuum quad6 sides: the two 3-node sides (xi direction) and the two
// 2-node sides (eta direction), which area() walks in two passes.
static long int border_nodes_quad6_xi[] = { 0, 1, 2,  5, 4, 3 };
static long int border_nodes_quad6_eta[] = { 2, 5,  3, 0 };

// prism6 (C46c, the axis elements of a control_mesh_rotate sweep): the two
// triangular faces (as tet4) and the three quadrilateral faces in the
// tensor node order of the hex8 faces; area() walks them in two passes, as
// the quad6.
static long int border_nodes_prism6_tria[] = { 0, 1, 2,  3, 4, 5 };
static long int border_nodes_prism6_quad[] = {
    0, 1, 3, 4,
    1, 2, 4, 5,
    0, 2, 3, 5};

// C133 (2026-12-09): the quadratic prisms. Their end faces are listed in
// the tria6 node order (corner 1, mid 1-2, corner 2, mid 3-1, mid 2-3,
// corner 3) and their lateral faces as a lattice along one tria6 edge
// (i fastest) times the zeta layers; area() walks the end faces in pass
// 0 and the lateral faces in pass 1, as the prism6. Node orders: prism18
// and prism12 polynom.cc prism18_shape / prism12_shape (tria6 layers),
// prism15 miscel.cc (corners 0-2 bottom, 3-5 top, 6-8 vertical mids,
// 9-11 bottom mids of the edges 0-1, 1-2, 2-0, 12-14 top mids). The
// prism15 lateral face is the 8-node serendipity lattice without centre.
static long int border_nodes_prism18_tria[] = {
     0,  1,  2,  3,  4,  5,
    12, 13, 14, 15, 16, 17};
static long int border_nodes_prism18_quad[] = {
    0, 1, 2,  6,  7,  8, 12, 13, 14,
    2, 4, 5,  8, 10, 11, 14, 16, 17,
    5, 3, 0, 11,  9,  6, 17, 15, 12};
static long int border_nodes_prism12_tria[] = {
    0, 1, 2, 3,  4,  5,
    6, 7, 8, 9, 10, 11};
static long int border_nodes_prism12_quad[] = {
    0, 1, 2,  6,  7,  8,
    2, 4, 5,  8, 10, 11,
    5, 3, 0, 11,  9,  6};
static long int border_nodes_prism15_tria[] = {
    0,  9, 1, 11, 10, 2,
    3, 12, 4, 14, 13, 5};
static long int border_nodes_prism15_quad[] = {
    0,  9, 1, 6, 7, 3, 12, 4,
    1, 10, 2, 7, 8, 4, 13, 5,
    2, 11, 0, 8, 6, 5, 14, 3};

// C133: face kind of side table 'sides' (FACE_NONE for
// the elements without quadratic prism faces)
static long int prism_face_kind( long int *sides )
{
  if ( ndim!=3 ) return FACE_NONE;
  if ( sides==border_nodes_prism18_tria || sides==border_nodes_prism12_tria ||
       sides==border_nodes_prism15_tria ) return FACE_TRIA6;
  if ( sides==border_nodes_prism18_quad ) return FACE_QUAD9;
  if ( sides==border_nodes_prism12_quad ) return FACE_QUAD6;
  if ( sides==border_nodes_prism15_quad ) return FACE_QUAD8;
  return FACE_NONE;
}

static long int border_nodes_tet4[] =  {
    0, 1, 2,
    0, 1, 3,
    0, 2, 3,
    1, 2, 3};

// 1D bar2 (number_of_space_dimensions 1): the two "edges" of the bar are
// its two end nodes (in axisymmetric 1D models each end is a ring of
// radius x; a force_edge/water edge load on such a ring is applied as a
// nodal force on the end node). Each side has a single node.
static long int border_nodes_bar2[] = {
    0,
    1};

static long int border_nodes_hex8[] =  {
    0, 1, 2, 3,
    4, 5, 6, 7,
    0, 1, 4, 5,
    1, 3, 5, 7,
    2, 3, 6, 7,
    0, 2, 4, 6};

static long int border_nodes_hex27[] =  {
   0,  1,  2,  3,  4,  5,  6,  7,  8,
  18, 19, 20, 21, 22, 23, 24, 25, 26,
   0,  1,  2,  9, 10, 11, 18, 19, 20,
   2,  5,  8, 11, 14, 17, 20, 23, 26,
   6,  7,  8, 15, 16, 17, 24, 25, 26,
   0,  3,  6,  9, 12, 15, 18, 21, 24};

// C155 (2026-12-08): consistent axisymmetric radius of side node a,
// integral( N_a r ds ) / integral( N_a ds ), on a 2D side of nnol_side
// equally spaced nodes (side node order along the edge). The edge load
// of node a is then (its plane weight) x 2 pi r_eff. Before, the node
// radius r_a was used: a uniform pressure on the top of a cylinder gave
// the axis node no load (the Professional 02-08-2026 integrates it
// consistently: uniform field, probe c155).
static double axisym_side_radius( long int nnol_side, long int side_nodes[],
  double coord[], long int a )
{
  const double gp[4] = { -0.861136311594052575, -0.339981043584856265,
    0.339981043584856265, 0.861136311594052575 };
  const double gw[4] = { 0.347854845137453857, 0.652145154862546143,
    0.652145154862546143, 0.347854845137453857 };
  long int ig=0, i=0, j=0;
  double xs[MNOL], N[MNOL], dN[MNOL], num=0., den=0., r=0., tx=0., ty=0.,
    jac=0., term=0.;

  if ( nnol_side<2 ) return coord[side_nodes[a]*ndim];
  for ( i=0; i<nnol_side; i++ ) xs[i] = -1. + 2.*i/(nnol_side-1);
  for ( ig=0; ig<4; ig++ ) {
    for ( i=0; i<nnol_side; i++ ) {
      N[i] = 1.; dN[i] = 0.;
      for ( j=0; j<nnol_side; j++ )
        if ( j!=i ) N[i] *= ( gp[ig]-xs[j] ) / ( xs[i]-xs[j] );
      for ( long int k=0; k<nnol_side; k++ ) {
        if ( k==i ) continue;
        term = 1. / ( xs[i]-xs[k] );
        for ( j=0; j<nnol_side; j++ )
          if ( j!=i && j!=k ) term *= ( gp[ig]-xs[j] ) / ( xs[i]-xs[j] );
        dN[i] += term;
      }
    }
    r = tx = ty = 0.;
    for ( i=0; i<nnol_side; i++ ) {
      r  += N[i]*coord[side_nodes[i]*ndim+0];
      tx += dN[i]*coord[side_nodes[i]*ndim+0];
      ty += dN[i]*coord[side_nodes[i]*ndim+1];
    }
    jac = sqrt( tx*tx + ty*ty );
    num += gw[ig]*N[a]*r*jac;
    den += gw[ig]*N[a]*jac;
  }
  if ( scalar_dabs(den)<=1.e-30 ) return coord[side_nodes[a]*ndim];
  return num/den;
}

  // things with area integral, e.g. convection, radiation, element_edge force

void area( long int element, long int name, 
  long int gr, long int nnol, long int nodes[], 
  double new_coord[], double new_dof[], double element_lhside[], 
  double element_matrix[], double element_rhside[] )

{
  long int inol=0, jnol=0, knol=0, inol_side=0, max=0, ind=0, nnod=0, ipuknwn=0,
    iside=0, nside=0, ok=0, ok_tmp=0, itype=0, use_geom=0, swit=0, inod=0, idim=0,
    ind1=0, ind2=0, i=0, j=0, n=0, axisymmetric=-NO, any_area_integral=0,
    length=0, indx=0, nnol_side=0, iprinc=0, iuknwn=0, 
    all_under_phreatic_level=0, ifreq=0, nfreq=0, ldum=0, idum[1],
    quad_side=0, *sides, type[MTYPES], type_area[MTYPES], 
    geometry_entity[DATA_ITEM_SIZE], dof_principal[MUKNWN], *area=NULL;
  double alpha=0., temp=0., env_temp=0., ar=0., 
    frequency=0., amplitude=0., area_size=0., heat_flux=0.,
    a=0., b=0., c=0., radius=0., pressure=0.,
    dtime=0., time_start=0., time_end=0., time_current=0., time_total=0.,
    heat_flux_stiffness=0., load=0., delta_z=0., rdum=0., 
    factor=0., water_level=0., tmp=0., ddum[MDIM+MUKNWN],
    iso[MNOL], average_element_coord[MDIM], average_side_coord[MDIM],
    weight[MNOL], weight_tmp[MNOL], vec01[MDIM], vec02[MDIM],
    values[DATA_ITEM_SIZE], vec[MDIM], normal[MDIM], normal_tmp[MDIM],
    values_fac[DATA_ITEM_SIZE],
    quad_side_w[27], quad_side_n[27*MDIM], quad_side_a[27*MDIM],
    *force_element_edge_time=NULL, *force_element_edge_normal_time=NULL,
    *force_element_edge_water_time=NULL, *force_element_edge_sine=NULL,
    *force_element_edge_normal_sine=NULL,
    *groundflow_flux_edge_normal_time=NULL, *groundflow_flux_edge_normal_sine=NULL;


  type[0] = CONDIF_RADIATION;
  type[1] = CONDIF_CONVECTION;
  type[2] = FORCE_ELEMENT_EDGE;
  type[3] = FORCE_ELEMENT_EDGE_NORMAL;
  type[4] = FORCE_ELEMENT_EDGE_WATER;
  type[5] = GROUNDFLOW_FLUX_EDGE_NORMAL;
  type[6] = CONDIF_HEAT_EDGE_NORMAL;
  type[7] = CONDIF_CONVECTION_EDGE_NORMAL;
  type[8] = CONDIF_RADIATION_EDGE_NORMAL;
  type[9] = FORCE_ELEMENT_EDGE_PROJECTED;
  type[10] = SUPPORT_EDGE_NORMAL;
  type_area[0] = CONDIF_RADIATION_GEOMETRY;
  type_area[1] = CONDIF_CONVECTION_GEOMETRY;
  type_area[2] = FORCE_ELEMENT_EDGE_GEOMETRY;
  type_area[3] = FORCE_ELEMENT_EDGE_NORMAL_GEOMETRY;
  type_area[4] = FORCE_ELEMENT_EDGE_WATER_GEOMETRY;
  type_area[5] = GROUNDFLOW_FLUX_EDGE_NORMAL_GEOMETRY;
  type_area[6] = CONDIF_HEAT_EDGE_NORMAL_GEOMETRY;
  type_area[7] = CONDIF_CONVECTION_EDGE_NORMAL_GEOMETRY;
  type_area[8] = CONDIF_RADIATION_EDGE_NORMAL_GEOMETRY;
  type_area[9] = FORCE_ELEMENT_EDGE_PROJECTED_GEOMETRY;
  type_area[10] = SUPPORT_EDGE_NORMAL_GEOMETRY;
  db( DOF_PRINCIPAL, 0, dof_principal, ddum, ldum, VERSION_NORMAL, GET_IF_EXISTS );

  db( DTIME, 0, idum, &dtime, ldum, VERSION_NEW, GET_IF_EXISTS );
  db( TIME_CURRENT, 0, idum, &time_current, ldum, VERSION_NORMAL, GET_IF_EXISTS );
  db( GROUP_AXISYMMETRIC, gr, &axisymmetric, ddum, ldum, 
    VERSION_NORMAL, GET_IF_EXISTS );
  time_total = time_current + dtime;

  for ( itype=0; itype<MTYPES; itype++ ) {
    if ( db_max_index( type[itype], max, VERSION_NORMAL, GET ) >=0 ) 
      any_area_integral = 1;
  }

  if ( any_area_integral ) {

    // node_support_edge_normal_force is re-zeroed once per assembly
    // sweep by elem(), serially before the element threads start (F6,
    // 2026-12-07; it was detected here from the element numbering with a
    // static, which broke with more than one thread).

    swit = set_swit(-1,-1,"area");
    if ( swit ) pri( "In routine AREA" );

    array_set( ddum, 0., MDIM+MUKNWN );

    if      ( name==-BAR2 ) {
      // 1D edge loads: the bar ends are the sides (border_nodes_bar2).
      nside = 2;
      nnol_side = 1;
      sides = border_nodes_bar2;
    }
    else if ( name==-TRIA3 ) {
      nside = 3;
      nnol_side = 2;
      sides = border_nodes_tria3;
    }
    else if ( name==-TRIA6 ) {
      nside = 3;
      nnol_side = 3;
      sides = border_nodes_tria6;
    }
    else if ( name==-QUAD4 ) {
      nside = 4;
      nnol_side = 2;
      sides = border_nodes_quad4;
    }
    else if ( name==-QUAD9 ) {
      nside = 4;
      nnol_side = 3;
      sides = border_nodes_quad9;
    }
    else if ( name==-QUAD16 ) {
      nside = 4;
      nnol_side = 4;
      sides = border_nodes_quad16;
    }
    else if ( name==-QUAD6 &&
              !db_active_index( GROUP_INTERFACE, gr, VERSION_NORMAL ) ) {
      nside = 2;
      nnol_side = 3;
      sides = border_nodes_quad6_xi;
    }
    else if ( name==-TET4 ) {
      nside = 4;
      nnol_side = 3;
      sides = border_nodes_tet4;
    }
    else if ( name==-PRISM6 && nnol==6 ) {
      nside = 2;
      nnol_side = 3;
      sides = border_nodes_prism6_tria;
    }
    else if ( ndim==3 && name==-PRISM18 && nnol==18 ) {
      nside = 2;
      nnol_side = 6;
      sides = border_nodes_prism18_tria;
    }
    else if ( ndim==3 && name==-PRISM15 && nnol==15 ) {
      nside = 2;
      nnol_side = 6;
      sides = border_nodes_prism15_tria;
    }
    else if ( ndim==3 && name==-PRISM12 && nnol==12 &&
              !db_active_index( GROUP_INTERFACE, gr, VERSION_NORMAL ) ) {
      nside = 2;
      nnol_side = 6;
      sides = border_nodes_prism12_tria;
    }
    else if ( name==-HEX8 ) {
      nside = 6;
      nnol_side = 4;
      sides = border_nodes_hex8;
    }
    else if ( name==-HEX27 ) {
      nside = 6;
      nnol_side = 9;
      sides = border_nodes_hex27;
    }
    else {
      nside = 0;
      sides = NULL;
    }
    array_set( average_element_coord, 0., ndim );
    for ( inol=0; inol<nnol; inol++ )
      array_add( &new_coord[inol*ndim], average_element_coord, average_element_coord, ndim );
    array_multiply( average_element_coord, average_element_coord, 1./nnol, ndim );

    // the second pass of the quad6 (its 2-node sides) re-enters here
    quad6_second_pass:
    for ( itype=0; itype<MTYPES; itype++ ) {
      if ( swit ) pri( "itype", (int)itype );

      db_max_index( type[itype], max, VERSION_NORMAL, GET );
      for ( ind=0; ind<=max; ind++ ) {
        if ( db_active_index( type[itype], ind, VERSION_NORMAL ) ) {
          if ( nside==0 ) {
            cout << "\nError: " << db_name( name ) << " not available for "; 
            cout << db_name( type[itype] ) << ".\n";
            exit(TN_EXIT_STATUS);
          }

          use_geom = nnod = 0;
          area = db_int( type_area[itype], ind, VERSION_NORMAL );
          if ( area[0]>0 ) {
            nnod = db_len( type_area[itype], ind, VERSION_NORMAL );
            renumbering_check( type_area[itype] );
          }
          else {
            db( type_area[itype], ind, geometry_entity, ddum, 
              ldum, VERSION_NORMAL, GET );
            use_geom = ( geometry_entity[0]<0 && 
              db_data_class(geometry_entity[0])==GEOMETRY );
            if ( !use_geom ) db_error( type[itype], ind );
          }
          if ( conv_rad_is_master(type[itype]) ) {
            // restriction variants for the convection/radiation families
            if ( db_active_index( conv_rad_companion(type[itype],0),
                ind, VERSION_NORMAL ) ) {
              long int elt[DATA_ITEM_SIZE], length_elt=0;
              db( conv_rad_companion(type[itype],0), ind, elt, ddum,
                length_elt, VERSION_NORMAL, GET );
              if ( !array_member( elt, element, length_elt, ldum ) ) continue;
            }
            if ( db_active_index( conv_rad_companion(type[itype],1),
                ind, VERSION_NORMAL ) ) {
              long int grp[DATA_ITEM_SIZE], length_grp=0;
              db( conv_rad_companion(type[itype],1), ind, grp, ddum,
                length_grp, VERSION_NORMAL, GET );
              if ( !array_member( grp, gr, length_grp, ldum ) ) continue;
            }
            if ( db_active_index( conv_rad_companion(type[itype],2),
                ind, VERSION_NORMAL ) ) {
              long int side_sel[DATA_ITEM_SIZE], length_side=0;
              db( conv_rad_companion(type[itype],2), ind, side_sel, ddum,
                length_side, VERSION_NORMAL, GET );
              long int ok_side = 0;
              for ( i=0; i+1<length_side; i+=2 )
                if ( side_sel[i]==element ) ok_side = 1;
              if ( !ok_side ) continue;
            }
          }
          if ( flux_edge_is_master(type[itype]) ) {
            // restriction variants for the edge-normal flux families
            if ( db_active_index( flux_edge_companion(type[itype],0),
                ind, VERSION_NORMAL ) ) {
              long int elt[DATA_ITEM_SIZE], length_elt=0;
              db( flux_edge_companion(type[itype],0), ind, elt, ddum,
                length_elt, VERSION_NORMAL, GET );
              if ( !array_member( elt, element, length_elt, ldum ) ) continue;
            }
            if ( db_active_index( flux_edge_companion(type[itype],1),
                ind, VERSION_NORMAL ) ) {
              long int grp[DATA_ITEM_SIZE], length_grp=0;
              db( flux_edge_companion(type[itype],1), ind, grp, ddum,
                length_grp, VERSION_NORMAL, GET );
              if ( !array_member( grp, gr, length_grp, ldum ) ) continue;
            }
            if ( db_active_index( flux_edge_companion(type[itype],2),
                ind, VERSION_NORMAL ) ) {
              long int side_sel[DATA_ITEM_SIZE], length_side=0;
              db( flux_edge_companion(type[itype],2), ind, side_sel, ddum,
                length_side, VERSION_NORMAL, GET );
              // pairs (element, side); skip this element if not listed
              long int ok_side = 0;
              for ( i=0; i+1<length_side; i+=2 )
                if ( side_sel[i]==element ) ok_side = 1;
              if ( !ok_side ) continue;
            }
          }

          if      ( type[itype]==FORCE_ELEMENT_EDGE ) {
            if      ( db_active_index( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL ) ) {
              force_element_edge_sine = db_dbl( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL );
              // Professional manual 6.465 (force_edge_sine): index start_time
              // end_time freq_0 amp_0 ... (same layout as bounda_sine 6.34).
              nfreq = ( db_len( FORCE_ELEMENT_EDGE_SINE, ind, VERSION_NORMAL ) - 2 ) / 2;
              time_start = force_element_edge_sine[0];
              time_end = force_element_edge_sine[1];
              load = 0.;
              if ( time_total>time_start && time_total<=time_end ) {
                for ( ifreq=0; ifreq<nfreq; ifreq++ ) {
                  frequency = force_element_edge_sine[2+ifreq*2+0];
                  amplitude = force_element_edge_sine[2+ifreq*2+1];
                  load += sine_term( frequency, amplitude, time_total );
                }
              }
            }
            else if ( db_active_index( FORCE_ELEMENT_EDGE_TIME, ind, VERSION_NORMAL ) ) {
              force_element_edge_time = db_dbl( FORCE_ELEMENT_EDGE_TIME, 
                ind, VERSION_NORMAL );
              length = db_len( FORCE_ELEMENT_EDGE_TIME, ind, VERSION_NORMAL );
              force_time( force_element_edge_time, "FORCE_ELEMENT_EDGE_TIME",
                length, load );
            }
            else if ( db_active_index( FORCE_ELEMENT_EDGE_TIME_FILE, ind, VERSION_NORMAL ) ) {
	      long int force_time_file=0;
              db( FORCE_ELEMENT_EDGE_TIME_FILE, ind, &force_time_file, ddum, ldum, 
                 VERSION_NORMAL, GET_IF_EXISTS );
              if ( force_time_file==-YES ) force_time_file_apply( ind, FORCE_ELEMENT_EDGE_TIME_FILE, load );
              else db_error( FORCE_ELEMENT_EDGE_TIME_FILE, ind );
            }
            else
              load = 1.;
          }
          else if ( type[itype]==FORCE_ELEMENT_EDGE_NORMAL ) {
            if      ( db_active_index( FORCE_ELEMENT_EDGE_NORMAL_SINE, ind, VERSION_NORMAL ) ) {
              force_element_edge_normal_sine = db_dbl( FORCE_ELEMENT_EDGE_NORMAL_SINE, ind, VERSION_NORMAL );
              // Professional manual 6.476 (force_edge_normal_sine): index
              // start_time end_time freq_0 amp_0 ... (same as 6.465).
              nfreq = ( db_len( FORCE_ELEMENT_EDGE_NORMAL_SINE, ind, VERSION_NORMAL ) - 2 ) / 2;
              time_start = force_element_edge_normal_sine[0];
              time_end = force_element_edge_normal_sine[1];
              load = 0.;
              if ( time_total>time_start && time_total<=time_end ) {
                for ( ifreq=0; ifreq<nfreq; ifreq++ ) {
                  frequency = force_element_edge_normal_sine[2+ifreq*2+0];
                  amplitude = force_element_edge_normal_sine[2+ifreq*2+1];
                  load += sine_term( frequency, amplitude, time_total );
                }
              }
            }
            else if ( db_active_index( FORCE_ELEMENT_EDGE_NORMAL_TIME, 
                ind, VERSION_NORMAL ) ) {
              force_element_edge_normal_time = db_dbl( FORCE_ELEMENT_EDGE_NORMAL_TIME, 
                ind, VERSION_NORMAL );
              length = db_len( FORCE_ELEMENT_EDGE_NORMAL_TIME, ind, VERSION_NORMAL );
              force_time( force_element_edge_normal_time,
                "FORCE_ELEMENT_EDGE_NORMAL_TIME", length, load );
            }
            else
              load = 1.;
          }
          else if ( type[itype]==FORCE_ELEMENT_EDGE_WATER ) {
            if ( db_active_index( FORCE_ELEMENT_EDGE_WATER_TIME, 
                ind, VERSION_NORMAL ) ) {
              force_element_edge_water_time = db_dbl( FORCE_ELEMENT_EDGE_WATER_TIME, 
                ind, VERSION_NORMAL );
              length = db_len( FORCE_ELEMENT_EDGE_WATER_TIME, ind, VERSION_NORMAL );
              force_time( force_element_edge_water_time,
                "FORCE_ELEMENT_EDGE_WATER_TIME", length, load );
            }
            else
              load = 1.;
          }
          else if ( type[itype]==FORCE_ELEMENT_EDGE_PROJECTED ) {
            if ( db_active_index( FORCE_ELEMENT_EDGE_PROJECTED_SINE,
                ind, VERSION_NORMAL ) ) {
              groundflow_flux_edge_normal_sine = db_dbl(
                FORCE_ELEMENT_EDGE_PROJECTED_SINE, ind, VERSION_NORMAL );
              // Professional manual 6.487 (force_edge_projected_sine): index
              // start_time end_time freq_0 amp_0 ... (same as 6.465).
              nfreq = ( db_len( FORCE_ELEMENT_EDGE_PROJECTED_SINE, ind,
                VERSION_NORMAL ) - 2 ) / 2;
              time_start = groundflow_flux_edge_normal_sine[0];
              time_end = groundflow_flux_edge_normal_sine[1];
              load = 0.;
              if ( time_total>time_start && time_total<=time_end ) {
                for ( ifreq=0; ifreq<nfreq; ifreq++ ) {
                  frequency = groundflow_flux_edge_normal_sine[2+ifreq*2+0];
                  amplitude = groundflow_flux_edge_normal_sine[2+ifreq*2+1];
                  load += sine_term( frequency, amplitude, time_total );
                }
              }
            }
            else if ( db_active_index( FORCE_ELEMENT_EDGE_PROJECTED_TIME,
                ind, VERSION_NORMAL ) ) {
              groundflow_flux_edge_normal_time = db_dbl(
                FORCE_ELEMENT_EDGE_PROJECTED_TIME, ind, VERSION_NORMAL );
              length = db_len( FORCE_ELEMENT_EDGE_PROJECTED_TIME, ind,
                VERSION_NORMAL );
              force_time( groundflow_flux_edge_normal_time,
                "FORCE_ELEMENT_EDGE_PROJECTED_TIME", length, load );
            }
            else
              load = 1.;
          }
          else if ( flux_edge_is_master(type[itype]) ) {
            if ( db_active_index( flux_edge_companion(type[itype],3),
                ind, VERSION_NORMAL ) ) {
              groundflow_flux_edge_normal_sine = db_dbl(
                flux_edge_companion(type[itype],3), ind, VERSION_NORMAL );
              // Professional manual 6.567 (groundflow_flux_edge_normal_sine):
              // index start_time end_time freq_0 amp_0 ... (same as 6.465).
              nfreq = ( db_len( flux_edge_companion(type[itype],3), ind,
                VERSION_NORMAL ) - 2 ) / 2;
              time_start = groundflow_flux_edge_normal_sine[0];
              time_end = groundflow_flux_edge_normal_sine[1];
              load = 0.;
              if ( time_total>time_start && time_total<=time_end ) {
                for ( ifreq=0; ifreq<nfreq; ifreq++ ) {
                  frequency = groundflow_flux_edge_normal_sine[2+ifreq*2+0];
                  amplitude = groundflow_flux_edge_normal_sine[2+ifreq*2+1];
                  load += sine_term( frequency, amplitude, time_total );
                }
              }
            }
            else if ( db_active_index( flux_edge_companion(type[itype],4),
                ind, VERSION_NORMAL ) ) {
              groundflow_flux_edge_normal_time = db_dbl(
                flux_edge_companion(type[itype],4), ind, VERSION_NORMAL );
              length = db_len( flux_edge_companion(type[itype],4), ind,
                VERSION_NORMAL );
              force_time( groundflow_flux_edge_normal_time,
                "EDGE_NORMAL_TIME", length, load );
            }
            else
              load = 1.;
          }
          if ( type[itype]==SUPPORT_EDGE_NORMAL ) {
            // support_edge_normal_time (manual Professional 6.1084):
            // a multiplication factor for the support edge force
            // (linear interpolation between the diagram points)
            if ( db_active_index( SUPPORT_EDGE_NORMAL_TIME, ind,
                 VERSION_NORMAL ) ) {
              double *sup_time = db_dbl( SUPPORT_EDGE_NORMAL_TIME, ind,
                VERSION_NORMAL );
              length = db_len( SUPPORT_EDGE_NORMAL_TIME, ind,
                VERSION_NORMAL );
              force_time( sup_time, "SUPPORT_EDGE_NORMAL_TIME",
                length, load );
            }
            else
              load = 1.;
          }
          if ( swit ) pri( "load", load );

          for ( iside=0; iside<nside; iside++ ) {
            all_under_phreatic_level = 1;
            ok = 1;
            array_set( normal, 0., ndim );
            array_set( average_side_coord, 0., ndim );
            for ( inol_side=0; inol_side<nnol_side && ok; inol_side++ ) {
              inol = sides[iside*nnol_side + inol_side]; 
              inod = nodes[inol];
              array_add( &new_coord[inol*ndim], average_side_coord,
                average_side_coord, ndim );
              if      ( use_geom ) {
                geometry( inod, ddum, geometry_entity, ok_tmp, rdum, normal_tmp, rdum,
                  ddum, NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
                array_add( normal_tmp, normal, normal, ndim );
              }
              else {
                assert( nnod>0 );
                ok_tmp = array_member( area, inod, nnod, ldum );
              }
              if ( !ok_tmp ) ok = 0;
              // The phreatic level is only defined for the nodes that are
              // actually on the selected edge geometry. The `ok` guard of
              // the enclosing for-loop is tested at the TOP of the next
              // iteration, so without the ok_tmp test the FIRST node of a
              // non-selected side (e.g. the x=2 boundary of an element
              // whose wet edge is the x=1 interface) is looked up too; a
              // node just outside the phreatic table then aborts the run
              // ("no valid phreatic level for FORCE_ELEMENT_EDGE_WATER",
              // area.cc). A side that is not on the geometry carries no
              // water force, so the lookup must be skipped for it.
              if ( type[itype]==FORCE_ELEMENT_EDGE_WATER && ok_tmp ) {
                if ( groundflow_phreatic_coord( inod, &new_coord[inol*ndim], 
                    ddum, ddum[0], ddum[0], water_level, NULL ) ) {
                  db( FORCE_ELEMENT_EDGE_WATER, ind, idum, values, 
                    ldum, VERSION_NORMAL, GET );
                  if ( new_coord[inol*ndim+ndim-1]>=water_level+EPS_COORD ) 
                    all_under_phreatic_level = 0;
                }
                else {
                  pri( "Error: no valid phreatic level for FORCE_ELEMENT_EDGE_WATER." );
                  exit(TN_EXIT_STATUS);
                }
              }
              else if ( type[itype]!=FORCE_ELEMENT_EDGE_WATER )
                all_under_phreatic_level = 0;
            }
            array_multiply( average_side_coord, average_side_coord, 1./nnol_side, ndim );
            array_subtract( average_side_coord, average_element_coord, vec, ndim );
            if ( ok && !side_node_restriction_ok( type[itype], ind, element,
                nodes, sides, iside, nnol_side ) ) ok = 0;
            if ( ok ) {
              if ( ndim==1 ) {
                // 1D bar2 edge: the degenerate side is the bar end node.
                // The "edge length" is 1 (the ring circumference 2*pi*r
                // is added per node when group_axisymmetric is on), so a
                // force_edge value acts as a direct nodal force on the
                // end node (axisymmetric: on the ring).
                ar = 1.;
                weight[0] = 1.;
              }
              else {
              // The load/flux direction of the edge families is the
              // PHYSICAL side normal, computed from the side node
              // coordinates (not from the selector geometry: a
              // geometry_point selector returns the RADIAL normal of
              // each side node, which for a side not aligned with the
              // point tilts the accumulated normal away from the true
              // face normal - corpus force12 loads the face between
              // group 1 and group 2 via geometry_point with a huge
              // tolerance).
              if ( ndim==2 ) {
                inol = sides[iside * nnol_side + 0];
                jnol = sides[iside * nnol_side + 1];
                array_subtract( &new_coord[inol*ndim], &new_coord[jnol*ndim],
                  vec01, ndim );
                array_outproduct_2D( vec01, normal );
              }
              else {
                inol = sides[iside * nnol_side + 0];
                jnol = sides[iside * nnol_side + 1];
                knol = sides[iside * nnol_side + 2];
                array_subtract( &new_coord[inol*ndim], &new_coord[jnol*ndim],
                  vec01, ndim );
                array_subtract( &new_coord[inol*ndim], &new_coord[knol*ndim],
                  vec02, ndim );
                array_outproduct_3D( vec01, vec02, normal );
              }
              if ( array_inproduct( normal, vec, ndim ) < 0. )
                array_multiply( normal, normal, -1., ndim );
              array_normalize( normal, ndim );
              if ( ndim==2 ) {
                array_subtract( &new_coord[sides[iside * nnol_side + 0]*ndim], 
                    &new_coord[sides[iside * nnol_side + nnol_side-1]*ndim], vec, ndim );
                ar = array_size( vec, ndim );
                integration_lobatto( nnol_side, iso, weight );
              }
              else {
                assert( ndim==3 );
                // by the face: 3-node triangles (tet4, prism6 ends) and
                // 4-node quadrilaterals (hex8, prism6 sides), C46c
                if ( nnol_side==3 ) {
                  inol = sides[iside * nnol_side + 0];
                  jnol = sides[iside * nnol_side + 1];
                  knol = sides[iside * nnol_side + 2];
                  array_subtract( &new_coord[inol*ndim], &new_coord[jnol*ndim], 
                    vec, ndim );
                  a = array_size( vec, ndim );
                  array_subtract( &new_coord[inol*ndim], &new_coord[knol*ndim], 
                    vec, ndim );
                  b = array_size( vec, ndim );
                  array_subtract( &new_coord[jnol*ndim], &new_coord[knol*ndim], 
                    vec, ndim );
                  c = array_size( vec, ndim );
                  ar = sqrt( (a+b+c)*(a+b-c)*(a-b+c)*(-a+b+c)/16 );
                  weight[0] = 1./3.;
                  weight[1] = 1./3.;
                  weight[2] = 1./3.;
                }
                else if ( prism_face_kind( sides )!=FACE_NONE ) {
                  // C133: prism15 / prism18 / prism12 faces, integrated
                  // consistently by prism_face_integrals() below
                  ar = 1.;
                }
                else {
                  if ( nnol_side==4 ) {
                    ind1 = 1;
                    ind2 = 2;
                    n = 2;
                  }
                  else {
                    assert( name==-HEX27 && nnol_side==9 );
                    ind1 = 2;
                    ind2 = 6;
                    n = 3;
                  }
                  assert( n*n==nnol_side );
                  ar = 
                    triangle_area( &new_coord[sides[iside * nnol_side + 0]*ndim],
                      &new_coord[sides[iside * nnol_side + ind1]*ndim],
                      &new_coord[sides[iside * nnol_side + ind2]*ndim] );
                  ar +=  triangle_area( &new_coord[sides[iside * nnol_side + ind1]*ndim],
                      &new_coord[sides[iside * nnol_side + ind2]*ndim],
                      &new_coord[sides[iside * nnol_side + nnol_side-1]*ndim] );
                  integration_lobatto( n, iso, weight_tmp );
                  for ( j=0; j<n; j++ ) {
                    for ( i=0; i<n; i++ ) {
                      weight[j*n+i] = weight_tmp[i]*weight_tmp[j];
                    }
                  }
                }
              }
              }
              // C135 / C154: quadratic sides integrated consistently,
              // with the normal of each side node (out direction = the
              // outward chord normal above)
              quad_side = 0;
              if ( ndim>1 ) {
                double out_dir[MDIM];
                array_move( normal, out_dir, ndim );
                long int face = prism_face_kind( sides );
                if ( face!=FACE_NONE ) {
                  // C133: the chord normal of the first three side nodes
                  // is degenerate (a corner and its mid node lie on one
                  // line): orient by the element centre instead
                  array_move( vec, out_dir, ndim );
                  prism_face_integrals( face, nnol_side,
                    &sides[iside * nnol_side], new_coord, out_dir,
                    quad_side_w, quad_side_n, quad_side_a );
                  quad_side = 1;
                }
                else
                  quad_side = quadratic_side_integrals( name, nnol_side,
                    &sides[iside * nnol_side], new_coord, out_dir,
                    quad_side_w, quad_side_n, quad_side_a );
                if ( quad_side ) ar = 1.;
              }
              if ( swit ) {
                pri( "ar", ar );
                pri( "weight", weight, nnol_side );
              }
              for ( inol_side=0; inol_side<nnol_side; inol_side++ ) {
                inol = sides[iside * nnol_side + inol_side];
                inod = nodes[inol];
                if ( quad_side ) {
                  weight[inol_side] = quad_side_w[inol_side];
                  array_move( &quad_side_n[inol_side*ndim], normal, ndim );
                }
                if ( axisymmetric==-YES ) {
                  // consistent radius on 2D sides, but tria3 / tria6
                  // keep the node radius as the Professional 02-08-2026
                  // (its tria3 results equal the lumped GNU to 13
                  // digits; tria6 sides are exact either way)
                  radius = ( ndim==2 && name!=-TRIA3 && name!=-TRIA6 ) ?
                    axisym_side_radius( nnol_side, &sides[iside*nnol_side],
                      new_coord, inol_side ) :
                    new_coord[inol*ndim];
                  area_size = ar * 2. * PIRAD * radius;
                }
                else
                  area_size = ar;
                if ( force_edge_is_master(type[itype]) ) {
                  // element-level restrictions for the force_element_edge
                  // families (Professional force_edge_*): _element,
                  // _element_group and _element_side companions. The
                  // _node and _element_node companions are checked again
                  // per type in the load application below.
                  if ( force_edge_companion(type[itype],0)>=0 &&
                       db_active_index( force_edge_companion(type[itype],0),
                           ind, VERSION_NORMAL ) ) {
                    long int elt[DATA_ITEM_SIZE], length_elt=0;
                    db( force_edge_companion(type[itype],0), ind, elt, ddum,
                      length_elt, VERSION_NORMAL, GET );
                    if ( !array_member( elt, element, length_elt, ldum ) )
                      continue;
                  }
                  if ( force_edge_companion(type[itype],1)>=0 &&
                       db_active_index( force_edge_companion(type[itype],1),
                           ind, VERSION_NORMAL ) ) {
                    long int grp[DATA_ITEM_SIZE], length_grp=0;
                    db( force_edge_companion(type[itype],1), ind, grp, ddum,
                      length_grp, VERSION_NORMAL, GET );
                    if ( !array_member( grp, gr, length_grp, ldum ) )
                      continue;
                  }
                  if ( force_edge_companion(type[itype],2)>=0 &&
                       db_active_index( force_edge_companion(type[itype],2),
                           ind, VERSION_NORMAL ) ) {
                    long int side_sel[DATA_ITEM_SIZE], length_side=0;
                    db( force_edge_companion(type[itype],2), ind, side_sel,
                      ddum, length_side, VERSION_NORMAL, GET );
                    long int ok_side = 0;
                    // element_side i  side_0 element_1 side_1...:
                    // BOTH the element AND the (1-based local) side
                    // must match for the side to be selected
                    for ( i=0; i+1<length_side; i+=2 )
                      if ( side_sel[i]==element &&
                           side_sel[i+1]==iside+1 ) ok_side = 1;
                    if ( !ok_side ) continue;
                  }
                }
                if ( type[itype]==CONDIF_RADIATION ||
                     type[itype]==CONDIF_CONVECTION ||
                     type[itype]==CONDIF_RADIATION_EDGE_NORMAL ||
                     type[itype]==CONDIF_CONVECTION_EDGE_NORMAL ) {
                  // node restrictions for the Professional-name masters
                  long int use_it = 1;
          if ( conv_rad_is_master(type[itype]) ) {
                    if ( db_active_index( conv_rad_companion(type[itype],3),
                        ind, VERSION_NORMAL ) ) {
                      long int nds[DATA_ITEM_SIZE], length_nds=0;
                      db( conv_rad_companion(type[itype],3), ind, nds, ddum,
                        length_nds, VERSION_NORMAL, GET );
                      if ( !array_member( nds, inod, length_nds, ldum ) )
                        use_it = 0;
                    }
                    if ( db_active_index( conv_rad_companion(type[itype],4),
                        ind, VERSION_NORMAL ) ) {
                      long int en[DATA_ITEM_SIZE], length_en=0;
                      db( conv_rad_companion(type[itype],4), ind, en, ddum,
                        length_en, VERSION_NORMAL, GET );
                      // en[0]=element, en[1..]=local node numbers
                      if ( en[0]!=element || !array_member( &en[1], inol,
                          length_en-1, ldum ) ) use_it = 0;
                    }
                  }
                  if ( !use_it ) continue;
                  db( type[itype], ind, idum, values,
                    ldum, VERSION_NORMAL, GET );
                  alpha = values[0]; env_temp = values[1];
                  if ( swit ) {
                    pri( "alpha", alpha );
                    pri( "env_temp", env_temp );
                  }
                  temp = new_dof[inol*nuknwn+temp_indx];
                  if ( swit ) pri( "temp", temp );
                  if ( type[itype]==CONDIF_RADIATION ||
                       type[itype]==CONDIF_RADIATION_EDGE_NORMAL ) {
                    heat_flux = alpha * weight[inol_side] * area_size *
                      (scalar_power(env_temp,4)-scalar_power(temp,4));
                    if ( swit ) pri( "heat_flux", heat_flux );
                    heat_flux_stiffness = alpha * weight[inol_side] * area_size *
                      4.*scalar_power(temp,3);
                    if ( swit ) pri( "heat_flux_stiffness", heat_flux_stiffness );
                  }
                  else {
                    heat_flux = alpha * weight[inol_side] * area_size * (env_temp-temp);
                    heat_flux_stiffness = alpha * weight[inol_side] * area_size;
                  }
                  if ( swit ) {
                    pri( "inol", inol );
                    pri( "temp", temp );
                    pri( "heat_flux_stiffness", heat_flux_stiffness );
                    pri( "heat_flux", heat_flux );
                  }
                  indx = inol*npuknwn + temp_indx/nder;
                  element_lhside[indx] += heat_flux_stiffness;
                  element_matrix[indx*nnol*npuknwn+indx] += heat_flux_stiffness;
                  element_rhside[inol*npuknwn+temp_indx/nder] +=
                    heat_flux;
                }
                else if ( type[itype]==FORCE_ELEMENT_EDGE ) {
                  // node restrictions (Professional force_edge_*)
                  long int use_it = 1;
                  if ( force_edge_companion(type[itype],3)>=0 &&
                       db_active_index( force_edge_companion(type[itype],3),
                           ind, VERSION_NORMAL ) ) {
                    long int nds[DATA_ITEM_SIZE], length_nds=0;
                    db( force_edge_companion(type[itype],3), ind, nds, ddum,
                      length_nds, VERSION_NORMAL, GET );
                    if ( !array_member( nds, inod, length_nds, ldum ) )
                      use_it = 0;
                  }
                  if ( force_edge_companion(type[itype],4)>=0 &&
                       db_active_index( force_edge_companion(type[itype],4),
                           ind, VERSION_NORMAL ) ) {
                    long int en[DATA_ITEM_SIZE], length_en=0;
                    db( force_edge_companion(type[itype],4), ind, en, ddum,
                      length_en, VERSION_NORMAL, GET );
                    if ( en[0]!=element || !array_member( &en[1], inol,
                        length_en-1, ldum ) ) use_it = 0;
                  }
                  double node_factor = 1.;
                  if ( db_active_index( FORCE_ELEMENT_EDGE_NODE_FACTOR,
                      ind, VERSION_NORMAL ) ) {
                    long int length_nf=0;
                    double values_nf[DATA_ITEM_SIZE];
                    db( FORCE_ELEMENT_EDGE_NODE_FACTOR, ind,
                      idum, values_nf, length_nf, VERSION_NORMAL, GET );
                    long int nf_el = (long int)values_nf[0], jnf;
                    if ( nf_el==element )
                      for ( jnf=0; jnf+1<length_nf; jnf++ )
                        if ( jnf==inol ) node_factor = values_nf[jnf+1];
                  }
                  if ( !use_it ) continue;
                  // force_edge_diagram (manual 6.455): factor from the
                  // vertical displacement of this edge node in the
                  // current iterate (Professional 02-08-2026: per node,
                  // the previous iteration's displacement; 0 outside the
                  // diagram, as force_edge_time)
                  if ( db_active_index( FORCE_ELEMENT_EDGE_DIAGRAM,
                      ind, VERSION_NORMAL ) ) {
                    if ( !materi_displacement ) {
                      pri( "Error: force_edge_diagram needs "
                        "materi_displacement (the factor is taken from "
                        "the vertical displacement)" );
                      exit(TN_EXIT_STATUS);
                    }
                    long int length_dg=0;
                    double table_dg[DATA_ITEM_SIZE], fac_dg=0.;
                    db( FORCE_ELEMENT_EDGE_DIAGRAM, ind, idum, table_dg,
                      length_dg, VERSION_NORMAL, GET );
                    if ( length_dg<4 || length_dg%2!=0 ) {
                      pri( "Error: force_edge_diagram needs pairs of "
                        "vertical displacement and factor, at least two "
                        "pairs." );
                      db_error( FORCE_ELEMENT_EDGE_DIAGRAM, ind );
                    }
                    table_xy( table_dg, "FORCE_EDGE_DIAGRAM", length_dg,
                      new_dof[inol*nuknwn+dis_indx+(ndim-1)*nder], fac_dg );
                    node_factor *= fac_dg;
                  }
                  force_factor( FORCE_ELEMENT_EDGE_FACTOR, ind,
                    edge_factor_coord( nodes[inol], &new_coord[inol*ndim] ),
                    factor );
                  db( FORCE_ELEMENT_EDGE, ind, idum, values, 
                    ldum, VERSION_NORMAL, GET );
                  // one value per space direction (Professional
                  // force_edge, manual 6.454); the number of stored
                  // values (ldum) bounds the principal dof mapping
                  iprinc = 0;
                  for ( ipuknwn=0; ipuknwn<npuknwn; ipuknwn++ ) {
                    iuknwn = ipuknwn*nder;
                    if ( dof_principal[iuknwn]>=0 ) {
                      if ( iprinc>=ldum ) break;
                      element_rhside[inol*npuknwn+ipuknwn] += factor * node_factor *
                        load * weight[inol_side] * area_size * values[iprinc];
                      iprinc++;
                    }
                  }
                }
                else if ( type[itype]==FORCE_ELEMENT_EDGE_NORMAL ) {
                  // node restrictions + per-node factor (Professional
                  // force_edge_normal_node_factor)
                  long int use_it = 1;
                  double node_factor = 1.;
                  if ( db_active_index( force_edge_companion(type[itype],3),
                      ind, VERSION_NORMAL ) ) {
                    long int nds[DATA_ITEM_SIZE], length_nds=0;
                    db( force_edge_companion(type[itype],3), ind, nds, ddum,
                      length_nds, VERSION_NORMAL, GET );
                    if ( !array_member( nds, inod, length_nds, ldum ) )
                      use_it = 0;
                  }
                  if ( db_active_index( force_edge_companion(type[itype],4),
                      ind, VERSION_NORMAL ) ) {
                    long int en[DATA_ITEM_SIZE], length_en=0;
                    db( force_edge_companion(type[itype],4), ind, en, ddum,
                      length_en, VERSION_NORMAL, GET );
                    if ( en[0]!=element || !array_member( &en[1], inol,
                        length_en-1, ldum ) ) use_it = 0;
                  }
                  if ( db_active_index( FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR,
                      ind, VERSION_NORMAL ) ) {
                    long int length_nf=0;
                    double values_nf[DATA_ITEM_SIZE];
                    db( FORCE_ELEMENT_EDGE_NORMAL_NODE_FACTOR, ind,
                      idum, values_nf, length_nf, VERSION_NORMAL, GET );
                    long int nf_el = (long int)values_nf[0], jnf;
                    if ( nf_el==element )
                      for ( jnf=0; jnf+1<length_nf; jnf++ )
                        if ( jnf==inol ) node_factor = values_nf[jnf+1];
                  }
                  if ( !use_it ) continue;
                  force_factor( FORCE_ELEMENT_EDGE_NORMAL_FACTOR, ind,
                    edge_factor_coord( nodes[inol], &new_coord[inol*ndim] ),
                    factor );
                  db( FORCE_ELEMENT_EDGE_NORMAL, ind, idum, values,
                    ldum, VERSION_NORMAL, GET );
                  for ( idim=0; idim<ndim; idim++ ) {
                    ipuknwn = vel_indx/nder + idim;
                    // quadratic side: the consistent vector load
                    // p * integral( N_k n dA ) (exact resultant
                    // p * projected area; C135 scheme A)
                    tmp = factor * node_factor * load * area_size *
                      values[0] * ( quad_side ?
                      quad_side_a[inol_side*ndim+idim] :
                      weight[inol_side] * normal[idim] );
                    element_rhside[inol*npuknwn+ipuknwn] += tmp;
                  }
                }
                else if ( type[itype]==SUPPORT_EDGE_NORMAL ) {
                  // Sprint 13 lot 1: the distributed Winkler support
                  // (manual Professional 6.1067). The support force is
                  // computed from the TOTAL DISPLACEMENTS of the side
                  // nodes (the Professional: "supports calculate forces
                  // directly from total displacements") and applied as
                  // a consistent nodal force of the side quadrature
                  // (Lobatto: the nodes themselves), per unit length in
                  // 2D / unit area in 3D:
                  //   f = -( k_n * u_n ) * n - k_t * ( u - u_n * n )
                  // with n the OUTWARD side normal (into the support:
                  // u_n > 0 compresses the support and it pushes back
                  // along -n). Element-level restrictions (element /
                  // element_group / element_side) and node-level
                  // restrictions (node / element_node), same index.
                  {
                    long int use_it = 1;
                    if ( db_active_index( support_edge_companion(0),
                        ind, VERSION_NORMAL ) ) {
                      long int elt[DATA_ITEM_SIZE], length_elt=0;
                      db( support_edge_companion(0), ind, elt, ddum,
                        length_elt, VERSION_NORMAL, GET );
                      if ( !array_member( elt, element, length_elt, ldum ) )
                        continue;
                    }
                    if ( db_active_index( support_edge_companion(1),
                        ind, VERSION_NORMAL ) ) {
                      long int grp[DATA_ITEM_SIZE], length_grp=0;
                      db( support_edge_companion(1), ind, grp, ddum,
                        length_grp, VERSION_NORMAL, GET );
                      if ( !array_member( grp, gr, length_grp, ldum ) )
                        continue;
                    }
                    if ( db_active_index( support_edge_companion(2),
                        ind, VERSION_NORMAL ) ) {
                      long int side_sel[DATA_ITEM_SIZE], length_side=0;
                      db( support_edge_companion(2), ind, side_sel, ddum,
                        length_side, VERSION_NORMAL, GET );
                      long int ok_side = 0;
                      for ( i=0; i+1<length_side; i+=2 )
                        if ( side_sel[i]==element &&
                             side_sel[i+1]==iside+1 ) ok_side = 1;
                      if ( !ok_side ) continue;
                    }
                    if ( db_active_index( support_edge_companion(3),
                        ind, VERSION_NORMAL ) ) {
                      long int nds[DATA_ITEM_SIZE], length_nds=0;
                      db( support_edge_companion(3), ind, nds, ddum,
                        length_nds, VERSION_NORMAL, GET );
                      if ( !array_member( nds, inod, length_nds, ldum ) )
                        use_it = 0;
                    }
                    if ( db_active_index( support_edge_companion(4),
                        ind, VERSION_NORMAL ) ) {
                      long int en[DATA_ITEM_SIZE], length_en=0;
                      db( support_edge_companion(4), ind, en, ddum,
                        length_en, VERSION_NORMAL, GET );
                      // en[0]=element, en[1..]=local node numbers
                      if ( en[0]!=element || !array_member( &en[1], inol,
                          length_en-1, ldum ) ) use_it = 0;
                    }
                    if ( !use_it ) continue;
                    if ( !materi_displacement ) {
                      pri( "Error: support_edge_normal needs "
                        "materi_displacement (the support force is "
                        "computed from total displacements)" );
                      exit(TN_EXIT_STATUS);
                    }
                    db( SUPPORT_EDGE_NORMAL, ind, idum, values,
                      ldum, VERSION_NORMAL, GET );
                    {
                      double un = 0., vn = 0., an = 0., f0 = 0.,
                        sup_nodal[MDIM], old_dof_node[MDIM+MUKNWN];
                      double cn = 0., ct = 0., fac_k = 1.;
                                            // the spatial factor scales the STIFFNESSES only
                      // (manual 6.1075: "for the support stiffnesses
                      // and not the force")
                      force_factor( SUPPORT_EDGE_NORMAL_FACTOR, ind,
                        &new_coord[inol*ndim], fac_k );
                      // the velocity and acceleration of the node
                      // (acceleration: backward difference of the
                      // velocity dofs; the old values from NODE_DOF
                      // VERSION_NORMAL)
                      array_move( db_dbl( NODE_DOF, inod,
                        VERSION_NORMAL ), old_dof_node, nuknwn );
                      for ( idim=0; idim<ndim; idim++ ) {
                        un += new_dof[inol*nuknwn+dis_indx+idim*nder]
                             *normal[idim];
                        vn += new_dof[inol*nuknwn+vel_indx+idim*nder]
                             *normal[idim];
                        an += ( new_dof[inol*nuknwn+vel_indx+idim*nder]
                              - old_dof_node[vel_indx+idim*nder] )
                              /dtime*normal[idim];
                      }
                      // the initial normal force (manual 6.1076):
                      // a0 + a1*depth, a compression preload of the
                      // support (the reaction pushes the element even
                      // at zero displacement)
                      if ( db_active_index( SUPPORT_EDGE_NORMAL_FORCE_INITIAL,
                           ind, VERSION_NORMAL ) ) {
                        double fi[2];
                        db( SUPPORT_EDGE_NORMAL_FORCE_INITIAL, ind,
                          idum, fi, ldum, VERSION_NORMAL, GET );
                        f0 = fi[0] + fi[1]
                          *new_coord[inol*ndim+ndim-1];
                      }
                      // the damping coefficients (manual 6.1068):
                      // viscous dampers on the support. Gated by
                      // control_support_edge_normal_damping_apply -no
                      // (manual 6.380). The automatic variants
                      // (6.1069/6.1070) compute them from the
                      // attached element group: c_n = Cn*rho*Vn with
                      // Cn = 1, Vn = sqrt(Eoed/rho), Eoed =
                      // (1-nu)E/((1+nu)(1-2nu)); c_t = Ct*rho*Vt with
                      // Ct = 0.25, Vt = sqrt(G/rho), G = E/(2(1+nu)).
                      // The _apparent variant uses the apparent
                      // moduli from the CURRENT nodal state (for
                      // elastic behavior identical to the nominal
                      // values; guards fall back to nominal).
                      {
                        long int damping_apply = -YES;
                        long int icontrol_d = 0;
                        db( ICONTROL, 0, &icontrol_d, ddum, ldum,
                          VERSION_NORMAL, GET_IF_EXISTS );
                        db( CONTROL_SUPPORT_EDGE_NORMAL_DAMPING_APPLY,
                          icontrol_d, &damping_apply, ddum, ldum,
                          VERSION_NORMAL, GET_IF_EXISTS );
                        if ( damping_apply!=-NO ) {
                          if ( db_active_index(
                               SUPPORT_EDGE_NORMAL_DAMPING, ind,
                               VERSION_NORMAL ) ) {
                            double cdamp[2];
                            db( SUPPORT_EDGE_NORMAL_DAMPING, ind,
                              idum, cdamp, ldum, VERSION_NORMAL, GET );
                            cn = cdamp[0];
                            ct = cdamp[1];
                          }
                          else if ( db_active_index(
                               SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC,
                               ind, VERSION_NORMAL ) ||
                                    db_active_index(
                               SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT,
                               ind, VERSION_NORMAL ) ) {
                            double e_mod = 0., nu = 0., rho = 0.;
                            db( GROUP_MATERI_ELASTI_YOUNG, gr, idum,
                              &e_mod, ldum, VERSION_NORMAL,
                              GET_IF_EXISTS );
                            db( GROUP_MATERI_ELASTI_POISSON, gr, idum,
                              &nu, ldum, VERSION_NORMAL,
                              GET_IF_EXISTS );
                            db( GROUP_MATERI_DENSITY, gr, idum, &rho,
                              ldum, VERSION_NORMAL, GET_IF_EXISTS );
                            if ( rho<=0. ) {
                              pri( "Warning: support_edge_normal_"
                                "damping_automatic needs "
                                "group_materi_density > 0 on the "
                                "supported group - no damping "
                                "applied" );
                            }
                            else if ( e_mod>0. && nu<0.5 ) {
                              if ( db_active_index(
                                   SUPPORT_EDGE_NORMAL_DAMPING_AUTOMATIC_APPARENT,
                                   ind, VERSION_NORMAL ) ) {
                                // the apparent moduli: from the
                                // current nodal stress/strain along
                                // the loading axis, with guards
                                double eps =
                                  new_dof[inol*nuknwn+ept_indx
                                    +(ndim-1)*nder];
                                double sig =
                                  new_dof[inol*nuknwn+stres_indx
                                    +(ndim-1)*nder];
                                if ( scalar_dabs(eps)>1.e-12 &&
                                     sig/eps>0. && sig/eps<e_mod )
                                  e_mod = sig/eps;
                              }
                              double eoed = (1.-nu)*e_mod
                                /((1.+nu)*(1.-2.*nu));
                              double g_mod = e_mod/(2.*(1.+nu));
                              cn = 1.    *sqrt( rho*eoed );
                              ct = 0.25 *sqrt( rho*g_mod );
                            }
                          }
                        }
                      }
                      // the distributed support density (manual
                      // 6.1071): inertia of the support mass
                      double dn = 0., dt_ = 0.;
                      if ( db_active_index( SUPPORT_EDGE_NORMAL_DENSITY,
                           ind, VERSION_NORMAL ) ) {
                        double densv[2];
                        db( SUPPORT_EDGE_NORMAL_DENSITY, ind, idum,
                          densv, ldum, VERSION_NORMAL, GET );
                        dn = densv[0];
                        dt_ = densv[1];
                      }
                      // the consistent nodal support force (Lobatto:
                      // the side nodes carry the line/area load),
                      // all terms times the time factor
                      // -- pre-loop: compute the RAW support reaction
                      // and tangential vector and apply the PLASTIC
                      // caps before the per-direction loop. My sign:
                      // S = k*u_n + c*v_n + d*a_n + f0 (POSITIVE =
                      // compression, manual convention 6.1079); fn
                      // = -S is the NORMAL REACTION (positive = pushes
                      // the element OUT of the support).
                      // stiffness freeze (C38): the stiffness forces
                      // from the displacements captured at the freeze
                      double u_k[MDIM], un_k = un;
                      long int frozen_k = sen_freeze_active &&
                        sen_freeze_dis && inod>=0 &&
                        inod<=sen_freeze_max_node;
                      for ( idim=0; idim<ndim; idim++ )
                        u_k[idim] = frozen_k ?
                          sen_freeze_dis[inod*MDIM+idim] :
                          new_dof[inol*nuknwn+dis_indx+idim*nder];
                      if ( frozen_k ) {
                        un_k = 0.;
                        for ( idim=0; idim<ndim; idim++ )
                          un_k += u_k[idim]*normal[idim];
                      }
                      double fn_raw = -( fac_k*values[0]*un_k
                        + cn*vn + dn*an + f0 );
                      double ft_raw_local[MDIM];
                      double ft_mag2_local = 0.;
                      // the TANGENTIAL components use the tangential
                      // displacement u_t = u - (u.n)n, velocity
                      // v_t = v - (v.n)n and acceleration a_t, NOT the
                      // full vectors (the normal part is carried by fn)
                      for ( long int idim_p = 0; idim_p<ndim; idim_p++ ) {
                        double ut_p = u_k[idim_p]
                          - un_k*normal[idim_p];
                        double vt_p =
                          new_dof[inol*nuknwn+vel_indx+idim_p*nder]
                          - vn*normal[idim_p];
                        double at_p =
                          ( new_dof[inol*nuknwn+vel_indx+idim_p*nder]
                          - old_dof_node[vel_indx+idim_p*nder] )
                          /dtime - an*normal[idim_p];
                        ft_raw_local[idim_p] = -( fac_k*values[1]*ut_p
                          + ct*vt_p + dt_*at_p );
                        ft_mag2_local += ft_raw_local[idim_p]
                          *ft_raw_local[idim_p];
                      }
                      // the PLASTICITY records (manual 6.1079-6.1082)
                      long int pt_gap = 0, has_tension_max = 0,
                        has_comp_min = 0, has_tang_fac = 0,
                        has_friction = 0;
                      double comp_min_mag = 1.e300, tang_factor = 1.e300,
                        tension_max = -1.e300, cohesion = 0.,
                        friction_mu = 0.;
                      if ( db_active_index(
                           SUPPORT_EDGE_NORMAL_PLASTI_TENSION, ind,
                           VERSION_NORMAL ) ) {
                        long int sw_pt = 0;
                        long int *ptr2 = db_int(
                          SUPPORT_EDGE_NORMAL_PLASTI_TENSION, ind,
                          VERSION_NORMAL );
                        sw_pt = *ptr2;
                        {
                                                // the parser stores -yes/-no as ival = -YES (the
                        // NEGATIVE of the YES enum ordinal); check the
                        // matching pattern
                        if ( sw_pt == -YES ) pt_gap = 1;
                        }
                      }
                      if ( db_active_index(
                           SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE, ind,
                           VERSION_NORMAL ) ) {
                        long int need = 1;
                        double ptmax_v = 0.;
                        if ( db_active_index(
                             SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE,
                             ind, VERSION_NEW ) ) {
                          double *ptr2 = db_dbl(
                            SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE,
                            ind, VERSION_NEW );
                          ptmax_v = *ptr2;
                        }
                        else {
                          db( SUPPORT_EDGE_NORMAL_PLASTI_TENSION_DOUBLE,
                            ind, idum, &ptmax_v, ldum,
                            VERSION_NORMAL, GET );
                        }
                        (void)need;
                        tension_max = ptmax_v;
                        has_tension_max = 1;
                      }
                      if ( db_active_index(
                           SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION, ind,
                           VERSION_NORMAL ) ) {
                        double pc[2];
                        db( SUPPORT_EDGE_NORMAL_PLASTI_COMPRESSION, ind,
                          idum, pc, ldum, VERSION_NORMAL, GET );
                        comp_min_mag = scalar_dabs( pc[0] );
                        has_comp_min = 1;
                        tang_factor = pc[1];
                        has_tang_fac = 1;
                      }
                      if ( db_active_index(
                           SUPPORT_EDGE_NORMAL_PLASTI_FRICTION, ind,
                           VERSION_NORMAL ) ) {
                        double pf[2];
                        db( SUPPORT_EDGE_NORMAL_PLASTI_FRICTION, ind,
                          idum, pf, ldum, VERSION_NORMAL, GET );
                        cohesion = pf[0];
                        friction_mu = pf[1];
                        has_friction = 1;
                      }
                      // apply the PLASTICITY caps (manual 6.1079-6.1082)
                      double S = -fn_raw;
                      long int side_opened = 0;
                      if ( has_tension_max ) {
                        // tension cap (manual 6.1082): when the
                        // tension exceeded, S is clipped and the
                        // tangential force is zeroed
                        if ( S<-tension_max ) S = -tension_max;
                      }
                      if ( has_comp_min ) {
                        // compression floor: the compression cannot
                        // exceed the floor (manual 6.1079)
                        if ( S>comp_min_mag ) S = comp_min_mag;
                      }
                      if ( pt_gap && S<0. ) {
                        // tension gap (manual 6.1081): when the support
                        // is in tension, all forces are zero
                        S = 0.; ft_mag2_local = 0.;
                        for ( long int idim_q = 0;
                          idim_q<ndim; idim_q++ )
                          ft_raw_local[idim_q] = 0.;
                        side_opened = 1;
                      }
                      if ( has_tension_max && S==-tension_max ) {
                        // tension cap zeroes the tangential force
                        for ( long int idim_r = 0; idim_r<ndim;
                          idim_r++ )
                          ft_raw_local[idim_r] = 0.;
                        ft_mag2_local = 0.;
                      }
                      // the tangential magnitude caps (manual 6.1079
                      // compression tangential factor and 6.1080
                      // Coulomb friction): the smallest of the two
                      // governs
                      if ( has_tang_fac || has_friction ) {
                        double ft_cap = 1.e300;
                        if ( has_tang_fac )
                          ft_cap = tang_factor*scalar_dabs(S);
                        if ( has_friction ) {
                          double f_lim = cohesion
                            + friction_mu*scalar_dabs(S);
                          if ( f_lim<ft_cap ) ft_cap = f_lim;
                        }
                        if ( ft_mag2_local>ft_cap*ft_cap &&
                             ft_mag2_local>0. ) {
                          double scale = ft_cap/sqrt(ft_mag2_local);
                          for ( long int idim_s = 0; idim_s<ndim;
                            idim_s++ )
                            ft_raw_local[idim_s] *= scale;
                        }
                      }
                      // the final capped values: fn (from S) and
                      // ft_raw_local[idim] for each direction
                      double fn = -S;
                      // now the per-direction loop builds fidim from
                      // the CAPPED fn and the CAPPED ft_raw_local
                      // element-level restrictions (support_edge_normal_
                      // element_side + _element_node, same index)
                      {
                        long int ok_side_l = 1, ok_node_l = 1;
                        if ( support_edge_companion(2)>=0 &&
                             db_active_index(
                                 support_edge_companion(2),
                                 ind, VERSION_NORMAL ) ) {
                          long int side_sel[DATA_ITEM_SIZE],
                            length_side=0;
                          db( support_edge_companion(2), ind, side_sel, ddum,
                            length_side, VERSION_NORMAL, GET );
                          ok_side_l = 0;
                          for ( long int ii=0; ii+1<length_side; ii+=2 )
                            if ( side_sel[ii]==element &&
                                 side_sel[ii+1]==iside+1 ) ok_side_l = 1;
                        }
                        if ( support_edge_companion(4)>=0 &&
                             db_active_index(
                                 support_edge_companion(4),
                                 ind, VERSION_NORMAL ) ) {
                          long int en[DATA_ITEM_SIZE], length_en=0;
                          db( support_edge_companion(4), ind, en, ddum,
                            length_en, VERSION_NORMAL, GET );
                          ok_node_l = 0;
                          for ( long int ii=0; ii+1<length_en; ii+=2 )
                            if ( en[ii]==element &&
                                 array_member( &en[ii+1], inol,
                                   length_en-ii-1, ldum ) )
                              ok_node_l = 1;
                        }
                        if ( !ok_side_l || !ok_node_l ) continue;
                      }
                      for ( idim=0; idim<ndim; idim++ ) {
                        // fidim uses the CAPPED fn and ft_raw_local
                        // (the gap/tension-cap branch zeros ft_raw_local
                        // and the per-side prefactor ft_raw_local is
                        // the only thing the tang force depends on)

                        double fidim = fn*normal[idim]
                          + ft_raw_local[idim];

                        sup_nodal[idim] =
                          load * weight[inol_side] * area_size * fidim;
                        ipuknwn = vel_indx/nder + idim;
                        element_rhside[inol*npuknwn+ipuknwn]
                          += sup_nodal[idim];
                      }
                      // the output record
                      // node_support_edge_normal_plasti_tension_status
                      // (manual 6.895): 0 = closed (no gap), 1 =
                      // opened (tension gap fired at this side).
                      // Same per-sweep re-zeroing as the force record
                      // (accumulated per node with OR semantics).
                      if ( db_active_index(
                           NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS,
                           inod, VERSION_NORMAL ) ) {
                        long int acc_t = 0;
                        if ( db_active_index(
                             NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS,
                             inod, VERSION_NEW ) ) {
                          long int *ptr = db_int(
                            NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS,
                            inod, VERSION_NEW );
                          acc_t = *ptr;
                        }
                        if ( side_opened>0.5 ) acc_t = 1;
                        {
                          long int *ptr = db_int(
                            NODE_SUPPORT_EDGE_NORMAL_PLASTI_TENSION_STATUS,
                            inod, VERSION_NEW );
                          *ptr = acc_t;
                        }
                      }
                      // the consistent support stiffness in the
                      // MATRIX (and the diagonal element_lhside):
                      // dt * int ( k_n n(x)n + k_t (I - n(x)n) ) N_i
                      // N_j dA over the side. Without it a body
                      // resting on the support keeps a zero-energy
                      // rigid mode in the velocity matrix and the
                      // solver breaks down (measured); with it the
                      // fixed point is unchanged (the equilibrium is
                      // in the RHS force; the matrix term only
                      // carries the iteration - the Professional's
                      // plasti_residual_stiffness documentation states
                      // the same for the plastic case). Same dtime
                      // scaling as the element stiffness (materi.cc:
                      // volume*dtime*stiffness).
                      // support_edge_normal_plasti_residual_stiffness
                      // (manual 6.1083): a fraction factor in [0,1] of the
                      // original elastic stiffness is added to the matrix
                      // for stability. Default factor=1 means NO extra
                      // stiffness beyond the elastic baseline.
                      {
                        double fac_res = 0.;
                        if ( db_active_index(
                             SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS,
                             ind, VERSION_NORMAL ) ) {
                          double res_v = 0.;
                          db( SUPPORT_EDGE_NORMAL_PLASTI_RESIDUAL_STIFFNESS,
                            ind, idum, &res_v, ldum,
                            VERSION_NORMAL, GET );
                          fac_res = res_v;
                        }
                        {
                          double gxi[3], gw[3];
                        long int ngs = ( nnol_side<3 ? 2 : 3 ), igs=0,
                          jgs=0, inol_i=0, inol_j=0, ia=0, ib=0;
                        long int n1 = ( ndim==2 ? nnol_side
                          : (long int) sqrt((double)nnol_side) );
                        // 2D: the side is a 1D interval [-1,1],
                        // ds = ar/2. 3D: the face is the tensor
                        // [-1,1]^2, dA = ar/4; the border-table face
                        // node order is tensor with the first
                        // direction fastest (the same order the 3D
                        // Lobatto weights above use).
                        double measfac = ( ndim==2 ? ar/2. : ar/4. );
                        double cij[MNOL*MNOL];
                        for ( inol_i=0; inol_i<nnol_side; inol_i++ )
                          for ( inol_j=0; inol_j<nnol_side; inol_j++ )
                            cij[inol_i*nnol_side+inol_j] = 0.;
                        integration_gauss( ngs, gxi, gw );
                        for ( igs=0; igs<ngs; igs++ ) {
                          double hi1[MNOL], pdum[MPOINT];
                          interpolation_polynomial( gxi[igs], n1,
                            hi1, pdum );
                          for ( jgs=0; jgs<( ndim==2 ? 1 : ngs );
                            jgs++ ) {
                            double hj1[MNOL];
                            double wt = gw[igs]*measfac;
                            interpolation_polynomial(
                              ( ndim==2 ? 0. : gxi[jgs] ), n1,
                              hj1, pdum );
                            if ( ndim==3 ) wt *= gw[jgs];
                            for ( inol_i=0; inol_i<nnol_side;
                              inol_i++ ) {
                              double hii = ( ndim==2 ? hi1[inol_i] :
                                hi1[inol_i%n1]*hj1[inol_i/n1] );
                              for ( inol_j=0; inol_j<nnol_side;
                                inol_j++ ) {
                                double hjj = ( ndim==2 ?
                                  hi1[inol_j] :
                                  hi1[inol_j%n1]*hj1[inol_j/n1] );
                                cij[inol_i*nnol_side+inol_j]
                                  += wt*hii*hjj;
                              }
                            }
                          }
                        }
                        for ( inol_i=0; inol_i<nnol_side; inol_i++ ) {
                          long int node_i =
                            sides[iside*nnol_side+inol_i];
                          for ( inol_j=0; inol_j<nnol_side; inol_j++ ) {
                            long int node_j =
                              sides[iside*nnol_side+inol_j];
                            for ( ia=0; ia<ndim; ia++ ) {
                              for ( ib=0; ib<ndim; ib++ ) {
                                // d(force)/d(velocity) of the support:
                                // stiffness k*dt (u = u_old + v*dt),
                                // damping c (manual 6.1068) and
                                // density d/dt (6.1071, a = (v -
                                // v_old)/dt). Without the damping and
                                // density terms the iteration matrix
                                // misses c/(k*dt) times the support
                                // tangent and the Newton update
                                // overshoots: Pro support_edge_normal_3
                                // (c = 1e6, k*dt = 1e3) diverged to
                                // disy 124.75 (Pro 5.01e-4).
                                double nn = normal[ia]*normal[ib];
                                double tt = (ia==ib?1.:0.) - nn;
                                // frozen stiffness forces (C38): no
                                // k*dt, the force does not follow u
                                double kfac = frozen_k ? 0. : 1.;
                                double kterm =
                                  ( kfac*dtime*( values[0]*nn + values[1]*tt )
                                    + cn*nn + ct*tt
                                    + ( dn*nn + dt_*tt )/dtime ) *
                                  cij[inol_i*nnol_side+inol_j];
                                long int indxi = node_i*npuknwn
                                  + vel_indx/nder + ia;
                                long int indxj = node_j*npuknwn
                                  + vel_indx/nder + ib;
                                element_matrix[indxi*nnol*npuknwn+indxj]
                                  += kterm;
                                  // support_edge_normal_plasti_residual_
                                  // stiffness (manual 6.1083): a fraction
                                  // factor in [0,1] of the original
                                  // elastic stiffness is added to the matrix
                                  // for stability; default 1 (no extra
                                  // stiffness beyond the elastic baseline).
                                  if ( fac_res>0. ) {
                                    double rterm = dtime*fac_res*
                                      ( values[0]*normal[ia]*normal[ib]
                                       + values[1]*((ia==ib?1.:0.)
                                         - normal[ia]*normal[ib]) )*
                                      cij[inol_i*nnol_side+inol_j];
                                    element_matrix[indxi*nnol*npuknwn+indxj]
                                      += rterm;
                                    if ( inol_i==inol_j && ia==ib )
                                      element_lhside[indxi] += rterm;
                                  }
                                if ( inol_i==inol_j && ia==ib )
                                  element_lhside[indxi] += kterm;
                              }
                            }
                          }
                        }
                      }
                      // the output record
                      // node_support_edge_normal_force: the consistent
                      // nodal support force, accumulated over the
                      // elements sharing the node. Re-zeroed at every
                      // assembly sweep by elem() before the threads
                      // start; the read-add-write runs under the lock
                      // (F6: elements of a node may be in other threads)
                      if ( db_active_index( NODE_SUPPORT_EDGE_NORMAL_FORCE,
                           inod, VERSION_NORMAL ) ) {
                        parallel_sys_lock();
                        double acc[MDIM];
                        array_set( acc, 0., MDIM );
                        db( NODE_SUPPORT_EDGE_NORMAL_FORCE, inod,
                          idum, acc, ldum, VERSION_NEW, GET_IF_EXISTS );
                        for ( idim=0; idim<ndim; idim++ )
                          acc[idim] += sup_nodal[idim];
                        db( NODE_SUPPORT_EDGE_NORMAL_FORCE, inod,
                          idum, acc, ndim, VERSION_NEW, PUT );
                        parallel_sys_unlock();
                      }
                      }
                    }
                  }
                }
                else if ( type[itype]==FORCE_ELEMENT_EDGE_WATER ) {
                  // node restrictions (Professional force_edge_water_*)
                  long int use_it = 1;
                  if ( db_active_index( force_edge_companion(type[itype],3),
                      ind, VERSION_NORMAL ) ) {
                    long int nds[DATA_ITEM_SIZE], length_nds=0;
                    db( force_edge_companion(type[itype],3), ind, nds, ddum,
                      length_nds, VERSION_NORMAL, GET );
                    if ( !array_member( nds, inod, length_nds, ldum ) )
                      use_it = 0;
                  }
                  if ( db_active_index( force_edge_companion(type[itype],4),
                      ind, VERSION_NORMAL ) ) {
                    long int en[DATA_ITEM_SIZE], length_en=0;
                    db( force_edge_companion(type[itype],4), ind, en, ddum,
                      length_en, VERSION_NORMAL, GET );
                    if ( en[0]!=element || !array_member( &en[1], inol,
                        length_en-1, ldum ) ) use_it = 0;
                  }
                  if ( !use_it ) continue;
                  if ( all_under_phreatic_level ) {
                    double water_factor = 1.;
                    force_factor( FORCE_ELEMENT_EDGE_WATER_FACTOR, ind,
                      &new_coord[inol*ndim], water_factor );
                    groundflow_phreatic_coord( inod, &new_coord[inol*ndim],
                      ddum, ddum[0], ddum[0], water_level, NULL );
                    db( FORCE_ELEMENT_EDGE_WATER, ind, idum, values,
                      ldum, VERSION_NORMAL, GET );
                    delta_z = water_level - new_coord[inol*ndim+ndim-1];
                    if ( ldum==1 && (long int)values[0]==-YES ) {
                      // Professional form (force_edge_water index -yes,
                      // manual 6.489): the hydrostatic pressure is
                      // computed automatically as rho*g*delta_z with
                      //   rho = groundflow_density (default water 1.0),
                      //   g   = the vertical component of force_gravity
                      // (signed; negative downward), delta_z the depth
                      // below the phreatic level; it acts normal to the
                      // element edge in INWARD direction, i.e. along
                      // -outward_normal. The outward side normal is the
                      // accumulated `normal` vector of the side.
                      double dens = 1.;
                      double grav[MDIM];
                      force_gravity_calculate( grav );
                      db( GROUNDFLOW_DENSITY, 0, idum, &dens, ldum,
                        VERSION_NORMAL, GET_IF_EXISTS );
                      if ( delta_z>0. && ndim>1 ) {
                        pressure = dens * grav[ndim-1] * delta_z;
                        for ( idim=0; idim<ndim; idim++ ) {
                          ipuknwn = vel_indx/nder + idim;
                          tmp = load * weight[inol_side] * area_size *
                            pressure * normal[idim] * water_factor;
                          element_rhside[inol*npuknwn+ipuknwn] += tmp;
                        }
                      }
                    }
                    else {
                      // legacy GNU layout: rho g dirx [diry dirz]
                      array_normalize( &values[2], ndim );
                      pressure = values[0] * values[1] * delta_z;
                      for ( idim=0; idim<ndim; idim++ ) {
                        ipuknwn = vel_indx/nder + idim;
                        tmp = load * weight[inol_side] * area_size *
                          pressure * values[2+idim] * water_factor;
                        element_rhside[inol*npuknwn+ipuknwn] += tmp;
                      }
                    }
                  }
                }
                else if ( type[itype]==FORCE_ELEMENT_EDGE_PROJECTED ) {
                  // force_edge_projected (manual Professional 6.478):
                  // Terzaghi tunnel load. A linear ground stress field
                  //   ph = ph0 + ph_grad . x   (horizontal, ⊥ tunnel axis)
                  //   pv = pv0 + pv_grad . x   (vertical, along v_dir)
                  // is projected on the edge: with the edge outward
                  // normal n and tangent t,
                  //   sig_radial     = ph (n.hd)^2 + pv (n.vd)^2
                  //   sig_tangential = ph (t.hd)(n.hd) + pv (t.vd)(n.vd)
                  // applied as factor_normal*sig_radial*n +
                  // factor_tangential*sig_tangential*t (the release load
                  // pushes the excavation boundary outward into the void).
                  // hd = tunnel_dir x v_dir (2D: out-of-plane x v_dir).
                  long int use_it = 1;
                  double node_factor = 1.;
                  if ( db_active_index( force_edge_companion(type[itype],3),
                      ind, VERSION_NORMAL ) ) {
                    long int nds[DATA_ITEM_SIZE], length_nds=0;
                    db( force_edge_companion(type[itype],3), ind, nds, ddum,
                      length_nds, VERSION_NORMAL, GET );
                    if ( !array_member( nds, inod, length_nds, ldum ) )
                      use_it = 0;
                  }
                  if ( db_active_index( force_edge_companion(type[itype],4),
                      ind, VERSION_NORMAL ) ) {
                    long int en[DATA_ITEM_SIZE], length_en=0;
                    db( force_edge_companion(type[itype],4), ind, en, ddum,
                      length_en, VERSION_NORMAL, GET );
                    if ( en[0]!=element || !array_member( &en[1], inol,
                        length_en-1, ldum ) ) use_it = 0;
                  }
                  if ( db_active_index( FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR,
                      ind, VERSION_NORMAL ) ) {
                    long int length_nf=0;
                    double values_nf[DATA_ITEM_SIZE];
                    db( FORCE_ELEMENT_EDGE_PROJECTED_NODE_FACTOR, ind,
                      idum, values_nf, length_nf, VERSION_NORMAL, GET );
                    long int nf_el = (long int)values_nf[0], jnf;
                    if ( nf_el==element )
                      for ( jnf=0; jnf+1<length_nf; jnf++ )
                        if ( jnf==inol ) node_factor = values_nf[jnf+1];
                  }
                  if ( !use_it ) continue;
                  force_factor( FORCE_ELEMENT_EDGE_PROJECTED_FACTOR, ind,
                    &new_coord[inol*ndim], factor );
                  {
                    double pdata[16], ph=0., pv=0., fn=1., ft=0.;
                    double vd[MDIM], hd[MDIM], tang[MDIM], n2=0., t2=0.;
                    db( FORCE_ELEMENT_EDGE_PROJECTED, ind, idum, pdata,
                      ldum, VERSION_NORMAL, GET );
                    // stress field at the node
                    if ( ndim==2 ) {
                      ph = pdata[0] + pdata[1]*new_coord[inol*ndim+0]
                                   + pdata[2]*new_coord[inol*ndim+1];
                      pv = pdata[3] + pdata[4]*new_coord[inol*ndim+0]
                                   + pdata[5]*new_coord[inol*ndim+1];
                      fn = pdata[6]; ft = pdata[7];
                      vd[0] = pdata[8]; vd[1] = pdata[9]; vd[2] = 0.;
                      // 2D: tunnel axis out-of-plane; hd = z_axis x vd
                      hd[0] = -vd[1]; hd[1] = vd[0]; hd[2] = 0.;
                    }
                    else {
                      ph = pdata[0]  + pdata[1]*new_coord[inol*ndim+0]
                                    + pdata[2]*new_coord[inol*ndim+1]
                                    + pdata[3]*new_coord[inol*ndim+2];
                      pv = pdata[4]  + pdata[5]*new_coord[inol*ndim+0]
                                    + pdata[6]*new_coord[inol*ndim+1]
                                    + pdata[7]*new_coord[inol*ndim+2];
                      fn = pdata[8]; ft = pdata[9];
                      vd[0] = pdata[10]; vd[1] = pdata[11]; vd[2] = pdata[12];
                      // hd = tunnel_dir x vd (tunnel pdata[13..15])
                      hd[0] = pdata[14]*vd[2] - pdata[15]*vd[1];
                      hd[1] = pdata[15]*vd[0] - pdata[13]*vd[2];
                      hd[2] = pdata[13]*vd[1] - pdata[14]*vd[0];
                    }
                    if ( !array_normalize( vd, 3 ) ) {
                      vd[0] = 0.; vd[1] = -1.; vd[2] = 0.;
                    }
                    if ( !array_normalize( hd, 3 ) ) {
                      pri( "Error: force_edge_projected tunnel/vertical directions degenerate." );
                      exit(TN_EXIT_STATUS);
                    }
                    // edge tangent from the outward normal (2D rotation)
                    tang[0] = -normal[1]; tang[1] = normal[0]; tang[2] = 0.;
                    {
                      double ndothd=0., ndotvd=0., tdothd=0., tdotvd=0.;
                      long int kk;
                      for ( kk=0; kk<3; kk++ ) {
                        ndothd += hd[kk]*normal[kk];
                        ndotvd += vd[kk]*normal[kk];
                        tdothd += hd[kk]*tang[kk];
                        tdotvd += vd[kk]*tang[kk];
                      }
                      n2 = ph*ndothd*ndothd + pv*ndotvd*ndotvd;
                      t2 = ph*ndothd*tdothd + pv*ndotvd*tdotvd;
                    }
                    for ( idim=0; idim<ndim; idim++ ) {
                      ipuknwn = vel_indx/nder + idim;
                      tmp = factor * node_factor * load *
                        weight[inol_side] * area_size *
                        ( fn * n2 * normal[idim] + ft * t2 * tang[idim] );
                      element_rhside[inol*npuknwn+ipuknwn] += tmp;
                    }
                  }
                }
                else if ( flux_edge_is_master(type[itype]) ) {
                  force_factor( flux_edge_companion(type[itype],5), ind,
                    &new_coord[inol*ndim], factor );
                  db( type[itype], ind, idum, values,
                    ldum, VERSION_NORMAL, GET );
                  // restriction by node
                  long int use_it = 1;
                  if ( db_active_index( flux_edge_companion(type[itype],6),
                      ind, VERSION_NORMAL ) ) {
                    long int nds[DATA_ITEM_SIZE], length_nds=0;
                    db( flux_edge_companion(type[itype],6), ind, nds, ddum,
                      length_nds, VERSION_NORMAL, GET );
                    if ( !array_member( nds, inod, length_nds, ldum ) ) use_it = 0;
                  }
                  if ( db_active_index( flux_edge_companion(type[itype],7),
                      ind, VERSION_NORMAL ) ) {
                    long int en[DATA_ITEM_SIZE], length_en=0;
                    db( flux_edge_companion(type[itype],7), ind, en, ddum,
                      length_en, VERSION_NORMAL, GET );
                    // en[0]=element, en[1..]=local node numbers
                    if ( en[0]!=element || !array_member( &en[1], inol,
                        length_en-1, ldum ) ) use_it = 0;
                  }
                  double node_factor = 1.;
                  if ( db_active_index( flux_edge_companion(type[itype],8),
                      ind, VERSION_NORMAL ) ) {
                    long int length_enf=0;
                    db( flux_edge_companion(type[itype],8), ind,
                      idum, values_fac, length_enf, VERSION_NORMAL, GET );
                    // values_fac[0]=element, values_fac[1..]=factors for the
                    // local nodes of that element
                    long int enf_el = (long int)values_fac[0];
                    long int j;
                    if ( enf_el==element ) {
                      for ( j=0; j+1<length_enf; j++ )
                        if ( j==inol ) node_factor = values_fac[j+1];
                    }
                  }
                  if ( use_it ) {
                    if ( type[itype]==GROUNDFLOW_FLUX_EDGE_NORMAL )
                      ipuknwn = pres_indx/nder;
                    else
                      ipuknwn = temp_indx/nder;
                    tmp = factor * node_factor *
                      load * weight[inol_side] * area_size * values[0];
                    element_rhside[inol*npuknwn+ipuknwn] += tmp;
                  }
                }
                else
                  db_error( type[itype], ind );
              }
            }
          }
        }
      }
    }

    if ( name==-QUAD6 && sides==border_nodes_quad6_xi ) {
      nside = 2;
      nnol_side = 2;
      sides = border_nodes_quad6_eta;
      goto quad6_second_pass;
    }
    if ( name==-PRISM6 && sides==border_nodes_prism6_tria ) {
      nside = 3;
      nnol_side = 4;
      sides = border_nodes_prism6_quad;
      goto quad6_second_pass;
    }
    if ( sides==border_nodes_prism18_tria ) {
      nside = 3; nnol_side = 9; sides = border_nodes_prism18_quad;
      goto quad6_second_pass;
    }
    if ( sides==border_nodes_prism15_tria ) {
      nside = 3; nnol_side = 8; sides = border_nodes_prism15_quad;
      goto quad6_second_pass;
    }
    if ( sides==border_nodes_prism12_tria ) {
      nside = 3; nnol_side = 6; sides = border_nodes_prism12_quad;
      goto quad6_second_pass;
    }

    if ( swit ) pri( "Out routine AREA" );
  }

}

void area_node_dataitem( )

{
  long int inod=0, max_node=0, found=0, iarea=0, max_area=0,
    length=0, ldum=0, data_item_name=0, idum[1], 
    geometry_entity[2], area_node_dataitem[3],
    *area_node_dataitem_integer=NULL;
  double rdum=0., ddum[MDIM], *area_node_dataitem_double=NULL;

  area_node_dataitem_integer = get_new_int(DATA_ITEM_SIZE);
  area_node_dataitem_double = get_new_dbl(DATA_ITEM_SIZE);
  db_max_index( AREA_NODE_DATAITEM, max_area, VERSION_NORMAL, GET );
  for ( iarea=0; iarea<=max_area; iarea++ ) {
    if ( db_active_index( AREA_NODE_DATAITEM, iarea, VERSION_NORMAL ) ) {
      db( AREA_NODE_DATAITEM, iarea, area_node_dataitem, ddum, ldum, 
        VERSION_NORMAL, GET );
      array_move( area_node_dataitem, geometry_entity, 2 );
      data_item_name = area_node_dataitem[2];
      if ( db_type(data_item_name)==INTEGER )
        db( AREA_NODE_DATAITEM_INTEGER, iarea, 
          area_node_dataitem_integer, ddum, length, VERSION_NORMAL, GET );
      else
        db( AREA_NODE_DATAITEM_DOUBLE, iarea, idum, 
          area_node_dataitem_double, length, VERSION_NORMAL, GET );
      db_max_index( NODE, max_node, VERSION_NORMAL, GET );
      for ( inod=0; inod<=max_node; inod++ ) {
        if ( db_active_index( NODE, inod, VERSION_NORMAL ) ) {
          geometry( inod, ddum, geometry_entity, found, rdum, ddum, rdum,
            ddum, NODE_START_REFINED, PROJECT_EXACT, VERSION_NORMAL );
          if ( found ) {
            db( data_item_name, inod, area_node_dataitem_integer, 
              area_node_dataitem_double, length, VERSION_NORMAL, PUT );
          }
        }
      }
    }
  }
  delete[] area_node_dataitem_integer;
  delete[] area_node_dataitem_double;

}

// ---------------------------------------------------------------------------
// element_normal (manual Professional 6.445): "the normal of an element in
// the inward normal direction of the mesh boundary. The side of an
// element is on the mesh boundary if no other element is connected to
// that side." Consumed by group_materi_plasti_*_direct_normal_automatic
// (6.728/6.740, materi.cc).
//
// Rule measured on the Professional (2026-09-30, see
// ProjectDocs/manual-developer/element_normal.md for the probe evidence):
//   1. boundary side: a side of an isoparametric element (the side tables
//      above) whose nodes are not all nodes of another isoparametric
//      element of the same dimension (element groups do not matter;
//      trusses/beams/springs do not close a side);
//   2. node normal: sum over the boundary sides of the node of the
//      consistent nodal side normal  integral( N_node * n dA )  (the
//      side normal weighted by the side shape function of the node;
//      linear sides: area/nnol_side * n), oriented towards the element
//      centre, then normalized (zero for a node without boundary side);
//   3. element normal: normalized sum of the (unit) node normals of the
//      element nodes, zero when the sum vanishes (interior elements,
//      elements whose boundary sides cancel).
// Computed from the current node coordinates when the record is absent
// and a group needs it; mesh_has_changed() deletes the record, so it is
// recomputed after every mesh change only (not for deformation).
// ---------------------------------------------------------------------------

  // 4-point Gauss rule on [-1,1] (full precision; exact up to degree 7,
  // enough for the side integrands of quad16 lines and hex27 faces)
static double element_normal_gauss_iso[4] = {
  -0.861136311594052575224, -0.339981043584856264803,
  +0.339981043584856264803, +0.861136311594052575224 };
static double element_normal_gauss_weight[4] = {
  0.347854845137453857373, 0.652145154862546142627,
  0.652145154862546142627, 0.347854845137453857373 };

  // side table of an element type for element_normal
  // kind: 0 end point (1D), 1 line of nnol_side equally spaced nodes (2D),
  //       2 linear triangle (3D), 3 k x k lexicographic face (3D),
  //       4 tria6 face, 6 3 x 2 face (prism12 lateral), 7 8-node
  //       serendipity face (prism15 lateral) (C133, prism_face_shape)
  // pass 1 only exists for the continuum quad6 (C131): its 3-node xi
  // sides come in pass 0, its 2-node eta sides in pass 1; and for the
  // quadratic prisms (C133): the two tria6 faces in pass 0, the three
  // lateral faces in pass 1
static long int element_normal_sides( long int name, long int &nside,
  long int &nnol_side, long int &kind, long int *&sides, long int pass=0 )

{
  nside = nnol_side = kind = 0;
  sides = NULL;
  if ( pass>0 ) {
    if ( pass==1 && ndim==2 && name==-QUAD6 ) {
      kind = 1; nside = 2; nnol_side = 2; sides = border_nodes_quad6_eta;
    }
    else if ( pass==1 && ndim==3 && name==-PRISM18 ) {
      kind = 3; nside = 3; nnol_side = 9; sides = border_nodes_prism18_quad;
    }
    else if ( pass==1 && ndim==3 && name==-PRISM12 ) {
      kind = 6; nside = 3; nnol_side = 6; sides = border_nodes_prism12_quad;
    }
    else if ( pass==1 && ndim==3 && name==-PRISM15 ) {
      kind = 7; nside = 3; nnol_side = 8; sides = border_nodes_prism15_quad;
    }
    return nside>0;
  }
  if      ( ndim==1 ) {
    if ( name==-BAR2 ) {
      nside = 2; nnol_side = 1; kind = 0; sides = border_nodes_bar2;
    }
  }
  else if ( ndim==2 ) {
    kind = 1;
    if      ( name==-TRIA3 ) {
      nside = 3; nnol_side = 2; sides = border_nodes_tria3;
    }
    else if ( name==-TRIA6 ) {
      nside = 3; nnol_side = 3; sides = border_nodes_tria6;
    }
    else if ( name==-QUAD4 ) {
      nside = 4; nnol_side = 2; sides = border_nodes_quad4;
    }
    else if ( name==-QUAD9 ) {
      nside = 4; nnol_side = 3; sides = border_nodes_quad9;
    }
    else if ( name==-QUAD6 ) {
      nside = 2; nnol_side = 3; sides = border_nodes_quad6_xi;
    }
    else if ( name==-QUAD16 ) {
      nside = 4; nnol_side = 4; sides = border_nodes_quad16;
    }
  }
  else if ( ndim==3 ) {
    if      ( name==-TET4 ) {
      nside = 4; nnol_side = 3; kind = 2; sides = border_nodes_tet4;
    }
    else if ( name==-HEX8 ) {
      nside = 6; nnol_side = 4; kind = 3; sides = border_nodes_hex8;
    }
    else if ( name==-HEX27 ) {
      nside = 6; nnol_side = 9; kind = 3; sides = border_nodes_hex27;
    }
    else if ( name==-PRISM18 ) {
      nside = 2; nnol_side = 6; kind = 4; sides = border_nodes_prism18_tria;
    }
    else if ( name==-PRISM12 ) {
      nside = 2; nnol_side = 6; kind = 4; sides = border_nodes_prism12_tria;
    }
    else if ( name==-PRISM15 ) {
      nside = 2; nnol_side = 6; kind = 4; sides = border_nodes_prism15_tria;
    }
  }
  return nside>0;
}

  // 1D Lagrange shape functions (n equally spaced nodes on [-1,1]) and
  // their derivatives at xi
static void element_normal_lagrange( long int n, double xi, double N[],
  double dN[] )

{
  long int i=0, j=0, k=0;
  double xs[MNOL], term=0.;

  for ( i=0; i<n; i++ ) xs[i] = -1. + 2.*i/(n-1);
  for ( i=0; i<n; i++ ) {
    N[i] = 1.;
    dN[i] = 0.;
    for ( j=0; j<n; j++ ) {
      if ( j!=i ) N[i] *= ( xi-xs[j] ) / ( xs[i]-xs[j] );
    }
    for ( k=0; k<n; k++ ) {
      if ( k==i ) continue;
      term = 1. / ( xs[i]-xs[k] );
      for ( j=0; j<n; j++ ) {
        if ( j!=i && j!=k ) term *= ( xi-xs[j] ) / ( xs[i]-xs[j] );
      }
      dN[i] += term;
    }
  }
}

  // consistent nodal normals of one side: w[a*MDIM+idim] =
  // integral( N_a n dA ) (not yet oriented)
static void element_normal_side_weights( long int kind, long int nnol_side,
  double side_coord[], double w[] )

{
  long int a=0, b=0, iu=0, iv=0, ig=0, jg=0, k=0, idim=0;
  double N[MNOL], dN[MNOL], Nv[MNOL], dNv[MNOL], tng[MDIM],
    xu[MDIM], xv[MDIM], n[MDIM], vec1[MDIM], vec2[MDIM], wg=0.;

  array_set( w, 0., nnol_side*MDIM );
  if      ( kind==0 ) {
    w[0] = 1.;
  }
  else if ( kind==1 ) {
    for ( ig=0; ig<4; ig++ ) {
      element_normal_lagrange( nnol_side, element_normal_gauss_iso[ig], N, dN );
      array_set( tng, 0., MDIM );
      for ( b=0; b<nnol_side; b++ ) {
        for ( idim=0; idim<2; idim++ ) tng[idim] += dN[b]*side_coord[b*MDIM+idim];
      }
      n[0] = -tng[1];
      n[1] = +tng[0];
      wg = element_normal_gauss_weight[ig];
      for ( a=0; a<nnol_side; a++ ) {
        for ( idim=0; idim<2; idim++ ) w[a*MDIM+idim] += wg*N[a]*n[idim];
      }
    }
  }
  else if ( kind==2 ) {
    array_subtract( &side_coord[1*MDIM], &side_coord[0*MDIM], vec1, 3 );
    array_subtract( &side_coord[2*MDIM], &side_coord[0*MDIM], vec2, 3 );
    array_outproduct_3D( vec1, vec2, n );
    for ( a=0; a<3; a++ ) {
      for ( idim=0; idim<3; idim++ ) w[a*MDIM+idim] = n[idim]/6.;
    }
  }
  else if ( kind==4 || kind==6 || kind==7 ) {
      // quadratic prism faces (C133): tria6 with the 7-point Dunavant
      // rule (area coordinates, weights sum 1/2), 3 x 2 and 8-node
      // serendipity faces with 4 x 4 Gauss points
    long int face = ( kind==4 ) ? FACE_TRIA6 :
      ( kind==6 ) ? FACE_QUAD6 : FACE_QUAD8;
    double s15 = sqrt( 15. );
    double ta = (6.+s15)/21., tb = (9.-2.*s15)/21.;
    double tc = (6.-s15)/21., td = (9.+2.*s15)/21.;
    double wa = (155.+s15)/2400., wc = (155.-s15)/2400.;
    double tpt[7][2] = { {1./3.,1./3.}, {tb,ta}, {ta,tb}, {ta,ta}, {td,tc},
      {tc,td}, {tc,tc} };
    double twt[7] = { 9./80., wa, wa, wa, wc, wc, wc };
    double Nf[9], dNs[9], dNt[9], total_n[MDIM];
    long int npt = ( kind==4 ) ? 7 : 16;
    array_set( total_n, 0., MDIM );
    for ( ig=0; ig<npt; ig++ ) {
      double ps=0., pt=0.;
      if ( kind==4 ) { ps = tpt[ig][0]; pt = tpt[ig][1]; wg = twt[ig]; }
      else {
        ps = element_normal_gauss_iso[ig%4];
        pt = element_normal_gauss_iso[ig/4];
        wg = element_normal_gauss_weight[ig%4]*element_normal_gauss_weight[ig/4];
      }
      prism_face_shape( face, ps, pt, Nf, dNs, dNt );
      array_set( xu, 0., MDIM );
      array_set( xv, 0., MDIM );
      for ( b=0; b<nnol_side; b++ ) {
        for ( idim=0; idim<3; idim++ ) {
          xu[idim] += dNs[b]*side_coord[b*MDIM+idim];
          xv[idim] += dNt[b]*side_coord[b*MDIM+idim];
        }
      }
      array_outproduct_3D( xu, xv, n );
        // the 8-node serendipity face has negative corner integrals
        // (-1/12 of the area), which would turn the corner node normals
        // outwards: HRZ-type positive weights N^2 there, rescaled below
        // to the face integral of n
      for ( a=0; a<nnol_side; a++ )
        for ( idim=0; idim<3; idim++ ) {
          w[a*MDIM+idim] += wg*( kind==7 ? Nf[a]*Nf[a] : Nf[a] )*n[idim];
          if ( kind==7 ) total_n[idim] += wg*Nf[a]*n[idim];
        }
    }
    if ( kind==7 ) {
      double sum_w[MDIM];
      array_set( sum_w, 0., MDIM );
      for ( a=0; a<nnol_side; a++ )
        array_add( &w[a*MDIM], sum_w, sum_w, 3 );
      double ls = array_size( sum_w, 3 ), lt = array_size( total_n, 3 );
      if ( ls>0. )
        array_multiply( w, w, lt/ls, nnol_side*MDIM );
    }
  }
  else {
    assert( kind==3 );
    k = ( nnol_side==4 ) ? 2 : 3;
    for ( ig=0; ig<4; ig++ ) {
      for ( jg=0; jg<4; jg++ ) {
        element_normal_lagrange( k, element_normal_gauss_iso[ig], N, dN );
        element_normal_lagrange( k, element_normal_gauss_iso[jg], Nv, dNv );
        array_set( xu, 0., MDIM );
        array_set( xv, 0., MDIM );
        for ( iv=0; iv<k; iv++ ) {
          for ( iu=0; iu<k; iu++ ) {
            b = iv*k + iu;
            for ( idim=0; idim<3; idim++ ) {
              xu[idim] += dN[iu]*Nv[iv]*side_coord[b*MDIM+idim];
              xv[idim] += N[iu]*dNv[iv]*side_coord[b*MDIM+idim];
            }
          }
        }
        array_outproduct_3D( xu, xv, n );
        wg = element_normal_gauss_weight[ig]*element_normal_gauss_weight[jg];
        for ( iv=0; iv<k; iv++ ) {
          for ( iu=0; iu<k; iu++ ) {
            a = iv*k + iu;
            for ( idim=0; idim<3; idim++ )
              w[a*MDIM+idim] += wg*N[iu]*Nv[iv]*n[idim];
          }
        }
      }
    }
  }
}

long int element_normal_needed( void )

{
  long int max=0;

  if ( db_max_index( GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC,
      max, VERSION_NORMAL, GET )>=0 ) return 1;
  if ( db_max_index( GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC,
      max, VERSION_NORMAL, GET )>=0 ) return 1;
  if ( db_max_index( GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC,
      max, VERSION_NORMAL, GET )>=0 ) return 1;
  return 0;
}

long int element_normal_automatic( long int gr )

  // the _normal_automatic record of group gr that is switched -yes and
  // actually defines the plane of its OWN law (the explicit normal of the
  // same law takes precedence, as in direct_normal_get, materi.cc; the
  // explicit normal of the other law does not); 0 when no law of the
  // group uses the automatic element normal

{
  long int swit=-NO, ldum=0, i=0;
  double ddum[1];
  long int automatic[3] = { GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC,
    GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL_AUTOMATIC,
    GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC };
  long int explicit_normal[3] = { GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL,
    GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_NORMAL,
    GROUP_MATERI_STRESS_NULL_DIRECTION };

  for ( i=0; i<3; i++ ) {
    if ( db_active_index( explicit_normal[i], gr, VERSION_NORMAL ) ) continue;
    if ( !db_active_index( automatic[i], gr, VERSION_NORMAL ) ) continue;
    swit = -NO;
    db( automatic[i], gr, &swit, ddum, ldum, VERSION_NORMAL, GET );
    if ( swit==-YES ) return automatic[i];
  }
  return 0;
}

void element_normal_set( void )

  // called before the parallel element loop (iteration_start, top.cc):
  // db allocation is not allowed inside that loop

{
  long int element=0, other=0, max_element=0, max_node=0, max=0, length=0,
    other_length=0, nnol=0, inol=0, jnol=0, inod=0, idim=0, iside=0,
    nside=0, nnol_side=0, kind=0, a=0, j=0, shared=0, ldum=0,
    swit=0, total=0, gr=0, automatic=0, idum[1], el[1+MNOL], nodes[MNOL], *sides=NULL,
    *other_el=NULL, *count=NULL, *list=NULL, *fill=NULL;
  double l=0., coord[MNOL*MDIM], side_coord[MNOL*MDIM], w[MNOL*MDIM],
    centre[MDIM], side_centre[MDIM], vec[MDIM], tot[MDIM], normal[MDIM],
    ddum[1], *node_normal=NULL, *node_scale=NULL;
  const char *explicit_normal=NULL;

  if ( !element_normal_needed() ) return;
  if ( db_max_index( ELEMENT_NORMAL, max, VERSION_NORMAL, GET )>=0 ) return;

  swit = set_swit(-1,-1,"element_normal_set");
  if ( swit ) pri( "In routine ELEMENT_NORMAL_SET" );

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_node<0 || max_element<0 ) return;

    // node -> side-bearing elements (compressed lists)
  count = get_new_int( max_node+2 );
  array_set( count, 0, max_node+2 );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    if ( !element_normal_sides( el[0], nside, nnol_side, kind, sides ) )
      continue;
    for ( inol=1; inol<length; inol++ ) count[el[inol]+1]++;
  }
  for ( inod=0; inod<=max_node; inod++ ) count[inod+1] += count[inod];
  total = count[max_node+1];
  list = get_new_int( scalar_imax( 1, total ) );
  fill = get_new_int( max_node+1 );
  array_move( count, fill, max_node+1 );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    if ( !element_normal_sides( el[0], nside, nnol_side, kind, sides ) )
      continue;
    for ( inol=1; inol<length; inol++ ) list[fill[el[inol]]++] = element;
  }

    // node normals: consistent side normals of the boundary sides
  node_normal = get_new_dbl( (max_node+1)*MDIM );
  node_scale = get_new_dbl( max_node+1 );
  array_set( node_normal, 0., (max_node+1)*MDIM );
  array_set( node_scale, 0., max_node+1 );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    if ( !element_normal_sides( el[0], nside, nnol_side, kind, sides ) )
      continue;
    nnol = length - 1;
    array_move( &el[1], nodes, nnol );
    array_set( centre, 0., MDIM );
    for ( inol=0; inol<nnol; inol++ ) {
      array_set( &coord[inol*MDIM], 0., MDIM );
      db( NODE, nodes[inol], idum, &coord[inol*MDIM], ldum, VERSION_NORMAL,
        GET );
      array_add( &coord[inol*MDIM], centre, centre, ndim );
    }
    array_multiply( centre, centre, 1./nnol, ndim );
    for ( long int pass=0; pass<2; pass++ ) {
    if ( pass>0 && !element_normal_sides( el[0], nside, nnol_side, kind,
        sides, pass ) ) break;
    for ( iside=0; iside<nside; iside++ ) {
        // shared side: another side-bearing element holds all side nodes
      inod = nodes[sides[iside*nnol_side]];
      shared = 0;
      for ( j=count[inod]; j<count[inod+1] && !shared; j++ ) {
        other = list[j];
        if ( other==element ) continue;
        other_el = db_int( ELEMENT, other, VERSION_NORMAL );
        other_length = db_len( ELEMENT, other, VERSION_NORMAL );
        shared = 1;
        for ( a=0; a<nnol_side && shared; a++ ) {
          if ( !array_member( &other_el[1],
              nodes[sides[iside*nnol_side+a]], other_length-1, ldum ) )
            shared = 0;
        }
      }
      if ( shared ) continue;
      array_set( side_centre, 0., MDIM );
      for ( a=0; a<nnol_side; a++ ) {
        inol = sides[iside*nnol_side+a];
        array_move( &coord[inol*MDIM], &side_coord[a*MDIM], MDIM );
        array_add( &coord[inol*MDIM], side_centre, side_centre, ndim );
      }
      array_multiply( side_centre, side_centre, 1./nnol_side, ndim );
      element_normal_side_weights( kind, nnol_side, side_coord, w );
        // inward: towards the element centre
      array_set( tot, 0., MDIM );
      for ( a=0; a<nnol_side; a++ ) array_add( &w[a*MDIM], tot, tot, ndim );
      array_subtract( centre, side_centre, vec, ndim );
      if ( array_inproduct( tot, vec, ndim )<0. )
        array_multiply( w, w, -1., nnol_side*MDIM );
      for ( a=0; a<nnol_side; a++ ) {
        inod = nodes[sides[iside*nnol_side+a]];
        array_add( &w[a*MDIM], &node_normal[inod*MDIM],
          &node_normal[inod*MDIM], ndim );
        node_scale[inod] += array_size( &w[a*MDIM], ndim );
      }
    }
    }
  }
  for ( inod=0; inod<=max_node; inod++ ) {
    l = array_size( &node_normal[inod*MDIM], ndim );
    if ( l>0. && l>1.e-12*node_scale[inod] )
      array_multiply( &node_normal[inod*MDIM], &node_normal[inod*MDIM],
        1./l, ndim );
    else
      array_set( &node_normal[inod*MDIM], 0., MDIM );
  }
    // node_normal record (C14): every node, as the Professional prints it
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( !db_active_index( NODE, inod, VERSION_NORMAL ) ) continue;
    for ( idim=0; idim<ndim; idim++ )
      if ( node_normal[inod*MDIM+idim]==0. ) node_normal[inod*MDIM+idim] = 0.;
    length = ndim;
    db( NODE_NORMAL, inod, idum, &node_normal[inod*MDIM], length,
      VERSION_NORMAL, PUT );
  }

    // element normals: normalized sum of the node normals (all elements)
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    nnol = length - 1;
    array_set( normal, 0., MDIM );
    for ( jnol=0; jnol<nnol; jnol++ ) {
      inod = el[1+jnol];
      if ( inod>=0 && inod<=max_node )
        array_add( &node_normal[inod*MDIM], normal, normal, ndim );
    }
    if ( !array_normalize( normal, ndim ) ) {
      array_set( normal, 0., MDIM );
        // a zero normal cannot define the direct cut-off plane: input
        // error for an isoparametric element of a group that uses the
        // automatic normal (the Professional aborts on an assertion)
      if ( element_normal_sides( el[0], nside, nnol_side, kind, sides ) ) {
        gr = 0;
        db( ELEMENT_GROUP, element, &gr, ddum, ldum, VERSION_NORMAL,
          GET_IF_EXISTS );
        automatic = element_normal_automatic( gr );
        if ( automatic ) {
          pri( "Error: element_normal is zero for element ", element );
          pri( "Error: element_group of that element is ", gr );
          pri( "The element is not on the mesh boundary (interior element," );
          pri( "or its opposite boundary sides cancel), so its normal cannot" );
          pri( "define the direct cut-off plane of ", db_name(automatic) );
          explicit_normal =
            automatic==GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL_AUTOMATIC ?
            "group_materi_plasti_tension_direct_normal" :
            automatic==GROUP_MATERI_STRESS_NULL_DIRECTION_AUTOMATIC ?
            "group_materi_stress_null_direction" :
            "group_materi_plasti_mohr_coul_direct_normal";
          pri( "Restrict the element group to the boundary interface layer," );
          pri( "or give the normal explicitly with ", explicit_normal );
          pri( "If the element rests on a supported face (e.g. a single row" );
          pri( "of elements on a support), give that face normal with ",
            explicit_normal );
          db_error( automatic, gr );
        }
      }
    }
      // print +0 instead of -0 (as the Professional does)
    for ( idim=0; idim<ndim; idim++ )
      if ( normal[idim]==0. ) normal[idim] = 0.;
    length = ndim;
    db( ELEMENT_NORMAL, element, idum, normal, length, VERSION_NORMAL, PUT );
  }

  delete[] count;
  delete[] list;
  delete[] fill;
  delete[] node_normal;
  delete[] node_scale;

  if ( swit ) pri( "Out routine ELEMENT_NORMAL_SET" );
}

void mesh_boundary_set( void )

  // node_boundary (manual Professional 6.877) and element_boundary
  // (6.417): the mesh boundary is the set of element sides that no other
  // side-bearing element shares; node_boundary -yes goes to the nodes of
  // those sides, element_boundary -yes to the elements that own one.
  // Generated here, outside the parallel loops (iteration_start, top.cc):
  // - with mesh_boundary -yes (6.816, default -no) both records, when no
  //   element_boundary record exists yet. The Professional 02-08-2026
  //   also fills them without mesh_boundary and marks every element
  //   (DIVERGENCES MESH-BOUNDARY-DEFAULT / ELEMENT-BOUNDARY-ALL).
  // - for the element-target contact (contact_target_element_group,
  //   6.105) and for geometry_boundary (6.509, F5 T4 U2) node_boundary
  //   only, when no node_boundary record exists:
  //   parallel_contact only accepts a target side whose nodes are all on
  //   the mesh boundary, and hand-written node_boundary input (the GNU
  //   2014 inputs) keeps its meaning.
  // A mesh change deletes both records (mesh_has_changed), and the next
  // iteration regenerates them for the new mesh.

{
  long int element=0, max_element=0, max_node=0, max=0, length=0,
    inod=0, ldum=0, node_boundary=-YES,
    element_boundary=-YES, mesh_boundary=-NO, set_elements=0,
    *on_boundary=NULL, *element_on_boundary=NULL;
  double ddum[1];

  db( MESH_BOUNDARY, 0, &mesh_boundary, ddum, ldum, VERSION_NORMAL,
    GET_IF_EXISTS );
  if ( mesh_boundary==-YES &&
       db_max_index( ELEMENT_BOUNDARY, max, VERSION_NORMAL, GET )<0 )
    set_elements = 1;
  else {
    long int max_geometry_boundary=-1;
    db_max_index( GEOMETRY_BOUNDARY, max_geometry_boundary, VERSION_NORMAL,
      GET );
    if ( !db_active_index( CONTACT_TARGET_ELEMENT_GROUP, 0,
        VERSION_NORMAL ) && max_geometry_boundary<0 )
      return;
    if ( db_max_index( NODE_BOUNDARY, max, VERSION_NORMAL, GET )>=0 ) return;
  }
  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_node<0 || max_element<0 ) return;

  on_boundary = get_new_int( max_node+1 );
  element_on_boundary = get_new_int( max_element+1 );
  mesh_boundary_nodes( on_boundary, element_on_boundary );
  if ( set_elements ) {
    for ( element=0; element<=max_element; element++ ) {
      if ( element_on_boundary[element] ) {
        length = 1;
        db( ELEMENT_BOUNDARY, element, &element_boundary, ddum, length,
          VERSION_NORMAL, PUT );
      }
    }
  }
  for ( inod=0; inod<=max_node; inod++ ) {
    if ( on_boundary[inod] && db_active_index( NODE, inod, VERSION_NORMAL ) ) {
      length = 1;
      db( NODE_BOUNDARY, inod, &node_boundary, ddum, length, VERSION_NORMAL,
        PUT );
    }
  }

  delete[] on_boundary;
  delete[] element_on_boundary;
}

// mesh boundary of the current mesh (VERSION_NORMAL) without writing any
// record: on_boundary[inod] (max_node+1 entries) = 1 for the nodes of the
// element sides that no other side-bearing element shares,
// element_on_boundary[element] (max_element+1 entries, may be NULL) = 1
// for the elements owning such a side. Returns 1 when the mesh has a
// side-bearing element. Used by mesh_boundary_set and by
// control_print_gmsh (node_boundary block, C27).
  // side sets of mesh_boundary_nodes(): the element_normal_sides() sets
  // plus the -tet10 and -bar3 (above) and the -prism6 (C168, 2026-12-09: node_boundary of a prism6 mesh;
  // pass 0 its two triangles, pass 1 its three quadrilaterals), which
  // element_normal does not take
  // -tet10 faces (tria6 layout c0 m c1 m m c2, Tochnog corners 0 2 5 9)
  // and the two -bar3 end nodes (C168, node_boundary only)
static long int border_nodes_tet10_mb[] = { 0, 1, 2, 3, 4, 5,
  0, 1, 2, 6, 7, 9,  0, 3, 5, 6, 8, 9,  2, 4, 5, 7, 8, 9 };
static long int border_nodes_bar3_mb[] = { 0, 2 };

static long int mesh_boundary_sides( long int name, long int &nside,
  long int &nnol_side, long int &kind, long int *&sides, long int pass )

{
  if ( ( ndim==3 && name==-TET10 ) || ( ndim==1 && name==-BAR3 ) ) {
    kind = 0;
    if ( pass==0 && name==-TET10 ) {
      nside = 4; nnol_side = 6; sides = border_nodes_tet10_mb;
    }
    else if ( pass==0 ) {
      nside = 2; nnol_side = 1; sides = border_nodes_bar3_mb;
    }
    else {
      nside = nnol_side = 0; sides = NULL;
    }
    return nside>0;
  }
  if ( ndim==3 && name==-PRISM6 ) {
    kind = 0;
    if ( pass==0 ) {
      nside = 2; nnol_side = 3; sides = border_nodes_prism6_tria;
    }
    else if ( pass==1 ) {
      nside = 3; nnol_side = 4; sides = border_nodes_prism6_quad;
    }
    else {
      nside = nnol_side = 0; sides = NULL;
    }
    return nside>0;
  }
  return element_normal_sides( name, nside, nnol_side, kind, sides, pass );
}

long int mesh_boundary_nodes( long int on_boundary[],
  long int element_on_boundary[] )

{
  long int element=0, other=0, max_element=-1, max_node=-1, length=0,
    other_length=0, inol=0, inod=0, iside=0, nside=0, nnol_side=0, kind=0,
    a=0, j=0, shared=0, ldum=0, total=0, any=0, el[1+MNOL],
    *sides=NULL, *other_el=NULL, *count=NULL, *list=NULL, *fill=NULL;
  double ddum[1];

  db_max_index( NODE, max_node, VERSION_NORMAL, GET );
  db_max_index( ELEMENT, max_element, VERSION_NORMAL, GET );
  if ( max_node>=0 ) array_set( on_boundary, 0, max_node+1 );
  if ( element_on_boundary!=NULL && max_element>=0 )
    array_set( element_on_boundary, 0, max_element+1 );
  if ( max_node<0 || max_element<0 ) return 0;

    // node -> side-bearing elements (compressed lists)
  count = get_new_int( max_node+2 );
  array_set( count, 0, max_node+2 );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    if ( !mesh_boundary_sides( el[0], nside, nnol_side, kind, sides, 0 ) )
      continue;
    any = 1;
    for ( inol=1; inol<length; inol++ ) count[el[inol]+1]++;
  }
  for ( inod=0; inod<=max_node; inod++ ) count[inod+1] += count[inod];
  total = count[max_node+1];
  list = get_new_int( scalar_imax( 1, total ) );
  fill = get_new_int( max_node+1 );
  array_move( count, fill, max_node+1 );
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    if ( !mesh_boundary_sides( el[0], nside, nnol_side, kind, sides, 0 ) )
      continue;
    for ( inol=1; inol<length; inol++ ) list[fill[el[inol]]++] = element;
  }

    // nodes of the sides that no other side-bearing element shares
  for ( element=0; element<=max_element; element++ ) {
    if ( !db_active_index( ELEMENT, element, VERSION_NORMAL ) ) continue;
    db( ELEMENT, element, el, ddum, length, VERSION_NORMAL, GET );
    for ( long int pass=0; pass<2; pass++ ) {
    if ( !mesh_boundary_sides( el[0], nside, nnol_side, kind, sides, pass ) )
      break;
    for ( iside=0; iside<nside; iside++ ) {
      inod = el[1+sides[iside*nnol_side]];
      shared = 0;
      for ( j=count[inod]; j<count[inod+1] && !shared; j++ ) {
        other = list[j];
        if ( other==element ) continue;
        other_el = db_int( ELEMENT, other, VERSION_NORMAL );
        other_length = db_len( ELEMENT, other, VERSION_NORMAL );
        shared = 1;
        for ( a=0; a<nnol_side && shared; a++ ) {
          if ( !array_member( &other_el[1], el[1+sides[iside*nnol_side+a]],
              other_length-1, ldum ) )
            shared = 0;
        }
      }
      if ( shared ) continue;
      for ( a=0; a<nnol_side; a++ )
        on_boundary[el[1+sides[iside*nnol_side+a]]] = 1;
      if ( element_on_boundary!=NULL ) element_on_boundary[element] = 1;
    }
    }
  }

  delete[] count;
  delete[] list;
  delete[] fill;
  return any;
}
