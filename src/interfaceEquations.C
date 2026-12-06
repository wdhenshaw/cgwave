// =============================================================================================================
//  Interface equations for sparse matrices: used by the direct Helmholtz solver (CgWaveHoltz) and
//  implicit time-stepping (implicit.bC).   *new* Dec 4, 2026 (taken from solveHelmholtzDirectMultiDomain)
//
//  At each pair of matching interface points, with unknowns U1(0), U2(0), U1(-1), U2(-1) (grid1 and grid2 of InterfaceInfo),
//  the rows of the matrix are:
//     row U1(0)  : the interior equation on side 1 (already filled by the caller)
//     row U2(0)  : [u]=0 :  u2(0) - u1(0) = 0
//     row U1(-1) : [kappa d_n u]=0 : kappa1 n1.grad_h u1 + kappa2 n2.grad_h u2 = 0 (outward normals n1=-n2)
//     row U2(-1) : the interior equation on side 2 centred at U2(0) (copied from row U2(0) before it is changed)
//  At fourth order (two ghost lines) the second ghost lines are extrapolated:
//     row U1(-2), U2(-2) : extrapolation (order 5) in the normal direction
//  The interior equation has the form  a_d I + b_d Delta_h (+ corrections) in domain d, e.g.
//     Helmholtz:               c_d^2 Delta_h + omega^2 I
//     implicit time-stepping:  I - alpha (c_d dt)^2 Delta_h
//  so the interface rows are the same for both.
//  The interface end points that lie on a Dirichlet boundary keep the Dirichlet conditions and the interface
//  ghost points there are extrapolated; this is also done at points that are not discretization points (mask<=0).
//
//  Note: The interface flux row only stores the non-zero entries (the derivative stencils only use the points on
//  the "cross" through the interface point) so that the stencil size can be the base stencil size plus one.
// =============================================================================================================

#include "CgWave.h"
#include "ParallelUtility.h"
#include "CompositeGridOperators.h"
#include "SparseRep.h"
#include "InterfaceInfo.h"
#include "OGFunction.h"

#define FOR_3D(i1,i2,i3,I1,I2,I3) \
int I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase();  \
int I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); \
for(i3=I3Base; i3<=I3Bound; i3++) \
for(i2=I2Base; i2<=I2Bound; i2++) \
for(i1=I1Base; i1<=I1Bound; i1++)

namespace
{
// global equation number of component n at point (i1,i2,i3) (note: the parentheses avoid any indexToEquation macro)
inline int eqNum( SparseRepForMGF & sparse, int n, int i1, int i2, int i3 ){ return (sparse.indexToEquation)(n,i1,i2,i3); }

// ----------------------------------------------------------------------------------------------------------
// Return true if the interface conditions are applied at the interface point iv=(i1,i2,i3) of grid1 (matching
// point jv on grid2). They are not applied at end points on a Dirichlet boundary or at non-discretization points.
// ----------------------------------------------------------------------------------------------------------
bool applyInterfaceConditionsAtPoint( MappedGrid & mg1, const int dir1, const int iv[3],
                                      const intSerialArray & mask1Local, const intSerialArray & mask2Local, const int jv[3] )
{
  bool apply = mask1Local(iv[0],iv[1],iv[2])>0 && mask2Local(jv[0],jv[1],jv[2])>0;
  for( int dir=0; dir<mg1.numberOfDimensions() && apply; dir++ )
  {
    if( dir==dir1 ) continue;
    for( int side=0; side<=1; side++ )
    {
      const int bc = mg1.boundaryCondition(side,dir);
      if( iv[dir]==mg1.gridIndexRange(side,dir) && (bc==CgWave::dirichlet || bc==CgWave::exactBC) )
        apply=false;
    }
  }
  return apply;
}
}


// ===================================================================================================
/// \brief Fill the interface equations into a sparse matrix (see the notes at the top of this file).
/// \param coeff (input/output) : coefficient matrix for nc=1 (real) or nc=2 (complex: real and imaginary parts) components.
///          The interface conditions are applied to each component separately; the copy of row U2(0) to row U2(-1) includes
///          any coupling between components in the interior equations. The interior equations must already be filled
///          at the interface points (row U2(0) is copied to row U2(-1)). The physical boundary conditions should also be filled.
///          The stencil should be the base stencil, (orderOfAccuracy+1)^d, plus at least one entry.
/// \param op (input) : operators used to compute the derivative coefficients (the same order of accuracy as the matrix).
/// \note The caller should call coeff.finishBoundaryConditions() after this function.
// ===================================================================================================
int CgWave::
fillInterfaceEquations( realCompositeGridFunction & coeff, CompositeGridOperators & op )
{
  const RealArray & kappa              = dbase.get<RealArray>("kappa"); // bulk modulus
  const int & orderOfAccuracy          = dbase.get<int>("orderOfAccuracy");
  const int & gridHasMaterialInterfaces= dbase.get<int>("gridHasMaterialInterfaces");
  if( !gridHasMaterialInterfaces ) return 0;
  std::vector<InterfaceInfo> & interfaceInfo = dbase.get< std::vector<InterfaceInfo> >("interfaceInfo");

  #ifdef USE_PPP
    OV_ABORT("fillInterfaceEquations: finish me for parallel");
  #endif

  CompositeGrid & cg = *coeff.getCompositeGrid();
  const int numberOfDimensions = cg.numberOfDimensions();

  if( orderOfAccuracy!=2 && orderOfAccuracy!=4 )
  {
    printF("fillInterfaceEquations:ERROR: orderOfAccuracy=%d is not implemented yet (only orders 2 and 4).\n",orderOfAccuracy);
    OV_ABORT("finish me");
  }

  // --- extrapolation coefficients (for ghost points) ---
  const int extrapOrder = orderOfAccuracy+1;
  const Real extrapCoeff3[] = {1.,-3.,3.,-1.};
  const Real extrapCoeff5[] = {1.,-5.,10.,-10.,5.,-1.};
  const Real *extrapCoeff = orderOfAccuracy==2 ? extrapCoeff3 : extrapCoeff5;

  const int stencilWidth = orderOfAccuracy+1;
  const int baseStencilSize = int( pow(stencilWidth,numberOfDimensions)+.5 );
  const int numberOfGhost = orderOfAccuracy/2;

  const int width = stencilWidth;
  const int halfWidth1 = (width-1)/2;
  const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
  const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;

  Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];
  Index Jbv[3], &Jb1=Jbv[0], &Jb2=Jbv[1], &Jb3=Jbv[2];
  int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2];

  for( int inter=0; inter<interfaceInfo.size(); inter++ )
  {
    InterfaceInfo & interface = interfaceInfo[inter];
    const int grid1=interface.grid1, side1=interface.side1, dir1=interface.dir1;
    const int grid2=interface.grid2, side2=interface.side2, dir2=interface.dir2;
    MappedGrid & mg1 = cg[grid1];
    MappedGrid & mg2 = cg[grid2];
    const int domain1=cg.domainNumber(grid1), domain2=cg.domainNumber(grid2);
    const Real kappa1=kappa(domain1), kappa2=kappa(domain2);

    SparseRepForMGF & sparse1 = *coeff[grid1].sparse;
    SparseRepForMGF & sparse2 = *coeff[grid2].sparse;
    const int stencilSize = sparse1.stencilSize;
    assert( sparse2.stencilSize==stencilSize );
    const int nc = sparse1.numberOfComponents;   // number of components in the system (1 or 2)
    assert( sparse2.numberOfComponents==nc );
    // first coefficient for component c in equation e:
    auto ce = [&]( int c, int e ){ return stencilSize*(c+nc*e); };
    if( stencilSize<=baseStencilSize )
    {
      printF("fillInterfaceEquations:ERROR: stencilSize=%d should be larger than the base stencil size=%d\n",stencilSize,baseStencilSize);
      OV_ABORT("error");
    }

    printF("fillInterfaceEquations: interface %d: (grid1,side1,dir1)=(%d,%d,%d) domain1=%d kappa1=%g, "
           "(grid2,side2,dir2)=(%d,%d,%d) domain2=%d kappa2=%g\n",
           inter,grid1,side1,dir1,domain1,kappa1,grid2,side2,dir2,domain2,kappa2);

    OV_GET_SERIAL_ARRAY(Real,coeff[grid1],coeff1Local);
    OV_GET_SERIAL_ARRAY(Real,coeff[grid2],coeff2Local);
    OV_GET_SERIAL_ARRAY(int,sparse1.equationNumber,eqn1Local);
    OV_GET_SERIAL_ARRAY(int,sparse2.equationNumber,eqn2Local);
    OV_GET_SERIAL_ARRAY(int,sparse1.classify,classify1Local);
    OV_GET_SERIAL_ARRAY(int,sparse2.classify,classify2Local);
    OV_GET_SERIAL_ARRAY(int,mg1.mask(),mask1Local);
    OV_GET_SERIAL_ARRAY(int,mg2.mask(),mask2Local);

    Range M  = stencilSize;   // entries for one component (derivative coefficients)

    getBoundaryIndex(mg1.gridIndexRange(),side1,dir1,Ib1,Ib2,Ib3);
    getBoundaryIndex(mg2.gridIndexRange(),side2,dir2,Jb1,Jb2,Jb3);
    int is1v[3]={0,0,0}, is2v[3]={0,0,0};
    is1v[dir1]=1-2*side1;  // ghost point is i - is1v
    is2v[dir2]=1-2*side2;

    // normals and coefficients of the first derivatives on the interface
    mg1.update(MappedGrid::THEvertexBoundaryNormal);
    mg2.update(MappedGrid::THEvertexBoundaryNormal);
    OV_GET_VERTEX_BOUNDARY_NORMAL(mg1,side1,dir1,normal1);
    OV_GET_VERTEX_BOUNDARY_NORMAL(mg2,side2,dir2,normal2);
    RealArray x1Coeff(M,Ib1,Ib2,Ib3), y1Coeff(M,Ib1,Ib2,Ib3), z1Coeff;
    RealArray x2Coeff(M,Jb1,Jb2,Jb3), y2Coeff(M,Jb1,Jb2,Jb3), z2Coeff;
    x1Coeff=0.; y1Coeff=0.; x2Coeff=0.; y2Coeff=0.;  // only the base stencil entries are assigned
    op[grid1].assignCoefficients(MappedGridOperators::xDerivative ,x1Coeff, Ib1,Ib2,Ib3,0,0);
    op[grid1].assignCoefficients(MappedGridOperators::yDerivative ,y1Coeff, Ib1,Ib2,Ib3,0,0);
    op[grid2].assignCoefficients(MappedGridOperators::xDerivative ,x2Coeff, Jb1,Jb2,Jb3,0,0);
    op[grid2].assignCoefficients(MappedGridOperators::yDerivative ,y2Coeff, Jb1,Jb2,Jb3,0,0);
    if( numberOfDimensions==3 )
    {
      z1Coeff.redim(M,Ib1,Ib2,Ib3);  z2Coeff.redim(M,Jb1,Jb2,Jb3);  z1Coeff=0.; z2Coeff=0.;
      op[grid1].assignCoefficients(MappedGridOperators::zDerivative ,z1Coeff, Ib1,Ib2,Ib3,0,0);
      op[grid2].assignCoefficients(MappedGridOperators::zDerivative ,z2Coeff, Jb1,Jb2,Jb3,0,0);
    }

    // Fill the row for the ghost point (k1,k2,k3)-ghost*is on side=1 or 2 with extrapolation (order extrapOrder)
    // in the normal direction.
    auto extrapolateInterfaceGhost = [&]( int side, int k1, int k2, int k3, int ghost )
    {
      const int *isv = side==1 ? is1v : is2v;
      auto & coeffLocal        = side==1 ? coeff1Local : coeff2Local;
      auto & eqnLocal          = side==1 ? eqn1Local   : eqn2Local;
      auto & classifyL         = side==1 ? classify1Local : classify2Local;
      SparseRepForMGF & sparse = side==1 ? sparse1     : sparse2;
      const int k1g=k1-ghost*isv[0], k2g=k2-ghost*isv[1], k3g=k3-ghost*isv[2];   // ghost point
      for( int e=0; e<nc; e++ )
      {
        coeffLocal(Range(ce(0,e),ce(0,e)+nc*stencilSize-1),k1g,k2g,k3g)=0.;  // zero the row for equation e
        for( int me=0; me<=extrapOrder; me++ )
        {
          coeffLocal(ce(e,e)+me,k1g,k2g,k3g) = extrapCoeff[me];
          eqnLocal(ce(e,e)+me,k1g,k2g,k3g)   = eqNum(sparse,e,k1g+me*isv[0],k2g+me*isv[1],k3g+me*isv[2]);
        }
        classifyL(k1g,k2g,k3g,e) = ghost==1 ? SparseRepForMGF::ghost1 : SparseRepForMGF::ghost2;
      }
    };

    int numberOfInterfacePoints=0, numberOfExtrapolatedPoints=0;
    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
    {
      // matching point on grid2:
      const int j1=Jb1.getBase()+(i1-Ib1.getBase()), j2=Jb2.getBase()+(i2-Ib2.getBase()), j3=Jb3.getBase()+(i3-Ib3.getBase());
      const int jv[3]={j1,j2,j3};
      // ghost points:
      const int i1m=i1-is1v[0], i2m=i2-is1v[1], i3m=i3-is1v[2];
      const int j1m=j1-is2v[0], j2m=j2-is2v[1], j3m=j3-is2v[2];

      if( !applyInterfaceConditionsAtPoint( mg1,dir1,iv,mask1Local,mask2Local,jv ) )
      {
        // --- extrapolate all ghost lines on both sides ---
        numberOfExtrapolatedPoints++;
        for( int ghost=1; ghost<=numberOfGhost; ghost++ )
        {
          extrapolateInterfaceGhost( 1,i1,i2,i3,ghost );
          extrapolateInterfaceGhost( 2,j1,j2,j3,ghost );
        }
        continue;
      }
      numberOfInterfacePoints++;

      for( int e=0; e<nc; e++ )  // equation (component) number
      {
      const Range Me(ce(0,e),ce(0,e)+nc*stencilSize-1);   // all entries in the row for equation e

      // --- row U2(-1) : interior equation on side 2 centred at U2(0) (copy row U2(0) before it is changed,
      //     including any coupling to the other components) ---
      for( int m=Me.getBase(); m<=Me.getBound(); m++ )
      {
        coeff2Local(m,j1m,j2m,j3m) = coeff2Local(m,j1,j2,j3);
        eqn2Local(m,j1m,j2m,j3m)   = eqn2Local(m,j1,j2,j3);
      }
      classify2Local(j1m,j2m,j3m,e) = SparseRepForMGF::ghost1;

      // --- row U2(0) : [u]=0 : u2(0) - u1(0) = 0  (component e) ---
      coeff2Local(Me,j1,j2,j3)=0.;
      coeff2Local(ce(e,e)  ,j1,j2,j3) =  1.;
      eqn2Local(  ce(e,e)  ,j1,j2,j3) = eqNum(sparse2,e,j1,j2,j3);
      coeff2Local(ce(e,e)+1,j1,j2,j3) = -1.;
      eqn2Local(  ce(e,e)+1,j1,j2,j3) = eqNum(sparse1,e,i1,i2,i3);

      // --- row U1(-1) : [kappa d_n u]=0 : kappa1 n1.grad u1 + kappa2 n2.grad u2 = 0  (component e) ---
      //  Only the non-zero entries are stored (the first derivative stencils only use points on the "cross"
      //  through the interface point) so that the entries from both sides fit into the stencil.
      coeff1Local(Me,i1m,i2m,i3m)=0.;
      classify1Local(i1m,i2m,i3m,e) = SparseRepForMGF::ghost1;
      int mc=0;  // counts entries in the row
      for( int side=1; side<=2; side++ )
      {
        for( int m3=-halfWidth3; m3<=halfWidth3; m3++ )
        for( int m2=-halfWidth2; m2<=halfWidth2; m2++ )
        for( int m1=-halfWidth1; m1<=halfWidth1; m1++ )
        {
          const int m = m1+halfWidth1+width*(m2+halfWidth2+width*(m3+halfWidth3));
          Real nCoeff;
          if( side==1 )
          {
            nCoeff = normal1(i1,i2,i3,0)*x1Coeff(m,i1,i2,i3) + normal1(i1,i2,i3,1)*y1Coeff(m,i1,i2,i3);
            if( numberOfDimensions==3 ) nCoeff += normal1(i1,i2,i3,2)*z1Coeff(m,i1,i2,i3);
            nCoeff *= kappa1;
          }
          else
          {
            nCoeff = normal2(j1,j2,j3,0)*x2Coeff(m,j1,j2,j3) + normal2(j1,j2,j3,1)*y2Coeff(m,j1,j2,j3);
            if( numberOfDimensions==3 ) nCoeff += normal2(j1,j2,j3,2)*z2Coeff(m,j1,j2,j3);
            nCoeff *= kappa2;
          }
          if( nCoeff==0. ) continue;
          if( mc>=stencilSize )
          {
            printF("fillInterfaceEquations:ERROR: too many entries in the interface flux row, stencilSize=%d\n",stencilSize);
            OV_ABORT("error");
          }
          coeff1Local(ce(e,e)+mc,i1m,i2m,i3m) = nCoeff;
          if( side==1 )
            eqn1Local(ce(e,e)+mc,i1m,i2m,i3m) = eqNum(sparse1,e,i1+m1,i2+m2,i3+m3);   // stencil centred on the interface point of grid1
          else
            eqn1Local(ce(e,e)+mc,i1m,i2m,i3m) = eqNum(sparse2,e,j1+m1,j2+m2,j3+m3);   // stencil centred on the interface point of grid2
          mc++;
        }
      }
      } // end for e

      // --- fourth-order: rows U1(-2), U2(-2) : extrapolate the second ghost line ---
      for( int ghost=2; ghost<=numberOfGhost; ghost++ )
      {
        extrapolateInterfaceGhost( 1,i1,i2,i3,ghost );
        extrapolateInterfaceGhost( 2,j1,j2,j3,ghost );
      }

      // row U1(0) : interior equation on side 1 (already filled)
    }
    printF("fillInterfaceEquations: interface %d: number of points with interface conditions=%d, number with extrapolated ghost=%d\n",
           inter,numberOfInterfacePoints,numberOfExtrapolatedPoints);
  } // end for interface

  return 0;
}


// ===================================================================================================
/// \brief Fill the right-hand-side for the interface equations of fillInterfaceEquations.
/// \param rhs (input/output) : on input holds the right-hand-side of the interior equation at the interface points
///      U1(0) and U2(0). On output:
///         rhs(U2(-1)) = rhs(U2(0))   (interior equation on side 2)
///         rhs(U2(0))  = [u] forcing  (zero, or the jump in the twilight-zone solution)
///         rhs(U1(-1)) = [kappa d_n u] forcing (zero, or kappa1 n1.grad ue + kappa2 n2.grad ue for twilight-zone)
///         rhs(extrapolated ghost) = 0
/// \param component (input) : component of rhs to use (e.g. frequency, or 0,1 for the real and imaginary parts); with
///    twilight-zone forcing the same component of the twilight-zone function is used.
/// \param addTwilightZone (input) : if true add the twilight-zone forcing to the interface conditions, evaluated at time t.
// ===================================================================================================
int CgWave::
fillInterfaceRHS( realCompositeGridFunction & rhs, int component /* =0 */, bool addTwilightZone /* = false */, Real t /* =0. */ )
{
  const RealArray & kappa              = dbase.get<RealArray>("kappa"); // bulk modulus
  const int & orderOfAccuracy          = dbase.get<int>("orderOfAccuracy");
  const int & gridHasMaterialInterfaces= dbase.get<int>("gridHasMaterialInterfaces");
  if( !gridHasMaterialInterfaces ) return 0;
  std::vector<InterfaceInfo> & interfaceInfo = dbase.get< std::vector<InterfaceInfo> >("interfaceInfo");

  CompositeGrid & cg = *rhs.getCompositeGrid();
  const int numberOfDimensions = cg.numberOfDimensions();
  const int numberOfGhost = orderOfAccuracy/2;
  const int n = component;

  OGFunction *pe = NULL;
  if( addTwilightZone )
  {
    pe = dbase.get<OGFunction*>("tz");
    assert( pe!=NULL );
  }

  Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];
  Index Jbv[3], &Jb1=Jbv[0], &Jb2=Jbv[1], &Jb3=Jbv[2];
  int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2];

  for( int inter=0; inter<interfaceInfo.size(); inter++ )
  {
    InterfaceInfo & interface = interfaceInfo[inter];
    const int grid1=interface.grid1, side1=interface.side1, dir1=interface.dir1;
    const int grid2=interface.grid2, side2=interface.side2, dir2=interface.dir2;
    MappedGrid & mg1 = cg[grid1];
    MappedGrid & mg2 = cg[grid2];
    const int domain1=cg.domainNumber(grid1), domain2=cg.domainNumber(grid2);
    const Real kappa1=kappa(domain1), kappa2=kappa(domain2);

    OV_GET_SERIAL_ARRAY(int,mg1.mask(),mask1Local);
    OV_GET_SERIAL_ARRAY(int,mg2.mask(),mask2Local);
    OV_GET_SERIAL_ARRAY(Real,rhs[grid1],f1Local);
    OV_GET_SERIAL_ARRAY(Real,rhs[grid2],f2Local);

    getBoundaryIndex(mg1.gridIndexRange(),side1,dir1,Ib1,Ib2,Ib3);
    getBoundaryIndex(mg2.gridIndexRange(),side2,dir2,Jb1,Jb2,Jb3);
    int is1v[3]={0,0,0}, is2v[3]={0,0,0};
    is1v[dir1]=1-2*side1;  // ghost point is i - is1v
    is2v[dir2]=1-2*side2;

    // --- twilight-zone forcing for the interface conditions ---
    RealArray ue1, ue2, flux1, flux2;
    if( addTwilightZone )
    {
      OGFunction & e = *pe;
      mg1.update(MappedGrid::THEvertex | MappedGrid::THEvertexBoundaryNormal);
      mg2.update(MappedGrid::THEvertex | MappedGrid::THEvertexBoundaryNormal);
      OV_GET_SERIAL_ARRAY(Real,mg1.vertex(),x1Local);
      OV_GET_SERIAL_ARRAY(Real,mg2.vertex(),x2Local);
      OV_GET_VERTEX_BOUNDARY_NORMAL(mg1,side1,dir1,normal1);
      OV_GET_VERTEX_BOUNDARY_NORMAL(mg2,side2,dir2,normal2);
      const int isRectangular=0;
      ue1.redim(Ib1,Ib2,Ib3); ue2.redim(Jb1,Jb2,Jb3);
      flux1.redim(Ib1,Ib2,Ib3); flux2.redim(Jb1,Jb2,Jb3);
      RealArray ued1(Ib1,Ib2,Ib3), ued2(Jb1,Jb2,Jb3);
      e.gd( ue1,x1Local,numberOfDimensions,isRectangular,0,0,0,0,Ib1,Ib2,Ib3,n,t );
      e.gd( ue2,x2Local,numberOfDimensions,isRectangular,0,0,0,0,Jb1,Jb2,Jb3,n,t );
      flux1=0.; flux2=0.;
      for( int dir=0; dir<numberOfDimensions; dir++ )
      {
        const int nx=dir==0, ny=dir==1, nz=dir==2;
        e.gd( ued1,x1Local,numberOfDimensions,isRectangular,0,nx,ny,nz,Ib1,Ib2,Ib3,n,t );
        e.gd( ued2,x2Local,numberOfDimensions,isRectangular,0,nx,ny,nz,Jb1,Jb2,Jb3,n,t );
        flux1 += normal1(Ib1,Ib2,Ib3,dir)*ued1;
        flux2 += normal2(Jb1,Jb2,Jb3,dir)*ued2;
      }
      flux1 *= kappa1;
      flux2 *= kappa2;
    }

    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
    {
      // matching point on grid2:
      const int j1=Jb1.getBase()+(i1-Ib1.getBase()), j2=Jb2.getBase()+(i2-Ib2.getBase()), j3=Jb3.getBase()+(i3-Ib3.getBase());
      const int jv[3]={j1,j2,j3};

      if( !applyInterfaceConditionsAtPoint( mg1,dir1,iv,mask1Local,mask2Local,jv ) )
      {
        for( int ghost=1; ghost<=numberOfGhost; ghost++ )
        {
          f1Local(i1-ghost*is1v[0],i2-ghost*is1v[1],i3-ghost*is1v[2],n)=0.;
          f2Local(j1-ghost*is2v[0],j2-ghost*is2v[1],j3-ghost*is2v[2],n)=0.;
        }
        continue;
      }

      const int i1m=i1-is1v[0], i2m=i2-is1v[1], i3m=i3-is1v[2];
      const int j1m=j1-is2v[0], j2m=j2-is2v[1], j3m=j3-is2v[2];

      f2Local(j1m,j2m,j3m,n) = f2Local(j1,j2,j3,n);    // row U2(-1) : interior equation on side 2 (do this first)
      if( addTwilightZone )
      {
        f2Local(j1,j2,j3,n)    = ue2(j1,j2,j3) - ue1(i1,i2,i3);        // row U2(0)  : [u]
        f1Local(i1m,i2m,i3m,n) = flux1(i1,i2,i3) + flux2(j1,j2,j3);    // row U1(-1) : [kappa d_n u]
      }
      else
      {
        f2Local(j1,j2,j3,n)    = 0.;
        f1Local(i1m,i2m,i3m,n) = 0.;
      }
      for( int ghost=2; ghost<=numberOfGhost; ghost++ )
      {
        f1Local(i1-ghost*is1v[0],i2-ghost*is1v[1],i3-ghost*is1v[2],n)=0.;
        f2Local(j1-ghost*is2v[0],j2-ghost*is2v[1],j3-ghost*is2v[2],n)=0.;
      }
    }
  } // end for interface

  return 0;
}
