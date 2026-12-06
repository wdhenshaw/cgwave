// ======================================================================================
// Exact solution for the scattering of a plane wave from a material disk (two domains)
// for the scalar wave equation, dispersive (GDM) or not.
//
// See the documentation in cgWave.tex, Section "Scattering of a plane wave from a material disk".
//   *new* Nov 29, 2026
// ======================================================================================

#include "DiskScatteringExactSolution.h"
#include "ParallelUtility.h"
// Note: include <complex> after the Overture headers and use LocalReal (=::real) below since
//       std::real would otherwise conflict with real.
#include <complex>

typedef ::real LocalReal;
typedef std::complex<LocalReal> LocalComplex;

#define rjbesl EXTERN_C_NAME(rjbesl)
#define rybesl EXTERN_C_NAME(rybesl)
#define zbesj EXTERN_C_NAME(zbesj)
extern "C"
{
  // real Bessel functions J_{alpha+n}(x), Y_{alpha+n}(x), n=0,1,...,nb-1
  void rjbesl( const LocalReal & x, const LocalReal & alpha, const int & nb, LocalReal & b, int & ncalc);
  void rybesl( const LocalReal & x, const LocalReal & alpha, const int & nb, LocalReal & by, int & ncalc);
  // complex Bessel functions J_{fnu+n}(z), n=0,1,...,n-1 (AMOS, double precision)
  void zbesj( const double & zr, const double & zi, const double & fnu, const int & kode, const int & n,
              double *cyr, double *cyi, int & nz, int & ierr );
}

#define FOR_3D(i1,i2,i3,I1,I2,I3)                                       \
int I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase(); \
int I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); \
for(i3=I3Base; i3<=I3Bound; i3++)                                       \
  for(i2=I2Base; i2<=I2Bound; i2++)                                     \
    for(i1=I1Base; i1<=I1Bound; i1++)

// powers of i: i^n
static inline LocalComplex iPower( int n )
{
  switch( n % 4 )
  {
    case 0: return LocalComplex(1.,0.);
    case 1: return LocalComplex(0.,1.);
    case 2: return LocalComplex(-1.,0.);
    default: return LocalComplex(0.,-1.);
  }
}

// Evaluate J_n(z), n=0,1,...,nb-1 for complex z (AMOS zbesj)
static void complexBesselJ( const LocalComplex & z, int nb, LocalComplex *J )
{
  if( std::abs(z) < 1.e-14 )
  {
    J[0]=1.;
    for( int n=1; n<nb; n++ ) J[n]=0.;
    return;
  }
  double cyr[DiskScatteringExactSolution::maxNumberOfTerms+2], cyi[DiskScatteringExactSolution::maxNumberOfTerms+2];
  const double zr=std::real(z), zi=std::imag(z), fnu=0.;
  const int kode=1;   // no scaling
  int nz=0, ierr=0;
  zbesj( zr,zi,fnu,kode,nb, cyr,cyi, nz,ierr );
  if( ierr!=0 || nz!=0 )
    printF("DiskScatteringExactSolution:WARNING: zbesj: z=(%g,%g) nb=%d : nz=%d ierr=%d\n",zr,zi,nb,nz,ierr);
  for( int n=0; n<nb; n++ ) J[n]=LocalComplex(cyr[n],cyi[n]);
}

// Evaluate J_n(x), Y_n(x), n=0,1,...,nb-1 for real x>0; return the number of Y's computed accurately
static int realBesselJY( LocalReal x, int nb, LocalReal *J, LocalReal *Y )
{
  const LocalReal alpha=0.;
  int ncalcJ=0, ncalcY=0;
  rjbesl( x, alpha, nb, J[0], ncalcJ );
  rybesl( x, alpha, nb, Y[0], ncalcY );
  return std::min(ncalcJ,ncalcY);
}


DiskScatteringExactSolution::
DiskScatteringExactSolution()
{
  initialized=false;
  k=0.; a=1.; amp=1.;
  numberOfTerms=0;
  sr=0.; si=0.; K2r=0.; K2i=0.;
  for( int d=0; d<2; d++ ){ rho[d]=1.; kappa[d]=1.; c[d]=1.; alphaP[d]=1.; npv[d]=0; }
}

DiskScatteringExactSolution::
~DiskScatteringExactSolution()
{
}


// ===============================================================================
/// \brief Initialize the solution: compute s, the inner wave number and the coefficients a_n, b_n.
///
/// \param dmp0, dmp1 (input) : dispersive material parameters for the outer and inner domains (or NULL).
/// \param rho0,kappa0,rho1,kappa1 (input) : material parameters for the outer (0) and inner (1) domains.
/// \param kx (input) : wave number in cycles (k=2*pi*kx).
/// \param radius (input) : radius of the disk.
/// \param ampl (input) : amplitude.
// ===============================================================================
int DiskScatteringExactSolution::
initialize( DispersiveMaterialParameters *dmp0, DispersiveMaterialParameters *dmp1,
            LocalReal rho0, LocalReal kappa0, LocalReal rho1, LocalReal kappa1,
            LocalReal kx, LocalReal radius, LocalReal ampl /* = 1. */ )
{
  const LocalReal pi = 4.*atan2(1.,1.);

  k = 2.*pi*kx;
  a = radius;
  amp = ampl;
  rho[0]=rho0; kappa[0]=kappa0;
  rho[1]=rho1; kappa[1]=kappa1;
  for( int d=0; d<2; d++ )
  {
    assert( rho[d]>0. && kappa[d]>0. );
    c[d]=sqrt(kappa[d]/rho[d]);
  }
  assert( k>0. && a>0. );

  DispersiveMaterialParameters *dmp[2]={dmp0,dmp1};
  for( int d=0; d<2; d++ )
  {
    npv[d]   = dmp[d]!=NULL ? dmp[d]->numberOfPolarizationVectors : 0;
    alphaP[d]= dmp[d]!=NULL ? dmp[d]->alphaP : 1.;
    if( npv[d]<0 || npv[d]>=maxNumberOfPolarizationVectors )
    {
      printF("DiskScatteringExactSolution::initialize:ERROR: numberOfPolarizationVectors=%d for domain %d is not supported\n",
             npv[d],d);
      OV_ABORT("error");
    }
    for( int m=0; m<maxNumberOfPolarizationVectors; m++ ){ chir[d][m]=0.; chii[d][m]=0.; }
  }

  // ---- s : root of the dispersion relation in the outer domain (real wave number k) ----
  LocalReal chiSumr, chiSumi;
  if( npv[0]>0 )
  {
    dmp0->evaluateDispersionRelation( c[0],k, sr,si, chir[0],chii[0],chiSumr,chiSumi ); // NOTE: uses c*k (no 2*pi)
  }
  else
  {
    sr=0.; si=-c[0]*k;  // exp(s*t) = exp(-i*omega*t)
  }
  const LocalComplex s(sr,si);

  // ---- K2 : complex wave number in the inner domain ----
  if( npv[1]>0 )
  {
    dmp1->evaluateComplexWaveNumber( c[1],sr,si, K2r,K2i, chir[1],chii[1],chiSumr,chiSumi );
  }
  else
  {
    LocalComplex K2 = std::sqrt( -s*s )/c[1];
    if( std::real(K2)<0. ) K2=-K2;
    K2r=std::real(K2); K2i=std::imag(K2);
  }
  const LocalComplex K2(K2r,K2i);

  // ---- number of terms in the series ----
  const LocalReal ka = k*a;
  const LocalReal kaMax = max( ka, std::abs(K2)*a );
  numberOfTerms = min( maxNumberOfTerms-2, int( 1.5*kaMax + 20 ) );
  const int N = numberOfTerms;
  const int nb = N+1;   // we need J_n, n=0,..,N for derivatives of terms n=0,...,N-1

  // ---- Bessel functions at r=a ----
  LocalReal Jka[maxNumberOfTerms+1], Yka[maxNumberOfTerms+1];
  int ncalc = realBesselJY( ka, nb, Jka, Yka );
  if( ncalc<nb )
    printF("DiskScatteringExactSolution::initialize:WARNING: only %d of %d Bessel functions J,Y(ka) computed.\n",ncalc,nb);
  LocalComplex Jm[maxNumberOfTerms+1];
  complexBesselJ( K2*a, nb, Jm );   // J_n(K2*a)

  // ---- coefficients ----
  const LocalComplex I(0.,1.);
  const LocalComplex gamma = (kappa[1]*K2)/(kappa[0]*k);
  for( int n=0; n<N; n++ )
  {
    // derivatives: J_n' = (J_{n-1} - J_{n+1})/2,  J_0' = -J_1
    const LocalReal Jp = n==0 ? -Jka[1] : .5*( Jka[n-1]-Jka[n+1] );
    const LocalReal Yp = n==0 ? -Yka[1] : .5*( Yka[n-1]-Yka[n+1] );
    const LocalComplex Jmp = n==0 ? -Jm[1] : .5*( Jm[n-1]-Jm[n+1] );
    const LocalComplex H(Jka[n],Yka[n]), Hp(Jp,Yp);   // H_n = H_n^(1) = J_n + i Y_n

    const LocalComplex D = Hp*Jm[n] - gamma*H*Jmp;
    const LocalComplex an = ( gamma*Jka[n]*Jmp - Jp*Jm[n] )/D;
    const LocalComplex bn = (2.*I)/( pi*ka*D );
    anr[n]=std::real(an); ani[n]=std::imag(an);
    bnr[n]=std::real(bn); bni[n]=std::imag(bn);
  }

  initialized=true;
  display();
  check();

  return 0;
}


// ===============================================================================
/// \brief Evaluate the complex function uHat (and optionally d(uHat)/dr) at (r,theta).
///    Outer domain: uHat = exp(i k x) + sum_n eps_n i^n a_n H_n(k r) cos(n theta)
///    Inner domain: uHat = sum_n eps_n i^n b_n J_n(K2 r) cos(n theta)
// ===============================================================================
void DiskScatteringExactSolution::
evalUHat( LocalReal r, LocalReal theta, int domain, LocalReal uHat[2], LocalReal uHatr[2] /* =NULL */ ) const
{
  const int N = numberOfTerms;
  const int nb = N+1;
  LocalComplex u=0., ur=0.;

  if( domain==0 )
  {
    // --- outer domain ---
    LocalReal J[maxNumberOfTerms+1], Y[maxNumberOfTerms+1];
    const LocalReal kr = k*r;
    int ncalc = realBesselJY( kr, nb, J, Y );
    const int nMax = min(N,ncalc-1);   // use terms n=0,...,nMax-1

    // incident wave
    const LocalReal x = r*cos(theta);
    const LocalComplex expikx( cos(k*x), sin(k*x) );
    u = expikx;
    if( uHatr!=NULL ) ur = LocalComplex(0.,k*cos(theta))*expikx;

    for( int n=0; n<nMax; n++ )
    {
      const LocalReal eps = n==0 ? 1. : 2.;
      const LocalComplex coeff = eps*iPower(n)*LocalComplex(anr[n],ani[n])*cos(n*theta);
      u += coeff*LocalComplex(J[n],Y[n]);
      if( uHatr!=NULL )
      {
        const LocalReal Jp = n==0 ? -J[1] : .5*( J[n-1]-J[n+1] );
        const LocalReal Yp = n==0 ? -Y[1] : .5*( Y[n-1]-Y[n+1] );
        ur += coeff*k*LocalComplex(Jp,Yp);
      }
    }
  }
  else
  {
    // --- inner domain ---
    const LocalComplex K2(K2r,K2i);
    LocalComplex J[maxNumberOfTerms+1];
    complexBesselJ( K2*r, nb, J );
    for( int n=0; n<N; n++ )
    {
      const LocalReal eps = n==0 ? 1. : 2.;
      const LocalComplex coeff = eps*iPower(n)*LocalComplex(bnr[n],bni[n])*cos(n*theta);
      u += coeff*J[n];
      if( uHatr!=NULL )
      {
        const LocalComplex Jp = n==0 ? -J[1] : .5*( J[n-1]-J[n+1] );
        ur += coeff*K2*Jp;
      }
    }
  }
  uHat[0]=std::real(u); uHat[1]=std::imag(u);
  if( uHatr!=NULL ){ uHatr[0]=std::real(ur); uHatr[1]=std::imag(ur); }
}


// ===============================================================================
/// \brief Evaluate the real solution (or its time derivative) at a point.
///   u   = amp*Re( q exp(s t) ),  P_m = (amp/alphaP)*Re( chi_m q exp(s t) )
///   where q = uHat (numberOfTimeDerivatives=0) or q = s*uHat (numberOfTimeDerivatives=1)
// ===============================================================================
int DiskScatteringExactSolution::
evalPoint( LocalReal x, LocalReal y, LocalReal t, int domain, LocalReal & u, LocalReal *P /* =NULL */,
           int numberOfTimeDerivatives /* =0 */ ) const
{
  assert( initialized );
  assert( domain==0 || domain==1 );
  if( numberOfTimeDerivatives>1 )
  {
    printF("DiskScatteringExactSolution::evalPoint:ERROR: numberOfTimeDerivatives=%d not supported\n",numberOfTimeDerivatives);
    OV_ABORT("error");
  }

  LocalReal r = sqrt( x*x + y*y );
  const LocalReal theta = atan2(y,x);
  if( domain==0 && r<.5*a )
  {
    // The outer solution is singular at r=0. Such points occur as unused (hole) points of the
    // outer background grid inside the disk; their values do not matter so we just limit r.
    static int numberOfWarnings=0;
    if( numberOfWarnings==0 )
      printF("DiskScatteringExactSolution::evalPoint:INFO: outer domain point (x,y)=(%g,%g) has r=%g < a/2."
             " Using r=a/2 for such points (these should be unused points). (This message is printed once.)\n",x,y,r);
    numberOfWarnings++;
    r=.5*a;
  }

  LocalReal uh[2];
  evalUHat( r,theta,domain,uh );
  const LocalComplex s(sr,si);
  LocalComplex q(uh[0],uh[1]);
  if( numberOfTimeDerivatives==1 ) q *= s;
  const LocalComplex expst = exp(sr*t)*LocalComplex( cos(si*t), sin(si*t) );

  u = amp*std::real( q*expst );
  if( P!=NULL )
  {
    for( int m=0; m<npv[domain]; m++ )
      P[m] = (amp/alphaP[domain])*std::real( LocalComplex(chir[domain][m],chii[domain][m])*q*expst );
  }
  return 0;
}


// ===============================================================================
/// \brief Evaluate the solution u (and polarization vectors P_m) on a grid.
// ===============================================================================
int DiskScatteringExactSolution::
eval( LocalReal t, CompositeGrid & cg, int grid,
      realArray & ua, realArray & pv,
      const Index & I1a, const Index &I2a, const Index &I3a,
      int numberOfTimeDerivatives /* = 0 */ )
{
  assert( initialized );
  const int domain = cg.domainNumber(grid);
  if( cg.numberOfDomains()!=2 || !(domain==0 || domain==1) )
  {
    printF("DiskScatteringExactSolution::eval:ERROR: expecting 2 domains (0=outer, 1=inner), numberOfDomains=%d\n",
           cg.numberOfDomains());
    OV_ABORT("error");
  }
  const int numPV = npv[domain];

  MappedGrid & mg = cg[grid];
  OV_GET_SERIAL_ARRAY(real,ua,uLocal);

  Index I1=I1a, I2=I2a, I3=I3a;
  bool ok = ParallelUtility::getLocalArrayBounds(ua,uLocal,I1,I2,I3,1);
  if( !ok ) return 0;  // no points on this processor

  OV_GET_SERIAL_ARRAY(real,pv,pLocal);
  if( numPV>0 && pLocal.getLength(3)<numPV )
  {
    printF("DiskScatteringExactSolution::eval:ERROR: pv has %d components but domain %d has %d polarization vectors\n",
           pLocal.getLength(3),domain,numPV);
    OV_ABORT("error");
  }
  const int uc = uLocal.getBase(3);
  const int pc = pLocal.getBase(3);

  const bool isRectangular=mg.isRectangular();
  if( !isRectangular )
    mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter);
  OV_GET_SERIAL_ARRAY_CONDITIONAL(real,mg.center(),xLocal,!isRectangular);

  LocalReal dvx[3]={1.,1.,1.}, xab[2][3]={{0.,0.,0.},{0.,0.,0.}};
  int iv0[3]={0,0,0};
  int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2];
  if( isRectangular )
  {
    mg.getRectangularGridParameters( dvx, xab );
    for( int dir=0; dir<mg.numberOfDimensions(); dir++ )
    {
      iv0[dir]=mg.gridIndexRange(0,dir);
      if( mg.isAllCellCentered() )
        xab[0][dir]+=.5*dvx[dir];  // offset for cell centered
    }
  }
#define XC(iv,axis) (xab[0][axis]+dvx[axis]*(iv[axis]-iv0[axis]))

  LocalReal P[maxNumberOfPolarizationVectors];
  LocalReal u;
  // Unused points (mask==0, e.g. the hole points of the outer background grid inside the disk) are not
  // evaluated with the (expensive) series solution; they are set to zero.  (Nov 29, 2026)
  OV_GET_SERIAL_ARRAY_CONST(int,mg.mask(),maskLocal);
  FOR_3D(i1,i2,i3,I1,I2,I3)
  {
    if( maskLocal(i1,i2,i3)==0 )
    {
      uLocal(i1,i2,i3,uc)=0.;
      for( int m=0; m<numPV; m++ )
        pLocal(i1,i2,i3,pc+m)=0.;
      continue;
    }
    const LocalReal x = isRectangular ? XC(iv,0) : xLocal(i1,i2,i3,0);
    const LocalReal y = isRectangular ? XC(iv,1) : xLocal(i1,i2,i3,1);
    evalPoint( x,y,t,domain, u, P, numberOfTimeDerivatives );
    uLocal(i1,i2,i3,uc)=u;
    for( int m=0; m<numPV; m++ )
      pLocal(i1,i2,i3,pc+m)=P[m];
  }
#undef XC

  return 0;
}


// ===============================================================================
/// \brief Check the interface conditions [uHat]=0, [kappa uHat_r]=0 at r=a.
/// \return the maximum relative jump.
// ===============================================================================
LocalReal DiskScatteringExactSolution::
check() const
{
  assert( initialized );
  LocalReal maxJumpU=0., maxJumpF=0., maxU=0., maxF=0.;
  const int numTheta=17;
  const LocalReal pi = 4.*atan2(1.,1.);
  for( int j=0; j<numTheta; j++ )
  {
    const LocalReal theta = j*pi/(numTheta-1);
    LocalReal u0[2],ur0[2],u1[2],ur1[2];
    evalUHat( a,theta,0,u0,ur0 );
    evalUHat( a,theta,1,u1,ur1 );
    const LocalComplex du = LocalComplex(u0[0],u0[1])-LocalComplex(u1[0],u1[1]);
    const LocalComplex df = kappa[0]*LocalComplex(ur0[0],ur0[1])-kappa[1]*LocalComplex(ur1[0],ur1[1]);
    maxJumpU = max(maxJumpU,std::abs(du));
    maxJumpF = max(maxJumpF,std::abs(df));
    maxU = max(maxU,std::abs(LocalComplex(u0[0],u0[1])));
    maxF = max(maxF,std::abs(kappa[0]*LocalComplex(ur0[0],ur0[1])));
  }
  const LocalReal relU = maxJumpU/max(maxU,REAL_MIN), relF = maxJumpF/max(maxF,REAL_MIN);
  printF("DiskScatteringExactSolution::check: rel-jump [u]=%9.2e, rel-jump [kappa u_r]=%9.2e (numberOfTerms=%d,"
         " |a_N|=%8.2e, |b_N|=%8.2e)\n",
         relU,relF,numberOfTerms,std::abs(LocalComplex(anr[numberOfTerms-1],ani[numberOfTerms-1])),
         std::abs(LocalComplex(bnr[numberOfTerms-1],bni[numberOfTerms-1])));
  return max(relU,relF);
}


// ===============================================================================
/// \brief Print the parameters that define the solution.
// ===============================================================================
int DiskScatteringExactSolution::
display() const
{
  printF("\n ------------------- DiskScatteringExactSolution (scalar wave equation) ------------------------\n");
  printF(" Scattering of a plane wave exp(i(k x)) exp(s t) from a material disk of radius a=%g, k=%g (ka=%g), amp=%g\n",
         a,k,k*a,amp);
  printF(" Interface conditions: [u]=0, [kappa u_r]=0\n");
  for( int d=0; d<2; d++ )
  {
    printF(" domain %d (%s): rho=%g kappa=%g c=%g alphaP=%g numberOfPolarizationVectors=%d\n",
           d,(d==0 ? "outer" : "inner"),rho[d],kappa[d],c[d],alphaP[d],npv[d]);
    for( int m=0; m<npv[d]; m++ )
      printF("     chi_%d=(%16.10e,%16.10e)\n",m,chir[d][m],chii[d][m]);
  }
  printF(" s=(%16.10e,%16.10e), K2=(%16.10e,%16.10e), m=K2/k=(%12.6e,%12.6e)\n",sr,si,K2r,K2i,K2r/k,K2i/k);
  printF(" numberOfTerms=%d\n",numberOfTerms);
  for( int n=0; n<min(5,numberOfTerms); n++ )
    printF("   n=%d: a_n=(%13.6e,%13.6e) b_n=(%13.6e,%13.6e)\n",n,anr[n],ani[n],bnr[n],bni[n]);
  printF(" -----------------------------------------------------------------------------------------------\n");
  return 0;
}
