// This file automatically generated from PlaneInterfaceExactSolution.bC with bpp.
#include "PlaneInterfaceExactSolution.h"
#include "ParallelUtility.h"
#include <vector>
// Note: include <complex> after the Overture headers and use LocalReal (=::real) below since
//       std::real would otherwise conflict with real.
#include <complex>

// ======================================================================================
// Class to define exact solutions to the scalar wave equation (dispersive or not) for
//     scattering of a plane wave from a plane material interface in 2D and 3D.
//
// See the documentation in cgWave.tex, Section "Plane interface exact solution".
// (The Maxwell version of this class is saved in src/maxwellSave)
// ======================================================================================

#define FOR_3D(i1,i2,i3,I1,I2,I3)                                       int I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase(); int I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); for(i3=I3Base; i3<=I3Bound; i3++)                                       for(i2=I2Base; i2<=I2Bound; i2++)                                     for(i1=I1Base; i1<=I1Bound; i1++)

typedef std::complex<LocalReal> LocalComplex;
typedef std::vector<LocalComplex> ComplexVector;

static const int maxNumberOfPolarizationVectors=10;

// complex dot product (no conjugation) of two 3-vectors
static inline LocalComplex cdot( const LocalComplex *a, const LocalComplex *b )
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

// ===============================================================================
/// \brief  Constructor
// ===============================================================================
PlaneInterfaceExactSolution::
PlaneInterfaceExactSolution()
{
    dbase.put<int>("numberOfDimensions")=2;
    dbase.put<LocalReal>("amp")=1.;
    dbase.put<int>("jumpConditions")=(int)tangentialJumpConditions;

  // interface: unit normal (pointing from domain 0 into domain 1) and a point on the interface
    dbase.put<LocalReal[3]>("nv");
    dbase.put<LocalReal[3]>("x0");

  // material parameters for the left (0) and right (1) domains:
    dbase.put<LocalReal[2]>("rho");
    dbase.put<LocalReal[2]>("kappa");
    dbase.put<LocalReal[2]>("c");
    dbase.put<LocalReal[2]>("alphaP");
    dbase.put<int[2]>("numberOfPolarizationVectors");
  // GDM parameters gdm0(0:3,m), gdm1(0:3,m) = [a0,a1,b0,b1] for polarization vector m (left,right)
    dbase.put<RealArray>("gdm0");
    dbase.put<RealArray>("gdm1");
  // damping d and linear term betaw (non-dispersive only):  rho u_tt = kappa Delta(u) - rho d u_t - rho betaw u
    LocalReal *dampd = dbase.put<LocalReal[2]>("damp");   dampd[0]=0.; dampd[1]=0.;
    LocalReal *betaw = dbase.put<LocalReal[2]>("betaw");  betaw[0]=0.; betaw[1]=0.;

  // solution parameters:
    dbase.put<LocalComplex>("s");          // time dependence exp(s*t)
    dbase.put<ComplexVector>("ki");   // incident wave vector
    dbase.put<ComplexVector>("kr");   // reflected wave vector
    dbase.put<ComplexVector>("kt");   // transmitted wave vector
    dbase.put<LocalComplex>("r");          // reflection coefficient
    dbase.put<LocalComplex>("tau");        // transmission coefficient
    dbase.put<ComplexVector>("eta");  // eta[side] in [eta*u]=0
    dbase.put<ComplexVector>("chi0"); // chiHat_m(s) for left domain
    dbase.put<ComplexVector>("chi1"); // chiHat_m(s) for right domain
    dbase.put<ComplexVector>("chiSum"); // chiSum[side] = sum_m chiHat_m(s)
}

// ===============================================================================
/// \brief destructor
// ===============================================================================
PlaneInterfaceExactSolution::
~PlaneInterfaceExactSolution()
{
}


// ===============================================================================
/// \brief Set the damping and linear term coefficients (non-dispersive materials only).
///      rho u_tt = kappa Delta(u) - rho d u_t - rho betaw u
/// \param d0,betaw0 (input) : left domain (0)
/// \param d1,betaw1 (input) : right domain (1)
/// \note Call this before initialize.  *new* Dec 10, 2026
// ===============================================================================
int PlaneInterfaceExactSolution::
setDampingAndLinearTerm( LocalReal d0, LocalReal betaw0, LocalReal d1, LocalReal betaw1 )
{
    LocalReal *dampd = dbase.get<LocalReal[2]>("damp");
    LocalReal *betaw = dbase.get<LocalReal[2]>("betaw");
    dampd[0]=d0; betaw[0]=betaw0;
    dampd[1]=d1; betaw[1]=betaw1;
    return 0;
}

// ===============================================================================
/// \brief Initialize the plane material interface solution.
///
/// \param cg (input) : grid with two domains. The interface is taken as the face (side=1,axis=0) of grid 0
///                     which must be in domain 0 (left).
/// \param dmp1, dmp2 (input) : dispersive material parameters for the left and right domains.
/// \param rho1,kappa1, rho2,kappa2 (input) : density and bulk modulus for left and right domains.
/// \param kv[3] (input) : incident wave vector (in cycles), the wave number is 2*pi*kv. Require n.kv > 0.
/// \param amp (input) : amplitude of the incident wave.
/// \param jumpConditions (input) : tangentialJumpConditions or normalJumpConditions.
// ===============================================================================
int PlaneInterfaceExactSolution::
initialize( CompositeGrid & cg,
                        DispersiveMaterialParameters & dmp1, DispersiveMaterialParameters & dmp2,
                        LocalReal rho1, LocalReal kappa1, LocalReal rho2, LocalReal kappa2,
                        const LocalReal *kv, LocalReal amp /* = 1. */,
                        JumpConditionsEnum jumpConditions /* = tangentialJumpConditions */ )
{
    int & numberOfDimensions = dbase.get<int>("numberOfDimensions");
    numberOfDimensions=cg.numberOfDimensions();

    if( cg.numberOfDomains()!=2 )
    {
        printF("PlaneInterfaceExactSolution::initialize:ERROR: there must be two domains but numberOfDomains=%d\n",
                      cg.numberOfDomains());
        OV_ABORT("error");
    }

    dbase.get<LocalReal>("amp")=amp;
    dbase.get<int>("jumpConditions")=(int)jumpConditions;

  // --------- Find the normal to the interface and a point on it -------
  // The interface is face (side,axis)=(1,0) of grid 0
    LocalReal *nv = dbase.get<LocalReal[3]>("nv");
    LocalReal *x0 = dbase.get<LocalReal[3]>("x0");
    for( int i=0; i<3; i++ ){ nv[i]=0.; x0[i]=0.; }  //
    {
        const int grid=0, side=1, axis=0;
        MappedGrid & mg = cg[grid];
        Mapping & map = mg.mapping().getMapping();

        RealArray r(1,3), x(1,3), rx(1,3,3);
        r=.5; r(0,axis)=side;    // r-coords for a point on the middle of the face of (grid,side,axis)
        map.mapS(r,x);
        map.inverseMapS(x,r,rx);  // easier to get normal from rx

    // length :  || grad(r)_xv ||
        LocalReal norm=0.;
        for( int dir=0; dir<numberOfDimensions; dir++ )
            norm += SQR(rx(0,axis,dir));
        norm=sqrt(norm);
        assert( norm>0. );
        for( int dir=0; dir<numberOfDimensions; dir++ )
        {
            nv[dir] = (2*side-1.)*rx(0,axis,dir)/norm; // outward normal = grad(r)_xv / || grad(r)_xv ||
            x0[dir] = x(0,dir);
        }
    }

  // ---- material parameters ----
    LocalReal *rho = dbase.get<LocalReal[2]>("rho");
    LocalReal *kappa = dbase.get<LocalReal[2]>("kappa");
    LocalReal *c = dbase.get<LocalReal[2]>("c");
    LocalReal *alphaP = dbase.get<LocalReal[2]>("alphaP");
    int *npv = dbase.get<int[2]>("numberOfPolarizationVectors");
    RealArray *gdm[2] = { &dbase.get<RealArray>("gdm0"), &dbase.get<RealArray>("gdm1") };

    rho[0]=rho1; kappa[0]=kappa1;
    rho[1]=rho2; kappa[1]=kappa2;
    DispersiveMaterialParameters *dmp[2] = { &dmp1, &dmp2 };
    for( int side=0; side<=1; side++ )
    {
        assert( rho[side]>0. && kappa[side]>0. );
        c[side]=sqrt(kappa[side]/rho[side]);
        alphaP[side]=dmp[side]->alphaP;
        LocalReal epsInf;
        dmp[side]->getIsotropicParameters( npv[side], epsInf, *gdm[side] );
        if( npv[side]<0 || npv[side]>=maxNumberOfPolarizationVectors )
        {
            printF("PlaneInterfaceExactSolution::initialize:ERROR: numberOfPolarizationVectors=%d for domain %d is not supported\n",
                          npv[side],side);
            OV_ABORT("error");
        }
    }

  // ---- incident wave vector ----
    ComplexVector & ki = dbase.get<ComplexVector>("ki");
    ComplexVector & kr = dbase.get<ComplexVector>("kr");
    ComplexVector & kt = dbase.get<ComplexVector>("kt");
    ki.assign(3,0.); kr.assign(3,0.); kt.assign(3,0.);
    LocalReal kvReal[3]={0.,0.,0.};
    for( int dir=0; dir<numberOfDimensions; dir++ )
        kvReal[dir]=twoPi*kv[dir];

    const LocalReal kn = kvReal[0]*nv[0] + kvReal[1]*nv[1] + kvReal[2]*nv[2];  // normal component of k
    if( kn <= 0. )
    {
        printF("PlaneInterfaceExactSolution::initialize:ERROR: n.k=%g must be positive so the incident wave\n"
                      " travels from domain 0 towards domain 1. nv=[%g,%g,%g] kv=[%g,%g,%g]\n",kn,nv[0],nv[1],nv[2],kv[0],kv[1],kv[2]);
        OV_ABORT("error");
    }
    LocalReal ktan[3];                // tangential component of k
    for( int dir=0; dir<3; dir++ )
        ktan[dir] = kvReal[dir] - kn*nv[dir];
    const LocalReal ktanSq = ktan[0]*ktan[0] + ktan[1]*ktan[1] + ktan[2]*ktan[2];
    const LocalReal kNorm = sqrt( kvReal[0]*kvReal[0] + kvReal[1]*kvReal[1] + kvReal[2]*kvReal[2] );

  // ---- Find s from the dispersion relation in the left domain ----
  //    s^2 (1 + chiHat(s) ) + c^2 k^2 = 0
    LocalReal sr,si, chir[maxNumberOfPolarizationVectors],chii[maxNumberOfPolarizationVectors], chiSumr,chiSumi;
    dmp1.evaluateDispersionRelation( c[0],kNorm, sr,si, chir,chii,chiSumr,chiSumi );
    LocalComplex & s = dbase.get<LocalComplex>("s");
    s = LocalComplex(sr,si);

    ComplexVector & chiSum = dbase.get<ComplexVector>("chiSum");
    chiSum.assign(2,0.);
    ComplexVector & chi0 = dbase.get<ComplexVector>("chi0");
    ComplexVector & chi1 = dbase.get<ComplexVector>("chi1");
    chi0.assign(npv[0],0.);
    chi1.assign(npv[1],0.);
    for( int m=0; m<npv[0]; m++ ){ chi0[m]=LocalComplex(chir[m],chii[m]); chiSum[0]+=chi0[m]; }

  // ---- Given s, find the complex wave number in the right domain ---
    LocalReal kRr,kRi;
    dmp2.evaluateComplexWaveNumber( c[1],sr,si, kRr,kRi, chir,chii,chiSumr,chiSumi );
    for( int m=0; m<npv[1]; m++ ){ chi1[m]=LocalComplex(chir[m],chii[m]); chiSum[1]+=chi1[m]; }
    LocalComplex kR(kRr,kRi);

  // ---- Damping and linear term (non-dispersive only)  *new* Dec 10, 2026 ----
  //   dispersion relation:  s^2 + d s + betaw + c^2 k.k = 0
    const LocalReal *dampd = dbase.get<LocalReal[2]>("damp");
    const LocalReal *betaw = dbase.get<LocalReal[2]>("betaw");
    if( dampd[0]!=0. || dampd[1]!=0. || betaw[0]!=0. || betaw[1]!=0. )
    {
        if( npv[0]>0 || npv[1]>0 )
        {
            printF("PlaneInterfaceExactSolution::initialize:ERROR: damping and the linear term betaw are only supported for\n"
                          " non-dispersive materials.\n");
            OV_ABORT("error");
        }
    // Left domain: choose the root s with the same sign of Im(s) as the undamped root (from above)
        const LocalComplex disc = std::sqrt( LocalComplex(dampd[0]*dampd[0] - 4.*(betaw[0]+SQR(c[0]*kNorm)),0.) );
        const LocalComplex sp = .5*(-dampd[0]+disc), sm = .5*(-dampd[0]-disc);
        if( std::imag(sp)==0. && std::imag(sm)==0. )
        {
            printF("PlaneInterfaceExactSolution::initialize:ERROR: the incident wave is over-damped (d^2 >= 4(betaw+c^2k^2)):\n"
                          " d=%g, betaw=%g, c=%g, |k|=%g.\n",dampd[0],betaw[0],c[0],kNorm);
            OV_ABORT("error");
        }
        s = (std::imag(sp)*std::imag(s) > 0.) ? sp : sm;
    // Right domain:  c1^2 kR^2 = -( s^2 + d1 s + betaw1 )
        const LocalComplex kRSq = -( s*s + dampd[1]*s + betaw[1] )/(c[1]*c[1]);
        kR = std::sqrt( kRSq );
    }
  // normal component of the transmitted wave vector (principal square root):
    const LocalComplex kRn = std::sqrt( kR*kR - ktanSq );

  // wave vectors: incident, reflected and transmitted
    for( int dir=0; dir<3; dir++ )
    {
        ki[dir] = kvReal[dir];
        kr[dir] = kvReal[dir] - 2.*kn*nv[dir];
        kt[dir] = ktan[dir] + kRn*nv[dir];
    }

  // ---- reflection and transmission coefficients ----
  //  [eta*u]=0, [kappa*u.n]=0  where eta=1 (tangential) or eta=rho*(1+chiHat) (normal)
    ComplexVector & eta = dbase.get<ComplexVector>("eta");
    eta.assign(2,1.);
    if( jumpConditions==normalJumpConditions )
    {
        for( int side=0; side<=1; side++ )
            eta[side] = rho[side]*(1.+chiSum[side]);
    }
    LocalComplex & r   = dbase.get<LocalComplex>("r");
    LocalComplex & tau = dbase.get<LocalComplex>("tau");
    const LocalComplex denom = kappa[0]*kn*eta[1] + kappa[1]*kRn*eta[0];
    r   = (kappa[0]*kn*eta[1] - kappa[1]*kRn*eta[0])/denom * amp;
    tau = (2.*kappa[0]*kn*eta[0])/denom * amp;

    display();

    return 0;
}


// ===============================================================================
/// \brief Initialize the plane material interface solution for the NON-DISPERSIVE case.
///
/// \param cg (input) : grid with two domains (see the dispersive version of initialize).
/// \param rho1,kappa1, rho2,kappa2 (input) : density and bulk modulus for left and right domains.
/// \param kv[3] (input) : incident wave vector (in cycles), the wave number is 2*pi*kv. Require n.kv > 0.
/// \param amp (input) : amplitude of the incident wave.
/// \param jumpConditions (input) : tangentialJumpConditions or normalJumpConditions.
///    (with no dispersion, normalJumpConditions are [rho u]=0, [kappa u.n]=0)
// ===============================================================================
int PlaneInterfaceExactSolution::
initialize( CompositeGrid & cg,
                        LocalReal rho1, LocalReal kappa1, LocalReal rho2, LocalReal kappa2,
                        const LocalReal *kv, LocalReal amp /* = 1. */,
                        JumpConditionsEnum jumpConditions /* = tangentialJumpConditions */ )
{
  // Default constructed material parameters are non-dispersive (no polarization vectors)
    DispersiveMaterialParameters dmp1, dmp2;
    return initialize( cg, dmp1,dmp2, rho1,kappa1, rho2,kappa2, kv, amp, jumpConditions );
}


// ===============================================================================
/// \brief Print the parameters that define the solution.
// ===============================================================================
int PlaneInterfaceExactSolution::
display() const
{
    const int & numberOfDimensions = dbase.get<int>("numberOfDimensions");
    const int & jumpConditions = dbase.get<int>("jumpConditions");
    const LocalReal *nv = dbase.get<LocalReal[3]>("nv");
    const LocalReal *x0 = dbase.get<LocalReal[3]>("x0");
    const LocalReal *rho = dbase.get<LocalReal[2]>("rho");
    const LocalReal *kappa = dbase.get<LocalReal[2]>("kappa");
    const LocalReal *c = dbase.get<LocalReal[2]>("c");
    const LocalReal *alphaP = dbase.get<LocalReal[2]>("alphaP");
    const int *npv = dbase.get<int[2]>("numberOfPolarizationVectors");
    const LocalComplex & s = dbase.get<LocalComplex>("s");
    const ComplexVector & ki = dbase.get<ComplexVector>("ki");
    const ComplexVector & kr = dbase.get<ComplexVector>("kr");
    const ComplexVector & kt = dbase.get<ComplexVector>("kt");
    const ComplexVector & eta = dbase.get<ComplexVector>("eta");
    const ComplexVector & chiSum = dbase.get<ComplexVector>("chiSum");
    const LocalComplex & r   = dbase.get<LocalComplex>("r");
    const LocalComplex & tau = dbase.get<LocalComplex>("tau");

    printF("\n ------------------- PlaneInterfaceExactSolution (scalar wave equation) ------------------------\n");
    printF(" numberOfDimensions=%d, jumpConditions=%s, amp=%g\n",numberOfDimensions,
                  (jumpConditions==tangentialJumpConditions ? "tangential: [u]=0, [kappa u.n]=0" :
                                                                                                          "normal: [rho u + rho alphaP P]=0, [kappa u.n]=0"),
                  dbase.get<LocalReal>("amp"));
    printF(" interface: x0=[%g,%g,%g] nv=[%g,%g,%g]\n",x0[0],x0[1],x0[2],nv[0],nv[1],nv[2]);
    for( int side=0; side<=1; side++ )
        printF(" domain %d: rho=%g kappa=%g c=%g alphaP=%g numberOfPolarizationVectors=%d chiSum=(%12.4e,%12.4e) eta=(%12.4e,%12.4e)\n",
                      side,rho[side],kappa[side],c[side],alphaP[side],npv[side],
                      std::real(chiSum[side]),std::imag(chiSum[side]),std::real(eta[side]),std::imag(eta[side]));
    const LocalReal *dampd = dbase.get<LocalReal[2]>("damp");
    const LocalReal *betaw = dbase.get<LocalReal[2]>("betaw");
    printF(" damping d=[%g,%g], linear term betaw=[%g,%g]\n",dampd[0],dampd[1],betaw[0],betaw[1]);
    printF(" s=(%16.10e,%16.10e)\n",std::real(s),std::imag(s));
    printF(" k (incident)    =(%12.4e,%12.4e)(%12.4e,%12.4e)(%12.4e,%12.4e)\n",
                  std::real(ki[0]),std::imag(ki[0]),std::real(ki[1]),std::imag(ki[1]),std::real(ki[2]),std::imag(ki[2]));
    printF(" k (reflected)   =(%12.4e,%12.4e)(%12.4e,%12.4e)(%12.4e,%12.4e)\n",
                  std::real(kr[0]),std::imag(kr[0]),std::real(kr[1]),std::imag(kr[1]),std::real(kr[2]),std::imag(kr[2]));
    printF(" k (transmitted) =(%12.4e,%12.4e)(%12.4e,%12.4e)(%12.4e,%12.4e)\n",
                  std::real(kt[0]),std::imag(kt[0]),std::real(kt[1]),std::imag(kt[1]),std::real(kt[2]),std::imag(kt[2]));
    printF(" r=(%16.10e,%16.10e) tau=(%16.10e,%16.10e)\n",std::real(r),std::imag(r),std::real(tau),std::imag(tau));
    printF(" -----------------------------------------------------------------------------------------------\n\n");
    return 0;
}


// ===================================================================================
/// \brief Evaluate the complex solution at a point.
///
/// \param x[3] (input) : point (x[2] is ignored in 2D)
/// \param t (input) : time
/// \param side (input) : evaluate the solution for the left (side=0) or right (side=1) domain,
///          or choose the side from the position of x if side=-1.
/// \param numberOfTimeDerivatives (input) : evaluate this time derivative of the solution.
/// \param P (output) : if not NULL return the complex polarization vectors P[m], m=0,...,npv-1,
/// \return the complex solution u. The LocalReal solution is the imaginary part.
// ===================================================================================
int PlaneInterfaceExactSolution::
evalPoint( const LocalReal x[3], LocalReal t, LocalReal uv[2], int side /* =-1 */, int numberOfTimeDerivatives /* =0 */,
                      LocalReal *Pv /* =NULL */ ) const
{
    LocalComplex P[maxNumberOfPolarizationVectors];
    const int & numberOfDimensions = dbase.get<int>("numberOfDimensions");
    const LocalReal *nv = dbase.get<LocalReal[3]>("nv");
    const LocalReal *x0 = dbase.get<LocalReal[3]>("x0");
    const LocalReal *alphaP = dbase.get<LocalReal[2]>("alphaP");
    const int *npv = dbase.get<int[2]>("numberOfPolarizationVectors");
    const LocalReal & amp = dbase.get<LocalReal>("amp");
    const LocalComplex & s = dbase.get<LocalComplex>("s");
    const ComplexVector & ki = dbase.get<ComplexVector>("ki");
    const ComplexVector & kr = dbase.get<ComplexVector>("kr");
    const ComplexVector & kt = dbase.get<ComplexVector>("kt");
    const LocalComplex & r   = dbase.get<LocalComplex>("r");
    const LocalComplex & tau = dbase.get<LocalComplex>("tau");

    const LocalComplex I(0.,1.);
    LocalComplex d[3]={ x[0]-x0[0], x[1]-x0[1], numberOfDimensions==3 ? x[2]-x0[2] : 0. };
    if( side<0 )
    {
        LocalReal nDotD = std::real( nv[0]*d[0] + nv[1]*d[1] + nv[2]*d[2] );
        side = nDotD > 0. ? 1 : 0;
    }

  // time dependence and time derivatives: s^n exp(s*t)
    LocalComplex est = std::exp(s*t);
    for( int n=0; n<numberOfTimeDerivatives; n++ )
        est *= s;

    LocalComplex u;
    if( side==0 )
        u = ( amp*std::exp(I*cdot(&ki[0],d)) + r*std::exp(I*cdot(&kr[0],d)) )*est;
    else
        u = tau*std::exp(I*cdot(&kt[0],d))*est;

    uv[0]=std::real(u); uv[1]=std::imag(u);
    if( Pv!=NULL )
    {
    // P_m = chiHat_m(s) u /alphaP
        const ComplexVector & chi = side==0 ? dbase.get<ComplexVector>("chi0") : dbase.get<ComplexVector>("chi1");
        for( int m=0; m<npv[side]; m++ )
        {
            P[m] = chi[m]*u/alphaP[side];
            Pv[2*m]=std::real(P[m]); Pv[2*m+1]=std::imag(P[m]);
        }
    }

    return 0;
}

// ===================================================================================
// Local utility: evaluate the complex solution u (and P) at a point using evalPoint.
// ===================================================================================
static LocalComplex
evalComplex( const PlaneInterfaceExactSolution & pies, const LocalReal x[3], LocalReal t, int side,
                          int numberOfTimeDerivatives=0, LocalComplex *P=NULL, int numPV=0 )
{
    LocalReal uv[2], Pv[2*maxNumberOfPolarizationVectors];
    pies.evalPoint( x,t,uv,side,numberOfTimeDerivatives,(P!=NULL ? Pv : NULL) );
    if( P!=NULL )
        for( int m=0; m<numPV; m++ ) P[m]=LocalComplex(Pv[2*m],Pv[2*m+1]);
    return LocalComplex(uv[0],uv[1]);
}


// ==========================================================================================
/// \brief  Evaluate the solution on a grid and save in arrays.
///
/// \param ua (output) : solution u is saved in component ua.getBase(3)
/// \param pv (output) : polarization vectors P_m are saved in components pv.getBase(3)+m (if the
///                      domain is dispersive)
/// \param numberOfTimeDerivatives (input) : evaluate this many time-derivatives of the solution.
// ==========================================================================================
int PlaneInterfaceExactSolution::
eval(LocalReal t, CompositeGrid & cg, int grid,
          realArray & ua, realArray & pv,
          const Index & I1a, const Index &I2a, const Index &I3a,
          int numberOfTimeDerivatives /* = 0 */ )
{
  // domain number for this grid (0=left, 1=right)
    const int side = cg.domainNumber(grid);
    assert( side==0 || side==1 );
    const int *npv = dbase.get<int[2]>("numberOfPolarizationVectors");
    const int numPV = npv[side];

    MappedGrid & mg = cg[grid];
    const int numberOfDimensions = cg.numberOfDimensions();

    OV_GET_SERIAL_ARRAY(real,ua,uLocal);

    Index I1=I1a, I2=I2a, I3=I3a;
    bool ok = ParallelUtility::getLocalArrayBounds(ua,uLocal,I1,I2,I3,1);
    if( !ok ) return 0;  // no points on this processor (NOTE: no communication should be done after this point)

    OV_GET_SERIAL_ARRAY(real,pv,pLocal);
    if( numPV>0 && pLocal.getLength(3)<numPV )
    {
        printF("PlaneInterfaceExactSolution::eval:ERROR: pv has %d components but domain %d has %d polarization vectors\n",
                      pLocal.getLength(3),side,numPV);
        OV_ABORT("error");
    }
    const int uc = uLocal.getBase(3);
    const int pc = pLocal.getBase(3);

  // -- we optimize for Cartesian grids (we can avoid creating the vertex array)
    const bool isRectangular=mg.isRectangular();
    if( !isRectangular )
        mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter);

    OV_GET_SERIAL_ARRAY_CONDITIONAL(real,mg.center(),xLocal,!isRectangular);

    LocalReal dvx[3]={1.,1.,1.}, xab[2][3]={{0.,0.,0.},{0.,0.,0.}};
    int iv0[3]={0,0,0}; //
    int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2];  // NOTE: iv[0]==i1, iv[1]==i2, iv[2]==i3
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
  // This macro defines the grid points for rectangular grids:
#define XC(iv,axis) (xab[0][axis]+dvx[axis]*(iv[axis]-iv0[axis]))

    LocalReal x[3]={0.,0.,0.};
    LocalComplex P[maxNumberOfPolarizationVectors];
    FOR_3D(i1,i2,i3,I1,I2,I3)
    {
        for( int dir=0; dir<numberOfDimensions; dir++ )
            x[dir] = isRectangular ? XC(iv,dir) : xLocal(i1,i2,i3,dir);

    // The LocalReal solution is the imaginary part of the complex solution
        LocalComplex u = evalComplex( *this, x, t, side, numberOfTimeDerivatives, P, numPV );
        uLocal(i1,i2,i3,uc) = std::imag(u);
        for( int m=0; m<numPV; m++ )
            pLocal(i1,i2,i3,pc+m) = std::imag(P[m]);
    }
#undef XC

    return 0;
}


// ===============================================================================
/// \brief Check that the solution satisfies the equations and jump conditions.
///
///  The checks use the complex solution (the LocalReal solution is its imaginary part and the equations
///  and jump conditions have LocalReal coefficients). Derivatives are approximated with fourth-order
///  accurate finite differences so that the checks are independent of the formulas used.
/// \return the number of checks that failed.
// ===============================================================================
int PlaneInterfaceExactSolution::
check()
{
    const int & numberOfDimensions = dbase.get<int>("numberOfDimensions");
    const int & jumpConditions = dbase.get<int>("jumpConditions");
    const LocalReal *nv = dbase.get<LocalReal[3]>("nv");
    const LocalReal *x0 = dbase.get<LocalReal[3]>("x0");
    const LocalReal *rho = dbase.get<LocalReal[2]>("rho");
    const LocalReal *kappa = dbase.get<LocalReal[2]>("kappa");
    const LocalReal *c = dbase.get<LocalReal[2]>("c");
    const LocalReal *alphaP = dbase.get<LocalReal[2]>("alphaP");
    const int *npv = dbase.get<int[2]>("numberOfPolarizationVectors");
    const RealArray *gdm[2] = { &dbase.get<RealArray>("gdm0"), &dbase.get<RealArray>("gdm1") };
    const LocalComplex & s = dbase.get<LocalComplex>("s");
    const ComplexVector & ki = dbase.get<ComplexVector>("ki");
    const ComplexVector & kr = dbase.get<ComplexVector>("kr");
    const ComplexVector & kt = dbase.get<ComplexVector>("kt");
    const ComplexVector & chiSum = dbase.get<ComplexVector>("chiSum");
    const LocalReal *dampd = dbase.get<LocalReal[2]>("damp");
    const LocalReal *betaw = dbase.get<LocalReal[2]>("betaw");

    printF("------------ PlaneInterfaceExactSolution::check ------------\n");

    const LocalReal tol=1.e-6;  // relative tolerance
    int numberOfFailures=0;
    LocalReal maxErr=0.;
#define CHECK(name,err) { aString name_=(name); LocalReal err_=(err); maxErr=max(maxErr,err_); if( err_>tol ) numberOfFailures++; printF(" %-40s : relative error = %9.2e %s\n",(const char*)name_,err_,(err_>tol ? "**FAILED**" : "")); }

  // --- dispersion relations: s^2 (1+chiSum) + d s + betaw + c^2 k.k = 0 ---
    {
        const ComplexVector *kvs[3] = { &ki, &kr, &kt };
        const char *names[3] = {"dispersion relation: incident wave","dispersion relation: reflected wave",
                                                        "dispersion relation: transmitted wave" };
        for( int w=0; w<3; w++ )
        {
            const int side = w<2 ? 0 : 1;
            const LocalComplex *kk = &(*kvs[w])[0];
            LocalComplex a = s*s*(1.+chiSum[side]) + dampd[side]*s + betaw[side], b = c[side]*c[side]*cdot(kk,kk);
            CHECK(names[w], std::abs(a+b)/(std::abs(s*s)+std::abs(b)) );
        }
    }

  // --- tangent vector to the interface (for choosing points) ---
    LocalReal tv[3]={0.,0.,0.};
    if( numberOfDimensions==2 )
    {
        tv[0]=-nv[1]; tv[1]=nv[0];
    }
    else
    {
    // tv = n X e where e is the coordinate direction least aligned with n
        int dirMin=0;
        for( int dir=1; dir<3; dir++ ) if( fabs(nv[dir])<fabs(nv[dirMin]) ) dirMin=dir;
        LocalReal e[3]={0.,0.,0.}; e[dirMin]=1.;
        tv[0]=nv[1]*e[2]-nv[2]*e[1]; tv[1]=nv[2]*e[0]-nv[0]*e[2]; tv[2]=nv[0]*e[1]-nv[1]*e[0];
        LocalReal norm=sqrt(tv[0]*tv[0]+tv[1]*tv[1]+tv[2]*tv[2]);
        for( int dir=0; dir<3; dir++ ) tv[dir]/=norm;
    }

    const LocalReal t0=.3;    // check at this time
    const LocalReal h=2.e-3;  // spacing for finite differences in space and time
    LocalComplex P[maxNumberOfPolarizationVectors];

  // fourth-order finite differences: f'(0) and f''(0) from f(-2h),f(-h),f(0),f(h),f(2h)
#define D1(fm2,fm1,f0,fp1,fp2) ( ( (fm2) - 8.*(fm1) + 8.*(fp1) - (fp2) )/(12.*h) )
#define D2(fm2,fm1,f0,fp1,fp2) ( ( -(fm2) + 16.*(fm1) - 30.*(f0) + 16.*(fp1) - (fp2) )/(12.*h*h) )

  // --- Check the PDE and the P ODEs at a point in each domain ---
    for( int side=0; side<=1; side++ )
    {
        LocalReal x[3];
        for( int dir=0; dir<3; dir++ )
            x[dir] = x0[dir] + (2*side-1)*.2*nv[dir] + .1*tv[dir];

    // u, P and their time derivatives using finite differences in time
        LocalComplex ut[5], Pt[5][maxNumberOfPolarizationVectors];
        for( int j=-2; j<=2; j++ )
        {
            ut[j+2] = evalComplex( *this, x, t0+j*h, side, 0, P, npv[side] );
            for( int m=0; m<npv[side]; m++ ) Pt[j+2][m]=P[m];
        }
        const LocalComplex u = ut[2];
        const LocalComplex uDot = D1(ut[0],ut[1],ut[2],ut[3],ut[4]);
        const LocalComplex uDDot = D2(ut[0],ut[1],ut[2],ut[3],ut[4]);
        LocalComplex PDDot=0.;
        for( int m=0; m<npv[side]; m++ )
            PDDot += D2(Pt[0][m],Pt[1][m],Pt[2][m],Pt[3][m],Pt[4][m]);

    // Laplacian
        LocalComplex lap=0.;
        for( int dir=0; dir<numberOfDimensions; dir++ )
        {
            LocalComplex uv[5];
            for( int j=-2; j<=2; j++ )
            {
                LocalReal xj[3]={x[0],x[1],x[2]};
                xj[dir] += j*h;
                uv[j+2] = evalComplex( *this, xj, t0, side, 0 );
            }
            lap += D2(uv[0],uv[1],uv[2],uv[3],uv[4]);
        }

    // rho u_tt + rho alphaP P_tt + rho d u_t + rho betaw u - kappa Delta(u) = 0
        LocalComplex res = rho[side]*uDDot + rho[side]*alphaP[side]*PDDot + rho[side]*(dampd[side]*uDot + betaw[side]*u) - kappa[side]*lap;
        CHECK( sPrintF("PDE for u: domain %d",side), std::abs(res)/(std::abs(kappa[side]*lap)) );

    // the time derivative from evalComplex should match the finite difference approximation:
        LocalComplex uDotExact = evalComplex( *this, x, t0, side, 1 );
        CHECK( sPrintF("time derivative u_t: domain %d",side), std::abs(uDotExact-uDot)/std::abs(uDotExact) );

    // P_m,tt + b1 P_m,t + b0 P_m - (a0 u + a1 u_t)/alphaP = 0
        for( int m=0; m<npv[side]; m++ )
        {
            const LocalReal a0=(*gdm[side])(0,m), a1=(*gdm[side])(1,m), b0=(*gdm[side])(2,m), b1=(*gdm[side])(3,m);
            LocalComplex Pm0 = Pt[2][m];
            LocalComplex PmDot  = D1(Pt[0][m],Pt[1][m],Pt[2][m],Pt[3][m],Pt[4][m]);
            LocalComplex PmDDot = D2(Pt[0][m],Pt[1][m],Pt[2][m],Pt[3][m],Pt[4][m]);
            LocalComplex rhs = (a0*u + a1*uDot)/alphaP[side];
            LocalComplex resP = PmDDot + b1*PmDot + b0*Pm0 - rhs;
            CHECK( sPrintF("ODE for P_%d: domain %d",m,side), std::abs(resP)/(std::abs(PmDDot)+std::abs(rhs)) );
        }
    }

  // --- Check the jump conditions at a point on the interface ---
    {
        LocalReal x[3];
        for( int dir=0; dir<3; dir++ )
            x[dir] = x0[dir] + .1*tv[dir];

        LocalComplex u[2], g[2], un[2];
        for( int side=0; side<=1; side++ )
        {
            u[side] = evalComplex( *this, x, t0, side, 0, P, npv[side] );
      // g = rho u + rho alphaP P  (normal jump conditions)
            LocalComplex PSum=0.;
            for( int m=0; m<npv[side]; m++ ) PSum += P[m];
            g[side] = rho[side]*u[side] + rho[side]*alphaP[side]*PSum;

      // normal derivative by finite differences along the normal (using the analytic continuation of each side)
            LocalComplex uv[5];
            for( int j=-2; j<=2; j++ )
            {
                LocalReal xj[3];
                for( int dir=0; dir<3; dir++ ) xj[dir] = x[dir] + j*h*nv[dir];
                uv[j+2] = evalComplex( *this, xj, t0, side, 0 );
            }
            un[side] = D1(uv[0],uv[1],uv[2],uv[3],uv[4]);
        }
        if( jumpConditions==tangentialJumpConditions )
            CHECK( "jump: [u]", std::abs(u[0]-u[1])/(std::abs(u[0])+std::abs(u[1])) )
        else
            CHECK( "jump: [rho u + rho alphaP P]", std::abs(g[0]-g[1])/(std::abs(g[0])+std::abs(g[1])) );
        CHECK( "jump: [kappa u.n]", std::abs(kappa[0]*un[0]-kappa[1]*un[1])/(std::abs(kappa[0]*un[0])+std::abs(kappa[1]*un[1])) );
    }
#undef D1
#undef D2
#undef CHECK

    if( numberOfFailures==0 )
        printF("PlaneInterfaceExactSolution::check: ALL CHECKS PASSED. max relative error=%9.2e (tol=%8.1e)\n",maxErr,tol);
    else
        printF("PlaneInterfaceExactSolution::check: **ERROR** %d CHECKS FAILED. max relative error=%9.2e (tol=%8.1e)\n",
                      numberOfFailures,maxErr,tol);
    printF("------------ PlaneInterfaceExactSolution::check: done ------------\n\n");

    return numberOfFailures;
}
