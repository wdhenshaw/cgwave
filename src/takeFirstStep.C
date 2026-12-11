// This file automatically generated from takeFirstStep.bC with bpp.
#include "CgWave.h"
#include "CompositeGridOperators.h"  
#include "display.h"
#include "ParallelUtility.h"


#define FOR_3D(i1,i2,i3,I1,I2,I3) for( int i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )



// =================================================================================================
// Evaluate the Laplacian of the twilight-zone function (or its ntd-th time derivative) for components C
//   (used by the GDM first step)  *new* Nov 28, 2026
// =================================================================================================
static void
evalLapTZ( OGFunction & e, RealArray & res, const RealArray & x, const int numberOfDimensions, const int ntd,
                      const Index & I1, const Index & I2, const Index & I3, const Range & C, const Real t )
{
    const int isRectangular=0;
    RealArray tmp; tmp.redim(res);
    e.gd( res,x,numberOfDimensions,isRectangular,ntd,2,0,0,I1,I2,I3,C,t );
    e.gd( tmp,x,numberOfDimensions,isRectangular,ntd,0,2,0,I1,I2,I3,C,t );
    res += tmp;
    if( numberOfDimensions==3 )
    {
        e.gd( tmp,x,numberOfDimensions,isRectangular,ntd,0,0,2,I1,I2,I3,C,t );
        res += tmp;
    }
}

//=================================================================================================
// Macro: Add forcing to the first step update
//=================================================================================================


//=================================================================================================
/// \brief Take the first step using Taylor series in time, or other approach
//=================================================================================================
int CgWave::
takeFirstStep( int cur, real t )
{
    const int & solveHelmholtz              = dbase.get<int>("solveHelmholtz");
    const ForcingOptionEnum & forcingOption = dbase.get<ForcingOptionEnum>("forcingOption");
    const int & takeImplicitFirstStep         = dbase.get<int>("takeImplicitFirstStep");
    int & interfaceFirstStep                  = dbase.get<int>("interfaceFirstStep");
    const TimeSteppingMethodEnum & timeSteppingMethod = dbase.get<TimeSteppingMethodEnum>("timeSteppingMethod");

    bool takeFirstStepImplicit = timeSteppingMethod==implicitTimeStepping &&  takeImplicitFirstStep; 

    const bool useTakeFirstStepHelmholtz = solveHelmholtz || forcingOption==helmholtzForcing;
  // const bool useTakeFirstStepHelmholtz = solveHelmholtz;

    if( useTakeFirstStepHelmholtz )
    {
        return takeFirstStepHelmholtz( cur, t );
    }


    assert( t==0. );

    const int & debug                   = dbase.get<int>("debug");
  // const Real & c                      = dbase.get<real>("c");          // old way 
    const RealArray & rho               = dbase.get<RealArray>("rho");   // density
    const RealArray & kappa             = dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                = dbase.get<RealArray>("cd");    // speed of sound in the domain

    const real & dt                     = dbase.get<real>("dt");
    const real & omega                  = dbase.get<real>("omega");
    const int & orderOfAccuracy         = dbase.get<int>("orderOfAccuracy");
    const Real & dampScalar             = dbase.get<Real>("damp");  // max over domains (see damp below for each grid)
    const RealArray & dampd             = dbase.get<RealArray>("dampd");
    const RealArray & betaw             = dbase.get<RealArray>("betaw");
    const IntegerArray & gridIsImplicit = dbase.get<IntegerArray>("gridIsImplicit");

    FILE *& debugFile  = dbase.get<FILE*>("debugFile");
    FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");

    if( debug & 4 )
    {
        printF("\n *******  CgWave::takeFirstStep t=%9.3e, cur=%d, dt=%9.3e *************\n",t,cur,dt);
        fprintf(pDebugFile,"\n *******  CgWave::takeFirstStep t=%9.3e, cur=%d, dt=%9.3e *************\n",t,cur,dt);
    }

  
    const int & addForcing = dbase.get<int>("addForcing");
    const bool twilightZone = addForcing && forcingOption==twilightZoneForcing ; 

    const int numberOfDimensions = cg.numberOfDimensions();

    const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    
    const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
    const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;


    realCompositeGridFunction *& u = dbase.get<realCompositeGridFunction*>("ucg");
    realCompositeGridFunction & up = u[prev];    // previous time 
    realCompositeGridFunction & uc = u[cur];     // current time 
    realCompositeGridFunction & un = u[next];    // next time

    const DispersionModelEnum & dispersionModel = dbase.get<DispersionModelEnum>("dispersionModel");  
    realCompositeGridFunction **& dmgf          = dbase.get<realCompositeGridFunction**>("dmgf");          // pointer to Dispersive Materials Grid functions  

  // forcing: 
    realCompositeGridFunction & f = dbase.get<realCompositeGridFunction>("f");

    CompositeGridOperators & operators = dbase.get<CompositeGridOperators>("operators");

  // --- Get the time-derivative at t=0 and save in up ---
    if( debug & 1 )
        printF("*******  CgWave::takeFirstStep; get TIME DERIVATIVE OF INITIAL CONDITIONS t=%9.3e, cur=%d, dt=%9.3e *************\n",t,cur,dt);
    bool getTimeDerivative=true; 
    getInitialConditions( prev,t,getTimeDerivative );


  // if( takeImplicitFirstStep )
  // {
  //   // --- implicit first step:
  //   //   Save the time derivative in up, this is used in advWave

  //   printF("\n **** takeFirstStep: IMPLICIT FIRST STEP : save time-derivative at t=0 *****\n\n");
  //   return 0;
  // }

      if( debug>0 )
      {
        if( takeImplicitFirstStep )
            printF("\n $$$$$$$ CgWave:takeFirstStep: take implicit first step -- eval u.t(x,0) to use with implicit time step $$$$$$$\n\n");
        else
            printF("\n $$$$$$$ CgWave:takeFirstStep: Take First Step using Taylor Series approach $$$$$$$\n\n");
      }


    Index I1,I2,I3;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
        if( gridIsImplicit(grid) && takeImplicitFirstStep )
        {
      // --- implicit first step:
      //   Save the time derivative in up, this is used in advWave
            if( debug>2 )
                printF("\n **** takeFirstStep: IMPLICIT FIRST STEP : save time-derivative at t=0 for grid=%d *****\n\n",grid);

            continue;
        }

        MappedGrid & mg = cg[grid];
        const int domain = cg.domainNumber(grid);
        const Real & c = cd(domain); 
    // damping and linear term for this grid:  u_tt = c^2 Delta u - damp*u_t - betawGrid*u + f   *new* Dec 9, 2026
        const Real dampMax = max(dampd);
        const Real damp = dampMax>0. ? dampScalar*dampd(domain)/dampMax : dampScalar;
        const Real betawGrid = betaw(domain);

        const Real c2=c*c, c3=c2*c, c4=c2*c2, c6=c4*c2;
        const Real dt2=dt*dt, dt3=dt2*dt, dt4=dt3*dt, dt5=dt4*dt, dt6=dt5*dt; 
        const Real cdt = c*dt, cdt2=cdt*cdt, cdt3=cdt2*cdt, cdt4=cdt3*cdt, cdt6=cdt3*cdt3; // powers of c*dt     

        OV_GET_SERIAL_ARRAY(Real,up[grid],upLocal);
        OV_GET_SERIAL_ARRAY(Real,uc[grid],ucLocal);
        OV_GET_SERIAL_ARRAY(Real,un[grid],unLocal);

        getIndex(mg.gridIndexRange(),I1,I2,I3);
        const int includeGhost=1;
        bool ok=ParallelUtility::getLocalArrayBounds(un[grid],unLocal,I1,I2,I3,includeGhost);

        Index J1,J2,J3; // add extra so we can compute Delta^2 
        int extra=orderOfAccuracy/2; 
        getIndex(mg.gridIndexRange(),J1,J2,J3,extra);
        ok=ParallelUtility::getLocalArrayBounds(un[grid],unLocal,J1,J2,J3,includeGhost);

        if( ok )
        {
        
      // --- Taylor series in time for the first step ---- **CHECK ME**
      // -- take a FORWARD STEP ---
      // u(t-dt) = u(t) + dt*ut + (dt^2/2)*utt + (dt^3/6)*uttt + (dt^4/4!)*utttt + (dt^5/5!)*u[5] + dt^6/6!*u[6]


      //  utt = c^2*Delta(u) + f
      //  uttt = c^2*Delta(ut) + ft 
      //  utttt = c^2*Delta(utt) + ftt
      //        = (c^2*Delta)^2 u + c^2*Delta(f) + ftt 

      // TZ:
      //     f = ue.tt - c^2*Delta( ue )     

      // FINISH ME FOR WHEN THERE IS FORCING
      // if( forcingOption ~
            if( forcingOption==userForcing || forcingOption==helmholtzForcing )
            {
                printF("**** takeFirstStep: EXPLICIT FIRST STEP -- FIX ME : ADD FORCING forcingOption=%d\n",(int)forcingOption);
                if( debug & 4 )
                    fprintf(pDebugFile,"**** takeFirstStep: EXPLICIT FIRST STEP -- FIX ME : ADD FORCING forcingOption=%d\n",(int)forcingOption);
            }

            RealArray lap(J1,J2,J3);
            operators[grid].derivative(MappedGridOperators::laplacianOperator,ucLocal,lap,J1,J2,J3);
  
            unLocal(I1,I2,I3) = ucLocal(I1,I2,I3) + dt*upLocal(I1,I2,I3) + (.5*cdt2)*lap(I1,I2,I3);
            if( damp!=0. )
            {
        // u.tt = c^2 Delta(u) - damp* u.t 
        // u.t = up 
                unLocal(I1,I2,I3) += (-.5*dt*dt*damp)*upLocal(I1,I2,I3);
            }
            if( betawGrid!=0. )
            {
        // u.tt = c^2 Delta(u) - betaw*u   *new* Dec 9, 2026
                unLocal(I1,I2,I3) += (-.5*dt*dt*betawGrid)*ucLocal(I1,I2,I3);
            }

      // ---------------------------------------------------------------------------------------------
      // ---- GDM dispersive model: Taylor series first step (order 2 and 4)  *new* Nov 28, 2026 ----
      //   (see the section "The first time step" in cgWave.pdf)
      //  Initial data:  u0=uc, u1=u_t(0)=up, P_m,0 = P[cur], P_m,1 = P_t(0) = P[prev]
      //   P_m,tt(0) = -b1 P_m,1 - b0 P_m,0 + a0 u0 + a1 u1 + fP_m
      //   u_tt(0)   = c^2 Delta(u0) - alphaP*S2 + fu,                 Sk = sum_m d^k/dt^k P_m(0)
      //  Fourth order also uses:
      //   P_m,ttt   = -b1 P_m,tt - b0 P_m,1 + a0 u1 + a1 u_tt + fP_m,t
      //   u_ttt     = c^2 Delta(u1) - alphaP*S3 + fu_t
      //   P_m,tttt  = -b1 P_m,ttt - b0 P_m,tt + a0 u_tt + a1 u_ttt + fP_m,tt
      //   u_tttt    = c^4 Delta^2(u0) - alphaP*c^2 Delta(S2) + c^2 Delta(fu) - alphaP*S4 + fu_tt
      //   c^2 Delta(P_m,tt) = c^2*( -b1 Delta(P_m,1) - b0 Delta(P_m,0) + a0 Delta(u0) + a1 Delta(u1) + Delta(fP_m) )
      //  Update:
      //   P_m(dt) = P_m,0 + dt*P_m,1 + dt^2/2*P_m,tt + dt^3/6*P_m,ttt + dt^4/24*P_m,tttt
      //   u(dt)   = u0 + dt*u1 + dt^2/2*u_tt + dt^3/6*u_ttt + dt^4/24*u_tttt
      //  The non-dispersive terms of u(dt) are added above/below this block:
      //     u0 + dt*u1 + dt^2/2*c^2 Delta(u0) [+ dt^3/6*c^2 Delta(u1) + dt^4/24*c^4 Delta^2(u0)]
      //  and the non-dispersive TZ forcing terms are added in addFirstStepForcing:
      //     dt^2/2*( ue_tt - c^2 Delta(ue) ) [+ dt^3/6*( ue_ttt - c^2 Delta(ue_t) ) + dt^4/24*( ue_tttt - c^4 Delta^2(ue) )]
      //  so here we add the GDM terms
      //     dt^2/2*( -alphaP*S2 ) [ + dt^3/6*( -alphaP*S3 ) + dt^4/24*( -alphaP*c^2 Delta(S2) - alphaP*S4 ) ]
      //  and for TZ the remaining parts of the forcing
      //     dt^2/2*alphaP*sum Pe_tt [ + dt^3/6*alphaP*sum Pe_ttt + dt^4/24*alphaP*( sum Pe_tttt + c^2 Delta(sum Pe_tt) ) ]
      // ---------------------------------------------------------------------------------------------
            if( dispersionModel!=noDispersion && isDispersive(grid) )
            {
                DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
                const int numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;
                if( numberOfPolarizationVectors>0 )
                {
                    if( orderOfAccuracy>4 )
                    {
                        printF("CgWave::takeFirstStep:ERROR: the Taylor series first step for the GDM model is only implemented\n"
                                      "  for orderOfAccuracy=2 and 4. Use the option `use known for first step' (-useKnownFirstStep=1).\n");
                        OV_ABORT("takeFirstStep: GDM first step: FINISH ME for orderOfAccuracy>4");
                    }
                    if( damp!=0. )
                    {
                        OV_ABORT("takeFirstStep: GDM first step: FINISH ME for damp!=0");
                    }
          // fourth-order Taylor series for orderInTime=4; second order for orderInTime=2 (also with fourth order in space)  *new* Dec 11, 2026
                    const int & orderOfAccuracyInTimeGDM = dbase.get<int>("orderOfAccuracyInTime");
                    const int orderInTimeGDM = orderOfAccuracyInTimeGDM==-1 ? orderOfAccuracy : orderOfAccuracyInTimeGDM;
                    const bool fourthOrder = orderOfAccuracy==4 && orderInTimeGDM==4;

                    const Real alphaP = dmp.alphaP;
          // a0 and a1 are scaled by 1/alphaP (as in getGDMParameters with gdmParOption=1)
                    const Real aScale = alphaP>0. ? 1./alphaP : 1.;
                const Real & gdmD0tFactor = dbase.get<Real>("gdmD0tFactor");  // WaveHoltz adjustment of a1,b1 (=1 otherwise) *new* Dec 5, 2026

                    realMappedGridFunction & p0 = getDispersionModelMappedGridFunction( grid,cur  );  // P(0)
                    realMappedGridFunction & p1 = getDispersionModelMappedGridFunction( grid,prev );  // P_t(0)
                    realMappedGridFunction & pn = getDispersionModelMappedGridFunction( grid,next );  // P(dt)
                    OV_GET_SERIAL_ARRAY(Real,p0,p0Local);
                    OV_GET_SERIAL_ARRAY(Real,p1,p1Local);
                    OV_GET_SERIAL_ARRAY(Real,pn,pnLocal);

                    const Range M(0,numberOfPolarizationVectors-1);     // P components

          // --- twilight-zone: exact solutions needed for the forcings fP_m and the GDM part of fu ---
          //   The TZ components for P_m are 1+m, m=0,1,...,numberOfPolarizationVectors-1 (P follows u)
                    RealArray ue, uet, uett, uettt, lapUe, lapUet;
                    RealArray pe, pet, pett, pettt, petttt, lapPe, lapPet, lapPett;
                    const Range PcTZ(1,numberOfPolarizationVectors);    // TZ components for P
                    OGFunction *tzp = twilightZone ? dbase.get<OGFunction*>("tz") : NULL;
                    OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xpLocal);
                    const int isRectangularTZ=0;
                    if( twilightZone )
                    {
                        assert( tzp!=NULL );
                        OGFunction & e = *tzp;
                        const Range C0(0,0);
                        ue.redim(I1,I2,I3); uet.redim(I1,I2,I3); uett.redim(I1,I2,I3);
                        pe.redim(I1,I2,I3,PcTZ); pet.redim(I1,I2,I3,PcTZ); pett.redim(I1,I2,I3,PcTZ);
                        e.gd( ue  ,xpLocal,numberOfDimensions,isRectangularTZ,0,0,0,0,I1,I2,I3,C0,t );    // u_e
                        e.gd( uet ,xpLocal,numberOfDimensions,isRectangularTZ,1,0,0,0,I1,I2,I3,C0,t );    // u_e,t
                        e.gd( uett,xpLocal,numberOfDimensions,isRectangularTZ,2,0,0,0,I1,I2,I3,C0,t );    // u_e,tt
                        e.gd( pe  ,xpLocal,numberOfDimensions,isRectangularTZ,0,0,0,0,I1,I2,I3,PcTZ,t );  // P_e
                        e.gd( pet ,xpLocal,numberOfDimensions,isRectangularTZ,1,0,0,0,I1,I2,I3,PcTZ,t );  // P_e,t
                        e.gd( pett,xpLocal,numberOfDimensions,isRectangularTZ,2,0,0,0,I1,I2,I3,PcTZ,t );  // P_e,tt
                        if( fourthOrder )
                        {
                            uettt.redim(I1,I2,I3); lapUe.redim(I1,I2,I3); lapUet.redim(I1,I2,I3);
                            pettt.redim(I1,I2,I3,PcTZ); petttt.redim(I1,I2,I3,PcTZ);
                            lapPe.redim(I1,I2,I3,PcTZ); lapPet.redim(I1,I2,I3,PcTZ); lapPett.redim(I1,I2,I3,PcTZ);
                            e.gd( uettt ,xpLocal,numberOfDimensions,isRectangularTZ,3,0,0,0,I1,I2,I3,C0,t );    // u_e,ttt
                            e.gd( pettt ,xpLocal,numberOfDimensions,isRectangularTZ,3,0,0,0,I1,I2,I3,PcTZ,t );  // P_e,ttt
                            e.gd( petttt,xpLocal,numberOfDimensions,isRectangularTZ,4,0,0,0,I1,I2,I3,PcTZ,t );  // P_e,tttt
                            evalLapTZ( e,lapUe  ,xpLocal,numberOfDimensions,0,I1,I2,I3,C0,t );     // Delta(u_e)
                            evalLapTZ( e,lapUet ,xpLocal,numberOfDimensions,1,I1,I2,I3,C0,t );     // Delta(u_e,t)
                            evalLapTZ( e,lapPe  ,xpLocal,numberOfDimensions,0,I1,I2,I3,PcTZ,t );   // Delta(P_e)
                            evalLapTZ( e,lapPet ,xpLocal,numberOfDimensions,1,I1,I2,I3,PcTZ,t );   // Delta(P_e,t)
                            evalLapTZ( e,lapPett,xpLocal,numberOfDimensions,2,I1,I2,I3,PcTZ,t );   // Delta(P_e,tt)
                        }
                    }

          // ---- Step 1: P_m,tt(0) and S2 = sum_m P_m,tt(0) ----
                    RealArray ptt(I1,I2,I3,M), S2(I1,I2,I3);
                    S2=0.;
                    for( int m=0; m<numberOfPolarizationVectors; m++ )
                    {
                        const Real a0 = dmp.modelParameters(0,m)*aScale;
                        const Real a1 = dmp.modelParameters(1,m)*aScale*gdmD0tFactor;
                        const Real b0 = dmp.modelParameters(2,m);
                        const Real b1 = dmp.modelParameters(3,m)*gdmD0tFactor;

                        ptt(I1,I2,I3,m) = -b1*p1Local(I1,I2,I3,m) - b0*p0Local(I1,I2,I3,m) + a0*ucLocal(I1,I2,I3) + a1*upLocal(I1,I2,I3);
                        if( twilightZone )
                        {
              // fP_m = P_e,tt + b1*P_e,t + b0*P_e - a0*u_e - a1*u_e,t   (TZ component for P_m is 1+m)
                            const int pc = 1+m;
                            ptt(I1,I2,I3,m) += pett(I1,I2,I3,pc) + b1*pet(I1,I2,I3,pc) + b0*pe(I1,I2,I3,pc) - a0*ue - a1*uet;
                        }
                        S2 += ptt(I1,I2,I3,m);
                    }

          // u(dt): GDM part of the dt^2/2 term
                    unLocal(I1,I2,I3) += (-.5*dt2*alphaP)*S2;
                    if( twilightZone )
                    {
            // fu = u_e,tt - c^2*Delta(u_e) + alphaP*sum_m P_m,e,tt : the last term is added here
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                            unLocal(I1,I2,I3) += (.5*dt2*alphaP)*pett(I1,I2,I3,1+m);
                    }

                    if( !fourthOrder )
                    {
            // ---- second-order: P_m(dt) ----
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                            pnLocal(I1,I2,I3,m) = p0Local(I1,I2,I3,m) + dt*p1Local(I1,I2,I3,m) + (.5*dt2)*ptt(I1,I2,I3,m);
                    }
                    else
                    {
            // ---- fourth-order ----
            // Laplacians (fourth-order accurate): Delta(u0) is in lap (computed above), Delta(u1), Delta(P_m,0), Delta(P_m,1)
                        RealArray lapU1(I1,I2,I3), lapP0(I1,I2,I3,M), lapP1(I1,I2,I3,M);
                        operators[grid].derivative(MappedGridOperators::laplacianOperator,upLocal,lapU1,I1,I2,I3);
                        operators[grid].derivative(MappedGridOperators::laplacianOperator,p0Local,lapP0,I1,I2,I3,M);
                        operators[grid].derivative(MappedGridOperators::laplacianOperator,p1Local,lapP1,I1,I2,I3,M);

            // u_tt(0) = c^2 Delta(u0) - alphaP*S2 + fu
                        RealArray utt(I1,I2,I3);
                        utt = c2*lap(I1,I2,I3) - alphaP*S2;
                        if( twilightZone )
                        {
                            utt += uett - c2*lapUe;
                            for( int m=0; m<numberOfPolarizationVectors; m++ )
                                utt += alphaP*pett(I1,I2,I3,1+m);
                        }

            // ---- Step 2: P_m,ttt and S3 ----
                        RealArray pttt(I1,I2,I3,M), S3(I1,I2,I3);
                        S3=0.;
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                        {
                            const Real a0 = dmp.modelParameters(0,m)*aScale;
                            const Real a1 = dmp.modelParameters(1,m)*aScale*gdmD0tFactor;
                            const Real b0 = dmp.modelParameters(2,m);
                            const Real b1 = dmp.modelParameters(3,m)*gdmD0tFactor;

                            pttt(I1,I2,I3,m) = -b1*ptt(I1,I2,I3,m) - b0*p1Local(I1,I2,I3,m) + a0*upLocal(I1,I2,I3) + a1*utt;
                            if( twilightZone )
                            {
                // fP_m,t = P_e,ttt + b1*P_e,tt + b0*P_e,t - a0*u_e,t - a1*u_e,tt
                                const int pc = 1+m;
                                pttt(I1,I2,I3,m) += pettt(I1,I2,I3,pc) + b1*pett(I1,I2,I3,pc) + b0*pet(I1,I2,I3,pc) - a0*uet - a1*uett;
                            }
                            S3 += pttt(I1,I2,I3,m);
                        }

            // u_ttt(0) = c^2 Delta(u1) - alphaP*S3 + fu_t
                        RealArray uttt(I1,I2,I3);
                        uttt = c2*lapU1 - alphaP*S3;
                        if( twilightZone )
                        {
                            uttt += uettt - c2*lapUet;
                            for( int m=0; m<numberOfPolarizationVectors; m++ )
                                uttt += alphaP*pettt(I1,I2,I3,1+m);
                        }

            // ---- Step 3: P_m,tttt, S4 and c^2 Delta(S2) ----
                        RealArray ptttt(I1,I2,I3), S4(I1,I2,I3), LS2(I1,I2,I3);
                        S4=0.; LS2=0.;
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                        {
                            const Real a0 = dmp.modelParameters(0,m)*aScale;
                            const Real a1 = dmp.modelParameters(1,m)*aScale*gdmD0tFactor;
                            const Real b0 = dmp.modelParameters(2,m);
                            const Real b1 = dmp.modelParameters(3,m)*gdmD0tFactor;

                            ptttt = -b1*pttt(I1,I2,I3,m) - b0*ptt(I1,I2,I3,m) + a0*utt + a1*uttt;
              // c^2 Delta(P_m,tt)
                            RealArray lapPtt(I1,I2,I3);
                            lapPtt = -b1*lapP1(I1,I2,I3,m) - b0*lapP0(I1,I2,I3,m) + a0*lap(I1,I2,I3) + a1*lapU1;
                            if( twilightZone )
                            {
                // fP_m,tt = P_e,tttt + b1*P_e,ttt + b0*P_e,tt - a0*u_e,tt - a1*u_e,ttt
                // Delta(fP_m) = Delta(P_e,tt) + b1*Delta(P_e,t) + b0*Delta(P_e) - a0*Delta(u_e) - a1*Delta(u_e,t)
                                const int pc = 1+m;
                                ptttt  += petttt(I1,I2,I3,pc) + b1*pettt(I1,I2,I3,pc) + b0*pett(I1,I2,I3,pc) - a0*uett - a1*uettt;
                                lapPtt += lapPett(I1,I2,I3,pc) + b1*lapPet(I1,I2,I3,pc) + b0*lapPe(I1,I2,I3,pc) - a0*lapUe - a1*lapUet;
                            }
                            S4  += ptttt;
                            LS2 += c2*lapPtt;

              // P_m(dt)
                            pnLocal(I1,I2,I3,m) = p0Local(I1,I2,I3,m) + dt*p1Local(I1,I2,I3,m) + (.5*dt2)*ptt(I1,I2,I3,m)
                                                                    + (dt3/6.)*pttt(I1,I2,I3,m) + (dt4/24.)*ptttt;
                        }

            // u(dt): GDM parts of the dt^3/6 and dt^4/24 terms
                        unLocal(I1,I2,I3) += (-dt3/6.*alphaP)*S3 + (-dt4/24.*alphaP)*( LS2 + S4 );
                        if( twilightZone )
                        {
              // remaining parts of fu_t and c^2 Delta(fu) + fu_tt
                            for( int m=0; m<numberOfPolarizationVectors; m++ )
                            {
                                const int pc = 1+m;
                                unLocal(I1,I2,I3) += (dt3/6.*alphaP)*pettt(I1,I2,I3,pc)
                                                                      + (dt4/24.*alphaP)*( petttt(I1,I2,I3,pc) + c2*lapPett(I1,I2,I3,pc) );
                            }
                        }
                    }

                    if( debug & 4 )
                        printF("takeFirstStep: GDM first step (order %d) for grid=%d, numberOfPolarizationVectors=%d, alphaP=%g\n",
                                      orderOfAccuracy,grid,numberOfPolarizationVectors,alphaP);
                }
            }

      // if( false )
      // {
      //   printF("takeFirstStep **TEMP** t+dt=%9.3e \n",t+dt);
      //   assert( dbase.get<OGFunction*>("tz")!=NULL );
      //   OGFunction & e = *dbase.get<OGFunction*>("tz");
      //   OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xLocal);
      //   Range C=Range(0,0);
      //   int isRectangular=0;
      //   e.gd( ucLocal ,xLocal,mg.numberOfDimensions(),isRectangular,0,0,0,0,I1,I2,I3,C,t ); // u
      //   e.gd( upLocal ,xLocal,mg.numberOfDimensions(),isRectangular,1,0,0,0,I1,I2,I3,C,t ); // ut 
      //   unLocal(I1,I2,I3) = ucLocal(I1,I2,I3) + dt*upLocal(I1,I2,I3) + (.5*c*c*dt*dt)*lap(I1,I2,I3);
      //   // unLocal(I1,I2,I3) = ucLocal(I1,I2,I3) + dt*upLocal(I1,I2,I3) + (.5*cdt2)*lap(I1,I2,I3);
      // }

      // if( false )
      // {
      //   printF("takeFirstStep **TEMP** set to TZ exact at t+dt=%9.3e \n",t+dt);
      //   assert( dbase.get<OGFunction*>("tz")!=NULL );
      //   OGFunction & e = *dbase.get<OGFunction*>("tz");
      //   OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xLocal);
      //   Range C=Range(0,0);
      //   int isRectangular=0;
      //   e.gd( unLocal ,xLocal,mg.numberOfDimensions(),isRectangular,0,0,0,0,I1,I2,I3,C,t+dt);
      // }

            if( orderOfAccuracy>=4 )
            { 

                if( damp!=0. || betawGrid!=0. )
                {
          // --- damping and linear term (see addFirstStepForcing for the formulas)  *new* Dec 9, 2026
          //   extra terms:  dt^3/6*( -b u1 - d A2 ) 
          //               + dt^4/24*( -2 d c^2 Delta u1 - 2 b c^2 Delta u0 + 2 b d u1 + b^2 u0 + d^2 A2 ),
          //   A2 = c^2 Delta u0 - d u1 - b u0     (lap holds Delta(u0) here)
                    RealArray lapU1(I1,I2,I3), a2(I1,I2,I3);
                    operators[grid].derivative(MappedGridOperators::laplacianOperator,upLocal,lapU1,I1,I2,I3); // Delta( ut )
                    a2 = c2*lap(I1,I2,I3) - damp*upLocal(I1,I2,I3) - betawGrid*ucLocal(I1,I2,I3);
                    unLocal(I1,I2,I3) += (dt3/6.)*( -betawGrid*upLocal(I1,I2,I3) - damp*a2 )
                                                          + (dt4/24.)*( -2.*damp*c2*lapU1 - 2.*betawGrid*c2*lap(I1,I2,I3) + 2.*betawGrid*damp*upLocal(I1,I2,I3)
                                                                                      + betawGrid*betawGrid*ucLocal(I1,I2,I3) + damp*damp*a2 );
                }

                operators[grid].derivative(MappedGridOperators::laplacianOperator,upLocal,lap,I1,I2,I3); // Delta( ut )
                unLocal(I1,I2,I3) += ( c2*dt3/6.)*lap(I1,I2,I3); 

        // --  compute Delta^2 to lower order order ---
                RealArray lapSq(I1,I2,I3);
                operators.setOrderOfAccuracy(orderOfAccuracy-2);

                operators[grid].derivative(MappedGridOperators::laplacianOperator,ucLocal,lap  ,J1,J2,J3);   // Delta(uc) 
                operators[grid].derivative(MappedGridOperators::laplacianOperator,lap    ,lapSq,I1,I2,I3);   // Delta^2( uc )
  
                unLocal(I1,I2,I3) += ( cdt4/24. )*lapSq(I1,I2,I3); 


                operators.setOrderOfAccuracy(orderOfAccuracy); // reset 
            }
            
            if( orderOfAccuracy>=6 )
            { 
                if( damp!=0. || betawGrid!=0. )
                {
                    OV_ABORT("takeFirstStep: ORDER>=6: FINISH ME FOR damping and the linear term betaw*u");
                }

        // --  compute Delta^2 ( ut ) to fourth order ---
        // *check me* is this stencil too wide?

                RealArray lapSq(J1,J2,J3);
                operators.setOrderOfAccuracy(orderOfAccuracy-2);

                operators[grid].derivative(MappedGridOperators::laplacianOperator,upLocal,lap  ,J1,J2,J3);   // Delta( ut )
                operators[grid].derivative(MappedGridOperators::laplacianOperator,lap    ,lapSq,I1,I2,I3);   // Delta^2( ut )
  
                unLocal(I1,I2,I3) += ( c2*dt5/120. )*lapSq(I1,I2,I3); 

        // --  compute Delta^3( u )  to second order ---
                operators.setOrderOfAccuracy(orderOfAccuracy-4);

                operators[grid].derivative(MappedGridOperators::laplacianOperator,ucLocal,lap  ,J1,J2,J3);   // Delta(uc) 
                operators[grid].derivative(MappedGridOperators::laplacianOperator,lap    ,lapSq,J1,J2,J3);   // Delta^2( uc )
                operators[grid].derivative(MappedGridOperators::laplacianOperator,lapSq  ,lap  ,I1,I2,I3);   // Delta^3( uc )
  
                unLocal(I1,I2,I3) += ( cdt6/720. )*lap(I1,I2,I3);         


                operators.setOrderOfAccuracy(orderOfAccuracy); // reset 
            }


            if( orderOfAccuracy>6 )
            {
                printF("CgWave::takeFirstStep:WARNING: orderOfAccuracy=%d not implemented. Fix me!\n",orderOfAccuracy);
        // OV_ABORT("error");
            }

      // --- adjust update for any forcing ----
                if( twilightZone )
                {
          // --- add forcing for twilight zone ---
          // TZ:
          //     f = ue.tt - c^2*Delta( ue )   
          // 
          //  utt = c^2*Delta(u) + f
          //  uttt = c^2*Delta(ut) + ft 
          //  utttt = c^2*Delta(utt) + ftt
          //        = (c^2*Delta)^2 u + c^2*Delta(f) + ftt          
                    assert( dbase.get<OGFunction*>("tz")!=NULL );
                    OGFunction & e = *dbase.get<OGFunction*>("tz");
                    OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xLocal);
                    Range C=Range(0,0);
                    int isRectangular=0;
                    RealArray f(I1,I2,I3), utt(I1,I2,I3), ut(I1,I2,I3), uxx(I1,I2,I3), uyy(I1,I2,I3), uzz(I1,I2,I3);
                    e.gd( utt,xLocal,numberOfDimensions,isRectangular,2,0,0,0,I1,I2,I3,C,t ); 
                    e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,2,0,0,I1,I2,I3,C,t ); 
                    e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,0,2,0,I1,I2,I3,C,t );
          // ----------- CORRECT u_tt with f = ue_ttt - c^2*Lap(ue )
                    if( numberOfDimensions==2 )
                    {
                        f = (.5*dt2)*( utt - (c*c)*( uxx + uyy ) );
                    }
                    else
                    {
                        e.gd( uzz,xLocal,numberOfDimensions,isRectangular,0,0,0,2,I1,I2,I3,C,t );
                        f = (.5*dt2)*( utt - (c*c)*( uxx + uyy + uzz ) );
                    }
                    if( damp!=0. )
                    {
                        e.gd( ut,xLocal,numberOfDimensions,isRectangular,1,0,0,0,I1,I2,I3,C,t ); 
                        f += (.5*dt2*damp)*ut; 
                    }    
                    if( betawGrid!=0. )
                    {
            // linear term: f includes + betaw*ue
                        RealArray ue(I1,I2,I3);
                        e.gd( ue,xLocal,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,C,t ); 
                        f += (.5*dt2*betawGrid)*ue; 
                    }
                    if( orderOfAccuracy>=4 )
                    {
            // ----------- CORRECT u_ttt with ft = ue_tttt - c^2*Lap( uet )
            // Compute ft  = ( utt - (c*c)*( uxx + uyy + uzz ) ).t
                        e.gd( utt,xLocal,numberOfDimensions,isRectangular,3,0,0,0,I1,I2,I3,C,t ); // u.ttt
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,1,2,0,0,I1,I2,I3,C,t ); // u.txx
                        e.gd( uyy,xLocal,numberOfDimensions,isRectangular,1,0,2,0,I1,I2,I3,C,t ); // u.tyy  
                        if( numberOfDimensions==2 )
                        {
                            f += (dt3/6.)*( utt - (c*c)*( uxx + uyy ) );
                        }
                        else
                        {
                            e.gd( uzz,xLocal,numberOfDimensions,isRectangular,1,0,0,2,I1,I2,I3,C,t ); // u.tzz
                            f += (dt3/6.)*( utt - (c*c)*( uxx + uyy + uzz ) );
                        }  
            // ----------- CORRECT u_tttt with  
            //       f_tt + c^2*Lap( f ) = ue_tttt - c^4 Delta^2( ue )
            // where 
            //     ftt  = ue_ttttt - c^2*Lap( uett )
            //     Lap( f )  =  Delta( ue.tt - c^2*Delta( ue ) )
            // *new way* Feb 5, 2022 -- account for terms cancelling to simplify
                        e.gd( utt,xLocal,numberOfDimensions,isRectangular,4,0,0,0,I1,I2,I3,C,t ); // really utttt
                        RealArray w(I1,I2,I3);
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,4,0,0,I1,I2,I3,C,t );  // u.xxxx
                        e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,0,4,0,I1,I2,I3,C,t );  // u.yyyy
                        w = uxx + uyy;
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,2,2,0,I1,I2,I3,C,t );  // u.xxyy
                        w += 2.*uxx; 
                        if( numberOfDimensions==3 )
                        {
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,0,0,4,I1,I2,I3,C,t ); // u.zzzz
                            w += uxx;
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,2,0,2,I1,I2,I3,C,t ); // u.xxzz
                            e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,0,2,2,I1,I2,I3,C,t ); // u.yyzz
                            w += 2.*( uxx + uyy );
                        } 
                        f += (dt4/24.)*( utt - c4*w );  // f += uetttt - c^4* Delta^2 ( ue )
                        if( damp!=0. || betawGrid!=0. )
                        {
              // --- damping and linear term: u_tt = c^2 Delta u - d u_t - b u + f  (d=damp, b=betaw)  *new* Dec 9, 2026
              // The update uses (without forcing)
              //    A2 = c^2 Delta u - d u_t - b u
              //    A3 = c^2 Delta u_t - b u_t - d A2
              //    A4 = c^4 Delta^2 u - 2 d c^2 Delta u_t - 2 b c^2 Delta u + 2 b d u_t + b^2 u + d^2 A2
              // and the forcing is Fk = d^k ue/dt^k - Ak(ue). Above we added the terms with d=b=0 (and F2 in full), here
              // we add the remaining parts of F3 and F4.
                            RealArray ue0(I1,I2,I3), uet(I1,I2,I3), lapE(I1,I2,I3), lapEt(I1,I2,I3), a2e(I1,I2,I3);
                            e.gd( ue0,xLocal,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,C,t ); 
                            e.gd( uet,xLocal,numberOfDimensions,isRectangular,1,0,0,0,I1,I2,I3,C,t ); 
                            evalLapTZ( e, lapE,  xLocal, numberOfDimensions, 0, I1,I2,I3, C, t );
                            evalLapTZ( e, lapEt, xLocal, numberOfDimensions, 1, I1,I2,I3, C, t );
                            a2e = c2*lapE - damp*uet - betawGrid*ue0;
                            f += (dt3/6.)*( betawGrid*uet + damp*a2e )
                                  + (dt4/24.)*( 2.*damp*c2*lapEt + 2.*betawGrid*c2*lapE - 2.*betawGrid*damp*uet - betawGrid*betawGrid*ue0 - damp*damp*a2e );
                        }
            // else
            // {
            //   // **OLD WAY** DID not account for terms cancelling
            //   e.gd( utt,xLocal,numberOfDimensions,isRectangular,4,0,0,0,I1,I2,I3,C,t ); 
            //   e.gd( uxx,xLocal,numberOfDimensions,isRectangular,2,2,0,0,I1,I2,I3,C,t ); 
            //   e.gd( uyy,xLocal,numberOfDimensions,isRectangular,2,0,2,0,I1,I2,I3,C,t );  
            //   if( numberOfDimensions==2 )
            //   {
            //     f += (dt4/24.)*( utt - (c*c)*( uxx + uyy ) );
            //   }
            //   else
            //   {
            //     e.gd( uzz,xLocal,numberOfDimensions,isRectangular,2,0,0,2,I1,I2,I3,C,t );
            //     f += (dt4/24.)*( utt - (c*c)*( uxx + uyy + uzz ) );
            //   } 
            //   // compute Delta( f ) = Delta( ut.tt - c^2*Delta( ue ) )
            //   RealArray w(I1,I2,I3);
            //   // utt <- Delta( utt )
            //   e.gd( utt,xLocal,numberOfDimensions,isRectangular,2,2,0,0,I1,I2,I3,C,t ); // u.ttxx
            //   e.gd(   w,xLocal,numberOfDimensions,isRectangular,2,0,2,0,I1,I2,I3,C,t ); // u.ttyy
            //   utt += w;
            //   if( numberOfDimensions==3 )
            //   {
            //     e.gd(   w,xLocal,numberOfDimensions,isRectangular,2,0,0,2,I1,I2,I3,C,t ); // uttzz
            //     utt += w;
            //   }
            //   // uxx <- Delta( uxx )
            //   e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,4,0,0,I1,I2,I3,C,t );  // u.xxxx
            //   e.gd(   w,xLocal,numberOfDimensions,isRectangular,0,2,2,0,I1,I2,I3,C,t );  // u.xxyy
            //   uxx += w;
            //   if( numberOfDimensions==3 )
            //   {
            //     e.gd( w,xLocal,numberOfDimensions,isRectangular,0,2,0,2,I1,I2,I3,C,t );
            //     uxx += w;
            //   } 
            //   // uyy <- Delta( uyy )
            //   e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,2,2,0,I1,I2,I3,C,t );  // u.xxyy
            //   e.gd(   w,xLocal,numberOfDimensions,isRectangular,0,0,4,0,I1,I2,I3,C,t );  // u.yyyy
            //   uyy += w;
            //   if( numberOfDimensions==3 )
            //   {
            //     e.gd( w,xLocal,numberOfDimensions,isRectangular,0,0,2,2,I1,I2,I3,C,t );
            //     uyy += w;
            //   }  
            //   if( numberOfDimensions==3 )
            //   {
            //     // uzz <- Delta( uzz )
            //     e.gd( uzz,xLocal,numberOfDimensions,isRectangular,0,2,0,2,I1,I2,I3,C,t );  // u.xxzz
            //     e.gd(   w,xLocal,numberOfDimensions,isRectangular,0,0,2,2,I1,I2,I3,C,t );  // u.yyzz
            //     uzz += w;
            //     e.gd(   w,xLocal,numberOfDimensions,isRectangular,0,0,0,4,I1,I2,I3,C,t );  // u.zzzz
            //     uzz += w;
            //   }                              
            //   if( numberOfDimensions==2 )
            //   {
            //     f += (c*c*dt4/24.)*( utt - (c*c)*( uxx + uyy ) );  //  += (dt^4/24)*( c^2*Delta( f ) )
            //   }
            //   else
            //   {
            //     f += (c*c*dt4/24.)*( utt - (c*c)*( uxx + uyy + uzz ) );
            //   } 
            // }
                    }
                    if( orderOfAccuracy>=6 )
                    {
            // ----- correct D_t^5 u  ------
            // with  D_t^5 ue - c^4 Delta^2( ue_t )
                        e.gd( utt,xLocal,numberOfDimensions,isRectangular,5,0,0,0,I1,I2,I3,C,t ); // really uttttt
                        RealArray w(I1,I2,I3);
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,1,4,0,0,I1,I2,I3,C,t );  // u.xxxxt
                        e.gd( uyy,xLocal,numberOfDimensions,isRectangular,1,0,4,0,I1,I2,I3,C,t );  // u.yyyyt
                        w = uxx + uyy;
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,1,2,2,0,I1,I2,I3,C,t );  // u.xxyyt
                        w += 2.*uxx; 
                        if( numberOfDimensions==3 )
                        {
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,1,0,0,4,I1,I2,I3,C,t ); // u.zzzzt
                            w += uxx;
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,1,2,0,2,I1,I2,I3,C,t ); // u.xxzzt
                            e.gd( uyy,xLocal,numberOfDimensions,isRectangular,1,0,2,2,I1,I2,I3,C,t ); // u.yyzzt
                            w += 2.*( uxx + uyy );
                        } 
                        f += (dt5/120.)*( utt - c4*w );  // f += uettttt - c^4* Delta^2 ( uet )
            // ------- correct D_t^6 u with ------
            //      D_t^6 ue - c^6 Delta^3( ue )
                        e.gd( utt,xLocal,numberOfDimensions,isRectangular,6,0,0,0,I1,I2,I3,C,t ); // really D_t^6 u
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,6,0,0,I1,I2,I3,C,t );  // u.xxxxxx
                        e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,0,6,0,I1,I2,I3,C,t );  // u.yyyyyy
                        w = uxx + uyy;
                        e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,4,2,0,I1,I2,I3,C,t );  // u.xxxxyy
                        e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,2,4,0,I1,I2,I3,C,t );  // u.xxyyyy
                        w += 3.*( uxx + uyy ); 
                        if( numberOfDimensions==3 )
                        {
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,0,0,6,I1,I2,I3,C,t ); // u.zzzzzz
                            w += uxx;
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,4,0,2,I1,I2,I3,C,t ); // u.xxxxzz
                            e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,2,0,4,I1,I2,I3,C,t ); // u.xxzzzz
                            w += 3.*( uxx + uyy );
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,0,4,2,I1,I2,I3,C,t ); // u.yyyyzz
                            e.gd( uyy,xLocal,numberOfDimensions,isRectangular,0,0,2,4,I1,I2,I3,C,t ); // u.yyzzzz
                            w += 3.*( uxx + uyy );  
                            e.gd( uxx,xLocal,numberOfDimensions,isRectangular,0,2,2,2,I1,I2,I3,C,t ); // u.xxyyzz
                            w += 6.*( uxx );
                        } 
                        f += (dt6/720.)*( utt - c6*w );  // f +=   D_t^6 ue - c^6 Delta^3( ue )
            // // f = ue.tt - c^2*Delta( ue )         
            // // Compute fttt 
            // e.gd( utt,xLocal,numberOfDimensions,isRectangular,5,0,0,0,I1,I2,I3,C,t );  // ue.ttttt
            // e.gd( uxx,xLocal,numberOfDimensions,isRectangular,3,2,0,0,I1,I2,I3,C,t );  // ue.tttxx
            // e.gd( uyy,xLocal,numberOfDimensions,isRectangular,3,0,2,0,I1,I2,I3,C,t );  
            // if( numberOfDimensions==2 )
            // {
            //   f += (dt5/120.)*( uttt - (c*c)*( uxx + uyy ) );
            // }
            // else
            // {
            //   e.gd( uzz,xLocal,numberOfDimensions,isRectangular,3,0,0,2,I1,I2,I3,C,t );
            //   f += (dt5/120.)*( uttt - (c*c)*( uxx + uyy + uzz ) );
            // } 
            // // f = ue.tt - c^2*Delta( ue )         
            // // Compute ftttt 
            // e.gd( utt,xLocal,numberOfDimensions,isRectangular,6,0,0,0,I1,I2,I3,C,t );  // ue.tttttt
            // e.gd( uxx,xLocal,numberOfDimensions,isRectangular,4,2,0,0,I1,I2,I3,C,t );  // ue.ttttxx
            // e.gd( uyy,xLocal,numberOfDimensions,isRectangular,4,0,2,0,I1,I2,I3,C,t );  
            // if( numberOfDimensions==2 )
            // {
            //   f += (dt6/720.)*( uttt - (c*c)*( uxx + uyy ) );
            // }
            // else
            // {
            //   e.gd( uzz,xLocal,numberOfDimensions,isRectangular,4,0,0,2,I1,I2,I3,C,t );
            //   f += (dt6/720.)*( uttt - (c*c)*( uxx + uyy + uzz ) );
            // } 
                    }
                    if( orderOfAccuracy>=8 )
                    {
                        printF("\n ***** TakeFirstStep : add forcing: finish me for orderOfAccuracy=%d ***** \n\n",orderOfAccuracy);
                    }
                    unLocal(I1,I2,I3) += f;
                }  
  

        }

    } // end for grid

  if( debug & 8 )
    {
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            ::display(u[next][grid],sPrintF("\nAFTER FIRST-STEP, BEFORE BCs: u  on grid=%d t=%9.3e",grid,t+dt),debugFile,"%10.2e ");

        fprintf(debugFile,"\n *** ERRORS AFTER TAKE FIRST STEP, BEFORE APPLY BCs\n\n");
        getErrors( u[next], t+dt,next );
    }  

    if( debug & 4 )
    {
        printF("*******  CgWave::takeFirstStep; APPLY BOUNDARY CONDTIONS t=%9.3e, cur=%d, dt=%9.3e *************\n",t,cur,dt);
        fprintf(pDebugFile,"*******  CgWave::takeFirstStep; APPLY BOUNDARY CONDTIONS t=%9.3e, cur=%d, dt=%9.3e *************\n",t,cur,dt);
    }


    bool applyExplicitBoundaryConditions=true;
    applyBoundaryConditions( next,t+dt, u[next],u[cur],applyExplicitBoundaryConditions  );

    bool assignInterfaceValues=1;
    bool assignInterfaceGhostValues=1;
    interfaceFirstStep=1;  // first step for the interface conditions, u[prev] holds u_t(0)  *new* Dec 10, 2026
    assignInterfaceBoundaryConditions( cur, t+dt, dt, assignInterfaceValues,  assignInterfaceGhostValues );     
    interfaceFirstStep=0;
    

    if( debug & 8 )
    {
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            ::display(u[next][grid],sPrintF("\nAFTER FIRST-STEP: u  on grid=%d t=%9.3e",grid,t+dt),debugFile,"%10.2e ");

        fprintf(debugFile,"\n *** ERRORS AFTER TAKE FIRST STEP AND APPLY BCs\n\n");
        getErrors( u[next], t+dt,next );
    }

  // u[next].display(sPrintF("u[next] after first step, t=%9.3e",t+dt),"%6.2f ");


    return 0;

}



// +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// Upwind (sosup) dissipation (4th-order difference used with 2nd-order scheme) 
// +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


// +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// Upwind (sosup) dissipation (6th-order difference used with 4th-order scheme)
// +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++



// ===========================================================================================
// Macro: compute the coefficients in the sosup dissipation for curvilinear grids
// ===========================================================================================




//=================================================================================================
/// \brief Take the first step using Taylor series in time (e.g. for Helmholtz solve) 
/// THIS ASSUMES A HELMHOLTZ SOLVE OR HELMHOLTZ FORCING 
//=================================================================================================
int CgWave::
takeFirstStepHelmholtz( int cur, real t )
{

    assert( t==0. );

    const int & debug           = dbase.get<int>("debug");
    FILE *& debugFile  = dbase.get<FILE*>("debugFile");
    FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");  

    if( debug & 4 )
    {
        printF("*******  CgWave::takeFirstStepHelmholtz GET SOLUTION at t=dt *************\n");
        fprintf(pDebugFile,"*******  CgWave::takeFirstStepHelmholtz GET SOLUTION at t=dt *************\n");
    }
    
  // const Real & c                        = dbase.get<real>("c");          // old way 
    const RealArray & rho                 = dbase.get<RealArray>("rho");   // density
    const RealArray & kappa               = dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                  = dbase.get<RealArray>("cd");    // speed of sound in the domain

    const real & dt                       = dbase.get<real>("dt");
  // const real & omega                    = dbase.get<real>("omega");
    const int & orderOfAccuracy           = dbase.get<int>("orderOfAccuracy");
    const int & orderOfAccuracyInTime     = dbase.get<int>("orderOfAccuracyInTime");
    const int & upwind                    = dbase.get<int>("upwind"); 

    const int & numberOfFrequencies       = dbase.get<int>("numberOfFrequencies");
    const RealArray & frequencyArray      = dbase.get<RealArray>("frequencyArray");  
    const RealArray & frequencyArraySave  = dbase.get<RealArray>("frequencyArraySave");  

    const int & solveHelmholtz            = dbase.get<int>("solveHelmholtz");
    const int & filterTimeDerivative      = dbase.get<int>("filterTimeDerivative");
    const int & takeImplicitFirstStep     = dbase.get<int>("takeImplicitFirstStep");
    const int & takePeriodicFirstStep     = dbase.get<int>("takePeriodicFirstStep");
    int & interfaceFirstStep              = dbase.get<int>("interfaceFirstStep");
    const RealArray & betaw               = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
    const int & useSuperGrid              = dbase.get<int>("useSuperGrid");
    const int & numWaveHoltzPolarizationVectors = dbase.get<int>("numWaveHoltzPolarizationVectors"); // >0 : GDM full-state WaveHoltz

    ForcingOptionEnum & forcingOption = dbase.get<ForcingOptionEnum>("forcingOption");
    const TimeSteppingMethodEnum & timeSteppingMethod = dbase.get<TimeSteppingMethodEnum>("timeSteppingMethod");

  // Do Helmholtz case for now: 

    assert( forcingOption==helmholtzForcing );

  //  ---- NOTE: change sign of forcing for Helmholtz since we want to solve ----
  //       ( omega^2 I + c^2 Delta) w = f  
    Real fSign = forcingOption==helmholtzForcing ? -1.0 : 1.0;

  // bool usePeriodicFirstStep= true;

    bool usePeriodicFirstStep = false; // *wdh* CHANGED : Sept 10, 2024 -- now this matches the theory in the overHoltz paper

  // *wdh* March 25, 2023 -- we cannot assume omega-periodic solution if we are computing eigen-modes
  // But there seems to be trouble using this !?
    const int & computeEigenmodes = dbase.get<int>("computeEigenmodes");  
    if( computeEigenmodes &&
            timeSteppingMethod == explicitTimeStepping)
    {
        usePeriodicFirstStep=false;
        fSign=0; // there is no forcing when computing eigenmodes.
        if( debug & 1 )
            printF("+++++++++++++ takeFirstStepHelmholtz: do NOT use periodic first step ++++++++++++\n");
    }


    if( ( computeEigenmodes || numberOfFrequencies>1 ) && timeSteppingMethod == implicitTimeStepping )
    {
        usePeriodicFirstStep=true; 
    }

    if( timeSteppingMethod == implicitTimeStepping && takeImplicitFirstStep )
    {
        usePeriodicFirstStep=false; // added April 29, 2025 -- we can do explicit/implicit first steps now
        if( debug & 1 )
            printF("+++++++++++++ takeFirstStepHelmholtz: TAKE IMPLICIT FIRST STEP ++++++++++++\n");
    }
    else if( filterTimeDerivative ) 
    {
    // usePeriodicFirstStep= true; // DO this for COMPLEX solutions **Sept 28, 2024 **
        usePeriodicFirstStep= takePeriodicFirstStep; // Dec 12, 2025

    // if( false && upwind )
    //   usePeriodicFirstStep=false; // DO this for COMPLEX solutions + upwind **Dec 11, 2025 **
    }

    

    if( filterTimeDerivative && useSuperGrid && takeImplicitFirstStep ) 
    {
        printF(">>> takeFirstStepHelmholtz:ERROR: takeImplicitFirstStep with SUPERGRID not working yet **FIX ME** ++++++++++++\n");
        OV_ABORT("error");

    }

    if( usePeriodicFirstStep && debug & 1 )
      printF("+++++++++++++ takeFirstStepHelmholtz: USE periodic first step ++++++++++++\n");

    const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    
    const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
    const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;


    realCompositeGridFunction *& u = dbase.get<realCompositeGridFunction*>("ucg");
    realCompositeGridFunction & up = u[prev];    // previous time 
    realCompositeGridFunction & uc = u[cur];     // current time 
    realCompositeGridFunction & un = u[next];    // next time

  // forcing: 
    realCompositeGridFunction & f = dbase.get<realCompositeGridFunction>("f");

    CompositeGridOperators & operators = dbase.get<CompositeGridOperators>("operators");

  // ---- WaveHoltz: initial condition is provided in v: ----

    realCompositeGridFunction & v = dbase.get<realCompositeGridFunction>("v");

    const Real & viFactor = dbase.get<Real>("viFactor");
    const Real omega  = frequencyArray(0);
    const Real scaleD0t = (sin(omega*dt)/dt)/viFactor;      

    Index I1,I2,I3;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
        MappedGrid & mg = cg[grid];
        const int domain = cg.domainNumber(grid);
        const Real & c = cd(domain);  
        const Real betawGrid = betaw(domain);  // linear term -betaw*u *new* Dec 10, 2026

        OV_GET_SERIAL_ARRAY(Real,un[grid],unLocal);

        if( usePeriodicFirstStep )
        {
      // do all points including ghost 
            getIndex(mg.dimension(),I1,I2,I3);
            int includeParallelGhost=1;
            bool ok=ParallelUtility::getLocalArrayBounds(un[grid],unLocal,I1,I2,I3,includeParallelGhost);

            if( solveHelmholtz )
            {
                OV_GET_SERIAL_ARRAY(Real,v[grid],vLocal);

                if( ok )
                {      
           // // ---> Set  u(dt) = u(0)*cos(omega*(dt)) if time-periodic
                    if( debug & 2 )
                        printF("takeFirstStepHelmholtz: grid=%d, setting  u(dt) = u(0)*cos(omega*(dt)) , dt=%20.12e, omega=%g, frequencyArray(0)=%g\n",
                                grid,dt,omega,frequencyArray(0));

           // Real diff = max(fabs(ucLocal(I1,I2,I3)-vLocal(I1,I2,I3,0)));
           // printF(" >> diff | uc - v |=%9.2e\n",diff);

                    if( filterTimeDerivative==0 )
                    {
                        unLocal(I1,I2,I3) = vLocal(I1,I2,I3,0)*cos( frequencyArray(0)*dt );
                        for( int freq=1; freq<numberOfFrequencies; freq++ )
                        {
                          unLocal(I1,I2,I3) += vLocal(I1,I2,I3,freq)*cos( frequencyArray(freq)*dt );
                        }
                    }
                    else
                    {
            // Periodic solution is 
            //   w(x,t) = vk*cos(omega*t) + (1/omega)*vDotk*sin(omega*t)
            // 
            // This includes the fix for the time-discretization error
            //   un(J) = vk(J,1)*cos(par.frequencyArray(1)*dt) + isign*vk(J,2)*dt; 
            // const Real isign=-1.; // FIX ME : for exp( isign*I*omega*t )

                        const Real isign=+1.; // FIX ME : for exp( isign*I*omega*t )

            // **NOTE**
            // viFactor must match in
            //     getFilterWeights
            //     takeFirstStep
            //     solveHelmholtz : definition of Im(u)
                        if( true )
                        { // *new way* June 19, 2023
                            const Real & viFactor = dbase.get<Real>("viFactor");
                            if( true || debug & 4 )
                            {
                                printF("\n @@@@@@ takeFirstStepHelmholtz: use periodic first step for filterTimeDerivative=%d frequencyArray(0)=%12.4e viFactor=%9.2e @@@@@@@@ \n\n",
                                    filterTimeDerivative,frequencyArray(0),viFactor);

                // ::display(vLocal,"vLocal","%5.2f ");

                // Real vMax = max(fabs(vLocal(I1,I2,I3,1)));
                // printF(" max(fabs(v(:,:,:,1))=%9.2e\n",vMax);
                            }

                            unLocal(I1,I2,I3) = vLocal(I1,I2,I3,0)*cos(frequencyArray(0)*dt ) + viFactor*vLocal(I1,I2,I3,1)*sin(frequencyArray(0)*dt);

              // GDM: periodic first step for the polarization vectors (full-state WaveHoltz iterate) *new* Dec 5, 2026
                            const int numberOfPolarizationVectors = numWaveHoltzPolarizationVectors>0 ? getNumberOfPolarizationVectors( grid ) : 0;
                            if( numberOfPolarizationVectors>0 )
                            {
                                realMappedGridFunction & pNext = getDispersionModelMappedGridFunction( grid,next );
                                OV_GET_SERIAL_ARRAY(Real,pNext,pnLocal);
                                for( int m=0; m<numberOfPolarizationVectors; m++ )
                                    pnLocal(I1,I2,I3,m) = vLocal(I1,I2,I3,2+2*m)*cos(frequencyArray(0)*dt) + viFactor*vLocal(I1,I2,I3,3+2*m)*sin(frequencyArray(0)*dt);
                            }
                        }
                        else if( true || timeSteppingMethod==explicitTimeStepping )
                        {
                            Real viFactor = isign/frequencyArray(0);     
                            unLocal(I1,I2,I3) = vLocal(I1,I2,I3,0)*cos(frequencyArray(0)*dt ) + viFactor*vLocal(I1,I2,I3,1)*sin(frequencyArray(0)*dt);
                        }
                        else
                        {
              // viFactor = dt/sin(om*dt) from filter weights
                            unLocal(I1,I2,I3) = vLocal(I1,I2,I3,0)*cos(frequencyArray(0)*dt ) + isign*vLocal(I1,I2,I3,1)*dt;
                        }
                    }


                }
            }
            else
            {
                OV_GET_SERIAL_ARRAY(Real,uc[grid],ucLocal);

                if( ok )
                {      
           // // ---> Set  u(dt) = u(0)*cos(omega*(dt)) if time-periodic
                      printF("takeFirstStepHelmholtz: setting  u(dt) = u(0)*cos(omega*(dt)) , dt=%20.12e, omega=%g\n",dt,omega);

                      unLocal(I1,I2,I3)  = ucLocal(I1,I2,I3) * cos(omega*dt);
                }
            }

        }
        else if( timeSteppingMethod == implicitTimeStepping )
        {
      // -----IMPLICIT FIRST STEP : COMPLEX CASE ----



            if( debug>2 )
                printF("\n **** takeFirstStep: IMPLICIT FIRST STEP : save v(:,:,:,1) in up(:,:,:) for use in implicit first step *****\n\n");   

            Index I1,I2,I3;
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
        //   Save v(:,:,:,1) in up(:,:,:), this is used in advWave
  
                MappedGrid & mg = cg[grid];
                OV_GET_SERIAL_ARRAY(Real,up[grid],upLocal);
                OV_GET_SERIAL_ARRAY(Real,v[grid],vLocal);
                getIndex(mg.dimension(),I1,I2,I3);
                int includeParallelGhost=1;
                bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost);
                if( ok )
                {
                    if( filterTimeDerivative )
                    {
                        upLocal(I1,I2,I3) = vLocal(I1,I2,I3,1)*scaleD0t; // this is really D0t W^0 

            // GDM: D0t P_m^0 from the full-state WaveHoltz iterate (used by the implicit first step in advWave) *new* Dec 5, 2026
                        const int numberOfPolarizationVectors = numWaveHoltzPolarizationVectors>0 ? getNumberOfPolarizationVectors( grid ) : 0;
                        if( numberOfPolarizationVectors>0 )
                        {
                            realMappedGridFunction & pPrev = getDispersionModelMappedGridFunction( grid,prev );
                            OV_GET_SERIAL_ARRAY(Real,pPrev,pmLocal);
                            for( int m=0; m<numberOfPolarizationVectors; m++ )
                                pmLocal(I1,I2,I3,m) = vLocal(I1,I2,I3,3+2*m)*scaleD0t;
                        }
                    }
                    else
                    {
                        upLocal(I1,I2,I3) = 0.; // assume initial time derivative is zero
                    }
                }

            }


        }
        else
        {
      // ---- EXPLICIT FIRST STEP -----

            OV_GET_SERIAL_ARRAY(Real,uc[grid],ucLocal);
            OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);

            if( computeEigenmodes )
                fLocal=0.; // *wdh* Jan 29, 2026

            RealDistributedArray & vg = filterTimeDerivative ? v[grid] : uc[grid];
            OV_GET_SERIAL_ARRAY(Real,vg,vLocal);

            getIndex(mg.gridIndexRange(),I1,I2,I3);
            bool ok=ParallelUtility::getLocalArrayBounds(un[grid],unLocal,I1,I2,I3);

            if( false )
                ::display(f[grid],"f for take first step","%9.2e ");

            if( ok )
            {
            
        // ----- Taylor series first step -------

        // *NOTE* This same first step occurs if we impose 
        //    D+tD-t U^0 = Lph U^0 + force
        //    Dzt U^0 = 0 

                RealArray lap(I1,I2,I3);
                operators[grid].derivative(MappedGridOperators::laplacianOperator,ucLocal,lap,I1,I2,I3);
      
        // -- take a FORWARD STEP ---
        // u(t-dt) = u(t) + dt*ut + (dt^2/2)*utt + (dt^3/6)*uttt + (dt^4/4!)*utttt
        //  utt = c^2*Delta(u) + f
        //  uttt = c^2*Delta(ut) + ft 
        //  utttt = c^2*Delta(utt) + ftt
        //        = (c^2*Delta)^2 u + c^2*Delta(f) + ftt 

                if( filterTimeDerivative )
                {
                    if( debug>2 )
                        printF("~~~~~~~~~~~~~~ Take EXPLICIT first step Complex case : omega=%14.6e, scaleD0t=%12.3e\n",omega,scaleD0t);

          // when viFactor =1 vLocal(:,;<;<1) holds ui, not omega*ui 
                    unLocal(I1,I2,I3)  = ucLocal(I1,I2,I3) + dt*vLocal(I1,I2,I3,1)*scaleD0t + (.5*dt*dt*c*c)*lap(I1,I2,I3) + (.5*dt*dt *cos(omega*t)*fSign)*fLocal(I1,I2,I3);
                    if( betawGrid!=0. )
                        unLocal(I1,I2,I3) -= (.5*dt*dt*betawGrid)*ucLocal(I1,I2,I3);  // linear term *new* Dec 10, 2026
          // damping term -(dt^2/2)*d*u_t(0), u_t(0) = vLocal(.,1)*scaleD0t  *new* Dec 10, 2026
                    {
                        const Real dampGrid = getDampingCoefficient(domain);
                        if( dampGrid!=0. )
                            unLocal(I1,I2,I3) -= (.5*dt*dt*dampGrid*scaleD0t)*vLocal(I1,I2,I3,1);
                    }

          // ---- GDM: explicit first step for the full-state WaveHoltz iterate *new* Dec 5, 2026 ----
          //  With the discrete initial conditions D0t U^0 = uDot, D0t P_m^0 = pDot (from the iterate), the second-order Taylor step
          //    P_m^1 = P_m^0 + dt*pDot + dt^2/2*Ptt_m,   Ptt_m = -b1*pDot - b0*P_m^0 + a0*U^0 + a1*uDot   (a0,a1 scaled by 1/alphaP)
          //    U^1  += -dt^2/2*alphaP*sum_m Ptt_m
          //  is the same as the second-order scheme with U^{-1} and P^{-1} eliminated, so it is exact for the discrete time-periodic solution.
          //  (a1,b1 include the WaveHoltz adjustment gdmD0tFactor)
                    const int numberOfPolarizationVectors = numWaveHoltzPolarizationVectors>0 ? getNumberOfPolarizationVectors( grid ) : 0;
                    if( numberOfPolarizationVectors>0 )
                    {
                        const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
                        const Real alphaP = dmp.alphaP;
                        const Real aScale = alphaP>0. ? 1./alphaP : 1.;
                        const Real & gdmD0tFactor = dbase.get<Real>("gdmD0tFactor");
                        realMappedGridFunction & pCur  = getDispersionModelMappedGridFunction( grid,cur );
                        realMappedGridFunction & pNext = getDispersionModelMappedGridFunction( grid,next );
                        OV_GET_SERIAL_ARRAY(Real,pCur,p0Local);
                        OV_GET_SERIAL_ARRAY(Real,pNext,pnLocal);
                        RealArray uDot(I1,I2,I3), pDot(I1,I2,I3), ptt(I1,I2,I3), S2(I1,I2,I3);
                        uDot = vLocal(I1,I2,I3,1)*scaleD0t;
                        S2=0.;
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                        {
                            const Real a0 = dmp.modelParameters(0,m)*aScale;
                            const Real a1 = dmp.modelParameters(1,m)*aScale*gdmD0tFactor;
                            const Real b0 = dmp.modelParameters(2,m);
                            const Real b1 = dmp.modelParameters(3,m)*gdmD0tFactor;
                            pDot = vLocal(I1,I2,I3,3+2*m)*scaleD0t;
                            ptt = -b1*pDot - b0*p0Local(I1,I2,I3,m) + a0*ucLocal(I1,I2,I3) + a1*uDot;
                            S2 += ptt;
                            pnLocal(I1,I2,I3,m) = p0Local(I1,I2,I3,m) + dt*pDot + (.5*dt*dt)*ptt;
                        }
                        unLocal(I1,I2,I3) += (-.5*dt*dt*alphaP)*S2;
                    }

                    if( false && upwind )
                    {
            // Add upwind term *wdh* Dec 11, 2025
                        Real adxSosup[3]={0.,0.,0.};
                        
                        const Real uDotFactor=.5;  // By default uDot is D-zero and so we scale (un-um) by .5 --> .5*(un-um)/(dt)

                        const Real upwindDissipationCoefficient = getUpwindDissipationCoefficient( grid ); 
                        const Real adSosup = upwindDissipationCoefficient; 
            // 
            // 
                        const bool isRectangular = mg.isRectangular();
                        if( isRectangular )
                        {
                            Real dx[3]={1.,1.,1.};
                            mg.getDeltaX(dx);              
                            adxSosup[0] = uDotFactor*adSosup/dx[0]; 
                            adxSosup[1] = uDotFactor*adSosup/dx[1]; 
                            adxSosup[2] = uDotFactor*adSosup/dx[2];     
                        }

                        if( mg.numberOfDimensions()==2 && orderOfAccuracy==2 )
                        {
                            FOR_3D(i1,i2,i3,I1,I2,I3)
                            {
                                if( !isRectangular )
                                {
                  // getSosupDissipationCoeff2d(adxSosup)
                                    OV_ABORT("finish me -- add upwind to first step");
                                }
                                unLocal(i1,i2,i3) += (dt*scaleD0t)*((-6.*vLocal(i1,i2,i3,1)+4.*(vLocal(i1+1,i2,i3,1)+vLocal(i1-1,i2,i3,1))-(vLocal(i1+2,i2,i3,1)+vLocal(i1-2,i2,i3,1)))*adxSosup[0]+(-6.*vLocal(i1,i2,i3,1)+4.*(vLocal(i1,i2+1,i3,1)+vLocal(i1,i2-1,i3,1))-(vLocal(i1,i2+2,i3,1)+vLocal(i1,i2-2,i3,1)))*adxSosup[1]); // note factor of dt *check me*
                            }
                        }
                        else
                        {
                            OV_ABORT("finish me -- add upwind to first step");
                        }
                    }
                }
                else
                {

                    if( numberOfFrequencies==1 )
                    {
                        if( debug>2 )
                            printF("~~~~~~~~~~~~~~ Take EXPLICIT first step assuming D0t U  = 0 : omega=%14.6e\n",omega);
                        unLocal(I1,I2,I3)  = ucLocal(I1,I2,I3) + (.5*dt*dt*c*c)*lap(I1,I2,I3) + (.5*dt*dt *cos(omega*t)*fSign)*fLocal(I1,I2,I3);
                        if( betawGrid!=0. )
                            unLocal(I1,I2,I3) -= (.5*dt*dt*betawGrid)*ucLocal(I1,I2,I3);  // linear term *new* Dec 10, 2026
                    }
                    else
                    {  // *WDH* May 15, 2025
                        if( debug>2 )
                            printF("~~~~~~~~~~~~~~ Take EXPLICIT first step assuming D0t U  = 0 ~~~~~~~~~~~~~\n");
                        unLocal(I1,I2,I3)  = ucLocal(I1,I2,I3) + (.5*dt*dt*c*c)*lap(I1,I2,I3);
                        if( betawGrid!=0. )
                            unLocal(I1,I2,I3) -= (.5*dt*dt*betawGrid)*ucLocal(I1,I2,I3);  // linear term *new* Dec 10, 2026
                        for( int freq=0; freq<numberOfFrequencies; freq++ )
                        {
                            unLocal(I1,I2,I3) += (.5*dt*dt *cos(frequencyArray(freq)*t)*fSign)*fLocal(I1,I2,I3,freq);
                        }
                    }
                }

        // if( orderOfAccuracy==4 ) // *WDH* May 15, 2025
                if( orderOfAccuracyInTime==4 )
                {
          // this may be good enough for 4th-order -- local error is dt^4
                    real DeltaUt =0.; // we assume ut=0
          // upLocal(I1,I2,I3) += ( (dt*dt*dt/6.)*(-omega*sin(omega*t) )*( (c*c)*DeltaUt + fLocal(I1,I2,I3) )
                    unLocal(I1,I2,I3) += ( fSign*(dt*dt*dt/6.)*(-omega*sin(omega*t) ) )*( fLocal(I1,I2,I3) );
                }

            }
            
        }
    } // end for grid

    if( !usePeriodicFirstStep && 
            timeSteppingMethod == explicitTimeStepping ) // May 2, 2025 added after implicit first step added for complex case
    {
        if( debug & 8 )
        {
            u[next].display(sPrintF("takeFirstStepHelmholtz: BEFORE applyBC to first step, t=%9.3e",t+dt),pDebugFile,"%9.2e ");
        }

        if( debug & 2 )
        {
            printF("~~~~~~~~~~~~~~ Apply boundary conditions after the EXPLICIT first step ~~~~~~~~~~~~~\n");
            fprintf(pDebugFile,"~~~~~~~~~~~~~~ Apply boundary conditions after the EXPLICIT first step ~~~~~~~~~~~~~\n");
        }
        bool applyExplicitBoundaryConditions=true;
        applyBoundaryConditions( next,t+dt, u[next],u[cur], applyExplicitBoundaryConditions );

    // assign interface values -- check me -- Tues DEc 1, 2026
        bool assignInterfaceValues=1;
        bool assignInterfaceGhostValues=1;
        interfaceFirstStep=2;  // first step for the interface conditions, u_t(0) not available  *new* Dec 10, 2026
        assignInterfaceBoundaryConditions( cur, t+dt, dt, assignInterfaceValues,  assignInterfaceGhostValues );  
        interfaceFirstStep=0;

    }
    else
    {
    // This next is needed for implicit time-stepping and eigenWave 
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            u[next][grid].updateGhostBoundaries();
    }
    
    if( debug & 8 )
    {
        u[next].display(sPrintF("takeFirstStepHelmholtz: u[next] after first step, t=%9.3e",t+dt),pDebugFile,"%9.2e ");
    }


    return 0;

}



//=================================================================================================
/// \brief Take the first BACKWARD step using Taylor series in time (e.g. for Helmholtz solve) 
/// THIS ASSUMES A HELMHOLTZ SOLVE OR HELMHOLTZ FORCING 
//=================================================================================================
int CgWave::
takeFirstBackwardStep( int cur, real t )
{

    const int & debug           = dbase.get<int>("debug");
    if( debug & 4 )
        printF("*******  CgWave::takeFirstBackwardStep GET SOLUTION at -dt *************\n");
    
    const Real & c                        = dbase.get<real>("c");          // old way 
    const RealArray & rho                 = dbase.get<RealArray>("rho");   // density
    const RealArray & kappa               = dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                  = dbase.get<RealArray>("cd");    // speed of sound in the domain

    const real & dt             = dbase.get<real>("dt");
    const real & omega          = dbase.get<real>("omega");
    const int & orderOfAccuracy = dbase.get<int>("orderOfAccuracy");

    ForcingOptionEnum & forcingOption = dbase.get<ForcingOptionEnum>("forcingOption");

  // Do Helmholtz case for now: 
    assert( forcingOption==helmholtzForcing );

    //  ---- NOTE: change sign of forcing for Helmholtz since we want to solve ----
  //       ( omega^2 I + c^2 Delta) w = f  
    const Real fSign = forcingOption==helmholtzForcing ? -1.0 : 1.0;

  // const int & solveHelmholtz = dbase.get<int>("solveHelmholtz");
  // const Real fSign = solveHelmholtz ? -1.0 : 1.0;  
    

    const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    
    const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
  // const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;

    realCompositeGridFunction *& u = dbase.get<realCompositeGridFunction*>("ucg");
    realCompositeGridFunction & un = u[cur];     // current time 
    realCompositeGridFunction & up = u[prev];    // previous time

  // forcing: 
    realCompositeGridFunction & f = dbase.get<realCompositeGridFunction>("f");

    CompositeGridOperators & operators = dbase.get<CompositeGridOperators>("operators");

    Index I1,I2,I3;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
        MappedGrid & mg = cg[grid];
        OV_GET_SERIAL_ARRAY(Real,un[grid],unLocal);
        OV_GET_SERIAL_ARRAY(Real,up[grid],upLocal);
        OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);

        getIndex(mg.gridIndexRange(),I1,I2,I3);
        bool ok=ParallelUtility::getLocalArrayBounds(un[grid],unLocal,I1,I2,I3);
        if( ok )
        {
            bool usePeriodicFirstStep=false;
            if( usePeriodicFirstStep )
            {
         // **TESTING** u(-dt) = u(0)*cos(omega*(-dt)) if time-periodic
                printF("takeFirstBackwardStep: setting  u(-dt) = u(0)*cos(omega*(-dt)) , dt=%20.12e\n",dt);
                upLocal(I1,I2,I3)  = unLocal(I1,I2,I3) * cos(-omega*dt);
            }
            else
            {
                RealArray lap(I1,I2,I3);
                operators[grid].derivative(MappedGridOperators::laplacianOperator,unLocal,lap,I1,I2,I3);
      
        // -- take a BACKWARD STEP ---
        // u(t-dt) = u(t) - dt*ut + (dt^2/2)*utt - (dt^3/6)*uttt + (dt^4/4!)*utttt
        //  utt = c^2*Delta(u) + f
        //  uttt = c^2*Delta(ut) + ft 
        //  utttt = c^2*Delta(utt) + ftt
        //        = (c^2*Delta)^2 u + c^2*Delta(f) + ftt 
                upLocal(I1,I2,I3)  = unLocal(I1,I2,I3) -dt*(0.) + (.5*dt*dt*c*c)*lap(I1,I2,I3) + (.5*dt*dt *cos(omega*t)*fSign)*fLocal(I1,I2,I3);
                if( orderOfAccuracy==4 )
                {
          // this may be good enough for 4th-order -- local erro is dt^4
                    real DeltaUt =0.; // we assume ut=0
          // upLocal(I1,I2,I3) += ( -(dt*dt*dt/6.)*(-omega*sin(omega*t) )*( (c*c)*DeltaUt + fLocal(I1,I2,I3) )
                    upLocal(I1,I2,I3) += ( -fSign*(dt*dt*dt/6.)*(-omega*sin(omega*t) ) )*( fLocal(I1,I2,I3) );
                }

            }
            
        }
    } // end for grid

    bool applyExplicitBoundaryConditions=true;
    applyBoundaryConditions( prev, t-dt, u[prev],u[cur], applyExplicitBoundaryConditions );
    

    return 0;

}