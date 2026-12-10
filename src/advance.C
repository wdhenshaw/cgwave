// This file automatically generated from advance.bC with bpp.
// ====================== CgWave: advance  =====================

#include "CgWave.h"
#include "CompositeGridOperators.h"  
#include "PlotStuff.h"
#include "display.h"
#include "ParallelOverlappingGridInterpolator.h"
#include "ParallelUtility.h"
#include "LoadBalancer.h"
#include "gridFunctionNorms.h"
#include "OGPolyFunction.h"
#include "ProcessorInfo.h"


#define FOR_3(i1,i2,i3,I1,I2,I3) for( i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( i1=I1.getBase(); i1<=I1.getBound(); i1++ )  
#define FOR_3D(i1,i2,i3,I1,I2,I3) for( int i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )


#define advWave EXTERN_C_NAME(advwave)
#define ogf EXTERN_C_NAME(ogf)
#define ogderiv EXTERN_C_NAME(ogderiv)

#define getGDMParameters EXTERN_C_NAME(getgdmparameters)
#define getMultilevelAtomicParameters EXTERN_C_NAME(getmultilevelatomicparameters)

extern "C"
{

      /* Here are functions for TZ flow that can be called from fortran */

    real
    ogf(OGFunction *&ep, const real &x, const real &y,const real &z, const int & c, const real & t )
    {
        return (*ep)(x,y,z,c,t);
    }
    
    
    /* return a general derivative */
    void
    ogderiv(OGFunction *&ep, const int & ntd, const int & nxd, const int & nyd, const int & nzd, 
                      const real &x, const real &y, const real &z, const real & t, const int & n, real & ud )
    {
        ud=(*ep).gd(ntd,nxd,nyd,nzd,x,y,z,n,t);
    }

}


// #defineMacro ARGLIST() nd,n1a,n1b,n2a,n2b,n3a,n3b,nd1a,nd1b,nd2a,nd2b,nd3a,nd3b,nd4a,nd4b,//                        mask,xy,rsxy,  um,u,un, f, stencilCoeff, v, vh,  pm,p,pn, lapCoeff, //                        etax, etay, etaz, bc, frequencyArray, pdb, ipar, rpar, ierr
extern "C"
{
    /*  Optimized Advance Routine  */
    void advWave(const int&nd,
            const int&n1a,const int&n1b,const int&n2a,const int&n2b,const int&n3a,const int&n3b,
            const int&nd1a,const int&nd1b,const int&nd2a,const int&nd2b,const int&nd3a,const int&nd3b,
            const int&nd4a,const int&nd4b,
            const int&mask,const real&xy, const real&rx,    
            const real&um, const real&u, real&un, const real&f, 
            const real&stencilCoeff, const real& v, const real& vh, 
            const real&pm, const real&p, real&pn, 
            real & lapCoeffPtr,
            const real & etax, const real & etay, const real & etaz, 
            const int&bc, const real & frequencyArray, const DataBase *pdb, const int&ipar, const real&rpar,  int&ierr );

}


static CgWave *cgWavePointer=NULL; // for getGDMParameters

extern "C"
{

// ================================================================================
///  \brief Return the gdm parameters (called by advOpt)
/// \param grid (input) : return parameters for this grid 
/// \param numberOfPolarizationVectors (output) : 
/// \param alphaP
/// \param gdm(0:maxNumberOfParameters-1, 0:maxNumberOfPolarizationVectors) : output
///           return gdm(0:3,iv) = (a0,a1,b0,b1) iv=0,1,2...,numberOfPolarizationVectors-1
/// \param maxNumberOfParameters, maxNumberOfPolarizationVectors (input) : specifies the
//      max number of entries that has been allocated in the gdmPar array.
/// \param gdmParOption (input) : 1=scale a0 and a1 parameters by 1/alphaP 
// ================================================================================
void getGDMParameters( int & grid, real & alphaP, real *gdmPar, 
                                              int & numberOfPolarizationVectors,
                                              const int & maxNumberOfParameters, 
                                              const int & maxNumberOfPolarizationVectors,
                                              const int & gdmParOption )
{
#define gdmVar(m,iv) gdmPar[(m)+maxNumberOfParameters*(iv)]

    assert( cgWavePointer != NULL );
    CompositeGrid & cg= (*cgWavePointer).cg;

    const int domain = cg.domainNumber(grid);
    const DispersiveMaterialParameters & dmp =  cgWavePointer->getDomainDispersiveMaterialParameters(domain);
    
    assert( dmp.numberOfPolarizationVectors>=0 );
    assert( dmp.numberOfPolarizationVectors<= maxNumberOfPolarizationVectors );
    assert( dmp.numberOfModelParameters <= maxNumberOfParameters );

    alphaP=dmp.alphaP;
  // printF("getGDMParameters: alphaP=%9.2e\n",alphaP);
    
    numberOfPolarizationVectors=dmp.numberOfPolarizationVectors;
    for( int iv=0; iv<dmp.numberOfPolarizationVectors; iv++ )
    {
        for( int m=0; m<dmp.numberOfModelParameters; m++ )
        {
            gdmVar(m,iv) = dmp.modelParameters(m,iv);
        
        }
    // WaveHoltz: adjust a1 and b1 for time-discretization errors (factor=1 otherwise) *new* Dec 5, 2026
        const Real & gdmD0tFactor = cgWavePointer->dbase.get<Real>("gdmD0tFactor");
        gdmVar(1,iv) *= gdmD0tFactor;
        gdmVar(3,iv) *= gdmD0tFactor;
        if( gdmParOption==1 && alphaP>0 )
        {
      // scale a0 and a1 by eps here (new way, June 14, 2018)
            const real eps=1./alphaP;  // assumes alphaP=1/eps
            gdmVar(0,iv) = gdmVar(0,iv)*eps; 
            gdmVar(1,iv) = gdmVar(1,iv)*eps;
        }

    }

#undef gdmVar  
}


// ================================================================================
///  \brief Return the parameters for nonlinear models (called by advOpt)
/// \param grid (input) : return parameters for this grid 
/// \param pnlPar : pointer to a 3d array "nlPar" that on output holds three matrices:
/// \param nda,nd2 (input) : leading dimensions of the array nlPar(0:nd-1,0:nd-1,0:*) 
/// \param numberOfPolarizationVectors (output) : np 
/// \param numberOfAtomicLevels (output) : na 
///    nlPar(0:*,0:*,0) = polarizationNECoefficients(0:np-1,0:na-1) : coefficient tensors in multilevelAtomic model:
///    nlPar(0:*,0:*,1) = populationRelaxationCoefficients(0:na-1,0:na-1) : coefficient tensors in multilevelAtomic model:
///    nlPar(0:*,0:*,2) = populationEPtCoefficients(0:na-1,0:np-1) : coefficient tensors in multilevelAtomic model:
//       
// ===========================================================================================
void getMultilevelAtomicParameters( int & grid,
                                                                        real *pnlPar, int & nd1, int & nd2, 
                                                                        int & numberOfPolarizationVectors,
                                                                        int & numberOfAtomicLevels )
{
#define nlPar(m1,m2,iv) pnlPar[(m1)+nd1*( (m2) + nd2*( iv ) )]

    assert( cgWavePointer != NULL );
    CompositeGrid & cg= (*cgWavePointer).cg;

/* ---- comment out for now : Oct 30, 2026
    const int domain = cg.domainNumber(grid);
    const DispersiveMaterialParameters & dmp =  cgWavePointer->getDomainDispersiveMaterialParameters(domain);
    
    numberOfPolarizationVectors = dmp.getNumberOfPolarizationVectors();
    
    RealArray multilevelAtomicParams;
    dmp.getNonlinearParameters( numberOfAtomicLevels, multilevelAtomicParams );
    if( false )
    {
        printF("getMultilevelAtomicParameters: grid=%d, nd1=%d, nd2=%d, numberOfPolarizationVectors=%d, numberOfAtomicLevels=%d\n",
                      grid,nd1,nd2,numberOfPolarizationVectors,numberOfAtomicLevels);
    }
    
    const int numberOfCoefficientTensors=3;

  // Pv_{m1,tt} + b_{1,m1} Pv_{m1,t}  + b_{0,m1} Pv_{m1}  = a_{m1,m2} N_{m2} Ev 
    for( int m1=0; m1<numberOfPolarizationVectors; m1++ )
        for( int m2=0; m2<numberOfAtomicLevels; m2++ )
            nlPar(m1,m2,0) = multilevelAtomicParams(m1,m2,0);  // a_{m1,m2}  = polarizationNECoefficients

  // N_{m1, t} = SUM_m2 alpha_{m1,m2} N_{m2} + beta_{m1,m2} \Ev dot \Pv_{m2, t}  
    for( int m1=0; m1<numberOfAtomicLevels; m1++ )
        for( int m2=0; m2<numberOfAtomicLevels; m2++ )
            nlPar(m1,m2,1) = multilevelAtomicParams(m1,m2,1); // alpha = populationRelaxationCoefficients(0:na-1,0:na-1)
  
    for( int m1=0; m1<numberOfAtomicLevels; m1++ )
        for( int m2=0; m2<numberOfPolarizationVectors; m2++ )
          nlPar(m1,m2,2) = multilevelAtomicParams(m1,m2,2); // beta = populationEPtCoefficients(0:na-1,0:np-1) 
  
---- */
#undef nlVar  
}

} // end extern "C"


// ==============================================================================================
// Macro: call the optimized advance routine 
// ==============================================================================================

// ==============================================================================================
// Macro: Plot solution, compute errors, output results
//   OPTION: PLOT_AND_OUTPUT, PLOT
// ==============================================================================================



// ===========================================================================
// Macro:
//   Assign the solution at t=0 
// ===========================================================================

// =======================================================================================
// ================ADD UPWIND DISSIPATION=================================================
//  
//     ----- UPWIND PREDICTOR CORRECTOR (UPC) ----
// UPC scheme: 
// Predict: 
//   (P)  u^{(0)} = 2 u^n - u^{n-1} + dt^2{ c^2 Delta_h( u^n) + ... }      (normal update) 
//        applyBC( u^{(0)}, t+dt )
// Correct
//     for k=1,...
//        u^{(k)} <-  u^{(k-1)} + dt^2 * Q ( u^{(k-1)} - u^{n-1} )/(2*dt)  ( add upwinding )
//        applyBC( u^{(k)}, t+dt )  
//     end
//     u^{n+1} = u^{(k)} 
//
// =======================================================================================

// ===================================================
//  Advance the solution  
// ***OLD VERSION**
// #Include "advanceOld.h"



// ================================================================================================
/// \brief Advance the solution 
/// This is the main advance routine for cgWave.
/// \param it (input) : iteration number when solving a Helmholtz problem.
// ================================================================================================
int CgWave::
advance( int it )
{
    real time0=getCPU();

    cgWavePointer = this; // used by routines called from Fortran

    const int & myid = dbase.get<int>("myid");
    const int & np = dbase.get<int>("np");

    int & iteration = dbase.get<int>("iteration");
    iteration=it;

    const int & debug  = dbase.get<int>("debug");
    FILE *& debugFile  = dbase.get<FILE*>("debugFile");
    FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");

    GenericGraphicsInterface & ps = gi;
    PlotStuffParameters psp;

  // const Real & c                    = dbase.get<real>("c");          // old way 
    const RealArray & rho             = dbase.get<RealArray>("rho");   // density
    const RealArray & kappa           = dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd              = dbase.get<RealArray>("cd");    // speed of sound in the domain


    Real & cfl                        = dbase.get<real>("cfl");
    Real & tFinal                     = dbase.get<real>("tFinal");
    Real & tPlot                      = dbase.get<real>("tPlot");
    Real & dtMax                      = dbase.get<Real>("dtMax"); 
    Real & damp                       = dbase.get<Real>("damp"); 
    Real & dampSave                   = dbase.get<Real>("dampSave"); 
    const Real & viFactor             = dbase.get<Real>("viFactor");

    const int & upwind                = dbase.get<int>("upwind");
    const int & numUpwindCorrections  = dbase.get<int>("numUpwindCorrections");
    const int & implicitUpwind        = dbase.get<int>("implicitUpwind");

    const int & dissipationFrequency  = dbase.get<int>("dissipationFrequency");
  // preComputeUpwindUt : true=precompute Ut in upwind dissipation, 
  //                      false=compute Ut inline in Gauss-Seidel fashion  
    int & preComputeUpwindUt = dbase.get<int>("preComputeUpwindUt");


    real & dt                         = dbase.get<real>("dt");
    real & dtUsed                     = dbase.get<real>("dtUsed");  // dt actually used
    RealArray & gridCFL               = dbase.get<RealArray>("gridCFL");
    const int & orderOfAccuracy       = dbase.get<int>("orderOfAccuracy");
    const int & orderOfAccuracyInTime = dbase.get<int>("orderOfAccuracyInTime");
    int & interactiveMode             = dbase.get<int>("interactiveMode");
    int & computeErrors               = dbase.get<int>("computeErrors"); 

    int & plotOptions                 = dbase.get<int>("plotOptions");
    int & plotChoices                 = dbase.get<int>("plotChoices");
    int & plotFrequency               = dbase.get<int>("plotFrequency");

    const int & useSuperGrid          = dbase.get<int>("useSuperGrid");
    IntegerArray & superGrid          = dbase.get<IntegerArray>("superGrid");
    
    const int & solveHelmholtz              = dbase.get<int>("solveHelmholtz");
    const int & computeTimeIntegral         = dbase.get<int>("computeTimeIntegral");
    const int & adjustOmega                 = dbase.get<int>("adjustOmega");  // 1 : choose omega from the symbol of D+t D-t 
    const int & adjustHelmholtzForUpwinding = dbase.get<int>("adjustHelmholtzForUpwinding");
    const int & deflateWaveHoltz            = dbase.get<int>("deflateWaveHoltz");
    const int & deflateForcing              = dbase.get<int>("deflateForcing");
    const int & numToDeflate                = dbase.get<int>("numToDeflate");
    const aString & eigenVectorFile         = dbase.get<aString>("eigenVectorFile"); //  name of file holding eigs and eigenvectors for deflation
    const int & computeEigenmodes           = dbase.get<int>("computeEigenmodes");
    const int & computeEigenmodesWithSLEPc  = dbase.get<int>("computeEigenmodesWithSLEPc");
    const int & filterTimeDerivative        = dbase.get<int>("filterTimeDerivative");
    const int & initTimeIntegral            = dbase.get<int>("initTimeIntegral");
    const int & filterD0t                   = dbase.get<int>("filterD0t");

    real & omega                      = dbase.get<real>("omega");
    real & Tperiod                    = dbase.get<real>("Tperiod");
    int & numPeriods                  = dbase.get<int>("numPeriods");
    real & omegaSave                  = dbase.get<real>("omegaSave");
    real & TperiodSave                = dbase.get<real>("TperiodSave");  
    real & dtSave                     = dbase.get<real>("dtSave");

    const int & numberOfFrequencies   = dbase.get<int>("numberOfFrequencies");
    RealArray & frequencyArray        = dbase.get<RealArray>("frequencyArray");
    RealArray & frequencyArrayAdjusted= dbase.get<RealArray>("frequencyArrayAdjusted");
    RealArray & periodArray           = dbase.get<RealArray>("periodArray"); 
    RealArray & periodArrayAdjusted   = dbase.get<RealArray>("periodArrayAdjusted"); 
    IntegerArray & numPeriodsArray    = dbase.get<IntegerArray>("numPeriodsArray");
    RealArray & frequencyArraySave    = dbase.get<RealArray>("frequencyArraySave");
    RealArray & periodArraySave       = dbase.get<RealArray>("periodArraySave");     

    int & addForcing                  = dbase.get<int>("addForcing");
    ForcingOptionEnum & forcingOption = dbase.get<ForcingOptionEnum>("forcingOption");

    const int & useKnownSolutionForFirstStep  = dbase.get<int>("useKnownSolutionForFirstStep");
    const int & takeImplicitFirstStep         = dbase.get<int>("takeImplicitFirstStep");

    const TimeSteppingMethodEnum & timeSteppingMethod = dbase.get<TimeSteppingMethodEnum>("timeSteppingMethod");

    const ModifiedEquationApproachEnum & modifiedEquationApproach = dbase.get<ModifiedEquationApproachEnum>("modifiedEquationApproach");

    IntegerArray & gridIsImplicit     = dbase.get<IntegerArray>("gridIsImplicit");
    const RealArray & bImp            = dbase.get<RealArray>("bImp");
    const RealArray & cImp            = dbase.get<RealArray>("cImp");

    real & solutionNorm               = dbase.get<real>("solutionNorm");  // save solution norm here 

    int & current = dbase.get<int>("current"); // hold the current solution index

    realCompositeGridFunction *& u = dbase.get<realCompositeGridFunction*>("ucg");
    CompositeGridOperators & operators = dbase.get<CompositeGridOperators>("operators");
    Interpolant *& pInterpolant = dbase.get<Interpolant*>("pInterpolant");
    assert( pInterpolant!=NULL );

  // ---- Linear term -betaw*u and domain dependent damping: check that this case is supported  *new* Dec 9, 2026 ----
    {
        const RealArray & betaw = dbase.get<RealArray>("betaw");
        const RealArray & dampd = dbase.get<RealArray>("dampd");
        const bool hasBetaw = max(fabs(betaw)) > 0.;
        const bool dampVaries = max(dampd) > min(dampd);
        const DispersionModelEnum & dispersionModelA = dbase.get<DispersionModelEnum>("dispersionModel");
        bool anyImplicit=false, anySuperGrid=false;
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
            if( gridIsImplicit(grid) ) anyImplicit=true;
            if( superGrid(grid) )      anySuperGrid=true;
        }
        if( hasBetaw )
        {
            aString reason="";
      // WaveHoltz with explicit time-stepping is supported (*new* Dec 10, 2026), but not yet with deflation (genEigs does not include betaw)
            if( solveHelmholtz && deflateWaveHoltz )               reason="WaveHoltz with deflation (deflateWaveHoltz=1)";
            else if( anyImplicit && orderOfAccuracyInTime!=2 )      reason="implicit time-stepping with orderInTime!=2";  // orderInTime=2 *new* Dec 10, 2026
            else if( dispersionModelA!=noDispersion )               reason="dispersive (GDM) materials";
            else if( anySuperGrid )                                 reason="superGrid absorbing layers";
            else if( orderOfAccuracyInTime>4 )                      reason="orderInTime>4";
            else if( orderOfAccuracyInTime==4 && modifiedEquationApproach!=standardModifiedEquation ) reason="hierarchical or stencil modified equation";
            if( reason!="" )
            {
                printF("CgWave::advance:ERROR: the linear term betaw*u (betaw!=0) is not yet implemented for %s.\n",(const char*)reason);
                OV_ABORT("ERROR");
            }
        }
        if( damp!=0. && orderOfAccuracy>=4 && orderOfAccuracyInTime>=4 )
        {
      // The fourth-order modified-equation scheme treats the damping term only to second-order in time
      // (see the section "A linear term and domain dependent damping" in cgWave.pdf)  *new* Dec 9, 2026
            printF("CgWave::advance:ERROR: damping (damp=%g) is not supported for orderOfAccuracy=%d and orderInTime=%d.\n"
                          "  The fourth-order modified-equation scheme treats the damping term only to second-order in time\n"
                          "  (the correction (dt^2/12)*u_tttt ignores the damping terms and D0t u has an O(dt^2) error).\n"
                          "  Use damp=0 or orderInTime=2.\n",damp,orderOfAccuracy,orderOfAccuracyInTime);
            OV_ABORT("ERROR");
        }
    // implicit time-stepping and WaveHoltz supported *new* Dec 10, 2026 (explicit time-stepping with a jump in damp across an
    // interface stops in assignInterfaceBoundaryConditions)
        if( dampVaries && dispersionModelA!=noDispersion )
        {
            printF("CgWave::advance:ERROR: domain dependent damping is not yet implemented for\n"
                          " dispersive materials. Use the same value of damp in all domains.\n");
            OV_ABORT("ERROR");
        }
    }
    Interpolant & interpolant = *pInterpolant;

    realCompositeGridFunction & f = dbase.get<realCompositeGridFunction>("f");

  // vh : used when adjusting WaveHoltz solution for upwinding, current best guess at the solution
    realCompositeGridFunction & vh = dbase.get<realCompositeGridFunction>("vh");

    const DispersionModelEnum & dispersionModel = dbase.get<DispersionModelEnum>("dispersionModel");  
    realCompositeGridFunction **& dmgf          = dbase.get<realCompositeGridFunction**>("dmgf");          // pointer to Dispersive Materials Grid functions  
    
    BoundaryConditionParameters bcParams;
    
    BCTypes::BCNames boundaryCondition=BCTypes::evenSymmetry; 
  // BCTypes::BCNames boundaryCondition=BCTypes::dirichlet;


  // check parameters for consistency
    checkParameters(); 

    Index I1,I2,I3;

    if( modifiedEquationApproach==hierarchicalModifiedEquation ||
            modifiedEquationApproach==stencilModifiedEquation )
    {
    // -- We compute and save the coefficients in the Laplacian for the hierachical approach --

        if( orderOfAccuracy!=orderOfAccuracyInTime )
        {
            printF("ERROR: modified equation hierachical scheme currently needs orderOfAccuracy=orderOfAccuracyInTime,\n");
            printF("   *but*  orderOfAccuracy=%d, orderOfAccuracyInTime=%d\n",orderOfAccuracy,orderOfAccuracyInTime);
            OV_ABORT("error");
        }
        
        if( !dbase.has_key("lapCoeff") )
        {
            RealArray *& lapCoeff = dbase.put<RealArray*>("lapCoeff");
            lapCoeff = new RealArray[cg.numberOfComponentGrids()];           
      // 2D: c200, c110, c020, c100, c010
      // 3D: c200, c020, c002, c110, c101, c011, c100, c010, c001
            const int numCoeff = cg.numberOfDimensions()==2 ? 5 : 9;    
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                lapCoeff[grid]=NULL;
                const bool isRectangular = cg[grid].isRectangular();
                if( !isRectangular )
                {
                    getIndex(cg[grid].dimension(),I1,I2,I3);
                    lapCoeff[grid].redim(I1,I2,I3,numCoeff);
                    lapCoeff[grid]=-1.; // this means the coefficients have not yet been set
                }
            }
        }
        if( modifiedEquationApproach==stencilModifiedEquation )
        {
            if( !dbase.has_key("stencilCoeff") )
            {
                RealArray *& stencilCoeff = dbase.put<RealArray*>("stencilCoeff");
                stencilCoeff = new RealArray[cg.numberOfComponentGrids()];        

                int stencilWidth = orderOfAccuracy+1;
                int numStencilCoeff;
                if( cg.numberOfDimensions()==2 )
                    numStencilCoeff= stencilWidth*stencilWidth;
                else
                    numStencilCoeff= stencilWidth*stencilWidth*stencilWidth;
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    stencilCoeff[grid]=NULL;
                    const bool isRectangular = cg[grid].isRectangular();
                    if( !isRectangular )
                    {
                        getIndex(cg[grid].dimension(),I1,I2,I3);
                        stencilCoeff[grid].redim(numStencilCoeff,I1,I2,I3);
                        stencilCoeff[grid]=-1.; // this means the coefficients have not yet been set
                    }
                }        

            }
        }
    }
    RealArray *lapCoeff = modifiedEquationApproach==standardModifiedEquation ? NULL : dbase.get<RealArray*>("lapCoeff");
    RealArray *stencilCoeff = modifiedEquationApproach!=stencilModifiedEquation ? NULL : dbase.get<RealArray*>("stencilCoeff");

    real t=0.;
  // real dtSquared = SQR(dt);
  // real cSquared=c*c;
        
    
    if( !(plotOptions==noPlotting || plotOptions==plotAndWait || plotOptions==plotNoWait) )
    {
        printF("ERROR: invalid plotOptions=%d \n",plotOptions);
        OV_ABORT("ERROR");
    }
    GUIState *& runTimeDialog = dbase.get<GUIState*>("runTimeDialog");
    if( plotOptions != noPlotting )
    {
     // ---- Build the run-time dialog if plotting is on ----
        if( runTimeDialog==NULL )
        {
            buildRunTimeDialog();
        }
        GUIState & dialog = *runTimeDialog;
        ps.pushGUI(dialog);
    }

    const int maxNumberOfTimeSteps=1e10; 
  // For now we do not adjust dt when using implicit time-stepping:
  // ** TURN OFF ADJUST TIME STEP *wdh* Nov 23, 2023
    bool adjustTimeStep = FALSE; // timeSteppingMethod==explicitTimeStepping;  
    
    Real nextTimeToPlot;

  // *new* way Sept 28, 2025
    adjustTimeStepAndFrequencies( it, nextTimeToPlot );


    int i1,i2,i3;

  // const bool takeForwardInitialStep=true; // false; // true; // *new* way : July 26, 2021

    int step=-1;
    t=0.;

    const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    
    const int cur = 0; // current time level
    const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
    const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;

    realCompositeGridFunction & u1 = u[cur];     // current time 
    realCompositeGridFunction & u2 = u[prev];    // previous time


    if( solveHelmholtz )
    {

          printF("\n &&&&&&&& advance : it=%d  &&&&&&&&&&& \n\n",it);
          if( it<0 )
          {
            printF("CgWave::advance: solveHelmholtz but it=%d < 0 ?\n",it);
            OV_ABORT("ERROR");
          }

        if( initTimeIntegral ) 
        {
            initializeTimeIntegral( dt ); // *new* Nov 29, 2024 
            if( deflateWaveHoltz )        // *wdh* Nov 29, 2024
            { // initialize deflation and deflate forcing 
                initializeDeflation();
            }
        }
    // Augmented Krylov (AGMRES) does not deflate: it only calls advance with it==0 to compute the RHS (zero initial condition)
    //  and the eigenvectors need not be orthogonal. *wdh* Dec 9, 2026
        const int & useAugmentedGmres = dbase.get<int>("useAugmentedGmres"); 
        if( it==0 && deflateWaveHoltz && (deflateForcing || true) && useAugmentedGmres==0 )
        {
      // deflate initial condition 
            int deflateOption=2;     // deflate solution even if deflateForcing=1
            deflateSolution( deflateOption );
            if( false )
            {
                  realCompositeGridFunction & v = dbase.get<realCompositeGridFunction>("v"); 
                  psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,false);
                  psp.set(GI_TOP_LABEL,"advance: deflated initial condition");
                  ps.erase();
                  PlotIt::contour(ps,v,psp);     
                  psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,true);      
            }
        }
    }

  // u1=0.;
  // u2=0.;
  // u[next]=0.; // initialize so there are valid values in all ghost (for WaveHoltz PETSc solver)

  // -------------------------------------------------------------
  // -------------- Initial Conditions : u1 = u(t=0) -------------
  // -------------------------------------------------------------
        if( !solveHelmholtz )
        {
            getInitialConditions( cur,t );
            if( debug & 16 )
            {
                fprintf(debugFile,"AFTER getInitialConditions, BEFORE applyBoundaryConditions\n");
                getErrors( u[cur], t, cur );
            }    
            if( true )
            { 
        // apply BC's at initial time *wdh* Nov 26, 2022
        // Include CPU with initialization ( to include LCBC init cost )
                if( true || debug & 1 )
                    printF("\n *** advance: After getInitialConditions: applyExplicitBoundaryConditions\n\n");
                Real cpuBC = getCPU();
                bool applyExplicitBoundaryConditions=true;
        // applyBoundaryConditions( u1,u1, t, applyExplicitBoundaryConditions );  
                applyBoundaryConditions( cur,t, u[cur],u[cur], applyExplicitBoundaryConditions );  
                cpuBC = getCPU()-cpuBC;
                timing(timeForInitializeBCs)      += cpuBC;  // add to initBC cpu
                timing(timeForBoundaryConditions) -= cpuBC;  // remove from BC cpu
            }
            if( debug & 4 || debug & 16 )
            {
                printf("\n *** AFTER getInitialConditions, AFTER applyBoundaryConditions write to debug file\n\n");
                fprintf(debugFile,"AFTER getInitialConditions, AFTER applyBoundaryConditions\n");
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    ::display(u[cur][grid],sPrintF("Initial conditions: grid=%d t   =%9.3e",grid,t),debugFile,"%11.3e ");
                }
                fprintf(debugFile,"AFTER getInitialConditions, AFTER applyBoundaryConditions\n");
                getErrors( u[cur], t, cur );
            }    
        }
        else
        {
      // ---- WaveHoltz: initial condition is provided in v: ----
            realCompositeGridFunction & v = dbase.get<realCompositeGridFunction>("v");
            if( computeEigenmodes )
            {
        // *wdh* March 22, 2023
        // Appy BC's to v -- important when we use Slepc ??
                bool applyExplicitBoundaryConditions=true;
                applyBoundaryConditions( cur, t, v,v, applyExplicitBoundaryConditions );  // **TRY THIS** -- not sure it is needed??
            }
      // u1=v;
      // ---- u1 : sum of solutions for each frequency ----
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                OV_GET_SERIAL_ARRAY(real,v[grid],vLocal);
                OV_GET_SERIAL_ARRAY(real,u1[grid],u1Local);
                getIndex(cg[grid].dimension(),I1,I2,I3);
                const int includeParallelGhost=1;
                bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost);
                if( ok ) 
                {
                    u1Local(I1,I2,I3) = vLocal(I1,I2,I3,0);
                    for( int freq=1; freq<numberOfFrequencies; freq++ )
                        u1Local(I1,I2,I3) += vLocal(I1,I2,I3,freq);
                }
            }  
      // ---- WaveHoltz with dispersive (GDM) materials: P_m(0) = Re(Phat_m) from the full-state iterate *new* Dec 5, 2026 ----
      //   v = [ ur, ui, p_{1,r}, p_{1,i}, ... ];  D0t P_m(0) (from p_{m,i}) is assigned in takeFirstStepHelmholtz
            if( dbase.get<int>("numWaveHoltzPolarizationVectors")>0 )
            {
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    const int numberOfPolarizationVectors = getNumberOfPolarizationVectors( grid );
                    if( numberOfPolarizationVectors==0 ) continue;
                    realMappedGridFunction & pCur = getDispersionModelMappedGridFunction( grid,cur );
                    OV_GET_SERIAL_ARRAY(real,v[grid],vLocal);
                    OV_GET_SERIAL_ARRAY(real,pCur,pLocal);
                    getIndex(cg[grid].dimension(),I1,I2,I3);
                    const int includeParallelGhost=1;
                    bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost);
                    if( ok )
                    {
                        for( int m=0; m<numberOfPolarizationVectors; m++ )
                            pLocal(I1,I2,I3,m) = vLocal(I1,I2,I3,2+2*m);
                    }
                }
            }
      // if( TRUE )
      //   u1.display("u1 : initial conditions","%5.2f ");
            if( !filterTimeDerivative ) // Oct 2, 2024
            {
        // We cannot do this with radiation BCs since they use previous solutions
                bool applyExplicitBoundaryConditions=true;
                applyBoundaryConditions( cur, t, u1, u1, applyExplicitBoundaryConditions );  // *wdh* Mar 6, 2020 -- try this 
            }
            if( computeEigenmodes )
            {
        // --- forcing for computing eigenmodes ----
        //   force = v * cos(omega t) 
                const Real & eigenVectorForcingFactor = dbase.get<Real>("eigenVectorForcingFactor");
        // printF("\n ++++ CgWave::advance: Set forcing to v for computing eigenmodes eigenVectorForcingFactor=%g+++++\n\n",
        //      eigenVectorForcingFactor);
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    OV_GET_SERIAL_ARRAY(real,v[grid],vLocal);
                    OV_GET_SERIAL_ARRAY(real,f[grid],fLocal);
                    getIndex(cg[grid].dimension(),I1,I2,I3);
                    bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3);
                    if( ok )
                    {
            // in waveHoltz.m we scale this to zero as we converge
                        for( int freq=1; freq<numberOfFrequencies; freq++ )
                            fLocal(I1,I2,I3,freq) = eigenVectorForcingFactor*vLocal(I1,I2,I3,freq);   
                    }  
                }  
            }
        }

    bool plotInitialConditions=false;
    if( plotInitialConditions )
    {
        Real cpua=getCPU();
        for( int i=0; i<1; i++ )
        {    
            if( debug & 1 )
                printF("Plot initial conditions\n");
        // if( (i % plotSteps) == 0 || (t >tFinal-.5*dt) )  // plot solution every 'plotSteps' steps
                if( i==0 || (t >nextTimeToPlot-.5*dt) || (i % plotFrequency)==0 )  // plot solution every 'plotSteps' steps
                {
           // ---- plot first step and last step and every plotSteps ---
                    if( debug & 4 )
                        printF("it=%d: completed step %i, t=%8.2e, nextTimeToPlot=%9.3e\n",it,i,t,nextTimeToPlot);
          // getErrors( u2, t-dt );
          // ** fix this: 
          // estimated number of time steps: (for output)
                    int numberOfTimeSteps=int( tFinal/dt+.5);
          // -- output with a nice format ---
          // sPrintF(buff,"%%4i: %%%is   ([%%2i:%%5i],[%%2i:%%5i],[%%2i:%%5i])  %%12g   %%8.2e %%8.2e    %%s\n",maxNameLength);
                    const Real cpuTime = getCPU()- cpua;
                    const int numDigits = ceil( log10(numberOfTimeSteps+1) );
                    char myFormat[180];
                    aString upwindChar="";
                    if( upwind ) upwindChar="u";
                    if( computeErrors && !solveHelmholtz )
                    {
                        real maxErr = getErrors( u[cur], t, cur );
                        sPrintF(myFormat,"cgWave:FD%i%i%s t=%%9.3e (%%%ii steps) dt=%%9.3e maxErr=%%9.2e, ||u||=%%9.2e, cpu=%%9.2e(s) np=%%d\n",orderOfAccuracyInTime,orderOfAccuracy,(const char*)upwindChar,numDigits);
                        printF(myFormat,t,step,dt,maxErr,solutionNorm,cpuTime,np);
                    }
                    else
                    {
            // compute the solution norm
                        solutionNorm = maxNorm(u[cur]);
                        sPrintF(myFormat,"cgWave:FD%i%i%s t=%%9.3e (%%%ii steps) dt=%%9.3e ||u||=%%9.2e, cpu=%%9.2e(s) np=%%d\n",orderOfAccuracyInTime,orderOfAccuracy,(const char*)upwindChar,numDigits);
                        printF(myFormat,t,step,dt,solutionNorm,cpuTime,np);
                    }
          // output results (e.g. print errors to the check file)
          // Optionally save results to a show file
                    saveShow( current,t,dt );
          // int current = step % 2;      // ********* FIX ME
          // ------ plot the solution -----
                    int finished = plot(current, t, dt );
                    if( finished ) break;
                    if( t >tFinal-.5*dt )
                    {
            // we are done (unless tFinal is increased in the next call to plot). plot solution at final time
                        if( interactiveMode==1 && plotOptions!=noPlotting )
                            plotOptions=plotNoWait; 
                        plot(current, t, dt );
                        if( t >tFinal-.5*dt ) // tFinal may have been increased, so check again
                        { 
                            finished=true;
                            break;
                        }
                    }
                    if( t >nextTimeToPlot-.5*dt )
                    {
             // --- Recompute nextTimeToPlot and dt ----
                        const Real prevTimeToPlot=nextTimeToPlot; 
                        nextTimeToPlot    = min(nextTimeToPlot+tPlot,tFinal);
                        Real timeInterval = nextTimeToPlot-prevTimeToPlot;
                        int numPlotSteps  = ceil( timeInterval/dtMax ); 
                        if( adjustTimeStep )
                        {
                            dt = timeInterval/numPlotSteps;
                            printF("\n ++++++++ WARNING: Adjust the time step at t=%10.3e +++++++++++\n",t);
                        }
                        if( debug & 4 ) 
                        {
                            printF("CgWave:advance: nextTimeToPlot=%9.3e, numPlotSteps=%d, new dt=%9.3e (dtMax=%9.3e) ratio=%5.3f\n",
                                    nextTimeToPlot,numPlotSteps, dt,dtMax,dt/dtMax);
                        }
                    }
                }
        }
    }

  // --------------------------------------------
  // --------------- FIRST STEP -----------------  
  // --------------------------------------------
    if( forcingOption==helmholtzForcing )  
    {
        takeFirstStep( cur, t ); 
    }
    else
    {
        if( !useKnownSolutionForFirstStep 
        // *wdh* Dec 23, 2023 && ( timeSteppingMethod==explicitTimeStepping || takeImplicitFirstStep )
                && orderOfAccuracy < 8 ) // do this for now 
        { 
            takeFirstStep( cur, t ); 
        }
        else
        { // Just get solution at t=dt from IC function
            if( debug>0 )
                printF("\n $$$$$$ CgWave:advance: Take First Step using KNOWN solution $$$$$$$$\n\n");   

            getInitialConditions( next,t+dt );
        }
    }


    if( computeTimeIntegral )
    {
    // When solving the Helmholtz problem with CgWaveHoltz we need to evaluate an integral 
    //      v  = (1/(2*T)* Int_0^T [  ( cos(omega*t)-.25)*u(x,t) dt ] 
        updateTimeIntegral( 0, firstStep, t, dt, u[cur], cur );
    }


    
    Real cpua=getCPU();

  
    if( false && deflateForcing )
    {
          realCompositeGridFunction & f = dbase.get<realCompositeGridFunction>("f");      
          GenericGraphicsInterface & ps = gi;
          PlotStuffParameters & psp =  dbase.get<PlotStuffParameters>("psp");

          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,false);
          psp.set(GI_TOP_LABEL,"ADVANCE: deflated forcing");
          ps.erase();
          PlotIt::contour(ps,f,psp);     
          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,true);
    }

    bool takeAnExtraStep=false;
    if( solveHelmholtz && filterTimeDerivative && filterD0t )
    {
    // -- if we filter D0t U^n then we need to take an extra step;
        takeAnExtraStep=true;
        printF("&&&&& ADD AN EXTRA STEP: tFinal=%9.3e --> tFinal=%9.3e\n\n",tFinal,tFinal+dt);
        tFinal=tFinal+dt; // *** CHECK ME : DOES THIS BREAK SOMETHING ???
    }

  // =======================================================
  // ================== TIME STEPS =========================
  // =======================================================
    for( int i=0; i<=maxNumberOfTimeSteps; i++ )                    // take some time steps
    {
        step++;

        if( debug >4 )
            printF("\n @@@@ advance: step=%d takeImplicitFirstStep=%d @@@@@\n",step,(int)takeImplicitFirstStep);

        const int cur = (step +numberOfTimeLevelsStored) % numberOfTimeLevelsStored; // current time level
        const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
        const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;

        current = cur; 

    // --- NOTE: LOOP ENDS INSIDE THIS NEXT MACRO WHEN t=tFinal of user CHOOSES finish -----
      // if( (i % plotSteps) == 0 || (t >tFinal-.5*dt) )  // plot solution every 'plotSteps' steps
            if( i==0 || (t >nextTimeToPlot-.5*dt) || (i % plotFrequency)==0 )  // plot solution every 'plotSteps' steps
            {
         // ---- plot first step and last step and every plotSteps ---
                if( debug & 4 )
                    printF("it=%d: completed step %i, t=%8.2e, nextTimeToPlot=%9.3e\n",it,i,t,nextTimeToPlot);
        // getErrors( u2, t-dt );
        // ** fix this: 
        // estimated number of time steps: (for output)
                int numberOfTimeSteps=int( tFinal/dt+.5);
        // -- output with a nice format ---
        // sPrintF(buff,"%%4i: %%%is   ([%%2i:%%5i],[%%2i:%%5i],[%%2i:%%5i])  %%12g   %%8.2e %%8.2e    %%s\n",maxNameLength);
                const Real cpuTime = getCPU()- cpua;
                const int numDigits = ceil( log10(numberOfTimeSteps+1) );
                char myFormat[180];
                aString upwindChar="";
                if( upwind ) upwindChar="u";
                if( computeErrors && !solveHelmholtz )
                {
                    real maxErr = getErrors( u[cur], t, cur );
                    sPrintF(myFormat,"cgWave:FD%i%i%s t=%%9.3e (%%%ii steps) dt=%%9.3e maxErr=%%9.2e, ||u||=%%9.2e, cpu=%%9.2e(s) np=%%d\n",orderOfAccuracyInTime,orderOfAccuracy,(const char*)upwindChar,numDigits);
                    printF(myFormat,t,step,dt,maxErr,solutionNorm,cpuTime,np);
                }
                else
                {
          // compute the solution norm
                    solutionNorm = maxNorm(u[cur]);
                    sPrintF(myFormat,"cgWave:FD%i%i%s t=%%9.3e (%%%ii steps) dt=%%9.3e ||u||=%%9.2e, cpu=%%9.2e(s) np=%%d\n",orderOfAccuracyInTime,orderOfAccuracy,(const char*)upwindChar,numDigits);
                    printF(myFormat,t,step,dt,solutionNorm,cpuTime,np);
                }
        // output results (e.g. print errors to the check file)
                    outputResults( cur, t );
        // Optionally save results to a show file
                saveShow( current,t,dt );
        // int current = step % 2;      // ********* FIX ME
        // ------ plot the solution -----
                int finished = plot(current, t, dt );
                if( finished ) break;
                if( t >tFinal-.5*dt )
                {
          // we are done (unless tFinal is increased in the next call to plot). plot solution at final time
                    if( interactiveMode==1 && plotOptions!=noPlotting )
                        plotOptions=plotNoWait; 
                    plot(current, t, dt );
                    if( t >tFinal-.5*dt ) // tFinal may have been increased, so check again
                    { 
                        finished=true;
                        break;
                    }
                }
                if( t >nextTimeToPlot-.5*dt )
                {
           // --- Recompute nextTimeToPlot and dt ----
                    const Real prevTimeToPlot=nextTimeToPlot; 
                    nextTimeToPlot    = min(nextTimeToPlot+tPlot,tFinal);
                    Real timeInterval = nextTimeToPlot-prevTimeToPlot;
                    int numPlotSteps  = ceil( timeInterval/dtMax ); 
                    if( adjustTimeStep )
                    {
                        dt = timeInterval/numPlotSteps;
                        printF("\n ++++++++ WARNING: Adjust the time step at t=%10.3e +++++++++++\n",t);
                    }
                    if( debug & 4 ) 
                    {
                        printF("CgWave:advance: nextTimeToPlot=%9.3e, numPlotSteps=%d, new dt=%9.3e (dtMax=%9.3e) ratio=%5.3f\n",
                                nextTimeToPlot,numPlotSteps, dt,dtMax,dt/dtMax);
                    }
                }
            }

    // vOld : current guess for Helmholtz solution 
        realCompositeGridFunction & vOld = solveHelmholtz ?  dbase.get<realCompositeGridFunction>("vOld") : u[prev];

        if( step==0 && !takeImplicitFirstStep )
        {
      // --- first step has already been taken ----
              t+=dt;
              if( debug & 2 )
                  printF("Skip first step since set to exact, or used time-periodic, or used Taylor series method.\n");
        }
        else
        { 

      // ----------------------------------------------
      // ---------------- take a time-step ------------
      // ----------------------------------------------
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                if( debug & 4 ) printF("Advance grid %i, step=%i, ...\n",grid,step);
                        

                if( step==0 && takeImplicitFirstStep && !gridIsImplicit(grid) )
                {  // skip explicit grids, since these have been assigned in takeFirstStep
                      continue;
                }

                MappedGrid & mg = cg[grid];
                const int domain = cg.domainNumber(grid);
                const Real & c = cd(domain);
                
                if( debug & 16 )
                {
                    ::display(u[prev][grid],sPrintF("BEFORE: u=prev grid=%d t-dt=%9.3e",grid,t-dt),debugFile,"%11.3e ");
                    ::display(u[cur ][grid],sPrintF("BEFORE: u=Cur  grid=%d t   =%9.3e",grid,t),debugFile,"%11.3e ");
                }
    
              const int useUpwindDissipation = upwind;  

              int useImplicitUpwindDissipation=false;
              if( gridIsImplicit(grid) && upwind && implicitUpwind )
                  useImplicitUpwindDissipation=true;
    

        // -- optimized advance ---
                OV_GET_SERIAL_ARRAY(real,u[prev][grid],umLocal);
                OV_GET_SERIAL_ARRAY(real,u[cur ][grid],uLocal);
                OV_GET_SERIAL_ARRAY(real,u[next][grid],unLocal);
                OV_GET_SERIAL_ARRAY_CONDITIONAL(real,vOld[grid],vOldLocal,solveHelmholtz);
    
                if( debug & 4 )
                {
                    printF("advance: UPDATE SOLUTION: step=%d, t=%9.3e using [prev,cur,nex]=[%d,%d,%d]\n",step,t,prev,cur,next);
                }      
    
                int option = 0;    // 0=advance, 1=add dissipation
    
        // =================== TAKE A STEP ==========================
                    real cpuOpt=getCPU();
                    const int orderOfAccuracyInSpace=orderOfAccuracy;
                    const int & orderOfAccuracyInTime = dbase.get<int>("orderOfAccuracyInTime");
          // ** FIX ME **
                    int numberOfForcingFunctions=1;
                    int fCurrent=0;
                    real sosupParameter=1.;
                    Real upwindDissipationCoefficient = getUpwindDissipationCoefficient( grid ); 
                    OGFunction *tz = dbase.get<OGFunction*>("tz");
                    const bool isRectangular = mg.isRectangular();
                    int gridType = isRectangular? 0 : 1;
                    if( computeEigenmodes )  // *wdh* March 28, 2023
                        addForcing=0;
                    const bool takeFirstStepImplicit = step==0 && timeSteppingMethod==implicitTimeStepping &&  takeImplicitFirstStep; 
                    int dispersionModelThisGrid=dispersionModel;
                    if( dispersionModel!=noDispersion )
                    {
            // --- check if this grid has dispersion ---
                        const int domain = cg.domainNumber(grid);
                        const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);  
                        dispersionModelThisGrid = dmp.isDispersiveMaterial();  
                    }
          // printF("advance: preComputeUpwindUt=%d\n",preComputeUpwindUt); 
                    int ipar[]={option,                          // ipar[ 0]
                                            grid,                            // ipar[ 1]
                                            gridType,                        // ipar[ 2]
                                            orderOfAccuracyInSpace,          // ipar[ 3]
                                            orderOfAccuracyInTime,           // ipar[ 4]
                                            (int)addForcing,                 // ipar[ 5]
                                            (int)forcingOption,              // ipar[ 6]
                                            numberOfForcingFunctions,        // ipar[ 7]
                                            fCurrent,                        // ipar[ 8] 
                                            debug,                           // ipar[ 9]
                                            gridIsImplicit(grid),            // ipar[10]
                                            useUpwindDissipation,            // ipar[11]
                                            useImplicitUpwindDissipation,    // ipar[12]
                                            preComputeUpwindUt,              // ipar[13]
                                            numberOfFrequencies,             // ipar[14]
                                            adjustOmega,                     // ipar[1]
                                            solveHelmholtz,                  // ipar[16]
                                            adjustHelmholtzForUpwinding,     // ipar[17]
                                            modifiedEquationApproach,        // ipar[18]
                                            takeFirstStepImplicit,           // ipar[19]
                                            superGrid(grid),                 // ipar[20]
                                            filterTimeDerivative,            // ipar[21]
                                            dispersionModelThisGrid          // ipar[22]
                                                                    };  //
                    real dx[3]={1.,1.,1.};
                    if( isRectangular )
                        mg.getDeltaX(dx);
                    DataBase *pdb = &dbase;
          // damping coefficient for this grid: the scalar damp holds the max over domains (and may have been adjusted for WaveHoltz)
                    const RealArray & dampdA = dbase.get<RealArray>("dampd");
                    const RealArray & betawA = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
                    const Real & dampA       = dbase.get<Real>("damp");
                    const Real dampMaxA = max(dampdA);
                    const Real dampGrid = dampMaxA>0. ? dampA*dampdA(domain)/dampMaxA : dampA;
                    real rpar[30];
                    rpar[ 0]=c;
                    rpar[ 1]=dt;
                    rpar[ 2]=dx[0];
                    rpar[ 3]=dx[1];
                    rpar[ 4]=dx[2];
                    rpar[ 5]=mg.gridSpacing(0);
                    rpar[ 6]=mg.gridSpacing(1);
                    rpar[ 7]=mg.gridSpacing(2);
                    rpar[ 8]=t;
                    rpar[ 9]= (real &)tz;  // twilight zone pointer
                    rpar[10]=sosupParameter;
                    rpar[11]=dbase.get<real>("omega");
                    rpar[12]=bImp(0);
                    rpar[13]=bImp(1);
                    rpar[14]=bImp(2);
                    rpar[15]=bImp(3);
                    rpar[16]=gridCFL(grid)*dt;                 // gridCFL(grid) hold "c/dx"
                    rpar[17]=upwindDissipationCoefficient;
                    rpar[18]=viFactor;
                    rpar[19]=betawA(domain);  // coefficient of the linear term  *new* Dec 9, 2026
                    rpar[20]=dampGrid;                              // damping coefficient for this grid
                    intArray & mask = mg.mask();
                    OV_GET_SERIAL_ARRAY(int,mask,maskLocal);
                    int *maskptr = maskLocal.getDataPointer(); 
                    getIndex(mg.gridIndexRange(),I1,I2,I3);
                    bool ok=ParallelUtility::getLocalArrayBounds(mask,maskLocal,I1,I2,I3);
                    if( ok )
                    {
                        real *umptr = umLocal.getDataPointer();
                        real *uptr  = uLocal.getDataPointer();
                        real *unptr = unLocal.getDataPointer();
                        real *vptr = umptr;  // This may be OK for dissipation stage
            // We may need v for upwinding or 4th-order curvilinear to hold Lap_2h(u) 
                        if( adjustOmega && solveHelmholtz )
                        { // In this case we pre-compute uDot for upwinding so that we can add a correction
              // to the Helmholtz scheme to remove the effect of the upwinding
                            preComputeUpwindUt=1; 
                        }
                        RealArray uDot; 
                        if( ( option==1 && preComputeUpwindUt ) || 
                                ( orderOfAccuracy==4 && (!isRectangular || superGrid(grid) ) ) )
                        {
              // v is used to hold uLap for fourth-order curvilinear
                            if( orderOfAccuracy==4 && orderOfAccuracyInTime==4 )
                            {
                // For orderInTime==4 we also need umLap
                // Index D1,D2,D3;
                // getIndex(mg.dimension(),D1,D2,D3);  // ** BROKEN IN PARALLEL  FIX ME ***********************************
                // uDot.redim(D1,D2,D3,2);
                                uDot.redim(uLocal.dimension(0),uLocal.dimension(1),uLocal.dimension(2),2); 
                            }
                            else
                                uDot.redim(uLocal);
                            vptr = uDot.getDataPointer();  // do this for now 
                        }
                        real *fptr  = umptr;  // use this if there is no forcing 
                        if( forcingOption != noForcing )
                        {
                            OV_GET_SERIAL_ARRAY(real,f[grid],fLocal);
                            fptr  = fLocal.getDataPointer();
              // if( true )
              //   ::display(fLocal,"advance: fLocal","%6.2f");
                        }
            // real *faptr  = fptr;   // do this for now 
                        real *rxptr;
                        if( isRectangular )
                        {
                            rxptr=uptr;
                        }
                        else
                        {
              // mg.update( MappedGrid::THEinverseVertexDerivative );
                            OV_GET_SERIAL_ARRAY(real,mg.inverseVertexDerivative(),rxLocal);
                            rxptr = rxLocal.getDataPointer();
                            if( superGrid(grid) && option==1 )
                            {
                // -- SuperGrid changes the metrics but upwinding uses the original metrics: 
                                RealArray *& rxOriginal = dbase.get<RealArray*>("rxOriginal");
                                rxptr = rxOriginal[grid].getDataPointer();
                            }
                        }
                        real *xyptr = uptr;
                        const bool centerNeeded = forcingOption == twilightZoneForcing; // **** IS THIS TRUE ?
                        if( centerNeeded )
                        {
              // Pass the xy array for twilight-zone 
                            mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter );
                            OV_GET_SERIAL_ARRAY(real,mg.center(),xLocal);
                            xyptr = xLocal.getDataPointer();
                        }
                        real *vhptr = vptr;
                        if( solveHelmholtz )
                        { // --- Pointer to current Helmholtz solution : used for correcting upwind ----
                            if( adjustHelmholtzForUpwinding ) // new Dec 9, 2025
                            {
                                OV_GET_SERIAL_ARRAY(real,vh[grid],vhLocal);
                                vhptr = vhLocal.getDataPointer();
                            }
              // vhptr = vOldLocal.getDataPointer();  // old Dec 9, 2025
                        }
                        real *lapCoeffptr= vptr;
                        if( modifiedEquationApproach!=standardModifiedEquation && !isRectangular )
                        {
                            assert( lapCoeff !=NULL );
                            lapCoeffptr = lapCoeff[grid].getDataPointer();
                        }
                        real *stencilCoeffptr= vptr;
                        if( modifiedEquationApproach==stencilModifiedEquation && !isRectangular )
                        {
                            assert( stencilCoeff !=NULL );
                            stencilCoeffptr = stencilCoeff[grid].getDataPointer();
                        }
            // polarization vectors 
                        Real *pmptr,*pptr,*pnptr;
                        if( dispersionModel==noDispersion )
                        {
                            pmptr=umptr;  pptr =uptr; pnptr=unptr;
                        }
                        else
                        {
              // --- Lookup info for the dispersion model ---
                            const int domain = cg.domainNumber(grid);
                            const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
                            const int numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;      
                            if( numberOfPolarizationVectors>0 )
                            {
                // --- Get grid functions for the dispersive model ----
                                realMappedGridFunction & pNext= getDispersionModelMappedGridFunction( grid,next );
                                realMappedGridFunction & pCur = getDispersionModelMappedGridFunction( grid,cur  );
                                realMappedGridFunction & pPrev= getDispersionModelMappedGridFunction( grid,prev );
                                OV_GET_SERIAL_ARRAY(real,pNext,pnLocal);
                                OV_GET_SERIAL_ARRAY(real, pCur,pLocal);
                                OV_GET_SERIAL_ARRAY(real,pPrev,pmLocal);
                                pnptr=pnLocal.getDataPointer();
                                pptr = pLocal.getDataPointer();
                                pmptr=pmLocal.getDataPointer();
                  // ::display(pLocal,"pLocal");
                            }      
                        }
                        real temp; 
                        real *petaxSuperGrid=&temp, *petaySuperGrid=&temp, *petazSuperGrid=&temp;
                        if( superGrid(grid) )
                        {
              // useAbsorbingLayer(axis,grid) = true or false if we use an absorbing layer for this axis and grid 
                            IntegerArray & useAbsorbingLayer = dbase.get<IntegerArray>("useAbsorbingLayer");
                            RealArray *& etaxSuperGrid = dbase.get<RealArray*>("etaxSuperGrid" );
                            RealArray *& etaySuperGrid = dbase.get<RealArray*>("etaySuperGrid" );
                            RealArray *& etazSuperGrid = dbase.get<RealArray*>("etazSuperGrid" );
                            if( useAbsorbingLayer(0,grid) )
                                petaxSuperGrid = etaxSuperGrid[grid].getDataPointer();
                            if( useAbsorbingLayer(1,grid) )
                                petaySuperGrid = etaySuperGrid[grid].getDataPointer();
                            if( mg.numberOfDimensions()>2 && useAbsorbingLayer(2,grid) )
                                petazSuperGrid = etazSuperGrid[grid].getDataPointer();
                        }
        // #defineMacro ARGLIST() nd,n1a,n1b,n2a,n2b,n3a,n3b,nd1a,nd1b,nd2a,nd2b,nd3a,nd3b,nd4a,nd4b,//                        mask,xy,rsxy,  um,u,un, f, stencilCoeff, v, vh, lapCoeff, //                        etax, etay, etaz, bc, frequencyArray, pdb, ipar, rpar, ierr
                        int ierr;
                        Real cyclesStart = ProcessorInfo::getCycles();
                        advWave(mg.numberOfDimensions(),
                                        I1.getBase(),I1.getBound(),I2.getBase(),I2.getBound(),I3.getBase(),I3.getBound(),
                                        uLocal.getBase(0),uLocal.getBound(0),
                                        uLocal.getBase(1),uLocal.getBound(1),
                                        uLocal.getBase(2),uLocal.getBound(2),
                                        uLocal.getBase(3),uLocal.getBound(3),
                                        *maskptr,*xyptr, *rxptr,  
                                        *umptr,*uptr,*unptr, *fptr,
                                        *stencilCoeffptr,    // stencil coeff
                                        *vptr,               // to hold uDot 
                                        *vhptr,              // Pointer to current Helmholtz solution
                                        *pmptr,*pptr,*pnptr, // polarization vectors 
                                        *lapCoeffptr, // coefficients in Laplacian for HA scheme are stored here
                                        *petaxSuperGrid, *petaySuperGrid, *petazSuperGrid,   // superGrid layer functions
                                        mg.boundaryCondition(0,0), frequencyArray(0), pdb, ipar[0], rpar[0],  ierr );
                        Real cycles = ProcessorInfo::getCycles() - cyclesStart;
                        if( false )
                        { // print cycles:
                            const IntegerArray & gid = mg.gridIndexRange();
                            Real numGridPoints = (gid(1,0)-gid(0,0)+1)*(gid(1,1)-gid(0,1)+1)*(gid(1,2)-gid(0,2)+1);
                            printF("advWave: grid=%d: numGridPoints=%9.3e, cycles/grid-point = %9.2e\n",grid,numGridPoints,cycles/numGridPoints);
                        }
                        if( false && option==0 )
                        {
                            ::display(uDot,"v=Lap2h(u)","%8.2e ");
                        }
                        if( false && grid==1 && option==1)
                        {
                            ::display(uDot,"uDot","%8.2e ");
                            ::display(umLocal,"umLocal","%8.2e ");
                            ::display(uLocal,"uLocal","%8.2e ");
                            ::display(unLocal,"unLocal","%8.2e ");
                        }
                    }
                    real cpu1=getCPU();
                    if( option==0 )
                    {
                        if( isRectangular )
                            timing(timeForAdvanceRectangularGrids) += cpu1-cpuOpt;
                        else
                            timing(timeForAdvanceCurvilinearGrids) += cpu1-cpuOpt;
                    }
                    else
                    {
                        timing(timeForDissipation) += cpu1-cpuOpt;
                    }
              
                if( false || ( timeSteppingMethod == explicitTimeStepping && debug & 16)  )
                {
                    ::display(u[next][grid],sPrintF("AFTER advOpt: uNext (before upwind) grid=%d t+dt=%9.3e",grid,t+dt),"%11.3e ");  // %%%%%%%%%%%%%%%%%%%%% TEMP 
                    ::display(u[next][grid],sPrintF("AFTER advOpt: uNext (before upwind) grid=%d t+dt=%9.3e",grid,t+dt),debugFile,"%11.3e ");
                }
    
                
            }  // end for grid
    
            if( timeSteppingMethod == implicitTimeStepping )
            {
        // boundary conditions for implicit time-stepping are added here:
                takeImplicitStep( t+dt );

        // dispersive (GDM) materials: P_m^{n+1} = gam_m U^{n+1} + R_m  *new* Dec 5, 2026
                updateImplicitPolarization( next, step==0 && takeImplicitFirstStep );

                if( debug & 4 )
                {
                    real maxErr = getErrors( u[next], t+dt, next );
                    printF("\n ++++ AFTER takeImplicitStep (before explicit BCs): t+dt=%9.3e, maxErr=%9.2e +++\n\n",t+dt,maxErr);
                }

                if( debug & 16 )
                {
                    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                        ::display(u[next][grid],sPrintF("AFTER takeImplicitStep (before explicit BCs): uNext grid=%d t+dt=%9.3e",grid,t+dt),debugFile,"%11.3e ");
                }

            }
    
            t+=dt;
    
            if( debug & 4 ) printf("...done advance, now interpolate...\n");
    
      // ----- apply boundary conditions ------
            if( true || (timeSteppingMethod != implicitTimeStepping) ) // ** TEST ********
            {
                if( debug & 1 && t <= 2.*dt )
                    printF("Call applyBoundaryConditions (and assignInterfaceBCs) : explicit BC's for step=%d, t(new)=%10.3e, dt=%10.3e\n",step,t,dt);

        // --- assign values on the material interfaces ---
        // With implicit time-stepping the interface conditions are part of the implicit system (fillInterfaceEquations)
        // so the explicit interface conditions are NOT applied (all grids next to an interface must be implicit).  *new* Dec 4, 2026
                const bool assignExplicitInterfaceConditions = timeSteppingMethod != implicitTimeStepping;
                bool assignInterfaceValues=1;
                bool assignInterfaceGhostValues=0;
                if( assignExplicitInterfaceConditions )
                    assignInterfaceBoundaryConditions( cur, t, dt, assignInterfaceValues,  assignInterfaceGhostValues );        

                bool applyExplicitBoundaryConditions=true;
        // printF(">>>>>>>>>>>>> CALL applyBoundaryConditions after implicit solve\n");
        // ::display(u[next][0],"u[next] before applyBC","%12.4e ");

                applyBoundaryConditions( next,t, u[next],u[cur], applyExplicitBoundaryConditions ); 

                if( debug & 16 )
                {
                    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                        ::display(u[next][grid],sPrintF("\n AFTER applyBC but before assignInterfaceBCs (ghost) uNext grid=%d t=%9.3e",grid,t),debugFile,"%11.3e ");
                }

        // ::display(u[next][0],"u[next] after applyBC","%12.4e ");
        // printF("<<<<<<<<<<<< DONE CALL applyBoundaryConditions after implicit solve\n");

        // --- assign material interface ghost values ---
                assignInterfaceValues=0;
                assignInterfaceGhostValues=1;
                if( assignExplicitInterfaceConditions )
                    assignInterfaceBoundaryConditions( cur, t, dt, assignInterfaceValues,  assignInterfaceGhostValues );
                else if( upwind && dbase.get<int>("gridHasMaterialInterfaces") )
                {
          // Implicit time-stepping with (explicit) upwind dissipation: the implicit system only assigns orderOfAccuracy/2
          // interface ghost lines; extrapolate the extra ghost line needed by the upwind stencil
          // (this is done in assignInterfaceBoundaryConditions for explicit time-stepping)  *new* Dec 4, 2026
                    BoundaryConditionParameters extrapParams;
                    extrapParams.ghostLineToAssign=orderOfAccuracy/2 + 1;
                    extrapParams.orderOfExtrapolation=orderOfAccuracy+1;
                    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                        u[next][grid].applyBoundaryCondition(0,BCTypes::extrapolate,interfaceBoundaryCondition,0.,t,extrapParams);
                }

            }




      // --------------------------------
      // ---- ADD upwind dissipation ----
      // --------------------------------
                const int useUpwindDissipation = upwind;  
                if( useUpwindDissipation )
                {
                    for( int upwindCorrectionStep=1; upwindCorrectionStep<=numUpwindCorrections; upwindCorrectionStep++ )
                    {
                        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                        {
                            MappedGrid & mg = cg[grid];
                            const int domain = cg.domainNumber(grid);
                            const Real & c = cd(domain);        
              // useUpwindDissipation : true if grid is implicit AND upwind dissipation in ON AND implicitUpwind=1
                            int useImplicitUpwindDissipation=false;
                            if( gridIsImplicit(grid) && upwind && implicitUpwind )
                                useImplicitUpwindDissipation=true;
                            if( useUpwindDissipation &&
                     !useImplicitUpwindDissipation &&           // implicit upwind dissipation is added with option=0 below
                                          ( (step % dissipationFrequency)==0 ) ||
                                          ( (step % dissipationFrequency)==1 ) )
                            {
                // ---- upwind dissipation ------
                                OV_GET_SERIAL_ARRAY(real,u[prev][grid],umLocal);
                                OV_GET_SERIAL_ARRAY(real,u[cur ][grid],uLocal);
                                OV_GET_SERIAL_ARRAY(real,u[next][grid],unLocal);
                // const int prev2= (cur-2+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
                // OV_GET_SERIAL_ARRAY(real,u[prev2][grid],umLocal);  // u(t-2*dt)
                // OV_GET_SERIAL_ARRAY(real,u[prev ][grid],uLocal);   // u(t-dt)
                // OV_GET_SERIAL_ARRAY(real,u[cur  ][grid],unLocal);  // u(t)
                                OV_GET_SERIAL_ARRAY_CONDITIONAL(real,vOld[grid],vOldLocal,solveHelmholtz);
                                if( debug & 4 )
                                {
                                    printF("advance: ADD UPWIND DISSIPATION: step=%d, upwindCorrectionStep=%d,t=%9.3e using [prev,cur,next]=[%d,%d,%d]\n",
                                        step,upwindCorrectionStep,t,prev,cur,next);
                                }
                                int option = 1;    // 0=advance, 1=add dissipation
                                    real cpuOpt=getCPU();
                                    const int orderOfAccuracyInSpace=orderOfAccuracy;
                                    const int & orderOfAccuracyInTime = dbase.get<int>("orderOfAccuracyInTime");
                  // ** FIX ME **
                                    int numberOfForcingFunctions=1;
                                    int fCurrent=0;
                                    real sosupParameter=1.;
                                    Real upwindDissipationCoefficient = getUpwindDissipationCoefficient( grid ); 
                                    OGFunction *tz = dbase.get<OGFunction*>("tz");
                                    const bool isRectangular = mg.isRectangular();
                                    int gridType = isRectangular? 0 : 1;
                                    if( computeEigenmodes )  // *wdh* March 28, 2023
                                        addForcing=0;
                                    const bool takeFirstStepImplicit = step==0 && timeSteppingMethod==implicitTimeStepping &&  takeImplicitFirstStep; 
                                    int dispersionModelThisGrid=dispersionModel;
                                    if( dispersionModel!=noDispersion )
                                    {
                    // --- check if this grid has dispersion ---
                                        const int domain = cg.domainNumber(grid);
                                        const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);  
                                        dispersionModelThisGrid = dmp.isDispersiveMaterial();  
                                    }
                  // printF("advance: preComputeUpwindUt=%d\n",preComputeUpwindUt); 
                                    int ipar[]={option,                          // ipar[ 0]
                                                            grid,                            // ipar[ 1]
                                                            gridType,                        // ipar[ 2]
                                                            orderOfAccuracyInSpace,          // ipar[ 3]
                                                            orderOfAccuracyInTime,           // ipar[ 4]
                                                            (int)addForcing,                 // ipar[ 5]
                                                            (int)forcingOption,              // ipar[ 6]
                                                            numberOfForcingFunctions,        // ipar[ 7]
                                                            fCurrent,                        // ipar[ 8] 
                                                            debug,                           // ipar[ 9]
                                                            gridIsImplicit(grid),            // ipar[10]
                                                            useUpwindDissipation,            // ipar[11]
                                                            useImplicitUpwindDissipation,    // ipar[12]
                                                            preComputeUpwindUt,              // ipar[13]
                                                            numberOfFrequencies,             // ipar[14]
                                                            adjustOmega,                     // ipar[1]
                                                            solveHelmholtz,                  // ipar[16]
                                                            adjustHelmholtzForUpwinding,     // ipar[17]
                                                            modifiedEquationApproach,        // ipar[18]
                                                            takeFirstStepImplicit,           // ipar[19]
                                                            superGrid(grid),                 // ipar[20]
                                                            filterTimeDerivative,            // ipar[21]
                                                            dispersionModelThisGrid          // ipar[22]
                                                                                    };  //
                                    real dx[3]={1.,1.,1.};
                                    if( isRectangular )
                                        mg.getDeltaX(dx);
                                    DataBase *pdb = &dbase;
                  // damping coefficient for this grid: the scalar damp holds the max over domains (and may have been adjusted for WaveHoltz)
                                    const RealArray & dampdA = dbase.get<RealArray>("dampd");
                                    const RealArray & betawA = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
                                    const Real & dampA       = dbase.get<Real>("damp");
                                    const Real dampMaxA = max(dampdA);
                                    const Real dampGrid = dampMaxA>0. ? dampA*dampdA(domain)/dampMaxA : dampA;
                                    real rpar[30];
                                    rpar[ 0]=c;
                                    rpar[ 1]=dt;
                                    rpar[ 2]=dx[0];
                                    rpar[ 3]=dx[1];
                                    rpar[ 4]=dx[2];
                                    rpar[ 5]=mg.gridSpacing(0);
                                    rpar[ 6]=mg.gridSpacing(1);
                                    rpar[ 7]=mg.gridSpacing(2);
                                    rpar[ 8]=t;
                                    rpar[ 9]= (real &)tz;  // twilight zone pointer
                                    rpar[10]=sosupParameter;
                                    rpar[11]=dbase.get<real>("omega");
                                    rpar[12]=bImp(0);
                                    rpar[13]=bImp(1);
                                    rpar[14]=bImp(2);
                                    rpar[15]=bImp(3);
                                    rpar[16]=gridCFL(grid)*dt;                 // gridCFL(grid) hold "c/dx"
                                    rpar[17]=upwindDissipationCoefficient;
                                    rpar[18]=viFactor;
                                    rpar[19]=betawA(domain);  // coefficient of the linear term  *new* Dec 9, 2026
                                    rpar[20]=dampGrid;                              // damping coefficient for this grid
                                    intArray & mask = mg.mask();
                                    OV_GET_SERIAL_ARRAY(int,mask,maskLocal);
                                    int *maskptr = maskLocal.getDataPointer(); 
                                    getIndex(mg.gridIndexRange(),I1,I2,I3);
                                    bool ok=ParallelUtility::getLocalArrayBounds(mask,maskLocal,I1,I2,I3);
                                    if( ok )
                                    {
                                        real *umptr = umLocal.getDataPointer();
                                        real *uptr  = uLocal.getDataPointer();
                                        real *unptr = unLocal.getDataPointer();
                                        real *vptr = umptr;  // This may be OK for dissipation stage
                    // We may need v for upwinding or 4th-order curvilinear to hold Lap_2h(u) 
                                        if( adjustOmega && solveHelmholtz )
                                        { // In this case we pre-compute uDot for upwinding so that we can add a correction
                      // to the Helmholtz scheme to remove the effect of the upwinding
                                            preComputeUpwindUt=1; 
                                        }
                                        RealArray uDot; 
                                        if( ( option==1 && preComputeUpwindUt ) || 
                                                ( orderOfAccuracy==4 && (!isRectangular || superGrid(grid) ) ) )
                                        {
                      // v is used to hold uLap for fourth-order curvilinear
                                            if( orderOfAccuracy==4 && orderOfAccuracyInTime==4 )
                                            {
                        // For orderInTime==4 we also need umLap
                        // Index D1,D2,D3;
                        // getIndex(mg.dimension(),D1,D2,D3);  // ** BROKEN IN PARALLEL  FIX ME ***********************************
                        // uDot.redim(D1,D2,D3,2);
                                                uDot.redim(uLocal.dimension(0),uLocal.dimension(1),uLocal.dimension(2),2); 
                                            }
                                            else
                                                uDot.redim(uLocal);
                                            vptr = uDot.getDataPointer();  // do this for now 
                                        }
                                        real *fptr  = umptr;  // use this if there is no forcing 
                                        if( forcingOption != noForcing )
                                        {
                                            OV_GET_SERIAL_ARRAY(real,f[grid],fLocal);
                                            fptr  = fLocal.getDataPointer();
                      // if( true )
                      //   ::display(fLocal,"advance: fLocal","%6.2f");
                                        }
                    // real *faptr  = fptr;   // do this for now 
                                        real *rxptr;
                                        if( isRectangular )
                                        {
                                            rxptr=uptr;
                                        }
                                        else
                                        {
                      // mg.update( MappedGrid::THEinverseVertexDerivative );
                                            OV_GET_SERIAL_ARRAY(real,mg.inverseVertexDerivative(),rxLocal);
                                            rxptr = rxLocal.getDataPointer();
                                            if( superGrid(grid) && option==1 )
                                            {
                        // -- SuperGrid changes the metrics but upwinding uses the original metrics: 
                                                RealArray *& rxOriginal = dbase.get<RealArray*>("rxOriginal");
                                                rxptr = rxOriginal[grid].getDataPointer();
                                            }
                                        }
                                        real *xyptr = uptr;
                                        const bool centerNeeded = forcingOption == twilightZoneForcing; // **** IS THIS TRUE ?
                                        if( centerNeeded )
                                        {
                      // Pass the xy array for twilight-zone 
                                            mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter );
                                            OV_GET_SERIAL_ARRAY(real,mg.center(),xLocal);
                                            xyptr = xLocal.getDataPointer();
                                        }
                                        real *vhptr = vptr;
                                        if( solveHelmholtz )
                                        { // --- Pointer to current Helmholtz solution : used for correcting upwind ----
                                            if( adjustHelmholtzForUpwinding ) // new Dec 9, 2025
                                            {
                                                OV_GET_SERIAL_ARRAY(real,vh[grid],vhLocal);
                                                vhptr = vhLocal.getDataPointer();
                                            }
                      // vhptr = vOldLocal.getDataPointer();  // old Dec 9, 2025
                                        }
                                        real *lapCoeffptr= vptr;
                                        if( modifiedEquationApproach!=standardModifiedEquation && !isRectangular )
                                        {
                                            assert( lapCoeff !=NULL );
                                            lapCoeffptr = lapCoeff[grid].getDataPointer();
                                        }
                                        real *stencilCoeffptr= vptr;
                                        if( modifiedEquationApproach==stencilModifiedEquation && !isRectangular )
                                        {
                                            assert( stencilCoeff !=NULL );
                                            stencilCoeffptr = stencilCoeff[grid].getDataPointer();
                                        }
                    // polarization vectors 
                                        Real *pmptr,*pptr,*pnptr;
                                        if( dispersionModel==noDispersion )
                                        {
                                            pmptr=umptr;  pptr =uptr; pnptr=unptr;
                                        }
                                        else
                                        {
                      // --- Lookup info for the dispersion model ---
                                            const int domain = cg.domainNumber(grid);
                                            const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
                                            const int numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;      
                                            if( numberOfPolarizationVectors>0 )
                                            {
                        // --- Get grid functions for the dispersive model ----
                                                realMappedGridFunction & pNext= getDispersionModelMappedGridFunction( grid,next );
                                                realMappedGridFunction & pCur = getDispersionModelMappedGridFunction( grid,cur  );
                                                realMappedGridFunction & pPrev= getDispersionModelMappedGridFunction( grid,prev );
                                                OV_GET_SERIAL_ARRAY(real,pNext,pnLocal);
                                                OV_GET_SERIAL_ARRAY(real, pCur,pLocal);
                                                OV_GET_SERIAL_ARRAY(real,pPrev,pmLocal);
                                                pnptr=pnLocal.getDataPointer();
                                                pptr = pLocal.getDataPointer();
                                                pmptr=pmLocal.getDataPointer();
                          // ::display(pLocal,"pLocal");
                                            }      
                                        }
                                        real temp; 
                                        real *petaxSuperGrid=&temp, *petaySuperGrid=&temp, *petazSuperGrid=&temp;
                                        if( superGrid(grid) )
                                        {
                      // useAbsorbingLayer(axis,grid) = true or false if we use an absorbing layer for this axis and grid 
                                            IntegerArray & useAbsorbingLayer = dbase.get<IntegerArray>("useAbsorbingLayer");
                                            RealArray *& etaxSuperGrid = dbase.get<RealArray*>("etaxSuperGrid" );
                                            RealArray *& etaySuperGrid = dbase.get<RealArray*>("etaySuperGrid" );
                                            RealArray *& etazSuperGrid = dbase.get<RealArray*>("etazSuperGrid" );
                                            if( useAbsorbingLayer(0,grid) )
                                                petaxSuperGrid = etaxSuperGrid[grid].getDataPointer();
                                            if( useAbsorbingLayer(1,grid) )
                                                petaySuperGrid = etaySuperGrid[grid].getDataPointer();
                                            if( mg.numberOfDimensions()>2 && useAbsorbingLayer(2,grid) )
                                                petazSuperGrid = etazSuperGrid[grid].getDataPointer();
                                        }
                // #defineMacro ARGLIST() nd,n1a,n1b,n2a,n2b,n3a,n3b,nd1a,nd1b,nd2a,nd2b,nd3a,nd3b,nd4a,nd4b,//                        mask,xy,rsxy,  um,u,un, f, stencilCoeff, v, vh, lapCoeff, //                        etax, etay, etaz, bc, frequencyArray, pdb, ipar, rpar, ierr
                                        int ierr;
                                        Real cyclesStart = ProcessorInfo::getCycles();
                                        advWave(mg.numberOfDimensions(),
                                                        I1.getBase(),I1.getBound(),I2.getBase(),I2.getBound(),I3.getBase(),I3.getBound(),
                                                        uLocal.getBase(0),uLocal.getBound(0),
                                                        uLocal.getBase(1),uLocal.getBound(1),
                                                        uLocal.getBase(2),uLocal.getBound(2),
                                                        uLocal.getBase(3),uLocal.getBound(3),
                                                        *maskptr,*xyptr, *rxptr,  
                                                        *umptr,*uptr,*unptr, *fptr,
                                                        *stencilCoeffptr,    // stencil coeff
                                                        *vptr,               // to hold uDot 
                                                        *vhptr,              // Pointer to current Helmholtz solution
                                                        *pmptr,*pptr,*pnptr, // polarization vectors 
                                                        *lapCoeffptr, // coefficients in Laplacian for HA scheme are stored here
                                                        *petaxSuperGrid, *petaySuperGrid, *petazSuperGrid,   // superGrid layer functions
                                                        mg.boundaryCondition(0,0), frequencyArray(0), pdb, ipar[0], rpar[0],  ierr );
                                        Real cycles = ProcessorInfo::getCycles() - cyclesStart;
                                        if( false )
                                        { // print cycles:
                                            const IntegerArray & gid = mg.gridIndexRange();
                                            Real numGridPoints = (gid(1,0)-gid(0,0)+1)*(gid(1,1)-gid(0,1)+1)*(gid(1,2)-gid(0,2)+1);
                                            printF("advWave: grid=%d: numGridPoints=%9.3e, cycles/grid-point = %9.2e\n",grid,numGridPoints,cycles/numGridPoints);
                                        }
                                        if( false && option==0 )
                                        {
                                            ::display(uDot,"v=Lap2h(u)","%8.2e ");
                                        }
                                        if( false && grid==1 && option==1)
                                        {
                                            ::display(uDot,"uDot","%8.2e ");
                                            ::display(umLocal,"umLocal","%8.2e ");
                                            ::display(uLocal,"uLocal","%8.2e ");
                                            ::display(unLocal,"unLocal","%8.2e ");
                                        }
                                    }
                                    real cpu1=getCPU();
                                    if( option==0 )
                                    {
                                        if( isRectangular )
                                            timing(timeForAdvanceRectangularGrids) += cpu1-cpuOpt;
                                        else
                                            timing(timeForAdvanceCurvilinearGrids) += cpu1-cpuOpt;
                                    }
                                    else
                                    {
                                        timing(timeForDissipation) += cpu1-cpuOpt;
                                    }
                            }
                        }  // end for grid 
                        bool applyExplicitBoundaryConditions=true;
                        applyBoundaryConditions( next,t, u[next],u[cur], applyExplicitBoundaryConditions );     
                    } // end for upwindCorrectionStep
                    if( false ) // ** TESTING : Nov 29, 2026 -- Is this needed?
                    {
             // --- assign material interface ghost values ---
                        int assignInterfaceValues=0;
                        int assignInterfaceGhostValues=1;
                        assignInterfaceBoundaryConditions( cur, t, dt, assignInterfaceValues,  assignInterfaceGhostValues );  
                    }  
                }

    
            if( debug & 16 ) 
            {
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    ::display(u[next][grid],sPrintF("after applyBC and upwind uNext grid=%d t=%12.6e",grid,t),"%10.3e ");
                    ::display(u[next][grid],sPrintF("after applyBC and upwind uNext grid=%d t=%12.6e",grid,t),debugFile,"%10.3e ");
                }
            }

          if( debug & 4 )
            printF("end time step=%d: t=%10.3e, dt=%10.3e\n",step,t,dt);      
    
        } // end take a time-step

        if( computeTimeIntegral )
        {
      // Integral in time -- trapezoidal rule
      // assert( i<=(numberOfTimeSteps-1) );
            
      // StepOptionEnum stepOption = i== (numberOfTimeSteps-1) ? lastStep : middleStep;
            StepOptionEnum stepOption = (t >tFinal-.5*dt) ? lastStep : middleStep;
      // printF(" computeTimeIntegral : t=%9.3e, stepOption=%d\n",t,stepOption);
            updateTimeIntegral( step+1, stepOption, t, dt, u[next], next );
        }
        
    } // end for i .. number of steps

    timing(timeForAdvance) += getCPU()- cpua;

    current = next; // curent solution

  // const Real tShift = takeAnExtraStep ? dt : 0;
    if( fabs(t-tFinal)/tFinal > dt*1e-3 )
    {
        printF("CgWave::advance:ERROR: done time-stepping but t is NOT equal to tFinal! Something is wrong.\n");
        printF("      t=%14.6e tFinal=%14.6e relative-diff=%9.3e\n",t,tFinal,(t-tFinal)/tFinal);
        OV_ABORT("FIX ME");
    }

    if( solveHelmholtz && adjustOmega )
    {
    // Reset adjusted omega and Tperiod

    // make this a function
        if( true )
        {
              resetFrequencyArrays();
        }
        else
        {
            omega   = omegaSave;
            Tperiod = TperiodSave;
            dt      = dtSave; 
            tFinal  = Tperiod; // reset too *wdh* Jul 25, 2021
            damp = dampSave;

            frequencyArray = frequencyArraySave;  // reset to original values 
            periodArray    = periodArraySave;     // reset to original values
        } 

        if( debug>2 )
        {
            printF("RESET periodArray\n");   
            for( int freq=0; freq<numberOfFrequencies; freq++ )
            {
                printF("freq=%d: periodArray=%12.4e\n",freq,periodArray(freq));
            } 
        }  
    // OV_ABORT("stop here for now");  
    }
    if( solveHelmholtz )
    {
    // correct eigenfunction for Eigenwave
  
        if( !computeEigenmodesWithSLEPc )
        {
            correctEigenfunction();
            
      // adjust frequency for EigenWave 
            adjustEigenWaveFrequency();  
        }  
    }   



    if( false && solveHelmholtz )
    {
    // --- Zero out unused points for Kyrlov solver -- *wdh* Jan 5, 2020
    // The Krylov solver will measure the residual at all grid points
    // We st used points to zero so the residual will always be zero there
    // Note: for upwinding we use some unused points; thus it is important
    //  that we apply the boundary conditions to the initial conditions to
    //  restore these values.
        printF("cgWave:INFO zero unused points at finish.\n");
        realCompositeGridFunction & v = dbase.get<realCompositeGridFunction>("v");
        Range all; 
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
            MappedGrid & mg = cg[grid];
            OV_GET_SERIAL_ARRAY(real,u[current][grid],uLocal);
            OV_GET_SERIAL_ARRAY(real,v[grid],vLocal);
            OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);

            getIndex(mg.dimension(),I1,I2,I3); 
            FOR_3D(i1,i2,i3,I1,I2,I3)
            {
                if( maskLocal(i1,i2,i3) ==0 )
                {
          // uLocal(i1,i2,i3,all)=0.; // is this needed?
          // vLocal(i1,i2,i3,all)=0.; 
                }    
            }  
        }

    }

  // total number of steps taken:
    int & numberOfStepsTaken = dbase.get<int>("numberOfStepsTaken");
    numberOfStepsTaken += step;

  // number of steps this solve
    int & numberOfStepsPerSolve = dbase.get<int>("numberOfStepsPerSolve");
    numberOfStepsPerSolve = step;

  // -- pop run time dialog 
    if( plotOptions != noPlotting )
        ps.popGUI();

    delete runTimeDialog;

    runTimeDialog=NULL;
    
    timing(totalTime) += getCPU()-time0;
            
    saveSequencesToShowFile(); // June 10, 2020

    if( !solveHelmholtz )
        printStatistics();
    
    return 0;
}



