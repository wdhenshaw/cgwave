// This file automatically generated from solveHelmholtzDirect.bC with bpp.
// ----Form and solve the Helmholtz equation using a direct or iterative solver ----

#include "CgWaveHoltz.h"
#include "CgWave.h"
// #include "Overture.h" 
// #include "MappedGridOperators.h"
#include "Oges.h"
#include "ParallelUtility.h"
#include "ParallelGridUtility.h"
#include "CompositeGridOperators.h"
#include "SparseRep.h"
#include "InterfaceInfo.h"

#include "PlotStuff.h"
#include "GL_GraphicsInterface.h"


#include "gridFunctionNorms.h"


#define ForBoundary(side,axis)   for( int axis=0; axis<cg.numberOfDimensions(); axis++ ) for( int side=0; side<=1; side++ )


// Use this for indexing into coefficient matrices representing systems of equations
#define CE(c,e) (stencilSize*((c)+numberOfComponentsForCoefficients*(e)))
#define M123(m1,m2,m3) (m1+halfWidth1+width*(m2+halfWidth2+width*(m3+halfWidth3)))
#define M123CE(m1,m2,m3,c,e) (M123(m1,m2,m3)+CE(c,e))


#define ForStencil(m1,m2,m3)   for( m3=-halfWidth3; m3<=halfWidth3; m3++) for( m2=-halfWidth2; m2<=halfWidth2; m2++) for( m1=-halfWidth1; m1<=halfWidth1; m1++) 

#define FOR_3D(i1,i2,i3,I1,I2,I3) int I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase();  int I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); for(i3=I3Base; i3<=I3Bound; i3++) for(i2=I2Base; i2<=I2Bound; i2++) for(i1=I1Base; i1<=I1Bound; i1++)

#define FOR_3(i1,i2,i3,I1,I2,I3) I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase();  I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); for(i3=I3Base; i3<=I3Bound; i3++) for(i2=I2Base; i2<=I2Bound; i2++) for(i1=I1Base; i1<=I1Bound; i1++)

// =======================================================================
// indexToEquation( n,i1,i2,i3 ) : defines the global index for each unknown in the system
//     n=component number (uc,vc,...) 
//    (i1,i2,i3) = grid point 
// =======================================================================
#define indexToEquation( n,i1,i2,i3 ) (n+1+ numberOfComponentsForCoefficients*(i1-equationNumberBase1+equationNumberLength1*(i2-equationNumberBase2+equationNumberLength2*(i3-equationNumberBase3))) + equationOffset)

// =======================================================================
// =======================================================================
#define setEquationNumber(m, ni,i1,i2,i3,  nj,j1,j2,j3 )equationNumberLocal(m,i1,i2,i3)=indexToEquation( nj,j1,j2,j3)

// =======================================================================
// =======================================================================
#define setClassify(n,i1,i2,i3, type) classifyLocal(i1,i2,i3,n)=type

// =======================================================================
//  Macro to zero out the matrix coefficients for equations e1,e1+1,..,e2
// =======================================================================
#define zeroMatrixCoefficients( coeff,e1,e2, i1,i2,i3 )for( int m=CE(0,e1); m<=CE(0,e2+1)-1; m++ ) coeffLocal(m,i1,i2,i3)=0.


// ==========================================================================
// Macro: fill the matrix with extrapolation for a given ghost=1,2,3,...
// ==========================================================================

// ==========================================================================
// Macro: fill the matrix with extrapolation formula
//
// Input: eq,uc : equation and component number 
// Input: i1g,i2g,i3g : point to extrapolate (unused point)
// Input: is1,is2,is3 : direction to extrpolate 
// 
// ==========================================================================


// ==========================================================================
// Macro: setup the variables needed to fill a sparse matrix on a mappedGrid
// ==========================================================================

// From advWave.bf90

// ! ===========================================================================================
// ! Macro: compute the coefficients in the sosup dissipation for curvilinear grids
// ! ===========================================================================================
// #beginMacro getSosupDissipationCoeff2d(upwindCoefficient)
//  do dir=0,1
//    ! diss-coeff ~= 1/(change in x along direction r(dir) )
//    ! Assuming a nearly orthogonal grid gives ||dx|| = || grad_x(r_i) || / dr_i 
//    upwindCoefficient(dir) = betaUpwind*uDotFactor*sqrt( rsxy(i1,i2,i3,dir,0)**2 + rsxy(i1,i2,i3,dir,1)**2 )/dr(dir) 
//  end do
// #endMacro

// #beginMacro getSosupDissipationCoeff3d(upwindCoefficient)
//  do dir=0,2
//    ! diss-coeff ~= 1/(change in x along direction r(dir) )
//    ! Assuming a nearly orthogonal grid gives ||dx|| = || grad_x(r_i) || / dr_i 
//    upwindCoefficient(dir) = betaUpwind*uDotFactor*sqrt( rsxy(i1,i2,i3,dir,0)**2 + rsxy(i1,i2,i3,dir,1)**2  + rsxy(i1,i2,i3,dir,2)**2 )/dr(dir) 
//  end do
//  ! write(*,'(" upwindCoefficient =",3(1pe10.2))') (upwindCoefficient(dir),dir=0,2)
// #endMacro



// ===============================================================
// Macro: setup OgesParmeters                                  
// ===============================================================


// ===============================================================
// Macro: fill the coefficients for upwindHelmholtz dissipation
//
// UpwindHelmholtz dissipation takes the form
//      w.tt = L w + beta * M w_t 
//          M =  -(h^2 D+D-)^2 
//  Setting
//      w = u exp( I*sigma*omega*t ) 
//      u = ur + I*ui 
// Gives
//     -omega^2 u = L u + I beta*sigma*omega M u 
// or 
//   -omega^2 ur = L ur  - beta*sigma*omega M ui
//   -omega^2 ui = L ui  + beta*sigma*omega M ur
//  
// ===============================================================

// =============================================================
// Macro: initialize the upwindHelmholtz coefficients
// =============================================================

// ============================================================================================
// ============================================================================================



// ============================================================================================
/// With superGrid there are two sets of metrics  
// ============================================================================================


// ============================================================================================
///   FILL the EM radiation boundary conditions
// ============================================================================================
// =================  END fill EM RBCs ========================


// ============================================================================================
///   FILL the Neumann BC for the complex equations
// ============================================================================================
// =================  END fill Complex Neumanns ========================

// ============================================================================================
/// \brief Form and solve the Helmholtz equation using a direct or iterative solver.
// ============================================================================================
int CgWaveHoltz::solveHelmholtzDirect( realCompositeGridFunction & u, realCompositeGridFunction & f  )
{
    int debug=1; 

    const real & omega                   = dbase.get<real>("omega");

    CgWave & cgWave                      = *dbase.get<CgWave*>("cgWave");

  // const Real & c                       = cgWave.dbase.get<real>("c");          // old way 
    const RealArray & rho                = cgWave.dbase.get<RealArray>("rho");   // density
    const RealArray & kappa              = cgWave.dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                 = cgWave.dbase.get<RealArray>("cd");    // speed of sound in the domain  

    const int & orderOfAccuracy          = cgWave.dbase.get<int>("orderOfAccuracy");
    const int & orderOfExtrapolation     = cgWave.dbase.get<int>("orderOfExtrapolation");
    const int & filterTimeDerivative     = cgWave.dbase.get<int>("filterTimeDerivative");
    const int & useSuperGrid             = cgWave.dbase.get<int>("useSuperGrid");
    const IntegerArray & superGrid       = cgWave.dbase.get<IntegerArray>("superGrid");
    const int & adjustPlotsForSuperGrid  = cgWave.dbase.get<int>("adjustPlotsForSuperGrid");
    const int & adjustErrorsForSuperGrid = cgWave.dbase.get<int>("adjustErrorsForSuperGrid");
    const int & solveForScatteredField   = cgWave.dbase.get<int>("solveForScatteredField");
    FILE *& pDebugFile                   = cgWave.dbase.get<FILE*>("pDebugFile");
    
    const Real & damp                    = cgWave.dbase.get<Real>("damp");
    const Real & dampSave                = cgWave.dbase.get<Real>("dampSave");
    const RealArray & betaw              = cgWave.dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
    const int & upwindHelmholtz          = cgWave.dbase.get<int>("upwindHelmholtz");  
    const CgWave::TimeSteppingMethodEnum & timeSteppingMethod = cgWave.dbase.get<CgWave::TimeSteppingMethodEnum>("timeSteppingMethod");

    const int & numberOfFrequencies      = dbase.get<int>("numberOfFrequencies");
    const RealArray & frequencyArray     = dbase.get<RealArray>("frequencyArray");

    const bool solveComplex = filterTimeDerivative; 

    int domain=0;
    const Real & c = cd(domain);
    const int & gridHasMaterialInterfaces = cgWave.dbase.get<int>("gridHasMaterialInterfaces");
    if( cg.numberOfDomains()>1 && !gridHasMaterialInterfaces )
    {
        printF("solveHelmholtzDirect:ERROR: multiple domains are only implemented with material interfaces.\n");
        OV_ABORT("finish me");
    }

    printF("\n =================== DIRECT SOLVE OF THE HELMHOLTZ EQUATION ==================\n");
    printF("   c=%.4g, numberOfFrequencies=%d, orderOfAccuracy=%d, solveComplex=%d, upwindHelmholtz=%d\n", 
                  c,numberOfFrequencies,orderOfAccuracy,(int)solveComplex,upwindHelmholtz);
    for( int freq=0; freq<numberOfFrequencies; freq++ )
    {
        printF(" freq(%d) = %.6g\n",freq,frequencyArray(freq));
    }
    if( damp!=0. )
        printF(" Damping is on: damp=%14.6e, dampSave=%14.6e\n",damp,dampSave);
    printF(" useSuperGrid=%d, superGrid[grid] = [",useSuperGrid);
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        printF("%i,",superGrid(grid));
    printF("]\n");
  // ::display(superGrid,"superGrid","%2i");
    printF(" =============================================================================\n");

  // ::display(frequencyArray,"frequencyArray");

    if( omega != frequencyArray(0) )
    {
        printF("solveHelmholtzDirect: ERROR omega=%g, != frequencyArray(0)=%g (TEMP SANITY CHECK -- FIX ME)\n",omega,frequencyArray(0));
        OV_ABORT("error"); 
    }


  // --- we save the number of iterations ---
    if( !dbase.has_key("helmholtzSolverIterations") )
        dbase.put<int>("helmholtzSolverIterations")=0;
    int & helmholtzSolverIterations =  dbase.get<int>("helmholtzSolverIterations");
  // --- we save the name of the sparse solver we use ---
    if( !dbase.has_key("helmholtzSolverName") )
        dbase.put<aString>("helmholtzSolverName");
    aString & helmholtzSolverName =  dbase.get<aString>("helmholtzSolverName");
    

    CompositeGrid & cg = *u.getCompositeGrid();
    const int & numberOfComponentGrids = cg.numberOfComponentGrids(); 
    const int & numberOfDimensions     = cg.numberOfDimensions();


  // --------------------------------------------------------
  // ------ Fill in the forcing and boundary conditions -----
  // --------------------------------------------------------
    cgWave.dbase.get<int>("solveHelmholtzDirect")=true;

    cgWave.getHelmholtzForcing( f );

    cgWave.dbase.get<int>("solveHelmholtzDirect")=false;

    if( 1==0 )
    {
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid ++ )
        {
            OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
            ::display(fLocal,sPrintF("solveHelmholtzDirect: fLocal grid=%d",grid),pDebugFile,"%9.2e ");
        }
    }



    const aString & knownSolutionOptionCgWave = cgWave.dbase.get<aString>("knownSolutionOption"); 

  // --- DO THIS FOR NOW : **FIX ME** -----
    const int planeWave=1, gaussianPlaneWave=2, boxHelmholtz=3;

    Real kxBoxHelmholtz=1., kyBoxHelmholtz=1., kzBoxHelmholtz=1.;
    int knownSolutionOption=0; // no known solution
    if( cgWave.dbase.has_key("userDefinedKnownSolutionData") )
    {
    // printF("++++ solveHelmholtzDirect: userDefinedKnownSolutionData is found\n");
        DataBase & db =  cgWave.dbase.get<DataBase>("userDefinedKnownSolutionData");
        const aString & userKnownSolution = db.get<aString>("userKnownSolution");
        if( userKnownSolution=="planeWave"  )
        {
            knownSolutionOption=planeWave;                   // this number must match in bcOptWave.bf90
        }
        else if( userKnownSolution=="gaussianPlaneWave"  ) 
        {
            knownSolutionOption=gaussianPlaneWave;           // this number must match in bcOptWave.bf90
        }    
        else if( userKnownSolution=="boxHelmholtz"  ) 
        {
            knownSolutionOption=boxHelmholtz;                // this number must match in bcOptWave.bf90
            kxBoxHelmholtz = cgWave.dbase.get<Real>("kxBoxHelmholtz");
            kyBoxHelmholtz = cgWave.dbase.get<Real>("kyBoxHelmholtz");
            kzBoxHelmholtz = cgWave.dbase.get<Real>("kzBoxHelmholtz"); 
            printF("\n @@@@ solveHelmholtzDirect: boxHelmholtz: kxBoxHelmholtz=%g\n\n",kxBoxHelmholtz);     
        }
        else if( userKnownSolution=="polyPeriodic"  ) 
        {
            knownSolutionOption=4;                   // this number must match in bcOptWave.bf90
        } 

    } 
    else
    {
     // printF("+++ solveHelmholtzDirect: userDefinedKnownSolutionData is NOT found\n");
    } 

    IntegerArray boundaryConditions(2,3,numberOfComponentGrids);
    boundaryConditions = OgesParameters::dirichlet; // default
    RealArray bcData(2,2,3,numberOfComponentGrids);
    Range all; 

  // Solve constCoeff(0,grid)*I +constCoeff(1,grid)*Laplacian 
  // We solve:  omega^2 I + c^2 Delta = f 
    RealArray constantCoeff(2,numberOfComponentGrids);
  // constantCoeff(0,all) = -SQR(omega);    // FIX SIGN IN CGWAVE 
  // constantCoeff(1,all) = -SQR(c); 

  // Assign boundary conditions for Oges
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
        MappedGrid & mg = cg[grid];
        ForBoundary(side,axis)
        {
              if( mg.boundaryCondition(side,axis)==CgWave::dirichlet ||
                      mg.boundaryCondition(side,axis)==CgWave::absorbing ||  
                      mg.boundaryCondition(side,axis)==CgWave::abcEM2 )  
              {
                  boundaryConditions(side,axis,grid) = OgesParameters::dirichlet;
              }
              else if( mg.boundaryCondition(side,axis)==CgWave::neumann )
              { 
                  boundaryConditions(side,axis,grid) = OgesParameters::neumann;
              }
              else if( mg.boundaryCondition(side,axis)==CgWave::interfaceBoundaryCondition )
              {
         // interfaces are handled in solveHelmholtzDirectMultiDomain
              }
              else if( mg.boundaryCondition(side,axis) > 0 )
              {
                  printF("CgWave::solveHelmholtzDirect:ERROR: unknown boundaryCondition=%d for (side,axis,grid)=(%d,%d,%d)\n", mg.boundaryCondition(side,axis),side,axis,grid);
                  OV_ABORT("ERROR");
              }
        }

    }  

    CompositeGridOperators op(cg);
    op.setOrderOfAccuracy(orderOfAccuracy);

  // -- set up extrapolation formula --
    const int extrapOrder = orderOfAccuracy+1;

    const Real extrapCoeff3[] = {1.,-3.,3.,-1.};
    const Real extrapCoeff4[] = {1.,-4.,6.,-4.,1.};
    const Real extrapCoeff5[] = {1.,-5.,10.,-10.,5.,-1.};
    const Real *extrapCoeff;
    if( extrapOrder==3 )
        extrapCoeff = extrapCoeff3;
    else if( extrapOrder==4 )
        extrapCoeff = extrapCoeff4;
    else if( extrapOrder==5 )
        extrapCoeff = extrapCoeff5;
    else
    {
      printF("solveHelmholtzDirect:: unexpected extrapOrder=%d\n",extrapOrder);
      OV_ABORT("ERROR");
    }

    if( gridHasMaterialInterfaces )
    {
    // --- material interfaces: fill the matrix directly (Oges has no predefined interface conditions) ---
    //     (real or complex solution)
        solveHelmholtzDirectMultiDomain( u,f );

        RealArray maxRes;
        int useAdjustedOmega=0; 
        residual( u,f,maxRes,useAdjustedOmega );
    }
    else if( !solveComplex )
    {
    //  ------------------------------------------------
    //  ------- solve the Real Helmholtz problem -------
    //  ------------------------------------------------

        for( int freq=0; freq<numberOfFrequencies; freq++ )
        {
            const Real omega = frequencyArray(freq);

            Oges solver( cg );                     // create a solver

                if( dbase.has_key("helmholtzOgesParameters") )
                {  
                    printF("solveHelmholtzDirect: OgesParameters found. Changing the direct Helmholtz solver parameters. \n");
                    OgesParameters & par = dbase.get<OgesParameters>("helmholtzOgesParameters");
                    solver.setOgesParameters(par);
                    #ifdef USE_PPP
                        int solverType;
                        solver.get(OgesParameters::THEsolverType,solverType); 
                        printF("solveHelmholtzDirect: solverType=%d, OgesParameters::yale=%d\n",solverType, (int)OgesParameters::yale);
                        if( solverType==OgesParameters::yale )
                        {
                            printF("solveHelmholtzDirect: solverType=yale does not work in parallel. Setting solverType = PETSc + bi-CG-Stab\n");
                            solverType = OgesParameters::PETScNew; // parallel
                            solver.set(OgesParameters::THEsolverType,solverType); 
                            solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                            int iluLevels=50;
                            solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                        }
                    #endif
                }
                else
                {
                    #ifndef USE_PPP
            // serial: by default use Yale solver
                        int solverType=OgesParameters::yale; 
                        solver.set(OgesParameters::THEsolverType,solverType); 
                    #else
                        int solverType = OgesParameters::PETScNew; // parallel
                        solver.set(OgesParameters::THEsolverType,solverType); 
                        solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                        int iluLevels=50;
                        solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                    #endif
          // solverType=OgesParameters::PETSc;
          // solverType=OgesParameters::PETScNew; // parallel
          // solver.set(OgesParameters::THEparallelSolverMethod,OgesParameters::gmres);
                    if( 1==0 )
                    {
                        solver.set(OgesParameters::THErelativeTolerance,REAL_EPSILON*10.);
                        solver.set(OgesParameters::THEabsoluteTolerance,REAL_EPSILON*10.);
                    }
          // solver.set(OgesParameters::THEmaximumNumberOfIterations,10000);
          // if( iluLevels>=0 )
          //   solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                }
                if( orderOfExtrapolation>0 )
                {
                    printF("\n $$$$$$$$$$ solveHelmholtzDirect: set orderOfExtrapolation=%d $$$$$$$$\n",orderOfExtrapolation);
                    solver.set(OgesParameters::THEorderOfExtrapolation,orderOfExtrapolation);
                }
                if( upwindHelmholtz )
                {
                    Real fillinRatio=0;
          //solver.get(OgesParameters::THEfillinRatio,fillinRatio );
          // printF("Current fillinRatio = %g\n",fillinRatio);
                    int stencilWidth = orderOfAccuracy+1;
                    int stencilSize=int( pow(stencilWidth,cg.numberOfDimensions())+1 );  // add 1 for interpolation equations
                    fillinRatio = (stencilSize+2)*2 + 20.; // what should this be ?
                    printF("Set new fillinRatio = %g\n",fillinRatio);
                    solver.set(OgesParameters::THEfillinRatio,fillinRatio );
                }

            if( freq==0 )
            {
                helmholtzSolverName = solver.parameters.getSolverName();
                printF("\n === Direct Helmholtz Solver:\n %s\n =====\n",(const char*)helmholtzSolverName);
            }

  
      // -- use predefined equations : 
            constantCoeff(0,all) = SQR(omega) - betaw(domain);  // include the linear term *new* Dec 10, 2026
            constantCoeff(1,all) = SQR(c); 
            bcData=0.;
            solver.setEquationAndBoundaryConditions( OgesParameters::heatEquationOperator ,op,boundaryConditions,bcData,constantCoeff );

      // realCompositeGridFunction u(cg,all,all,all);
      // realCompositeGridFunction f(cg,all,all,all);

      // --- fill in boundary conditions --- 
      //  Boundary conditions will be filled in by getHelmholtzForcing, but these are not correct for numberOfFrequencies>1 
      // Index Ib1,Ib2,Ib3; 
            Index Ig1,Ig2,Ig3; 

            Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];

            IntegerArray bcLocal(2,3);
            for( int grid=0; grid<numberOfComponentGrids; grid++ )
            {
                MappedGrid & mg = cg[grid];
                OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);

                ParallelGridUtility::getLocalBoundaryConditions( mg, bcLocal );

                for( int axis=0; axis<cg.numberOfDimensions(); axis++ )
                {
                    for( int side=0; side<=1; side++ )
                    {
                        if( bcLocal(side,axis)==CgWave::dirichlet )
                        {
                            getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
                            bool ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ib1,Ib2,Ib3);
                            if( ok ) 
                            {
                                OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
                                OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xLocal);

                                if( knownSolutionOption==boxHelmholtz )
                                {
                  // const Real kx = kxBoxHelmholtz + twoPi*freq;
                  // const Real ky = kyBoxHelmholtz + twoPi*freq;
                  // const Real kz = kzBoxHelmholtz + twoPi*freq;
                                    const Real rpar[] = {0.,kxBoxHelmholtz/twoPi,kyBoxHelmholtz/twoPi,kzBoxHelmholtz/twoPi}; // 
                                    Real omega,kx,ky,kz; 
                      // This macro is used in: 
                      //    userDefinedKnownSolution.bC
                      //    userDefinedForcing.bC
                      //    solveHelmholtz.bC 
                                            omega = frequencyArray(freq);
                                            kx  = rpar[1]*twoPi*(freq*.5+1.);
                                            ky  = rpar[2]*twoPi*(freq*.5+1.);
                                            kz  = rpar[3]*twoPi*(freq*.5+1.);  
                      // kx  = (rpar[1]+freq)*twoPi;
                      // ky  = (rpar[2]+freq)*twoPi;
                      // kz  = (rpar[3]+freq)*twoPi; 
                                                                  
                                    if( mg.numberOfDimensions()==2 )
                                        fLocal(Ib1,Ib2,Ib3,freq)= sin( kx*xLocal(Ib1,Ib2,Ib3,0) )*sin( ky*xLocal(Ib1,Ib2,Ib3,1) );
                                    else
                                        fLocal(Ib1,Ib2,Ib3,freq)= sin( kx*xLocal(Ib1,Ib2,Ib3,0) )*sin( ky*xLocal(Ib1,Ib2,Ib3,1) )*sin( kz*xLocal(Ib1,Ib2,Ib3,2) );
                                }
                                else if( knownSolutionOptionCgWave=="userDefinedKnownSolution" )
                                {
                  // new way 
                                    Real t = 0.;
                                    if( cgWave.isDispersive(grid) )
                                    {
                                        OV_ABORT("solveHelmHoltzDirect: Finish me for dispersion");
                                    }

                                    cgWave.getUserDefinedKnownSolution( t, grid, f[grid], f[grid], Ib1,Ib2,Ib3 );

                                }
                            }
                        }
                        else if( bcLocal(side,axis)==CgWave::neumann )
                        {
                              getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3);
                              OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
               // fLocal(Ig1,Ig2,Ig3)=0.;              // Neumann BC -- fill ghost values
                        }
                        else if( bcLocal(side,axis)>0 )
                        {
                            printF("CgWave::solveHelmholtzDirect:ERROR: unknown boundaryCondition=%d for (side,axis,grid)=(%d,%d,%d)\n", mg.boundaryCondition(side,axis),side,axis,grid);
                            OV_ABORT("ERROR");
                        }   
                    }
                }
            }

            real time0=getCPU();

            if( 1==0 )
            {
                f.display("f: RHS before direct Helmholtz solve","%8.1e ");  
        // for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        // {
        //   f[grid].updateGhostBoundaries();
        // }        
            }

      // ------- SOLVE THE HELMHOLTZ EQUATIONS -----
            if( numberOfFrequencies==1 )
            {
                u=0.;  // initial guess for iterative solvers
                solver.solve( u,f ); 
            }
            else
            {
                realCompositeGridFunction uTemp(cg,all,all,all), fTemp(cg,all,all,all);
                uTemp=0.;  // initial guess for iterative solvers
                Index I1,I2,I3;
        // copy f(.,.,.,freq) to fTemp
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
                    OV_GET_SERIAL_ARRAY(Real,fTemp[grid],fTempLocal);
                    getIndex(cg[grid].dimension(),I1,I2,I3);
                    bool ok=ParallelUtility::getLocalArrayBounds(f[grid],fLocal,I1,I2,I3);

                    if( ok )
                        fTempLocal(I1,I2,I3)=fLocal(I1,I2,I3,freq);
                }

                solver.solve( uTemp,fTemp ); 

                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    OV_GET_SERIAL_ARRAY(Real,u[grid],uLocal);
                    OV_GET_SERIAL_ARRAY(Real,uTemp[grid],uTempLocal);
                    getIndex(cg[grid].dimension(),I1,I2,I3);
                    bool ok=ParallelUtility::getLocalArrayBounds(u[grid],uLocal,I1,I2,I3);
                    if( ok )
                        uLocal(I1,I2,I3,freq)=uTempLocal(I1,I2,I3);
                }
            }  

            if( 1==0 )
            {
                f.display("f","%10.5f ");
                u.display("u","%10.5f ");
            }

            real time= ParallelUtility::getMaxValue(getCPU()-time0);
            helmholtzSolverIterations += solver.getNumberOfIterations();

            printF("\n*** freq=%d: omega=%.5g, solver-max-res=%8.2e, time for direct Helmholtz solve = %8.2e (s) (iterations=%i) ***\n",
                          freq,omega,solver.getMaximumResidual(),time,helmholtzSolverIterations);
      

        } // end for freq 

    // --- Evaluate equation residuals ---
        RealArray maxRes;
        int useAdjustedOmega=0; 
        residual( u,f,maxRes,useAdjustedOmega );

    }
    else
    {
    // ----------------------------------------------------------
    // ----------------------------------------------------------
    // ------------- Solve the complex Helmholtz ----------------
    // ----------------------------------------------------------
    // ----------------------------------------------------------

        const int numberOfComponents = 2;

        IntegerArray & superGrid = cgWave.dbase.get<IntegerArray>("superGrid");

        Range all;
        Index Iv[3], &I1=Iv[0], &I2=Iv[1], &I3=Iv[2];
        Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];
        Index Igv[3], &Ig1=Igv[0], &Ig2=Igv[1], &Ig3=Igv[2];
        int isv[3], &is1=isv[0], &is2=isv[1], &is3=isv[2];   
        int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2]; 
        int j1,j2,j3, m1,m2,m3;

    // make a grid function to hold the coefficients
    // assert( orderOfAccuracy==2 );

        int stencilWidth = orderOfAccuracy+1;
    // if( upwindHelmholtz )
    //   stencilWidth +=2;
    // printF(" **** SETTING stencilWidth=%d *****\n",stencilWidth);


        int stencilSize=int( pow(stencilWidth,cg.numberOfDimensions())+1 );  // add 1 for interpolation equations

      
        bool isAllRectangular=true;
        bool isAllCurvilinear=true;
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
            MappedGrid & mg = cg[grid];
            bool isRectangular = mg.isRectangular();
            isAllRectangular = isAllRectangular && isRectangular;
            isAllCurvilinear  = isAllCurvilinear &&  !isRectangular;
        }   
        if( upwindHelmholtz  )
        {
      // UpwindHelmholtz: there are 4 extra coefficients in 2D for EACH equation
      //                    X 4
      //                    |                Cartesian: 
      //                    O                 3  O  4
      //                    |                    |
      //            X---O---O---O---X         O--O--O
      //            1       |       2            |
      //                    O                 1  O  2
      //                    |
      //                    X 3   
      // Cartesian case: Store extra upwindHelmholtz in unused points
      // Curvilinear case: we need extra storage in the coeff array


            if( !isAllRectangular )
            {
                int extraStencil = 3;   // we already have 1 extra for interpolation
                stencilSize += extraStencil; 
                printF(" **** SETTING stencilSize=%d, extraStencil=%d (for wider upwindHelmholtz formula) *****\n",stencilSize,extraStencil);
            }
        }

        int stencilDimension=stencilSize*SQR(numberOfComponents);
        realCompositeGridFunction coeff(cg,stencilDimension,all,all,all); 
    // make this grid function a coefficient matrix:
    // int numberOfGhostLines= 1;
        int numberOfGhostLines=(stencilWidth-1)/2;
        if( upwindHelmholtz )
        {
            numberOfGhostLines += 1;   // for extrapolate an extra ghost line when upwinding
        }    

        coeff.setIsACoefficientMatrix(TRUE,stencilSize,numberOfGhostLines,numberOfComponents);
        coeff=0.;

        op.setStencilSize(stencilSize);
            
    // create grid functions to hold two components (real and imag parts): 
    // realCompositeGridFunction uc(cg,all,all,all,numberOfComponents),
        realCompositeGridFunction fc(cg,all,all,all,numberOfComponents);

        op.setNumberOfComponentsForCoefficients(numberOfComponents);
    // uc.setOperators(op);                              // associate differential operators with u
        coeff.setOperators(op);

        const int eq1=0, eq2=1;   // equation numbers
        const int urc=0, uic=1;      // component numbers
        const int ic1=0, ic2=1;      // component numbers

    // Here are the interior equations: 
    //    c^2 * Delta u + omega^2 u + sigma*omega*damp*v = f(x)
    //    c^2 * Delta v + omega^2 v - sigma*omega*damp*u = 0 

    // Real damp  =  1.;    // ** FIX ME ***  
        Real sigma     = -1.;       // SIGN FOR exp( sigma*I*omega*t)    ** FIX ME ***  
        Real omegaSign = -1.; // ** FIX ME ****************************************

    // Dispersive (GDM) materials: the time-harmonic problem is  c^2 Delta uHat + omega^2 epsHat uHat = f, epsHat = epsr + i epsi,
    //    c^2 * Delta ur + omega^2*( epsr*ur - epsi*ui ) = f
    //    c^2 * Delta ui + omega^2*( epsi*ur + epsr*ui ) = 0
    // (single domain here; epsHat=1 for non-dispersive materials)  *new* Dec 5, 2026
        Real epsr=1., epsi=0.;
        cgWave.getEpsHat( domain, omega, sigma, epsr, epsi );
        if( cgWave.isDispersive(0) )
            printF("solveHelmholtzDirect: dispersive material: omega=%g, sigma=%g, epsHat=(%14.6e,%14.6e)\n",omega,sigma,epsr,epsi);

    // include the linear term betaw (and damping) *new* Dec 10, 2026
        Real aCoeff, bCoeff;
        cgWave.getHelmholtzCoefficients( domain, omega, sigma, aCoeff, bCoeff );
        const Real a1 = aCoeff;
        const Real a2 = aCoeff;
        const Real b1 =  bCoeff;   // coefficient of ui in the ur equation
        const Real b2 = -bCoeff;   // coefficient of ur in the ui equation
        const Real cSq = c*c;


        if( !useSuperGrid || isAllCurvilinear )
        {
      // we can use the standard operators
            if( 1==0 )
            { // trouble here in parallel -- Jan 54, 2026
                coeff=( cSq*op.laplacianCoefficients(eq1,urc) + a1*op.identityCoefficients(eq1,urc) + b1*op.identityCoefficients(eq1,uic)+
                                cSq*op.laplacianCoefficients(eq2,uic) + a2*op.identityCoefficients(eq2,uic) + b2*op.identityCoefficients(eq2,urc)   );
            }
            else
            {
                const int numberOfComponentsForCoefficients =2;
                Range M0 = stencilSize;  // for first equation
                Range M1 = M0 + CE(1,1); // for second equation     
                Index D1,D2,D3;   
                for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
                {
                    MappedGrid & mg = cg[grid];

                    realMappedGridFunction & mgCoeff = coeff[grid];
                    MappedGridOperators & mgop       = op[grid]; 

                    OV_GET_SERIAL_ARRAY(Real,mgCoeff,coeffLocal);
                    OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);

                    getIndex(mg.dimension(),D1,D2,D3);
                    getIndex(mg.gridIndexRange(),I1,I2,I3);

                    bool ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,D1,D2,D3);
                    ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,I1,I2,I3);
                    if( ok )
                    {
                        RealArray dCoeff(M0,D1,D2,D3);
                        dCoeff=0.;  // assignCoefficients may not fill all stencilSize entries

            // --- Coefficients for Laplacian --
                        mgop.assignCoefficients( MappedGridOperators::laplacianOperator,dCoeff,I1,I2,I3,0,0);

                        coeffLocal(M0,I1,I2,I3) = cSq*( dCoeff(M0,I1,I2,I3) );  
                        coeffLocal(M1,I1,I2,I3) = cSq*( dCoeff(M0,I1,I2,I3) ); 

            // ---- terms involving the identity ------
                        dCoeff=0.;
                        mgop.assignCoefficients( MappedGridOperators::identityOperator,dCoeff,I1,I2,I3,0,0);

                        coeffLocal(M0,I1,I2,I3) += a1*dCoeff(M0,I1,I2,I3);   // omega^2 I 
                        coeffLocal(M1,I1,I2,I3) += a2*dCoeff(M0,I1,I2,I3);   // omega^2 I 

                        if( b1!=0. || b2!=0. )
                        { // ---- damping and dispersive terms couple ur and ui (*new* Dec 5, 2026: these were missing here) ---
                            coeffLocal(M0+CE(1,0),I1,I2,I3) += b1*dCoeff(M0,I1,I2,I3);   // b1*ui in ur eqn
                            coeffLocal(M0+CE(0,1),I1,I2,I3) += b2*dCoeff(M0,I1,I2,I3);   // b2*ur in ui eqn
                        }
                    }           

                }      

            }
        }

        else
        {
      // -- Some Cartesian Grids + SuperGrid
            const int numberOfComponentsForCoefficients =2;
          
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                MappedGrid & mg = cg[grid];
                const bool isRectangular = mg.isRectangular(); 

                realMappedGridFunction & mgCoeff = coeff[grid];
                MappedGridOperators & mgop       = op[grid];

                if( !isRectangular || !superGrid(grid) )
                {
          // Curvilinear grid, or Cartesian and no superGrid
                    if( 1==0 )
                    { // trouble here : why ?
                        mgCoeff =( cSq*mgop.laplacianCoefficients(eq1,urc) + a1*mgop.identityCoefficients(eq1,urc) + b1*mgop.identityCoefficients(eq1,uic)+
                                              cSq*mgop.laplacianCoefficients(eq2,uic) + a2*mgop.identityCoefficients(eq2,uic) + b2*mgop.identityCoefficients(eq2,urc)   );
                    }
                    else
                    {
                      
                        Range M0 = stencilSize;  // for first equation
                        Range M1 = M0 + CE(1,1); // for second equation

                        OV_GET_SERIAL_ARRAY(Real,mgCoeff,coeffLocal);

                        getIndex(mg.dimension(),I1,I2,I3);
                        RealArray dCoeff(M0,I1,I2,I3);

            // --- Coefficients for Laplacian --
                        mgop.assignCoefficients( MappedGridOperators::laplacianOperator,dCoeff,I1,I2,I3,0,0);

                        coeffLocal(M0,I1,I2,I3) = cSq*( dCoeff(M0,I1,I2,I3) );  
                        coeffLocal(M1,I1,I2,I3) = cSq*( dCoeff(M0,I1,I2,I3) ); 

            // ---- terms involving the identity ------
                        mgop.assignCoefficients( MappedGridOperators::identityOperator,dCoeff,I1,I2,I3,0,0);

                        coeffLocal(M0,I1,I2,I3) += a1*dCoeff(M0,I1,I2,I3);   // omega^2 I 
                        coeffLocal(M1,I1,I2,I3) += a2*dCoeff(M0,I1,I2,I3);   // omega^2 I 

                        if( b1!=0. || b2!=0. )
                        { // ---- damping and dispersive terms ---
                            coeffLocal(M0+CE(1,0),I1,I2,I3) += b1*dCoeff(M0,I1,I2,I3);   // b1*ui in ur eqn
                            coeffLocal(M0+CE(0,1),I1,I2,I3) += b2*dCoeff(M0,I1,I2,I3);   // b2*ur in ui eqn
                        }


                    }

                }
                else
                {
          // Cartesian grid + super grid 
                    printF("&&&&&& solveHelmholtzDirect: Adjust Cartesian grid=%d for superGrid &&&&&&&\n",grid);

          // useAbsorbingLayer(axis,grid) = 1 if this axis has a superGridLayer 
                    IntegerArray & useAbsorbingLayer = cgWave.dbase.get<IntegerArray>("useAbsorbingLayer");

                    Range M0 = stencilSize;  // for first equation
                    Range M1 = M0 + CE(1,1); // for second equation

          // Range M = mgCoeff.dimension(0);

                    OV_GET_SERIAL_ARRAY(Real,mgCoeff,coeffLocal);

                    getIndex(mg.dimension(),I1,I2,I3);
                    RealArray ddCoeff(M0,I1,I2,I3), dCoeff(M0,I1,I2,I3);

          // --- Coefficients for xx and x derivatives ---
                    mgop.assignCoefficients( MappedGridOperators::xxDerivative,ddCoeff,I1,I2,I3,0,0);
                    mgop.assignCoefficients( MappedGridOperators::xDerivative,  dCoeff,I1,I2,I3,0,0);

                    if( useAbsorbingLayer(0,grid) )
                    {
            // -- scale coefficients using superGrid functions --
                        RealArray *& etaxSuperGrid = cgWave.dbase.get<RealArray*>("etaxSuperGrid" );
                        RealArray & etax = etaxSuperGrid[grid];
                        for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )
                        {
                            for( int m=0; m<stencilSize; m++ )
                            {
                                ddCoeff(m,i1,I2,I3) *= etax(i1,0);  // scale by "(r.x)^2"
                                dCoeff(m,i1,I2,I3)  *= etax(i1,1);  // scale by "r.xx"
                            }
                        }
                    }

                    coeffLocal(M0,I1,I2,I3) = cSq*( ddCoeff(M0,I1,I2,I3)+ dCoeff(M0,I1,I2,I3) );    // transformed .xx derivative
                    coeffLocal(M1,I1,I2,I3) = cSq*( ddCoeff(M0,I1,I2,I3)+ dCoeff(M0,I1,I2,I3) ); 

          // --- Coefficients for yy and y derivatives ---
                    mgop.assignCoefficients( MappedGridOperators::yyDerivative,ddCoeff,I1,I2,I3,0,0);
                    mgop.assignCoefficients( MappedGridOperators::yDerivative,  dCoeff,I1,I2,I3,0,0);

                    if( useAbsorbingLayer(1,grid) )
                    {
            // -- scale coefficients using superGrid functions --  
                        RealArray *& etaySuperGrid = cgWave.dbase.get<RealArray*>("etaySuperGrid" );
                        RealArray & etay = etaySuperGrid[grid];
                        for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )
                        {
                            for( int m=0; m<stencilSize; m++ )
                            {
                                ddCoeff(m,I1,i2,I3) *= etay(i2,0);
                                dCoeff(m,I1,i2,I3)  *= etay(i2,1);
                            }
                        }
                    }

                    coeffLocal(M0,I1,I2,I3) += cSq*( ddCoeff(M0,I1,I2,I3)+ dCoeff(M0,I1,I2,I3) );    // transformed .yy derivative
                    coeffLocal(M1,I1,I2,I3) += cSq*( ddCoeff(M0,I1,I2,I3)+ dCoeff(M0,I1,I2,I3) ); 

          // ---- terms involving the identity ------
                    mgop.assignCoefficients( MappedGridOperators::identityOperator,dCoeff,I1,I2,I3,0,0);

                    coeffLocal(M0,I1,I2,I3) += a1*dCoeff(M0,I1,I2,I3);   // omega^2 I 
                    coeffLocal(M1,I1,I2,I3) += a2*dCoeff(M0,I1,I2,I3);   // omega^2 I 

                    if( b1!=0. || b2!=0. )
                    { // ---- damping and dispersive terms ---
                        coeffLocal(M0+CE(1,0),I1,I2,I3) += b1*dCoeff(M0,I1,I2,I3);   // b1*ui in ur eqn
                        coeffLocal(M0+CE(0,1),I1,I2,I3) += b2*dCoeff(M0,I1,I2,I3);   // b2*ur in ui eqn
                    }

                }


            }  
      // OV_ABORT("solveHelmholtzDirect: Finish Cartesian grid with Supergrid"); 

        }




        Real upwindCoefficient[3]; // holds upwindHelmholtz-diss coeff
        int upwindWidth=5;
    // upwindWidth=3;    // ************USE LOWER ORDER UPWINDHelmholtz FOR NOW ********
        int upwindHalfWidth=(upwindWidth-1)/2;

        Range Ruw(-upwindHalfWidth,upwindHalfWidth);
        RealArray upwindWeights(Ruw);    

        if( upwindWidth==5 )
        {
      //  here are weights in -( -h^2 D+D-)^2 
            upwindWeights(-2) = -1.;
            upwindWeights(-1) =  4.;
            upwindWeights( 0) = -6.;
            upwindWeights( 1) =  4.;
            upwindWeights( 2) = -1.; 
        }
        else if( upwindWidth==3 )
        {
      //  here are weights in -( -h^2 D+D-)
            upwindWeights(-1) =  1.;
            upwindWeights( 0) = -2.;
            upwindWeights( 1) =  1.;
        }   

        if( upwindHelmholtz )
        {
      // --------- add upwindHelmholtz dissipation --------

          

            printF("\n ########## ADD UPWINDHelmholtz TO DIRECT HELMHOLTZ SOLVER UpwindHelmholtz-stencil=%d ####### \n\n", upwindWidth);

      // UpwindHelmholtz dissipation takes the form
      //      w.tt = L w + beta * M w_t 
      //          M =  -(h^2 D+D-)^2 
      //  Setting
      //      w = u exp( I*sigma*omega*t ) 
      //      u = ur + I*ui 
      // Gives
      //     -omega^2 u = L u + I beta*sigma*omega M u 
      // or 
      //   -omega^2 ur = L ur  - beta*sigma*omega M ui
      //   -omega^2 ui = L ui  + beta*sigma*omega M ur      

      // OV_ABORT(" *** FINISH ME ***");
  
      // int i1m,i2m,i3m;
      // int isv[3], &is1=isv[0], &is2=isv[1], &is3=isv[2];

            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                MappedGrid & mg = cg[grid];
                const bool isRectangular = mg.isRectangular();
                OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);

                realMappedGridFunction & coeffg = coeff[grid];
                MappedGridOperators & mgop = *coeffg.getOperators();
                
                // SparseRepForMGF & sparse = *coeffg.sparse;
                // const int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
                // const int numberOfGhostLines                = sparse.numberOfGhostLines;
                // const int stencilSize                       = sparse.stencilSize;
                // const int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
                // const int equationOffset      = sparse.equationOffset;
                // IntegerArray & equationNumber = sparse.equationNumber;
                // IntegerArray & classify       = sparse.classify;
                // const int equationNumberBase1  =equationNumber.getBase(1);
                // const int equationNumberLength1=equationNumber.getLength(1);
                // const int equationNumberBase2  =equationNumber.getBase(2);
                // const int equationNumberLength2=equationNumber.getLength(2);
                // const int equationNumberBase3  =equationNumber.getBase(3);
                // const int orderOfAccuracy=mgop.getOrderOfAccuracy(); assert( orderOfAccuracy==2 );
                // // stencil width's and half-width's : 
                // // const int width = orderOfAccuracy+1;
                // const int width = stencilWidth;
                // const int halfWidth1 = (width-1)/2;
                // const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
                // const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                    assert( coeffg.sparse!=NULL );
                    SparseRepForMGF & sparse = *coeffg.sparse;
                    int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
                    int numberOfGhostLines = sparse.numberOfGhostLines;
                    int stencilSize = sparse.stencilSize;
                    int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
                    const int equationOffset=sparse.equationOffset;
                    intArray & equationNumber = sparse.equationNumber;
                    intArray & classify = sparse.classify;
                    OV_GET_SERIAL_ARRAY(int,equationNumber,equationNumberLocal);
                    OV_GET_SERIAL_ARRAY(int,classify,classifyLocal);  
                    const int equationNumberBase1  =equationNumber.getBase(1);
                    const int equationNumberLength1=equationNumber.getLength(1);
                    const int equationNumberBase2  =equationNumber.getBase(2);
                    const int equationNumberLength2=equationNumber.getLength(2);
                    const int equationNumberBase3  =equationNumber.getBase(3);
                    const int orderOfAccuracy=mgop.getOrderOfAccuracy(); 
          // stencil width's and half-width's :
                    const int width = orderOfAccuracy+1;
          // const int width      = stencilWidth;
                    const int halfWidth1 = (width-1)/2;
                    const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
                    const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                    Range M0 = stencilSize;  
                    Range M = coeffg.dimension(0);
                    Range M1 = M0 + CE(1,1); // for second equation

                OV_GET_SERIAL_ARRAY(Real,coeffg,coeffLocal);

                    Real dx[3]={1.,1.,1.};
                    Real dr[3]={1.,1.,1.};
                    if( isRectangular )
                    { // rectangular grid grid-spacings: 
                        mg.getDeltaX(dx);
                    }
                    else
                    {
            // unit square grid spacings: 
                        for( int dir=0; dir<3; dir++ )
                            dr[dir]=mg.gridSpacing(dir);           
                    }        

        // get some constants in the upwinding:
          // Here is the upwindHelmholtz prefactor : 
          //    In 2D: betaUpwind = (sigma*omega*c)/( sqrt(2)* 8 )
                    const Real dtUpwind=1.;             // dt to use when computing upwindHelmholtz coeff
                    const bool adjustForTimeStep=false; // do not adjust for dt
                    Real upwindDissipationCoefficient = cgWave.getUpwindDissipationCoefficient( grid,dtUpwind,adjustForTimeStep );
                    if( true )
                    {
                        Real adSosup = (c)/( sqrt(1.*numberOfDimensions) * pow(2.,orderOfAccuracy+1) );
                        printF(">>>>>>solveHelmholtzDirect: upwindDissipationCoefficient=%g, old-way=%g, omega=%g\n",upwindDissipationCoefficient,adSosup,omega);
                    }
          // Real betaUpwind = (omegaSign*omega*c)/( sqrt(1.*numberOfDimensions) * pow(2.,orderOfAccuracy+1) ); // OLD
                    Real betaUpwind = (omegaSign*omega)*upwindDissipationCoefficient;
          // betaUpwind *= 10; // ** TEST ***
          // betaUpwind =0.; // *** TEMP TEST
                    if( isRectangular )
                    {
            // --- Here is the upwindHelmholtz coefficient for Cartesian grids ---
            // const Real beta= (1./(8.*sqrt(2.)))*c;
                        upwindCoefficient[0] = betaUpwind/dx[0];  
                        upwindCoefficient[1] = betaUpwind/dx[1];
                    } 

                if( !isRectangular )
                    mg.update(MappedGrid::THEinverseVertexDerivative );

                    bool useOriginalMetrics = useSuperGrid && superGrid(grid) && !isRectangular;
          // OV_GET_SERIAL_ARRAY_CONDITIONAL(Real,mg.inverseVertexDerivative(),rsxyLocal2,!useOriginalMetrics);
                    OV_GET_SERIAL_ARRAY_CONDITIONAL(Real,mg.inverseVertexDerivative(),rsxyLocalNew,!useOriginalMetrics);
          // if( useSuperGrid && superGrid(grid) )
          // {
          //   // -- SuperGrid changes the metrics but upwinding uses the original metrics: 
          //   RealArray *& rxOriginal = cgWave.dbase.get<RealArray*>("rxOriginal");
          //   // rsxyLocal.reference(rxOriginal[grid]);
          // }
                    RealArray & rsxyLocal = useOriginalMetrics ? cgWave.dbase.get<RealArray*>("rxOriginal")[grid] : rsxyLocalNew;

        // bool useOriginalMetrics = superGrid(grid);
        // OV_GET_SERIAL_ARRAY_CONDITIONAL(Real,mg.inverseVertexDerivative(),rsxyLocal,!useOriginalMetrics);
        // if( superGrid(grid) )
        // {
        //   // -- SuperGrid changes the metrics but upwinding uses the original metrics: 
        //   RealArray *& rxOriginal = cgWave.dbase.get<RealArray*>("rxOriginal");
        //   rsxyLocal.reference(rxOriginal[grid]);
        // }

        // macro to turn 4D array rxsyLocal(:,:,:,*) into 5D array RXLocal(:,:,:,m,n)
                #define RXLocal(i1,i2,i3,m,n) rsxyLocal(i1,i2,i3,(m)+numberOfDimensions*(n))

                
                if( numberOfDimensions==3 )  
                {
                    OV_ABORT("finish me: 3D upwinding");
                }   

        // int extra=-1; 
                int extra=0; 
                getIndex(mg.gridIndexRange(),I1,I2,I3,extra); // add dissipation here  

                if( isRectangular )
                {
                        FOR_3D(i1,i2,i3,I1,I2,I3) // loop over points on the grid
                        {
                            if( maskLocal(i1,i2,i3)>0 )
                            {
                                for( int eq = eq1; eq<=eq2; eq++ )
                                {
                  // The upwinding has a sqrt(-1) multiplying it and so it fits in the other component: 
                                    const int uc = eq==eq1 ? uic : urc;
                  // Real and Imaginary equations have different signs for the dissipation term: 
                                    const Real eqnSign = eq==eq1 ? -1. : 1.; 
                  // const Real eqnSign = eq==eq1 ? 1. : -1.; 
                  // Range MM = eq==eq1 ? M0 : M1;
                                    ForStencil(m1,m2,m3)
                                    {
                                        if( m1!=0 && m2!=0 ) // upwindHelmholtz stencil is "thin"
                                            continue;
                                        int m  = M123(m1,m2,m3);        // the single-component coeff-index
                                        int mm = M123CE(m1,m2,m3,uc,eq);  // the system coeff-index 
                    // // This could be cleaned up using an index array -- do this for now 
                    // if( (m1==0 && abs(m2) > halfWidth2)  || ( m2==0 && abs(m1) >halfWidth1 ) )
                    // {
                    //   // --- upwindHelmholtz stencil lies outside usual stencil ---
                    //   // Choose an index past the last normal index 
                    //   // There are 4 extra coefficients in 2D for EACH equation
                    //   //                    X 4
                    //   //                    |
                    //   //                    O
                    //   //                    |
                    //   //            X---O---O---O---X         
                    //   //            1       |       2
                    //   //                    O
                    //   //                    |
                    //   //                    X 3
                    //   // 
                    //   mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq);  // index of last entry of normal stencil
                    //   mm += 4*(eq-eq1);   // offset for equation 
                    //   if( m1==-2 ) 
                    //     mm += 1;
                    //   else if( m1==2 ) 
                    //     mm += 2;
                    //   else if( m2==-2 ) 
                    //     mm += 3;
                    //   else if( m2==2 ) 
                    //     mm += 4;  
                    //   else
                    //   {
                    //     OV_ABORT("unexpected upwindHelmholtz stencil");
                    //   }                    
                    // }
                                        if( m2==0 )
                                            coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        if( m1==0 )
                                            coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                    // Specify that the above coeff value is the coefficient of component c at the grid point (j1,j2,j3).
                    // NOTE: This is probably not needed: 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber
                                    }
                  // add extra entries for wider upwindHelmholtz stencil:
                  //
                  // --- upwindHelmholtz stencil lies outside usual stencil ---
                  // Choose an index past the last normal index 
                  // There are 4 extra coefficients in 2D for EACH equation
                  //                    X 4
                  //                    |
                  //                    O
                  //                    |
                  //            X---O---O---O---X         
                  //            1       |       2
                  //                    O
                  //                    |
                  //                    X 3
                  // 
                                    if( upwindWidth==5 && isRectangular )
                                    {
                    // Put extra entries in UNUSED SPOTS
                    // ** This works for Cartesian Grids ***
                                        int m1=-2, m2=0, m3=0;
                                        int mm = M123CE(-1,-1,0,uc,eq);  
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber    
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=2; m2=0; 
                                        mm = M123CE(1,-1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,-1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(-1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (-1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,-1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=-2;
                                        mm = M123CE(-1,1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=2;
                                        mm = M123CE(1,1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction  
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber              
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,-1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(-1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,-1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,-1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                    }
                                    if( upwindWidth==5 && !isRectangular )
                                    {
                    // ---- Curvilinear grid : we need extra points in the stencil ---
                                        int m1=-2, m2=0, m3=0;
                                        int mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+1;                   // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=2; m2=0; 
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+2;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,-1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(-1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (-1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,-1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=-2;
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+3;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=2;
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+4;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction  
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber              
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,-1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(-1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,-1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,-1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                    }      
                                } 
                            } // end if maskLocal
                        } // end for3d
                }
                else
                {
                        FOR_3D(i1,i2,i3,I1,I2,I3) // loop over points on the grid
                        {
                            if( maskLocal(i1,i2,i3)>0 )
                            {
                  // eval upwindHelmholtz coeff for curvilinear grids 
                                    for( int dir=0; dir<numberOfDimensions; dir++ )
                                        upwindCoefficient[dir] = betaUpwind*sqrt( SQR(RXLocal(i1,i2,i3,dir,0)) + SQR(RXLocal(i1,i2,i3,dir,1)) )/dr[dir];
                                for( int eq = eq1; eq<=eq2; eq++ )
                                {
                  // The upwinding has a sqrt(-1) multiplying it and so it fits in the other component: 
                                    const int uc = eq==eq1 ? uic : urc;
                  // Real and Imaginary equations have different signs for the dissipation term: 
                                    const Real eqnSign = eq==eq1 ? -1. : 1.; 
                  // const Real eqnSign = eq==eq1 ? 1. : -1.; 
                  // Range MM = eq==eq1 ? M0 : M1;
                                    ForStencil(m1,m2,m3)
                                    {
                                        if( m1!=0 && m2!=0 ) // upwindHelmholtz stencil is "thin"
                                            continue;
                                        int m  = M123(m1,m2,m3);        // the single-component coeff-index
                                        int mm = M123CE(m1,m2,m3,uc,eq);  // the system coeff-index 
                    // // This could be cleaned up using an index array -- do this for now 
                    // if( (m1==0 && abs(m2) > halfWidth2)  || ( m2==0 && abs(m1) >halfWidth1 ) )
                    // {
                    //   // --- upwindHelmholtz stencil lies outside usual stencil ---
                    //   // Choose an index past the last normal index 
                    //   // There are 4 extra coefficients in 2D for EACH equation
                    //   //                    X 4
                    //   //                    |
                    //   //                    O
                    //   //                    |
                    //   //            X---O---O---O---X         
                    //   //            1       |       2
                    //   //                    O
                    //   //                    |
                    //   //                    X 3
                    //   // 
                    //   mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq);  // index of last entry of normal stencil
                    //   mm += 4*(eq-eq1);   // offset for equation 
                    //   if( m1==-2 ) 
                    //     mm += 1;
                    //   else if( m1==2 ) 
                    //     mm += 2;
                    //   else if( m2==-2 ) 
                    //     mm += 3;
                    //   else if( m2==2 ) 
                    //     mm += 4;  
                    //   else
                    //   {
                    //     OV_ABORT("unexpected upwindHelmholtz stencil");
                    //   }                    
                    // }
                                        if( m2==0 )
                                            coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        if( m1==0 )
                                            coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                    // Specify that the above coeff value is the coefficient of component c at the grid point (j1,j2,j3).
                    // NOTE: This is probably not needed: 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber
                                    }
                  // add extra entries for wider upwindHelmholtz stencil:
                  //
                  // --- upwindHelmholtz stencil lies outside usual stencil ---
                  // Choose an index past the last normal index 
                  // There are 4 extra coefficients in 2D for EACH equation
                  //                    X 4
                  //                    |
                  //                    O
                  //                    |
                  //            X---O---O---O---X         
                  //            1       |       2
                  //                    O
                  //                    |
                  //                    X 3
                  // 
                                    if( upwindWidth==5 && isRectangular )
                                    {
                    // Put extra entries in UNUSED SPOTS
                    // ** This works for Cartesian Grids ***
                                        int m1=-2, m2=0, m3=0;
                                        int mm = M123CE(-1,-1,0,uc,eq);  
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber    
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=2; m2=0; 
                                        mm = M123CE(1,-1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,-1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(-1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (-1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,-1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=-2;
                                        mm = M123CE(-1,1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=2;
                                        mm = M123CE(1,1,0,uc,eq);
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction  
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber              
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,-1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(-1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,-1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,-1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                    }
                                    if( upwindWidth==5 && !isRectangular )
                                    {
                    // ---- Curvilinear grid : we need extra points in the stencil ---
                                        int m1=-2, m2=0, m3=0;
                                        int mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+1;                   // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction 
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=2; m2=0; 
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+2;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m1)*upwindCoefficient[0];   // x-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,-1,0,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(-1), j2e=j2 + ie*(0), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (-1,0,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,-1,0,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=-2;
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+3;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber          
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                        m1=0; m2=2;
                                        mm = M123CE(halfWidth1,halfWidth2,halfWidth3,uc,eq)+4;                       // *NOTE* special formula for location of coeff
                                        coeffLocal(mm,i1,i2,i3) += eqnSign*upwindWeights(m2)*upwindCoefficient[1];   // y-direction  
                                        j1=i1+m1, j2=i2+m2, j3=i3+m3;   // the stencil is centred on the boundary pt (i1,i2,i3)
                                        setEquationNumber(mm, eq,i1,i2,i3,  uc,j1,j2,j3 );  // macro to set equationNumber              
                                        if( maskLocal(j1,j2,j3)==0 )  
                                            {
                                                assert( maskLocal(j1,j2,j3)==0 );
                                                if( true || classify(j1,j2,j3,eq) !=  SparseRepForMGF::active ) // this point may have already been extrapolated
                                                {
                                                    const int ice = eq; // interpolate this component
                                                    if( false )
                                                        printF("solveHelmholtzDirect: EXTRAPOLATE upwindHelmholtz stencil point: grid=%d, EQ=%d, (j1,j2,j3)=(%d,%d,%d) direction=(%d,%d,%d)\n",grid,eq,j1,j2,j3,0,-1,0);
                          // turn the unused point into an active point (new option added to SparseRep, July 10, 2023)
                                                    setClassify( eq,j1,j2,j3, SparseRepForMGF::active );   
                                                    Range Me = M0 + CE(0,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                                                    Me = M0 + CE(1,eq);
                                                    coeffLocal(Me,j1,j2,j3)=0.; 
                          // int mStart = M0.getBase() + CE(0,eq);
                          // Range Me(mStart,mStart+stencilSize -1); 
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // Range Me = MM;
                          // coeffLocal(Me,j1,j2,j3) = 0.0;         // zero all coeff to start
                          // --- fill in the coefficients of the extrapolation formula ---
                                                    for( int ie=0; ie<=extrapOrder; ie++ )
                                                    {
                                                        int m0 = ie + CE(ice,eq);  // start location in matrix for equation=eq and component=ice is CE(ice,eq)
                                                        coeffLocal(m0,j1,j2,j3) = extrapCoeff[ie];
                                                        int j1e=j1 + ie*(0), j2e=j2 + ie*(-1), j3e=j3 + ie*(0);     // index of point "m" in extrap formula is shifted in the direction (0,-1,0)
                                                        setEquationNumber(m0, eq,j1,j2,j3,  ice,j1e,j2e,j3e );      // macro to set equationNumber
                                                        if( ie>0 && maskLocal(j1e,j2e,j3e)==0 )
                                                        {
                                                            printF("solveHelmHoltzDirect: ERROR: extrapolation formula invovlves an unused point -- FIX ME: reduce order of extrap\n");
                                                            printF(" extrap unused point (j1,j2,j3)=(%d,%d,%d), direction=(%d,%d,%d), grid=%d, ie=%d, point (j1,j2,j3)=(%d,%d,%d)\n",
                                                                        j1,j2,j3,0,-1,0,grid,ie,j1e,j2e,j3e);
                                                            OV_ABORT("error");
                                                        }
                                                    }
                                                }
                                            }
                                    }      
                                } 
                            } // end if maskLocal
                        } // end for3d
                }


            }     
        } // end if upwindHelmholtz

    // --------------- FILL BOUNDARY CONDITIONS ----------------

        if( true )
        {
      // *** NEW WAY : July 6, 2023 ****

      // OV_ABORT("FINISH ME");

      // --- This mostly duplicates code from implicit.bC ---
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                MappedGrid & mg = cg[grid];
                const bool isRectangular = mg.isRectangular();
                const IntegerArray & gid = mg.gridIndexRange();

                realMappedGridFunction & coeffg = coeff[grid];
                MappedGridOperators & mgop = *coeffg.getOperators();
                
                // SparseRepForMGF & sparse = *coeffg.sparse;
                // const int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
                // const int numberOfGhostLines                = sparse.numberOfGhostLines;
                // const int stencilSize                       = sparse.stencilSize;
                // const int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
                // const int equationOffset      = sparse.equationOffset;
                // IntegerArray & equationNumber = sparse.equationNumber;
                // IntegerArray & classify       = sparse.classify;
                // const int equationNumberBase1  =equationNumber.getBase(1);
                // const int equationNumberLength1=equationNumber.getLength(1);
                // const int equationNumberBase2  =equationNumber.getBase(2);
                // const int equationNumberLength2=equationNumber.getLength(2);
                // const int equationNumberBase3  =equationNumber.getBase(3);
                // const int orderOfAccuracy=mgop.getOrderOfAccuracy(); assert( orderOfAccuracy==2 );
                // // stencil width's and half-width's : 
                // // const int width = orderOfAccuracy+1;
                // const int width = stencilWidth;
                // const int halfWidth1 = (width-1)/2;
                // const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
                // const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                    assert( coeffg.sparse!=NULL );
                    SparseRepForMGF & sparse = *coeffg.sparse;
                    int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
                    int numberOfGhostLines = sparse.numberOfGhostLines;
                    int stencilSize = sparse.stencilSize;
                    int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
                    const int equationOffset=sparse.equationOffset;
                    intArray & equationNumber = sparse.equationNumber;
                    intArray & classify = sparse.classify;
                    OV_GET_SERIAL_ARRAY(int,equationNumber,equationNumberLocal);
                    OV_GET_SERIAL_ARRAY(int,classify,classifyLocal);  
                    const int equationNumberBase1  =equationNumber.getBase(1);
                    const int equationNumberLength1=equationNumber.getLength(1);
                    const int equationNumberBase2  =equationNumber.getBase(2);
                    const int equationNumberLength2=equationNumber.getLength(2);
                    const int equationNumberBase3  =equationNumber.getBase(3);
                    const int orderOfAccuracy=mgop.getOrderOfAccuracy(); 
          // stencil width's and half-width's :
                    const int width = orderOfAccuracy+1;
          // const int width      = stencilWidth;
                    const int halfWidth1 = (width-1)/2;
                    const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
                    const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                    Range M0 = stencilSize;  
                    Range M = coeffg.dimension(0);
                    Range M1 = M0 + CE(1,1); // for second equation
                              
                OV_GET_SERIAL_ARRAY(Real,coeffg,coeffLocal);

                    Real dx[3]={1.,1.,1.};
                    Real dr[3]={1.,1.,1.};
                    if( isRectangular )
                    { // rectangular grid grid-spacings: 
                        mg.getDeltaX(dx);
                    }
                    else
                    {
            // unit square grid spacings: 
                        for( int dir=0; dir<3; dir++ )
                            dr[dir]=mg.gridSpacing(dir);           
                    }        


                const int e=0, ic=0; // equation number and component number 

                const int mDiag0 = M123CE(0,0,0,ic1,eq1);   // M123(0,0,0);              // index of diagonal entry, equation 0 
                const int mDiag1 = M123CE(0,0,0,ic2,eq2);    // index of diagonal entry, equation 1 

        // The CBC for EM2 at order 4 uses a one-sided approx to u.xxyy
                const bool useOneSidedXXYY = timeSteppingMethod==CgWave::explicitTimeStepping; // *******

                OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);
                ForBoundary(side,axis)
                {

                    Index Ib1,Ib2,Ib3;
                    getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
                    bool ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ib1,Ib2,Ib3);
                    if( ok )
                    {

            // Set the index-shift for this side
                        is1=is2=is3=0;
                        isv[axis]=1-2*side;   // +1 on left and -1 on right  

                        const int axisp1 = (axis+1) % numberOfDimensions;    

                        if( mg.boundaryCondition(side,axis)==CgWave::dirichlet         ||
                // mg.boundaryCondition(side,axis)==CgWave::absorbing ||  // ** DO THIS FOR NOW : absorbing terminated with Dirichlet
                                mg.boundaryCondition(side,axis)==CgWave::exactBC )
                        {
              // ------------ FILL DIRICHLET BC ------------

                            printF("+++++ solveHelmholtzDirect BC: FILL MATRIX BC=%d FOR (grid,side,axis)=(%d,%d,%d) DIRICHLET/ABSORBING/EXACT\n",mg.boundaryCondition(side,axis),grid,side,axis);
                            coeffLocal(     M,Ib1,Ib2,Ib3) = 0.0;  // zero out any existing equations
                            coeffLocal(mDiag0,Ib1,Ib2,Ib3) = 1.0;            
                            coeffLocal(mDiag1,Ib1,Ib2,Ib3) = 1.0;

              // --- EXTRAPOLATE GHOST LINES ---

                            for( int ghost=1; ghost<=numberOfGhostLines; ghost++ )
                            {
                                {
                                    assert( ok );
                                    getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                    bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                    coeffLocal(M0,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // --- fill in the coefficients of the extrapolation formula ---
                                        for( int me=0; me<=extrapOrder; me++ )
                                        {
                                            int m0 = me + M0.getBase(); 
                                            coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                            int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                            setEquationNumber(m0, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );      // macro to set equationNumber
                                        }
                                    } // end FOR_3D
                                }
                                {
                                    assert( ok );
                                    getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                    bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                    coeffLocal(M1,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // --- fill in the coefficients of the extrapolation formula ---
                                        for( int me=0; me<=extrapOrder; me++ )
                                        {
                                            int m0 = me + M1.getBase(); 
                                            coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                            int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                            setEquationNumber(m0, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );      // macro to set equationNumber
                                        }
                                    } // end FOR_3D
                                }
                            } // end for ghost

                        }
                        else if( mg.boundaryCondition(side,axis)==CgWave::neumann )
                        {
              // ------------ FILL NEUMANN BC ------------

                                printF("+++++ solveHelmholtzDirect: BC: FILL (grid,side,axis)=(%d,%d,%d) MATRIX COMPLEX NEUANN BC \n",grid,side,axis);
                                Range Rw(-halfWidth1,halfWidth1);
                                RealArray nCoeffr(Rw,Rw,Rw);
                                RealArray nCoeff2r(Rw,Rw,Rw); // for CBC
                                nCoeffr=0.; nCoeff2r=0.;
                // Unit normal on a Cartesian grid:
                                Real an1 = -is1;
                                Real an2 = -is2;
                                Real an3 = -is3;
                                if( isRectangular )
                                {
                                    if( orderOfAccuracy==2 ) 
                                    {
                                        const Real cx  = an1/(2.*dx[0]);                
                                        const Real cy  = an2/(2.*dx[1]);
                                        if( numberOfDimensions==2 )
                                        {
                                            nCoeffr( 0,-1,0) =        -1.*cy;
                                            nCoeffr(-1, 0,0) = -1.*cx;
                                            nCoeffr(+1, 0,0) =  1.*cx;
                                            nCoeffr( 0,+1,0) =         1.*cy;
                                        }
                                        else
                                        {
                      // --- THREE DIMENSIONS ---
                                            const Real cz  = an3/(2.*dx[2]);    
                                            nCoeffr( 0, 0,-1) =                 -1.*cz;
                                            nCoeffr( 0,-1, 0) =        -1.*cy;
                                            nCoeffr(-1, 0, 0) = -1.*cx;
                                            nCoeffr(+1, 0, 0) =  1.*cx;
                                            nCoeffr( 0,+1, 0) =         1.*cy;
                                            nCoeffr( 0, 0,+1) =                  1.*cz;
                                        }
                                    }
                                    else if( orderOfAccuracy==4 )
                                    {  
                                        const Real cx  = an1/(12.*dx[0]);                
                                        const Real cy  = an2/(12.*dx[1]);
                                        const Real cz  = an3/(12.*dx[2]);
                                        if( numberOfDimensions==2 )
                                        {
                                            nCoeffr( 0,-2,0) =     cy;
                                            nCoeffr( 0,-1,0) = -8.*cy;
                                            nCoeffr(-2, 0,0) =     cx;
                                            nCoeffr(-1, 0,0) = -8.*cx;
                                            nCoeffr(+1, 0,0) =  8.*cx;
                                            nCoeffr(+2, 0,0) =    -cx;
                                            nCoeffr( 0,+1,0) =  8.*cy;
                                            nCoeffr( 0,+2,0) =    -cy;
                                        }
                                        else
                                        {
                                            nCoeffr( 0,0,-2) =                   cz;
                                            nCoeffr( 0,0,-1) =               -8.*cz;
                                            nCoeffr( 0,-2,0) =            cy;
                                            nCoeffr( 0,-1,0) =        -8.*cy;
                                            nCoeffr(-2, 0,0) =     cx;
                                            nCoeffr(-1, 0,0) = -8.*cx;
                                            nCoeffr(+1, 0,0) =  8.*cx;
                                            nCoeffr(+2, 0,0) =    -cx;
                                            nCoeffr( 0,+1,0) =        8.*cy;
                                            nCoeffr( 0,+2,0) =          -cy;
                                            nCoeffr( 0,0,+1) =                8.*cz;
                                            nCoeffr( 0,0,+2) =                  -cz;
                                        }
                                    } 
                                    else
                                    {
                                        printF("solveHelmholtzDirect: FINISH COMPLEX NEUMANN BCfor this order of accuracy = %d\n",orderOfAccuracy);
                                        OV_ABORT("ERROR");
                                    }
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {              
                                        const int ghost=1; 
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // Specify that this a "real" equation on the first ghost line: 
                    // (A "real" equation has a possible non-zero right-hand-side)
                                        setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        ForStencil(m1,m2,m3)
                                        {
                      // -- Equation 1 : Real part 
                                            int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = nCoeffr(m1,m2,m3);
                                            int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                            setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                      // -- Equation 2 : imaginary part: 
                                            int mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) =  nCoeffr(m1,m2,m3);
                                            setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                        }
                                    } // end FOR_3D
                                }
                                else
                                {
                  //  -- COMPLEX NEUMANN BC -- curvilinear ---
                                    mg.update(MappedGrid::THEvertexBoundaryNormal);
                                    OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal); 
                                    realSerialArray xCoeff(M0,Ib1,Ib2,Ib3), yCoeff(M0,Ib1,Ib2,Ib3), zCoeff; 
                                    mgop.assignCoefficients(MappedGridOperators::xDerivative ,xCoeff, Ib1,Ib2,Ib3,0,0);
                                    mgop.assignCoefficients(MappedGridOperators::yDerivative ,yCoeff, Ib1,Ib2,Ib3,0,0);
                                    if( numberOfDimensions==3 )
                                    {
                                        zCoeff.redim(M0,Ib1,Ib2,Ib3);
                                        mgop.assignCoefficients(MappedGridOperators::zDerivative ,zCoeff, Ib1,Ib2,Ib3,0,0);
                                    }
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {              
                                        ForStencil(m1,m2,m3)
                                        {
                                            int m0 = M123(m1,m2,m3);
                                            nCoeffr(m1,m2,m3) = normal(i1,i2,i3,0)*xCoeff(m0,i1,i2,i3) 
                                                                                  +normal(i1,i2,i3,1)*yCoeff(m0,i1,i2,i3);
                                            if( numberOfDimensions==3 )
                                            {
                                                  nCoeffr(m1,m2,m3) += normal(i1,i2,i3,2)*zCoeff(m0,i1,i2,i3);
                                            }
                                        }
                                        const int ghost=1; 
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // Specify that this a "real" equation on the first ghost line: 
                    // (A "real" equation has a possible non-zero right-hand-side)
                                        setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        ForStencil(m1,m2,m3)
                                        {
                      // -- Equation 1 : Real part 
                                            int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = nCoeffr(m1,m2,m3);
                                            int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                            setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                      // -- Equation 2 : imaginary part: 
                                            int mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) =  nCoeffr(m1,m2,m3);
                                            setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                        }
                                    } // end FOR_3D
                                }
                                bool useCBC = orderOfAccuracy==4;
                                if( useCBC )
                                {
                  // -----------------------------
                  // --- FILL THE Neumann CBC ----
                  // -----------------------------
                  //  CBC: D_n( c^2 Delta u + omega^2 u ) = 0 
                  // => 
                  //  CBC: D_n( Delta(u) ) = 0 
                                    if( isRectangular )
                                    {
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            nCoeff2r=0.; 
                                            if( orderOfAccuracy==4 )
                                            {  
                                                Real cxxx  = an1/(2.*dx[0]*dx[0]*dx[0]);                
                                                Real cyyy  = an2/(2.*dx[1]*dx[1]*dx[1]); 
                                                Real czzz  = an3/(2.*dx[2]*dx[2]*dx[2]); 
                        // real part of equation
                                                if( numberOfDimensions==2 )
                                                {            
                                                    nCoeff2r( 0,-2,0) =             -cyyy;
                                                    nCoeff2r( 0,-1,0) =           2.*cyyy;
                                                    nCoeff2r(-2, 0,0) =    -cxxx;
                                                    nCoeff2r(-1, 0,0) =  2.*cxxx;
                                                    nCoeff2r(+1, 0,0) = -2.*cxxx;
                                                    nCoeff2r(+2, 0,0) =     cxxx;
                                                    nCoeff2r( 0,+1,0) =          -2.*cyyy;
                                                    nCoeff2r( 0,+2,0) =              cyyy;
                                                }
                                                else
                                                {
                          // ---- 3D -----
                                                    nCoeff2r( 0,0,-2) =                      -czzz;
                                                    nCoeff2r( 0,0,-1) =                    2.*czzz;
                                                    nCoeff2r( 0,-2,0) =             -cyyy;
                                                    nCoeff2r( 0,-1,0) =           2.*cyyy;
                                                    nCoeff2r(-2, 0,0) =    -cxxx;
                                                    nCoeff2r(-1, 0,0) =  2.*cxxx;
                                                    nCoeff2r(+1, 0,0) = -2.*cxxx;
                                                    nCoeff2r(+2, 0,0) =     cxxx;
                                                    nCoeff2r( 0,+1,0) =          -2.*cyyy;
                                                    nCoeff2r( 0,+2,0) =              cyyy;                        
                                                    nCoeff2r( 0,0,+1) =                   -2.*czzz;
                                                    nCoeff2r( 0,0,+2) =                       czzz;                        
                                                }
                                            } 
                                            else
                                            {
                                                printF("solveHelmholtzDirect: FINISH COMPLEX NEUMANN CBC for this order of accuracy = %d\n",orderOfAccuracy);
                                                OV_ABORT("ERROR");
                                            }
                                            const int ghost=2; 
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // Specify that this a "real" equation on the second ghost line: 
                      // (A "real" equation has a possible non-zero right-hand-side)
                                            setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            ForStencil(m1,m2,m3)
                                            {
                        // -- Equation 1 : Real part 
                                                int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                                coeffLocal(mr,i1m,i2m,i3m) = nCoeff2r(m1,m2,m3);
                                                int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                                setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                        // -- Equation 2 : imaginary part: 
                                                int mi  = M123CE(m1,m2,m3,ic2,eq2);                        // equation 2, component 2
                                                coeffLocal(mi,i1m,i2m,i3m) =  nCoeff2r(m1,m2,m3);
                                                setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                            }
                                        } // end FOR_3D
                                    }
                                    else
                                    {
                    // ----- COMPLEX NEUMANN CURVILINEAR CBC ----
                    // NOTE: >>>>>>> THIS MATCHES CODE IN implicit.bC <<<<<<<<<
                    // -------------------------------------------------
                    //  CBC: D_n( c^2 Delta u + omega^2 u ) = 0 
                    // => 
                    //  CBC: D_n( Delta(u) ) = 0 
                    //
                    // n1*D_x( u_xx+u_yy+u_zz ) + n2*D_y( u_xx+u_yy+u_zz ) + n3*D_z( u_xx+u_yy+u_zz )
                    // ------------------------------------
                                        Real dr[3]={1.,1.,1.};
                                        mg.update(MappedGrid::THEinverseVertexDerivative );
                    // unit square grid spacings: 
                                        for( int dir=0; dir<3; dir++ )
                                        {
                                            dr[dir]=mg.gridSpacing(dir);   
                                        }
                                        mg.update(MappedGrid::THEvertexBoundaryNormal);
                                        OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal);       
                                        OV_GET_SERIAL_ARRAY(Real,mg.inverseVertexDerivative(),rxLocal);
                    // macro to make the rxLocal array look 5-dimensional 
                                        #define DD(i1,i2,i3,m1,m2) rxLocal(i1,i2,i3,(m1)+numberOfDimensions*(m2))     
                    // ----- COMPUTE DERIVATIVES OF METRICS -----
                                        Range Rd2=numberOfDimensions*numberOfDimensions;
                                        RealArray ddx(Ib1,Ib2,Ib3,Rd2), ddy(Ib1,Ib2,Ib3,Rd2);
                                        mgop.derivative( MappedGridOperators::xDerivative,rxLocal,ddx,Ib1,Ib2,Ib3,Rd2);            
                                        mgop.derivative( MappedGridOperators::yDerivative,rxLocal,ddy,Ib1,Ib2,Ib3,Rd2);
                                        RealArray ddxx(Ib1,Ib2,Ib3,Rd2), ddxy(Ib1,Ib2,Ib3,Rd2), ddyy(Ib1,Ib2,Ib3,Rd2);    
                                        mgop.derivative( MappedGridOperators::xxDerivative,rxLocal,ddxx,Ib1,Ib2,Ib3,Rd2);            
                                        mgop.derivative( MappedGridOperators::xyDerivative,rxLocal,ddxy,Ib1,Ib2,Ib3,Rd2);            
                                        mgop.derivative( MappedGridOperators::yyDerivative,rxLocal,ddyy,Ib1,Ib2,Ib3,Rd2);             
                                        #define DDX(i1,i2,i3,m1,m2) ddx(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                                        #define DDY(i1,i2,i3,m1,m2) ddy(i1,i2,i3,(m1)+numberOfDimensions*(m2)) 
                                        #define DDXX(i1,i2,i3,m1,m2) ddxx(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                                        #define DDXY(i1,i2,i3,m1,m2) ddxy(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                                        #define DDYY(i1,i2,i3,m1,m2) ddyy(i1,i2,i3,(m1)+numberOfDimensions*(m2)) 
                    // Define stencils for parametric derivatives 
                                        Range R5 = Range(-2,2);
                                        RealArray rrrCoeff(R5), sssCoeff(R5);
                                        rrrCoeff=0.; sssCoeff=0.;
                    // D0(D+D-) stencil 
                                        rrrCoeff(-2) = -1./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff(-2) = -1./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff(-1) = +2./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff(-1) = +2./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff( 0) =  0.;                         sssCoeff( 0) =  0.;    
                                        rrrCoeff( 1) = -2./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff( 1) = -2./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff( 2) =  1./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff( 2) =  1./(2.*dr[1]*dr[1]*dr[1]);
                                        RealArray rrCoeff(R5), ssCoeff(R5);
                                        rrCoeff=0.; ssCoeff=0.;
                    // D+D-
                                        rrCoeff(-1) = 1./(dr[0]*dr[0]); ssCoeff(-1) = 1./(dr[1]*dr[1]); 
                                        rrCoeff( 0) =-2./(dr[0]*dr[0]); ssCoeff( 0) =-2./(dr[1]*dr[1]); 
                                        rrCoeff( 1) = 1./(dr[0]*dr[0]); ssCoeff( 1) = 1./(dr[1]*dr[1]); 
                                        RealArray rCoeff(R5), sCoeff(R5);
                                        rCoeff=0.; sCoeff=0.;
                    // Dz stencil 
                                        rCoeff(-1) = -1./(2.*dr[0]); sCoeff(-1) = -1./(2.*dr[1]); 
                                        rCoeff( 0) =  0.;            sCoeff( 0) =  0.;
                                        rCoeff( 1) =  1./(2.*dr[0]); sCoeff( 1) =  1./(2.*dr[1]); 
                    // Identity stencil 
                                        RealArray iCoeff(R5);
                                        iCoeff=0.;
                                        iCoeff(0)=1.; 
                                        if( numberOfDimensions==2 )
                                        {      
                                            FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                            {
                                                if( maskLocal(i1,i2,i3)>0 )
                                                {
                                                    Real rx    =    DD(i1,i2,i3,0,0);
                                                    Real ry    =    DD(i1,i2,i3,0,1);
                                                    Real rxx   =   DDX(i1,i2,i3,0,0);
                                                    Real rxy   =   DDY(i1,i2,i3,0,0);
                                                    Real ryy   =   DDY(i1,i2,i3,0,1);  // ry.y
                                                    Real rxxx  =  DDXX(i1,i2,i3,0,0);
                                                    Real rxxy  =  DDXY(i1,i2,i3,0,0);  // rx.xy
                                                    Real rxyy  =  DDYY(i1,i2,i3,0,0);  // rx.yy
                                                    Real ryyy  =  DDYY(i1,i2,i3,0,1);  // ry.yy
                          // Real rxxxx = DDXXX(i1,i2,i3,0,0);  // rx.xxx
                          // Real rxxyy = DDXYY(i1,i2,i3,0,1);  // ry.xyy
                          // Real ryyyy = DDYYY(i1,i2,i3,0,1);  // ry.yyy   
                                                    Real sx    =    DD(i1,i2,i3,1,0);
                                                    Real sy    =    DD(i1,i2,i3,1,1);
                                                    Real sxx   =   DDX(i1,i2,i3,1,0);
                                                    Real sxy   =   DDY(i1,i2,i3,1,0);
                                                    Real syy   =   DDY(i1,i2,i3,1,1);  
                                                    Real sxxx  =  DDXX(i1,i2,i3,1,0);
                                                    Real sxxy  =  DDXY(i1,i2,i3,1,0);
                                                    Real sxyy  =  DDYY(i1,i2,i3,1,0);  // sx.yy
                                                    Real syyy  =  DDYY(i1,i2,i3,1,1);  
                          // Real sxxxx = DDXXX(i1,i2,i3,1,0);  // sx.xxx
                          // Real sxxyy = DDXYY(i1,i2,i3,1,1);  // sy.xyy
                          // Real syyyy = DDYYY(i1,i2,i3,1,1);  // sy.yyy             
                                                    const Real an1 =  normal(i1,i2,i3,0);
                                                    const Real an2 =  normal(i1,i2,i3,1);
                          // ---- COEFFICIENTS OF 2D n.Grad( LAPLACIAN ) : from laplacianCoefficients.mpl ----
                                                    Real urrr = an1 * (pow(rx, 0.3e1) + ry * ry * rx) + an2 * (ry * rx * rx + pow(ry, 0.3e1));
                                                    Real urrs = an1 * (3 * rx * rx * sx + ry * (sy * rx + ry * sx) + sy * ry * rx) + an2 * (sy * rx * rx + 2 * ry * sx * rx + 3 * ry * ry * sy);
                                                    Real urss = an1 * (3 * rx * sx * sx + ry * sx * sy + sy * (sy * rx + ry * sx)) + an2 * (2 * sy * sx * rx + ry * sx * sx + 3 * ry * sy * sy);
                                                    Real usss = an1 * (pow(sx, 0.3e1) + sx * sy * sy) + an2 * (sy * sx * sx + pow(sy, 0.3e1));
                                                    Real urr = an1 * (3 * rx * rxx + ryy * rx + 2 * ry * rxy) + an2 * (2 * rxy * rx + ry * rxx + 3 * ry * ryy);
                                                    Real urs = an1 * (3 * sxx * rx + syy * rx + 3 * sx * rxx + 2 * sy * rxy + 2 * ry * sxy + ryy * sx) + an2 * (2 * sxy * rx + sy * rxx + 2 * sx * rxy + ry * sxx + 3 * syy * ry + 3 * sy * ryy);
                                                    Real uss = an1 * (3 * sx * sxx + sx * syy + 2 * sxy * sy) + an2 * (2 * sx * sxy + sxx * sy + 3 * sy * syy);
                                                    Real ur = an1 * (rxxx + rxyy) + an2 * (rxxy + ryyy);
                                                    Real us = an1 * (sxxx + sxyy) + an2 * (sxxy + syyy);
                                                    const int ghost=2; 
                                                    int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                          // Specify that this a "real" equation on the second ghost line: 
                          // (A "real" equation has a possible non-zero right-hand-side)
                                                    setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                                    setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                                    ForStencil(m1,m2,m3)
                                                    {
                                                        Real coeffm  = cSq*(  urrr * rrrCoeff(m1)*   iCoeff(m2)
                                                                                                + urrs *  rrCoeff(m1)*   sCoeff(m2)
                                                                                                + urss *   rCoeff(m1)*  ssCoeff(m2)
                                                                                                + usss *   iCoeff(m1)* sssCoeff(m2)
                                                                                                + urr  *  rrCoeff(m1)*   iCoeff(m2)
                                                                                                + urs  *   rCoeff(m1)*   sCoeff(m2)
                                                                                                + uss  *   iCoeff(m1)*  ssCoeff(m2)
                                                                                                + ur   *   rCoeff(m1)*   iCoeff(m2)
                                                                                                + us   *   iCoeff(m1)*   sCoeff(m2)
                                                                                                ); 
                            // -- Equation 1 : Real part 
                                                        int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                                        coeffLocal(mr,i1m,i2m,i3m) = coeffm;
                                                        int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                                        setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                            // -- Equation 2 : imaginary part: 
                                                        int mi  = M123CE(m1,m2,m3,ic2,eq2);                        // equation 2, component 2
                                                        coeffLocal(mi,i1m,i2m,i3m) =  coeffm;
                                                        setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                                    }
                                                } // end if mask
                                            } // end FOR_3D
                                        }
                                        else
                                        {
                      // --- COMPLEX NEUMANN CBC - CURVILINEAR --THREE DIMENSIONS -----
                                            RealArray rxza(I1,I2,I3,Rd2);
                                            mgop.derivative( MappedGridOperators::zDerivative,rxLocal,rxza,I1,I2,I3,Rd2);            
                                            #define DDZ(i1,i2,i3,m1,m2) rxza(i1,i2,i3,(m1)+numberOfDimensions*(m2))
                                            const int extra=1; 
                                            RealArray ddxz(I1,I2,I3,Rd2), ddyz(I1,I2,I3,Rd2), ddzz(I1,I2,I3,Rd2);         
                                            mgop.derivative( MappedGridOperators::xzDerivative,rxLocal,ddxz,I1,I2,I3,Rd2);            
                                            mgop.derivative( MappedGridOperators::yzDerivative,rxLocal,ddyz,I1,I2,I3,Rd2);            
                                            mgop.derivative( MappedGridOperators::zzDerivative,rxLocal,ddzz,I1,I2,I3,Rd2);             
                                            #define DDXZ(i1,i2,i3,m1,m2) ddxz(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                                            #define DDYZ(i1,i2,i3,m1,m2) ddyz(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                                            #define DDZZ(i1,i2,i3,m1,m2) ddzz(i1,i2,i3,(m1)+numberOfDimensions*(m2))  
                      // RealArray ddxxx(I1,I2,I3,Rd2), ddxyy(I1,I2,I3,Rd2), ddyyy(I1,I2,I3,Rd2);
                      // RealArray ddxzz(I1,I2,I3,Rd2), ddzzz(I1,I2,I3,Rd2), ddyzz(I1,I2,I3,Rd2);
                                            RealArray tttCoeff(R5);
                                            tttCoeff=0.; 
                      // D0(D+D-) stencil 
                                            tttCoeff(-2) = -1./(2.*dr[2]*dr[2]*dr[2]); 
                                            tttCoeff(-1) = +2./(2.*dr[2]*dr[2]*dr[2]); 
                                            tttCoeff( 0) =  0.;                        
                                            tttCoeff( 1) = -2./(2.*dr[2]*dr[2]*dr[2]); 
                                            tttCoeff( 2) =  1./(2.*dr[2]*dr[2]*dr[2]); 
                                            RealArray ttCoeff(R5);
                                            ttCoeff=0.;
                      // D+D-
                                            ttCoeff(-1) = 1./(dr[2]*dr[2]);
                                            ttCoeff( 0) =-2./(dr[2]*dr[2]);
                                            ttCoeff( 1) = 1./(dr[2]*dr[2]);
                                            RealArray tCoeff(R5);
                                            tCoeff=0.; 
                      // Dz stencil 
                                            tCoeff(-1) = -1./(2.*dr[2]);
                                            tCoeff( 0) =  0.;           
                                            tCoeff( 1) =  1./(2.*dr[2]);  
                                            FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                            {
                                                if( maskLocal(i1,i2,i3)>0 )
                                                {
                          // declareMetricDerivatives3d(r,0)
                          // declareMetricDerivatives3d(s,1)
                          // declareMetricDerivatives3d(t,2)
                                                    const Real an1 = normal(i1,i2,i3,0);
                                                    const Real an2 = normal(i1,i2,i3,1);
                                                    const Real an3 = normal(i1,i2,i3,2);
                                                    Real rx     =     DD(i1,i2,i3,0,0);
                                                    Real ry     =     DD(i1,i2,i3,0,1);
                                                    Real rz     =     DD(i1,i2,i3,0,2);
                                                    Real rxx    =    DDX(i1,i2,i3,0,0);
                                                    Real rxy    =    DDX(i1,i2,i3,0,1);  // .xy 
                                                    Real rxz    =    DDX(i1,i2,i3,0,2);  // .xz
                                                    Real ryy    =    DDY(i1,i2,i3,0,1);  // .yy
                                                    Real ryz    =    DDY(i1,i2,i3,0,2);  // .yz                 
                                                    Real rzz    =    DDZ(i1,i2,i3,0,2);  // .zz
                                                    Real rxxx   =   DDXX(i1,i2,i3,0,0);  // .xxx
                                                    Real rxxy   =   DDXX(i1,i2,i3,0,1);  // .xxy
                                                    Real rxyy   =   DDYY(i1,i2,i3,0,0);  // .xyy
                                                    Real ryyy   =   DDYY(i1,i2,i3,0,1);  // .yyy
                                                    Real rxxz   =   DDXX(i1,i2,i3,0,2);  // .xxz
                                                    Real rxzz   =   DDZZ(i1,i2,i3,0,1);  // .xzz
                                                    Real rzzz   =   DDZZ(i1,i2,i3,0,2);  // .zzz
                                                    Real ryyz   =   DDYY(i1,i2,i3,0,2);  // .yyz
                                                    Real ryzz   =   DDZZ(i1,i2,i3,0,1);  // .yzz
                          // Real rxxxx  =  DDXXX(i1,i2,i3,0,0);  // .xxxx
                          // Real rxxyy  =  DDXYY(i1,i2,i3,0,0);  // .xxyy
                          // Real ryyyy  =  DDYYY(i1,i2,i3,0,1);  // .yyy
                          // Real rxxzz  =  DDXZZ(i1,i2,i3,0,0);  // .xxzz
                          // Real rzzzz  =  DDZZZ(i1,i2,i3,0,2);  // .zzzz
                          // Real ryyzz  =  DDYZZ(i1,i2,i3,0,1);  // .yyzz                        
                                                    Real sx     =     DD(i1,i2,i3,1,0);
                                                    Real sy     =     DD(i1,i2,i3,1,1);
                                                    Real sz     =     DD(i1,i2,i3,1,2);
                                                    Real sxx    =    DDX(i1,i2,i3,1,0);
                                                    Real sxy    =    DDX(i1,i2,i3,1,1);  // .xy 
                                                    Real sxz    =    DDX(i1,i2,i3,1,2);  // .xz
                                                    Real syy    =    DDY(i1,i2,i3,1,1);  // .yy
                                                    Real syz    =    DDY(i1,i2,i3,1,2);  // .yz                 
                                                    Real szz    =    DDZ(i1,i2,i3,1,2);  // .zz
                                                    Real sxxx   =   DDXX(i1,i2,i3,1,0);  // .xxx
                                                    Real sxxy   =   DDXX(i1,i2,i3,1,1);  // .xxy
                                                    Real sxyy   =   DDYY(i1,i2,i3,1,0);  // .xyy
                                                    Real syyy   =   DDYY(i1,i2,i3,1,1);  // .yyy
                                                    Real sxxz   =   DDXX(i1,i2,i3,1,2);  // .xxz
                                                    Real sxzz   =   DDZZ(i1,i2,i3,1,1);  // .xzz
                                                    Real szzz   =   DDZZ(i1,i2,i3,1,2);  // .zzz
                                                    Real syyz   =   DDYY(i1,i2,i3,1,2);  // .yyz
                                                    Real syzz   =   DDZZ(i1,i2,i3,1,1);  // .yzz
                          // Real sxxxx  =  DDXXX(i1,i2,i3,1,0);  // .xxxx
                          // Real sxxyy  =  DDXYY(i1,i2,i3,1,0);  // .xxyy
                          // Real syyyy  =  DDYYY(i1,i2,i3,1,1);  // .yyy
                          // Real sxxzz  =  DDXZZ(i1,i2,i3,1,0);  // .xxzz
                          // Real szzzz  =  DDZZZ(i1,i2,i3,1,2);  // .zzzz
                          // Real syyzz  =  DDYZZ(i1,i2,i3,1,1);  // .yyzz                        
                                                    Real tx     =     DD(i1,i2,i3,2,0);
                                                    Real ty     =     DD(i1,i2,i3,2,1);
                                                    Real tz     =     DD(i1,i2,i3,2,2);
                                                    Real txx    =    DDX(i1,i2,i3,2,0);
                                                    Real txy    =    DDX(i1,i2,i3,2,1);  // .xy 
                                                    Real txz    =    DDX(i1,i2,i3,2,2);  // .xz
                                                    Real tyy    =    DDY(i1,i2,i3,2,1);  // .yy
                                                    Real tyz    =    DDY(i1,i2,i3,2,2);  // .yz                 
                                                    Real tzz    =    DDZ(i1,i2,i3,2,2);  // .zz
                                                    Real txxx   =   DDXX(i1,i2,i3,2,0);  // .xxx
                                                    Real txxy   =   DDXX(i1,i2,i3,2,1);  // .xxy
                                                    Real txyy   =   DDYY(i1,i2,i3,2,0);  // .xyy
                                                    Real tyyy   =   DDYY(i1,i2,i3,2,1);  // .yyy
                                                    Real txxz   =   DDXX(i1,i2,i3,2,2);  // .xxz
                                                    Real txzz   =   DDZZ(i1,i2,i3,2,1);  // .xzz
                                                    Real tzzz   =   DDZZ(i1,i2,i3,2,2);  // .zzz
                                                    Real tyyz   =   DDYY(i1,i2,i3,2,2);  // .yyz
                                                    Real tyzz   =   DDZZ(i1,i2,i3,2,1);  // .yzz
                          // Real txxxx  =  DDXXX(i1,i2,i3,2,0);  // .xxxx
                          // Real txxyy  =  DDXYY(i1,i2,i3,2,0);  // .xxyy
                          // Real tyyyy  =  DDYYY(i1,i2,i3,2,1);  // .yyy
                          // Real txxzz  =  DDXZZ(i1,i2,i3,2,0);  // .xxzz
                          // Real tzzzz  =  DDZZZ(i1,i2,i3,2,2);  // .zzzz
                          // Real tyyzz  =  DDYZZ(i1,i2,i3,2,1);  // .yyzz                
                          // ---- COEFFICIENTS OF 3D n.Grad( LAPLACIAN ): from laplacianCoefficients.mpl ----
                                                    Real urrr = an1 * (pow(rx, 0.3e1) + ry * ry * rx) + an2 * (ry * rx * rx + pow(ry, 0.3e1)) + an1 * rz * rz * rx + an2 * rz * rz * ry + an3 * (rz * rx * rx + rz * ry * ry + pow(rz, 0.3e1));
                                                    Real urrs = an1 * (3 * rx * rx * sx + ry * (sy * rx + ry * sx) + sy * ry * rx) + an2 * (sy * rx * rx + 2 * ry * sx * rx + 3 * ry * ry * sy) + an1 * (rz * (sz * rx + rz * sx) + sz * rz * rx) + an2 * (rz * (sz * ry + rz * sy) + sz * rz * ry) + an3 * (sz * rx * rx + 2 * rz * sx * rx + sz * ry * ry + 2 * rz * sy * ry + 3 * rz * rz * sz);
                                                    Real urss = an1 * (3 * rx * sx * sx + ry * sx * sy + sy * (sy * rx + ry * sx)) + an2 * (2 * sy * sx * rx + ry * sx * sx + 3 * ry * sy * sy) + an1 * (rz * sz * sx + sz * (sz * rx + rz * sx)) + an2 * (rz * sz * sy + sz * (sz * ry + rz * sy)) + an3 * (2 * sz * sx * rx + 2 * sz * sy * ry + rz * sx * sx + rz * sy * sy + 3 * rz * sz * sz);
                                                    Real usss = an1 * (pow(sx, 0.3e1) + sx * sy * sy) + an2 * (sy * sx * sx + pow(sy, 0.3e1)) + an1 * sz * sz * sx + an2 * sz * sz * sy + an3 * (sz * sx * sx + sz * sy * sy + pow(sz, 0.3e1));
                                                    Real urrt = an1 * (ry * (ty * rx + ry * tx) + ty * ry * rx + 3 * rx * rx * tx) + an2 * (ty * rx * rx + 2 * ry * tx * rx + 3 * ry * ry * ty) + an1 * (rz * (tz * rx + rz * tx) + tz * rz * rx) + an2 * (rz * (tz * ry + rz * ty) + tz * rz * ry) + an3 * (tz * rx * rx + 2 * rz * tx * rx + tz * ry * ry + 2 * rz * ty * ry + 3 * rz * rz * tz);
                                                    Real urtt = an1 * (ry * tx * ty + ty * (ty * rx + ry * tx) + 3 * rx * tx * tx) + an2 * (2 * ty * tx * rx + ry * tx * tx + 3 * ry * ty * ty) + an1 * (rz * tx * tz + tz * (tz * rx + rz * tx)) + an2 * (rz * ty * tz + tz * (tz * ry + rz * ty)) + an3 * (2 * tz * tx * rx + 2 * tz * ty * ry + rz * tx * tx + rz * ty * ty + 3 * rz * tz * tz);
                                                    Real uttt = an1 * (pow(tx, 0.3e1) + tx * ty * ty) + an2 * (ty * tx * tx + pow(ty, 0.3e1)) + an1 * tx * tz * tz + an2 * ty * tz * tz + an3 * (tz * tx * tx + tz * ty * ty + pow(tz, 0.3e1));
                                                    Real usst = an1 * (sy * (ty * sx + sy * tx) + ty * sx * sy + 3 * sx * sx * tx) + an2 * (ty * sx * sx + 2 * sy * tx * sx + 3 * sy * sy * ty) + an1 * (sz * (tz * sx + sz * tx) + tz * sz * sx) + an2 * (sz * (tz * sy + sz * ty) + tz * sz * sy) + an3 * (tz * sx * sx + 2 * sz * tx * sx + tz * sy * sy + 2 * sz * ty * sy + 3 * sz * sz * tz);
                                                    Real ustt = an1 * (sy * tx * ty + ty * (ty * sx + sy * tx) + 3 * sx * tx * tx) + an2 * (2 * ty * tx * sx + sy * tx * tx + 3 * sy * ty * ty) + an1 * (sz * tx * tz + tz * (tz * sx + sz * tx)) + an2 * (sz * ty * tz + tz * (tz * sy + sz * ty)) + an3 * (2 * tz * tx * sx + 2 * tz * ty * sy + sz * tx * tx + sz * ty * ty + 3 * sz * tz * tz);
                                                    Real urr = an1 * (3 * rx * rxx + ryy * rx + 2 * ry * rxy) + an2 * (2 * rxy * rx + ry * rxx + 3 * ry * ryy) + an1 * (rzz * rx + 2 * rz * rxz) + an2 * (rzz * ry + 2 * rz * ryz) + an3 * (2 * rxz * rx + rz * rxx + 2 * ryz * ry + rz * ryy + 3 * rz * rzz);
                                                    Real urs = an1 * (3 * sxx * rx + syy * rx + 3 * sx * rxx + 2 * sy * rxy + 2 * ry * sxy + ryy * sx) + an2 * (2 * sxy * rx + sy * rxx + 2 * sx * rxy + ry * sxx + 3 * syy * ry + 3 * sy * ryy) + an1 * (szz * rx + 2 * sz * rxz + 2 * rz * sxz + rzz * sx) + an2 * (szz * ry + 2 * sz * ryz + 2 * rz * syz + rzz * sy) + an3 * (2 * rx * sxz + sz * rxx + 2 * rxz * sx + 2 * ry * syz + sz * ryy + 2 * ryz * sy + rz * sxx + rz * syy + 3 * rz * szz + 3 * sz * rzz);
                                                    Real uss = an1 * (3 * sx * sxx + sx * syy + 2 * sxy * sy) + an2 * (2 * sx * sxy + sxx * sy + 3 * sy * syy) + an1 * (szz * sx + 2 * sz * sxz) + an2 * (szz * sy + 2 * sz * syz) + an3 * (2 * sxz * sx + sz * sxx + 2 * syz * sy + sz * syy + 3 * sz * szz);
                                                    Real urt = an1 * (3 * txx * rx + tyy * rx + 3 * tx * rxx + 2 * ty * rxy + 2 * ry * txy + ryy * tx) + an2 * (2 * txy * rx + ty * rxx + 2 * tx * rxy + ry * txx + 3 * tyy * ry + 3 * ty * ryy) + an1 * (tzz * rx + 2 * tz * rxz + 2 * rz * txz + rzz * tx) + an2 * (tzz * ry + 2 * tz * ryz + 2 * rz * tyz + rzz * ty) + an3 * (2 * txz * rx + tz * rxx + 2 * tx * rxz + 2 * tyz * ry + tz * ryy + 2 * ty * ryz + rz * txx + rz * tyy + 3 * tzz * rz + 3 * tz * rzz);
                                                    Real utt = an1 * (3 * tx * txx + tx * tyy + 2 * txy * ty) + an2 * (2 * tx * txy + txx * ty + 3 * ty * tyy) + an1 * (tx * tzz + 2 * txz * tz) + an2 * (ty * tzz + 2 * tyz * tz) + an3 * (2 * tx * txz + txx * tz + 2 * ty * tyz + tyy * tz + 3 * tz * tzz);
                                                    Real ust = an1 * (3 * txx * sx + tyy * sx + 3 * tx * sxx + 2 * ty * sxy + 2 * sy * txy + syy * tx) + an2 * (2 * txy * sx + ty * sxx + 2 * tx * sxy + sy * txx + 3 * tyy * sy + 3 * ty * syy) + an1 * (tzz * sx + 2 * tz * sxz + 2 * sz * txz + szz * tx) + an2 * (tzz * sy + 2 * tz * syz + 2 * sz * tyz + szz * ty) + an3 * (2 * txz * sx + tz * sxx + 2 * tx * sxz + 2 * tyz * sy + tz * syy + 2 * ty * syz + sz * txx + sz * tyy + 3 * tzz * sz + 3 * tz * szz);
                                                    Real ur = an1 * (rxxx + rxyy) + an2 * (rxxy + ryyy) + an1 * rxzz + an2 * ryzz + an3 * (rzzz + ryyz + rxxz);
                                                    Real us = an1 * (sxxx + sxyy) + an2 * (sxxy + syyy) + an1 * sxzz + an2 * syzz + an3 * (szzz + syyz + sxxz);
                                                    Real ut = an1 * (txyy + txxx) + an2 * (tyyy + txxy) + an1 * txzz + an2 * tyzz + an3 * (tzzz + tyyz + txxz);
                                                    const int ghost=2; 
                                                    int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                          // Specify that this a "real" equation on the second ghost line: 
                          // (A "real" equation has a possible non-zero right-hand-side)
                                                    setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                                    setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                                    ForStencil(m1,m2,m3)
                                                    {
                                                        Real coeffm  = cSq*( 
                                                                                                            urrr * rrrCoeff(m1)*   iCoeff(m2)*   iCoeff(m3) 
                                                                                                        + urrs *  rrCoeff(m1)*   sCoeff(m2)*   iCoeff(m3) 
                                                                                                        + urss *   rCoeff(m1)*  ssCoeff(m2)*   iCoeff(m3) 
                                                                                                        + usss *   iCoeff(m1)* sssCoeff(m2)*   iCoeff(m3) 
                                                                                                        + urrt *  rrCoeff(m1)*   iCoeff(m2)*   tCoeff(m3) 
                                                                                                        + urtt *   rCoeff(m1)*   iCoeff(m2)*  ttCoeff(m3) 
                                                                                                        + uttt *   iCoeff(m1)*   iCoeff(m2)* tttCoeff(m3) 
                                                                                                        + usst *   iCoeff(m1)*  ssCoeff(m2)*   tCoeff(m3) 
                                                                                                        + ustt *   iCoeff(m1)*   sCoeff(m2)*  ttCoeff(m3) 
                                                                                                        + urr  *  rrCoeff(m1)*   iCoeff(m2)*   iCoeff(m3) 
                                                                                                        + urs  *   rCoeff(m1)*   sCoeff(m2)*   iCoeff(m3) 
                                                                                                        + uss  *   iCoeff(m1)*  ssCoeff(m2)*   iCoeff(m3) 
                                                                                                        + urt  *   rCoeff(m1)*   iCoeff(m2)*   tCoeff(m3) 
                                                                                                        + ust  *   iCoeff(m1)*   sCoeff(m2)*   tCoeff(m3) 
                                                                                                        + utt  *   iCoeff(m1)*   iCoeff(m2)*  ttCoeff(m3)                                             
                                                                                                        + ur   *   rCoeff(m1)*   iCoeff(m2)*   iCoeff(m3) 
                                                                                                        + us   *   iCoeff(m1)*   sCoeff(m2)*   iCoeff(m3) 
                                                                                                        + ut   *   iCoeff(m1)*   iCoeff(m2)*   tCoeff(m3) 
                                                                                                );                                              
                            // -- Equation 1 : Real part 
                                                        int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                                        coeffLocal(mr,i1m,i2m,i3m) = coeffm;
                                                        int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                                        setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                            // -- Equation 2 : imaginary part: 
                                                        int mi  = M123CE(m1,m2,m3,ic2,eq2);                        // equation 2, component 2
                                                        coeffLocal(mi,i1m,i2m,i3m) =  coeffm;
                                                        setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                                    } // end for stencil
                                                } // end if mask
                                            } // end FOR_3D
                                        }
                                    }  // end Curvilinear
                                } // end useCBC
                // fill any extra ghost with extrapolation
                                int startGhost = orderOfAccuracy/2+1;
                                if( orderOfAccuracy==4 && !useCBC ) startGhost=orderOfAccuracy/2;
                                for( int ghost=startGhost; ghost<=numberOfGhostLines; ghost++ )
                                {
                                    {
                                        assert( ok );
                                        getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                        bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                        coeffLocal(M0,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // --- fill in the coefficients of the extrapolation formula ---
                                            for( int me=0; me<=extrapOrder; me++ )
                                            {
                                                int m0 = me + M0.getBase(); 
                                                coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                                int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                                setEquationNumber(m0, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );      // macro to set equationNumber
                                            }
                                        } // end FOR_3D
                                    }
                                    {
                                        assert( ok );
                                        getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                        bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                        coeffLocal(M1,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // --- fill in the coefficients of the extrapolation formula ---
                                            for( int me=0; me<=extrapOrder; me++ )
                                            {
                                                int m0 = me + M1.getBase(); 
                                                coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                                int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                                setEquationNumber(m0, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );      // macro to set equationNumber
                                            }
                                        } // end FOR_3D
                                    }
                                } // end for ghost 

                            printF("+++++ solveHelmholtzDirect BC: FILL MATRIX BC FOR (grid,side,axis)=(%d,%d,%d) NEUMANN\n",grid,side,axis);
              // OV_ABORT("FINISH ME");

              // mg.update(MappedGrid::THEvertexBoundaryNormal);
              // OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal); 

              // realSerialArray xCoeff(M0,Ib1,Ib2,Ib3), yCoeff(M0,Ib1,Ib2,Ib3), zCoeff; 
              // mgop.assignCoefficients(MappedGridOperators::xDerivative ,xCoeff, Ib1,Ib2,Ib3,0,0);
              // mgop.assignCoefficients(MappedGridOperators::yDerivative ,yCoeff, Ib1,Ib2,Ib3,0,0);
              // if( numberOfDimensions==3 )
              // {
              //   zCoeff.redim(M0,Ib1,Ib2,Ib3);
              //   mgop.assignCoefficients(MappedGridOperators::zDerivative ,zCoeff, Ib1,Ib2,Ib3,0,0);
              // }

              // FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
              // {
                                    
              //   int i1m=i1-is1, i2m=i2-is2, i3m=i3-is3; //  ghost point is (i1m,i2m,i3m)

              //   // Specify that this a "real" equation on the first ghost line: 
              //   // (A "real" equation has a possible non-zero right-hand-side)
              //   setClassify(e,i1m,i2m,i3m, SparseRepForMGF::ghost1);              

              //   ForStencil(m1,m2,m3)
              //   {
              //     int m  = M123(m1,m2,m3);        // the single-component coeff-index
                                    
              //     coeffLocal(m,i1m,i2m,i3m) = normal(i1,i2,i3,0)*xCoeff(m,i1,i2,i3) + normal(i1,i2,i3,1)*yCoeff(m,i1,i2,i3);
              //     if( numberOfDimensions==3 )
              //       coeffLocal(m,i1m,i2m,i3m) += normal(i1,i2,i3,2)*zCoeff(m,i1,i2,i3);

              //     // Specify that the above coeff value is the coefficient of component ic at the grid point (j1,j2,j3).
              //     int j1=i1+m1, j2=i2+m2, j3=i3+m3;                       // the stencil is centred on the boundary pt (i1,i2,i3)
              //     setEquationNumber(m, e,i1m,i2m,i3m,  ic,j1,j2,j3 );      // macro to set equationNumber
              //   }

              // } // end FOR_3D

              // // fill ghost 2 with extrapolation
              // for( int ghost=2; ghost<=numberOfGhostLines; ghost++ )
              // {
              //   fillGhostExtrapolation(eq1,ic1,M0,ghost);
              //   fillGhostExtrapolation(eq2,ic2,M1,ghost);              
              // } // end for ghost


                        }
                        else if( mg.boundaryCondition(side,axis)==CgWave::absorbing || 
                                          mg.boundaryCondition(side,axis)==CgWave::abcEM2 )
                        {

              //---- FILL IN THE EM RADIATION BCS ----
                                printF("+++++ solveHelmholtzDirect: BC: FILL MATRIX BC FOR (grid,side,axis)=(%d,%d,%d) ABSORBING/EM2, c=%e\n",grid,side,axis,c);
                // EM2 
                //     c D+xD-x + .5*c D+yD-y - is*I*sgn*omega* D0x = 0 
                // 
                // Engquist-Majda order2 scheme
                //  D+t (-D0x W^n) + D+xD-x .5*(W^{n+1} + W^n ) + .5* D+yD-y .5*(W^{n+1} + W^n ) = 0 : left 
                //  D+t ( D0x W^n) + D+xD-x .5*(W^{n+1} + W^n ) + .5* D+yD-y .5*(W^{n+1} + W^n ) = 0 : right                
                //
                //   - D0x + c D+xD-x + .5*c D+yD-y  : left 
                //     D0x + c D+xD-x + .5*c D+yD-y  : right
                 // *** FINISH ME ***
                                Real ca = c; // c * 0.;
                // if( par.adjustOmega )
                //   ca = c*tan(par.frequencyArray(1)*dt/2)/(par.frequencyArraySaved(1)*dt/2); % adjust c for dt errors 
                // end
                // res = -is*(unx-ucx)/dt + (.5*c)*( unxx + ucxx) + (.25*c)*( unyy + ucyy );
                                Range Rw(-halfWidth1,halfWidth1);
                                RealArray abcCoeffr(Rw,Rw,Rw), abcCoeffi(Rw,Rw,Rw);
                                RealArray abcCoeff2r(Rw,Rw,Rw), abcCoeff2i(Rw,Rw,Rw); // for CBC
                                abcCoeffr=0.; abcCoeffi=0.; abcCoeff2r=0.; abcCoeff2i=0.; 
                // EM2: BC: 
                //     -is*(u).xt +  c( Dxx u + .5*Dyy u ) = 0
                // => 
                //   - is* i * omega*omegaSign* Dx u + c( Dxx u + .5*Dyy u ) = 0
                //  
                // u = ur + i*ui : 
                //     is* omega*omegaSign* Dx ui + c( Dxx ur + .5*Dyy ur ) = 0 
                //    -is* omega*omegaSign* Dx ur + c( Dxx ui + .5*Dyy ui ) = 0 
                //             
                                if( isRectangular )
                                {
                                    if( orderOfAccuracy==2 ) 
                                    {
                                        const Real cxx = axis==0 ? ca/(dx[0]*dx[0]) : .5*ca/(dx[0]*dx[0]);
                                        const Real cyy = axis==1 ? ca/(dx[1]*dx[1]) : .5*ca/(dx[1]*dx[1]);
                                        const Real cx  = axis==0 ? is1*omega/(2.*dx[0]) : 0.;                
                                        const Real cy  = axis==1 ? is2*omega/(2.*dx[1]) : 0.;
                                        if( numberOfDimensions==2 )
                                        {
                      // real part of equation
                                            abcCoeffr( 0,-1,0) =         1.*cyy;
                                            abcCoeffr(-1, 0,0) = 1.*cxx;
                                            abcCoeffr( 0, 0,0) =-2.*cxx -2.*cyy;
                                            abcCoeffr(+1, 0,0) = 1.*cxx;
                                            abcCoeffr( 0,+1,0) =         1.*cyy;
                      // imaginary part of equation
                                            abcCoeffi( 0,-1,0) =        -1.*cy;
                                            abcCoeffi(-1, 0,0) = -1.*cx;
                                            abcCoeffi(+1, 0,0) =  1.*cx;
                                            abcCoeffi( 0,+1,0) =         1.*cy;
                                        }
                                        else
                                        {
                      // --- THREE DIMENSIONS ---
                                            const Real czz = axis==2 ? ca/(dx[2]*dx[2]) : .5*ca/(dx[2]*dx[2]);
                                            const Real cz  = axis==2 ? is3*omega/(2.*dx[2]) : 0.;    
                      // real part of equation
                                            abcCoeffr( 0, 0,-1) =                 1.*czz;
                                            abcCoeffr( 0,-1, 0) =         1.*cyy;
                                            abcCoeffr(-1, 0, 0) = 1.*cxx;
                                            abcCoeffr( 0, 0, 0) =-2.*cxx -2.*cyy -2.*czz;
                                            abcCoeffr(+1, 0, 0) = 1.*cxx;
                                            abcCoeffr( 0,+1, 0) =         1.*cyy;
                                            abcCoeffr( 0, 0,+1) =                 1.*czz;
                      // imaginary part of equation
                                            abcCoeffi( 0, 0,-1) =                 -1.*cz;
                                            abcCoeffi( 0,-1, 0) =        -1.*cy;
                                            abcCoeffi(-1, 0, 0) = -1.*cx;
                                            abcCoeffi(+1, 0, 0) =  1.*cx;
                                            abcCoeffi( 0,+1, 0) =         1.*cy;
                                            abcCoeffi( 0, 0,+1) =                  1.*cz;
                                        }
                                    }
                                    else if( orderOfAccuracy==4 )
                                    {  
                                        const Real cxx = axis==0 ? ca/(12.*dx[0]*dx[0]) : .5*ca/(12.*dx[0]*dx[0]);
                                        const Real cyy = axis==1 ? ca/(12.*dx[1]*dx[1]) : .5*ca/(12.*dx[1]*dx[1]);
                                        const Real czz = axis==2 ? ca/(12.*dx[2]*dx[2]) : .5*ca/(12.*dx[2]*dx[2]);
                                        const Real cx  = axis==0 ? is1*omega/(12.*dx[0]) : 0.;                
                                        const Real cy  = axis==1 ? is2*omega/(12.*dx[1]) : 0.;
                                        const Real cz  = axis==2 ? is3*omega/(12.*dx[2]) : 0.;
                   // Real cxxxx = axis==0 ? ca/(dx[0]*dx[0]*dx[0]*dx[0]) : 0.;
                   // Real cyyyy = axis==1 ? ca/(dx[1]*dx[1]*dx[1]*dx[1]) : 0.;
                   // Real cxxyy =        .5*ca/(dx[0]*dx[0]*dx[1]*dx[1]);
                   // Real cxxx  = axis==0 ? is1*omega/(2.*dx[0]*dx[0]*dx[0]) : 0.;                
                   // Real cyyy  = axis==1 ? is2*omega/(2.*dx[1]*dx[1]*dx[1]) : 0.; 
                    // cxxxx=0.; cyyyy=0.; 
                    // cxxyy=0.; // ** TEST 
                    // printF("solveHelmDirect: fill EM BCs order=4 (side,axis)=(%d,%d) cxxx=%g, cyyy=%g\n",side,axis,cxxx,cyyy);                 
                                        if( numberOfDimensions==2 )
                                        {
                      // real part of equation
                                            abcCoeffr( 0,-2,0) =            -cyy;
                                            abcCoeffr( 0,-1,0) =         16.*cyy;
                                            abcCoeffr(-2, 0,0) =    -cxx;
                                            abcCoeffr(-1, 0,0) = 16.*cxx;
                                            abcCoeffr( 0, 0,0) =-30.*cxx -30.*cyy;
                                            abcCoeffr(+1, 0,0) = 16.*cxx;
                                            abcCoeffr(+2, 0,0) =    -cxx;
                                            abcCoeffr( 0,+1,0) =         16.*cyy;
                                            abcCoeffr( 0,+2,0) =            -cyy;
                      // imaginary part of equation
                                            abcCoeffi( 0,-2,0) =     cy;
                                            abcCoeffi( 0,-1,0) = -8.*cy;
                                            abcCoeffi(-2, 0,0) =     cx;
                                            abcCoeffi(-1, 0,0) = -8.*cx;
                                            abcCoeffi(+1, 0,0) =  8.*cx;
                                            abcCoeffi(+2, 0,0) =    -cx;
                                            abcCoeffi( 0,+1,0) =  8.*cy;
                                            abcCoeffi( 0,+2,0) =    -cy;
                                        }
                                        else
                                        {
                      // real part of equation
                                            abcCoeffr( 0,0,-2) =                      -czz;
                                            abcCoeffr( 0,0,-1) =                   16.*czz;
                                            abcCoeffr( 0,-2,0) =            -cyy;
                                            abcCoeffr( 0,-1,0) =         16.*cyy;
                                            abcCoeffr(-2, 0,0) =    -cxx;
                                            abcCoeffr(-1, 0,0) = 16.*cxx;
                                            abcCoeffr( 0, 0,0) =-30.*cxx -30.*cyy -30.*czz;
                                            abcCoeffr(+1, 0,0) = 16.*cxx;
                                            abcCoeffr(+2, 0,0) =    -cxx;
                                            abcCoeffr( 0,+1,0) =         16.*cyy;
                                            abcCoeffr( 0,+2,0) =            -cyy;
                                            abcCoeffr( 0,0,+1) =                   16.*czz;
                                            abcCoeffr( 0,0,+2) =                      -czz;
                      // imaginary part of equation
                                            abcCoeffi( 0,0,-2) =                   cz;
                                            abcCoeffi( 0,0,-1) =               -8.*cz;
                                            abcCoeffi( 0,-2,0) =            cy;
                                            abcCoeffi( 0,-1,0) =        -8.*cy;
                                            abcCoeffi(-2, 0,0) =     cx;
                                            abcCoeffi(-1, 0,0) = -8.*cx;
                                            abcCoeffi(+1, 0,0) =  8.*cx;
                                            abcCoeffi(+2, 0,0) =    -cx;
                                            abcCoeffi( 0,+1,0) =        8.*cy;
                                            abcCoeffi( 0,+2,0) =          -cy;
                                            abcCoeffi( 0,0,+1) =                8.*cz;
                                            abcCoeffi( 0,0,+2) =                  -cz;
                                        }
                                    } 
                                    else
                                    {
                                        printF("solveHelmholtzDirect: FINISH radiation BC EM2 for this order of accuracy = %d\n",orderOfAccuracy);
                                        OV_ABORT("ERROR");
                                    }
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {              
                                        const int ghost=1; 
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // Specify that this a "real" equation on the first ghost line: 
                    // (A "real" equation has a possible non-zero right-hand-side)
                                        setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        ForStencil(m1,m2,m3)
                                        {
                      // -- Equation 1 : Real part 
                      //     is* omega*omegaSign* Dx ui + c( Dxx ur + .5*Dyy ur ) = 0 
                                            int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = abcCoeffr(m1,m2,m3);
                                            int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                            setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                            int mi  = M123CE(m1,m2,m3,ic2,eq1);                        // equation 1, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) = -abcCoeffi(m1,m2,m3);         // *CHECK SIGN 
                                            setEquationNumber(mi, eq1,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                      // -- Equation 2 : imaginary part: 
                      //    -is* omega*omegaSign* Dx ur + c( Dxx ui + .5*Dyy ui ) = 0   
                                            mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) =  abcCoeffr(m1,m2,m3);
                                            setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                            mr  = M123CE(m1,m2,m3,ic1,eq2);                            // equation 2, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = +abcCoeffi(m1,m2,m3);
                                            setEquationNumber(mr, eq2,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                        }
                                    } // end FOR_3D
                                }
                                else
                                {
                                    printF("solveHelmholtzDirect:: FILL Engquist Majda RMC -- CURVILINEAR \n");
                  // ---------------------------------------------------------
                  //     ----- Engquist Majda BC : curvilinear -----
                  // 
                  //   i omega D_n u = c*Dnn u + (.5*c)( L - Dnn ) u 
                  //    where 
                  //         u = ur + i ui 
                  // Real part: 
                  //     -omega* Dn ui = c*Dnn ur + .5*c*( L - Dnn) ur 
                  // Imag part:
                  //    +omega* Dn ur = c*Dnn ui + .5*c*( L - Dnn ) ui   
                  // ---------------------------------------------------------
                                    const int is = isv[axis];
                                    RealArray nCoeffr(Rw,Rw,Rw), nnCoeffr(Rw,Rw,Rw);
                                    nCoeffr=0.; nnCoeffr=0.; 
                                    mg.update(MappedGrid::THEinverseVertexDerivative );
                  // Real dr[3]={1.,1.,1.};
                  // // unit square grid spacings: 
                  // for( int dir=0; dir<3; dir++ )
                  // {
                  //   dr[dir]=mg.gridSpacing(dir);   
                  // }
                  // mg.update(MappedGrid::THEvertexBoundaryNormal);
                  // OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal);       
                                    OV_GET_SERIAL_ARRAY(Real,mg.inverseVertexDerivative(),rxLocal);
                  // macro to make the rxLocal array look 5-dimensional 
                                    #define DD(i1,i2,i3,m1,m2) rxLocal(i1,i2,i3,(m1)+numberOfDimensions*(m2))     
                                    mg.update(MappedGrid::THEvertexBoundaryNormal);
                                    OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal); 
                  // rCoeff holds D_r, D_s or D_t 
                                    realSerialArray rCoeff(M0,Ib1,Ib2,Ib3), rrCoeff(M0,Ib1,Ib2,Ib3);
                                    if( axis==0 )
                                    {
                                        mgop.assignCoefficients(MappedGridOperators::r1Derivative  ,rCoeff,  Ib1,Ib2,Ib3,0,0);
                                        mgop.assignCoefficients(MappedGridOperators::r1r1Derivative,rrCoeff, Ib1,Ib2,Ib3,0,0);
                                    }
                                    else if( axis==1 )
                                    {
                                        mgop.assignCoefficients(MappedGridOperators::r2Derivative  ,rCoeff,  Ib1,Ib2,Ib3,0,0);
                                        mgop.assignCoefficients(MappedGridOperators::r2r2Derivative,rrCoeff, Ib1,Ib2,Ib3,0,0);      
                                    }
                                    else
                                    {
                                        mgop.assignCoefficients(MappedGridOperators::r3Derivative  ,rCoeff,  Ib1,Ib2,Ib3,0,0);
                                        mgop.assignCoefficients(MappedGridOperators::r3r3Derivative,rrCoeff, Ib1,Ib2,Ib3,0,0);      
                                    }
                                    realSerialArray lapCoeff(M0,Ib1,Ib2,Ib3);
                                    mgop.assignCoefficients( MappedGridOperators::laplacianOperator,lapCoeff,Ib1,Ib2,Ib3,0,0);
                  // realSerialArray xxCoeff(M0,Ib1,Ib2,Ib3), yyCoeff(M0,Ib1,Ib2,Ib3), zzCoeff; 
                  // mgop.assignCoefficients(MappedGridOperators::xxDerivative ,xxCoeff, Ib1,Ib2,Ib3,0,0);
                  // mgop.assignCoefficients(MappedGridOperators::yyDerivative ,yyCoeff, Ib1,Ib2,Ib3,0,0);
                  // if( numberOfDimensions==3 )
                  // {
                  //   zzCoeff.redim(M0,Ib1,Ib2,Ib3);
                  //   mgop.assignCoefficients(MappedGridOperators::zzDerivative ,zzCoeff, Ib1,Ib2,Ib3,0,0);
                  // }
                                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                    {              
                                        ForStencil(m1,m2,m3)
                                        {
                                            int m0 = M123(m1,m2,m3);
                                            Real normRx;
                                            if( numberOfDimensions==2 )
                                            {
                                                normRx = sqrt( SQR(DD(i1,i2,i3,axis,0)) + SQR(DD(i1,i2,i3,axis,1)) );
                        // lapCoeff(m1,m2,m3) = xxCoeff(m0,i1,i2,i3) + yyCoeff(m0,i1,i2,i3);
                                            }
                                            else
                                            {
                                                normRx = sqrt( SQR(DD(i1,i2,i3,axis,0)) + SQR(DD(i1,i2,i3,axis,1)) + SQR(DD(i1,i2,i3,axis,2)) );
                        // lapCoeff(m1,m2,m3) = xxCoeff(m0,i1,i2,i3) + yyCoeff(m0,i1,i2,i3) + zzCoeff(m0,i1,i2,i3);
                                            }
                                            nCoeffr(m1,m2,m3) = -is*normRx*rCoeff(m0,i1,i2,i3);  // approximation to D_n 
                                            nnCoeffr(m1,m2,m3) = SQR(normRx)*rrCoeff(m0,i1,i2,i3); // D_n^2 
                                        }
                                        const int ghost=1; 
                                        int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                    // Specify that this a "real" equation on the first ghost line: 
                    // (A "real" equation has a possible non-zero right-hand-side)
                                        setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                                        ForStencil(m1,m2,m3)
                                        {
                                            int m0 = M123(m1,m2,m3); 
                      // -- Equation 1 : Real part 
                      //    - omega* Dn ui = c* Dnn ur + .5*c*(L -Dnn) ur 
                                            int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = ca*nnCoeffr(m1,m2,m3) + .5*ca*( lapCoeff(m0,i1,i2,i3) - nnCoeffr(m1,m2,m3) );
                                            int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                            setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                            int mi  = M123CE(m1,m2,m3,ic2,eq1);                        // equation 1, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) = omega*nCoeffr(m1,m2,m3);      // *check sign**   
                                            setEquationNumber(mi, eq1,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                      // -- Equation 2 : imaginary part: 
                      //    +omega* Dn ur = c*Dnn ui + .5*c*( L - Dnn ) ui = 0   
                                            mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                            coeffLocal(mi,i1m,i2m,i3m) =  ca*nnCoeffr(m1,m2,m3) + .5*ca*( lapCoeff(m0,i1,i2,i3) - nnCoeffr(m1,m2,m3) );
                                            setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                            mr  = M123CE(m1,m2,m3,ic1,eq2);                            // equation 2, component 1
                                            coeffLocal(mr,i1m,i2m,i3m) = -omega*nCoeffr(m1,m2,m3);      // *check sign**   
                                            setEquationNumber(mr, eq2,i1m,i2m,i3m,  ic1,j1,j2,j3 );  
                                        }
                                    } // end FOR_3D
                                }
                // if( false )
                // {
                //   ::display(abcCoeffr,"abcCoeffr");
                //   ::display(abcCoeffi,"abcCoeffi");
                // }              
                // Dec 17, 2025 -- we now use CBC for explicit time-stepping (but one-sided u.xxyy)
                                bool useCBC = orderOfAccuracy==4;
                // if( timeSteppingMethod==CgWave::explicitTimeStepping )  // turn off Dec 17, 2025
                //   useCBC=false;  // currently explicit EM order 4 uses extrap5
                                if( useCBC )
                                {
                  // ------------------------
                  // --- FILL THE EM CBC ----
                  // ------------------------
                                    if( isRectangular )
                                    {
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            abcCoeff2r=0.; abcCoeff2i=0.; 
                                            if( orderOfAccuracy==4 )
                                            {  
                                                const Real cxx = axis==0 ? ca/(12.*dx[0]*dx[0]) : .5*ca/(12.*dx[0]*dx[0]);
                                                const Real cyy = axis==1 ? ca/(12.*dx[1]*dx[1]) : .5*ca/(12.*dx[1]*dx[1]);
                                                const Real czz = axis==2 ? ca/(12.*dx[2]*dx[2]) : .5*ca/(12.*dx[2]*dx[2]);
                                                const Real cx  = axis==0 ? is1*omega/(12.*dx[0]) : 0.;                
                                                const Real cy  = axis==1 ? is2*omega/(12.*dx[1]) : 0.;
                                                const Real cz  = axis==2 ? is3*omega/(12.*dx[2]) : 0.;
                                                Real cxxxx = axis==0 ? ca/(dx[0]*dx[0]*dx[0]*dx[0]) : 0.;
                                                Real cyyyy = axis==1 ? ca/(dx[1]*dx[1]*dx[1]*dx[1]) : 0.;
                                                Real czzzz = axis==2 ? ca/(dx[2]*dx[2]*dx[2]*dx[2]) : 0.;
                                                Real cxxyy = ( axis==0 || axis==1 ) ? .5*ca/(dx[0]*dx[0]*dx[1]*dx[1]) : 0.;
                                                Real cxxzz = ( axis==0 || axis==2 ) ? .5*ca/(dx[0]*dx[0]*dx[2]*dx[2]) : 0;
                                                Real cyyzz = ( axis==1 || axis==2 ) ? .5*ca/(dx[1]*dx[1]*dx[2]*dx[2]) : 0;
                                                Real cxxx  = axis==0 ? is1*omega/(2.*dx[0]*dx[0]*dx[0]) : 0.;                
                                                Real cyyy  = axis==1 ? is2*omega/(2.*dx[1]*dx[1]*dx[1]) : 0.; 
                                                Real czzz  = axis==2 ? is3*omega/(2.*dx[2]*dx[2]*dx[2]) : 0.; 
                        // *** TEMP ***
                        // cxxyy=0.; cxxzz=0.; cyyzz=0.;
                        // cxxzz=0.; cyyzz=0.;
                        // *** CBC ****
                        // real part of equation
                                                if( numberOfDimensions==2 )
                                                {            
                                                    abcCoeff2r(-1,-1,0) =  0.;
                                                    abcCoeff2r(+1,-1,0) =  0.;
                                                    abcCoeff2r( 0,-2,0) =               cyyyy;
                                                    abcCoeff2r( 0,-1,0) =           -4.*cyyyy;
                                                    abcCoeff2r(-2, 0,0) =     cxxxx;
                                                    abcCoeff2r(-1, 0,0) = -4.*cxxxx;
                                                    abcCoeff2r( 0, 0,0) =  6.*cxxxx +6.*cyyyy;
                                                    abcCoeff2r(+1, 0,0) = -4.*cxxxx;
                                                    abcCoeff2r(+2, 0,0) =     cxxxx;
                                                    abcCoeff2r( 0,+1,0) =           -4.*cyyyy;
                                                    abcCoeff2r( 0,+2,0) =               cyyyy;
                                                    abcCoeff2r(-1,+1,0) = 0.;
                                                    abcCoeff2r(+1,+1,0) = 0.;                 
                          // -- ADD u.xxyy term 
                                                    int ksv[2], &ks1=ksv[0], &ks2=ksv[1];
                                                    ks1=0, ks2=0; // centered stencil
                                                    if( useOneSidedXXYY )
                                                    { 
                            // The CBC for EM2 at order 4 uses a one-sided approx to u.xxyy
                            //           X--X--X
                            //           |     |     G=ghost, B=boundary point (i1,i2)
                            //     G--G--B--X--X     B,X = stencil for u.xxyy on left face 
                            //           |     |
                            //           X--X--X                        
                                                        ks1=is1; ks2=is2;  // shift stencil inward from the boundary
                            // check for corners and do an additional shift so only boundary and interior points are used
                                                        int axisp1 = (axis+1) % mg.numberOfDimensions(); // adjacent axis
                                                        for( int side2=0; side2<=1; side2++ )            // adjacent sides
                                                        {
                                                            if( iv[axisp1]==mg.gridIndexRange(side2,axisp1) && mg.boundaryCondition(side2,axisp1)>0 )
                                                            {
                                                                ksv[axisp1] = 1-2*side2;
                                // printF("solveHelmholtzDirect: useOneSided u.xxyy (i1,i2)=%3d,%3d) (side,side2)=(%2d,%2d) (ks1,ks2)=(%2d,%2d)\n",i1,i2,side,side2,ks1,ks2);
                                                            }
                                                        }
                                                    }
                          // printF("solveHelmholtzDirect: useOneSided u.xxyy (side,axis)=(%d,%d) (i1,i2)=%3d,%3d) (ks1,ks2)=(%2d,%2d)\n",side,axis,i1,i2,ks1,ks2);
                                                    abcCoeff2r(-1+ks1,-1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r(+1+ks1,-1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r( 0+ks1,-1+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r(-1+ks1, 0+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r( 0+ks1, 0+ks2,0) +=  +4.*cxxyy;
                                                    abcCoeff2r(+1+ks1, 0+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r( 0+ks1,+1+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r(-1+ks1,+1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r(+1+ks1,+1+ks2,0) +=      cxxyy;
                          // imaginary part of equation
                                                    abcCoeff2i( 0,-2,0) =             -cyyy;
                                                    abcCoeff2i( 0,-1,0) =           2.*cyyy;
                                                    abcCoeff2i(-2, 0,0) =    -cxxx;
                                                    abcCoeff2i(-1, 0,0) =  2.*cxxx;
                                                    abcCoeff2i(+1, 0,0) = -2.*cxxx;
                                                    abcCoeff2i(+2, 0,0) =     cxxx;
                                                    abcCoeff2i( 0,+1,0) =          -2.*cyyy;
                                                    abcCoeff2i( 0,+2,0) =              cyyy;
                                                }
                                                else
                                                {
                           // ---- 3D -----
                                                    abcCoeff2r(-1,-1,0) =  0.;
                                                    abcCoeff2r(+1,-1,0) =  0.; 
                                                    abcCoeff2r(-1,0,-1) =  0.;
                                                    abcCoeff2r(+1,0,-1) =  0.;
                                                    abcCoeff2r(0,-1,-1) =  0.;
                                                    abcCoeff2r(0,+1,-1) =  0.;
                                                    abcCoeff2r( 0,0,-2) =                         czzzz;
                                                    abcCoeff2r( 0,0,-1) =                     -4.*czzzz;
                                                    abcCoeff2r( 0,-2,0) =               cyyyy;
                                                    abcCoeff2r( 0,-1,0) =           -4.*cyyyy;
                                                    abcCoeff2r(-2, 0,0) =     cxxxx;
                                                    abcCoeff2r(-1, 0,0) = -4.*cxxxx;
                                                    abcCoeff2r( 0, 0,0) =  6.*cxxxx +6.*cyyyy +6.*czzzz;
                                                    abcCoeff2r(+1, 0,0) = -4.*cxxxx;
                                                    abcCoeff2r(+2, 0,0) =     cxxxx;
                                                    abcCoeff2r( 0,+1,0) =           -4.*cyyyy;
                                                    abcCoeff2r( 0,+2,0) =               cyyyy;
                                                    abcCoeff2r( 0,0,+1) =                     -4.*czzzz;
                                                    abcCoeff2r( 0,0,+2) =                         czzzz;
                                                    abcCoeff2r(-1,+1,0) = 0.;
                                                    abcCoeff2r(+1,+1,0) = 0.;  
                                                    abcCoeff2r(-1,0,+1) = 0.;
                                                    abcCoeff2r(+1,0,+1) = 0.;  
                                                    abcCoeff2r(0,-1,+1) = 0.;
                                                    abcCoeff2r(0,+1,+1) = 0.;                 
                          // --- ADD u.xxyy, u.xxzz, u.yyzz terms ---
                                                    int ksv[3], &ks1=ksv[0], &ks2=ksv[1], &ks3=ksv[2];
                                                    ks1=0, ks2=0, ks3=0; // centered stencil
                                                    if( useOneSidedXXYY )
                                                    { 
                            // The CBC for EM2 at order 4 uses a one-sided approx to u.xxyy
                            //           X--X--X
                            //           |     |     G=ghost, B=boundary point (i1,i2)
                            //     G--G--B--X--X     B,X = stencil for u.xxyy on left face 
                            //           |     |
                            //           X--X--X                        
                                                        ks1=is1; ks2=is2; ks3=is3; // shift stencil inward from the boundary
                            // check for corners and do an additional shift so only boundary and interior points are used
                                                        int axisp1 = (axis+1) % mg.numberOfDimensions(); // adjacent axis
                                                        int axisp2 = (axis+2) % mg.numberOfDimensions(); // adjacent axis
                                                        for( int side2=0; side2<=1; side2++ )            // adjacent sides
                                                        {
                                                            if( iv[axisp1]==mg.gridIndexRange(side2,axisp1) && mg.boundaryCondition(side2,axisp1)>0 )
                                                            {
                                                                ksv[axisp1] = 1-2*side2;
                                // printF("solveHelmholtzDirect: useOneSided u.xxyy (i1,i2)=%3d,%3d) (side,side2)=(%2d,%2d) (ks1,ks2)=(%2d,%2d)\n",i1,i2,side,side2,ks1,ks2);
                                                            }
                                                            if( iv[axisp2]==mg.gridIndexRange(side2,axisp2) && mg.boundaryCondition(side2,axisp2)>0 )
                                                            {
                                                                ksv[axisp2] = 1-2*side2;
                                // printF("solveHelmholtzDirect: useOneSided u.xxyy (i1,i2)=%3d,%3d) (side,side2)=(%2d,%2d) (ks1,ks2)=(%2d,%2d)\n",i1,i2,side,side2,ks1,ks2);
                                                            }                            
                                                        }
                                                    }
                          // printF("solveHelmholtzDirect: useOneSided u.xxyy (side,axis)=(%d,%d) (i1,i2)=%3d,%3d) (ks1,ks2)=(%2d,%2d)\n",side,axis,i1,i2,ks1,ks2);
                                                    abcCoeff2r(-1+ks1,-1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r(+1+ks1,-1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r( 0+ks1,-1+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r(-1+ks1, 0+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r( 0+ks1, 0+ks2,0) +=  +4.*cxxyy;
                                                    abcCoeff2r(+1+ks1, 0+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r( 0+ks1,+1+ks2,0) +=  -2.*cxxyy;
                                                    abcCoeff2r(-1+ks1,+1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r(+1+ks1,+1+ks2,0) +=      cxxyy;
                                                    abcCoeff2r(-1+ks1,0,-1+ks3) +=      cxxzz;
                                                    abcCoeff2r(+1+ks1,0,-1+ks3) +=      cxxzz;
                                                    abcCoeff2r( 0+ks1,0,-1+ks3) +=  -2.*cxxzz;
                                                    abcCoeff2r(-1+ks1,0, 0+ks3) +=  -2.*cxxzz;
                                                    abcCoeff2r( 0+ks1,0, 0+ks3) +=  +4.*cxxzz;
                                                    abcCoeff2r(+1+ks1,0, 0+ks3) +=  -2.*cxxzz;
                                                    abcCoeff2r( 0+ks1,0,+1+ks3) +=  -2.*cxxzz;
                                                    abcCoeff2r(-1+ks1,0,+1+ks3) +=      cxxzz;
                                                    abcCoeff2r(+1+ks1,0,+1+ks3) +=      cxxzz;
                                                    abcCoeff2r(0,-1+ks2,-1+ks3) +=      cyyzz;
                                                    abcCoeff2r(0,+1+ks2,-1+ks3) +=      cyyzz;
                                                    abcCoeff2r(0, 0+ks2,-1+ks3) +=  -2.*cyyzz;
                                                    abcCoeff2r(0,-1+ks2, 0+ks3) +=  -2.*cyyzz;
                                                    abcCoeff2r(0, 0+ks2, 0+ks3) +=  +4.*cyyzz;
                                                    abcCoeff2r(0,+1+ks2, 0+ks3) +=  -2.*cyyzz;
                                                    abcCoeff2r(0, 0+ks2,+1+ks3) +=  -2.*cyyzz;
                                                    abcCoeff2r(0,-1+ks2,+1+ks3) +=      cyyzz;
                                                    abcCoeff2r(0,+1+ks2,+1+ks3) +=      cyyzz;
                          // imaginary part of equation
                                                    abcCoeff2i( 0,0,-2) =                      -czzz;
                                                    abcCoeff2i( 0,0,-1) =                    2.*czzz;
                                                    abcCoeff2i( 0,-2,0) =             -cyyy;
                                                    abcCoeff2i( 0,-1,0) =           2.*cyyy;
                                                    abcCoeff2i(-2, 0,0) =    -cxxx;
                                                    abcCoeff2i(-1, 0,0) =  2.*cxxx;
                                                    abcCoeff2i(+1, 0,0) = -2.*cxxx;
                                                    abcCoeff2i(+2, 0,0) =     cxxx;
                                                    abcCoeff2i( 0,+1,0) =          -2.*cyyy;
                                                    abcCoeff2i( 0,+2,0) =              cyyy;                        
                                                    abcCoeff2i( 0,0,+1) =                   -2.*czzz;
                                                    abcCoeff2i( 0,0,+2) =                       czzz;                        
                                                }
                                            } 
                                            else
                                            {
                                                printF("solveHelmholtzDirect: FINISH radiation BC EM2 for this order of accuracy = %d\n",orderOfAccuracy);
                                                OV_ABORT("ERROR");
                                            }
                      // if( false )
                      // {
                      //   ::display(abcCoeffr,"abcCoeffr");
                      //   ::display(abcCoeffi,"abcCoeffi");
                      // }
                                            const int ghost=2; 
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // Specify that this a "real" equation on the second ghost line: 
                      // (A "real" equation has a possible non-zero right-hand-side)
                                            setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            ForStencil(m1,m2,m3)
                                            {
                        // -- Equation 1 : Real part 
                        //     is* omega*omegaSign* DxD+D- ui + c( Dxxxx ur + .5*Dxxyy ur ) = 0 
                                                int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                                coeffLocal(mr,i1m,i2m,i3m) = abcCoeff2r(m1,m2,m3);
                                                int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                                setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                                int mi  = M123CE(m1,m2,m3,ic2,eq1);                        // equation 1, component 2
                                                coeffLocal(mi,i1m,i2m,i3m) = -abcCoeff2i(m1,m2,m3);         // *CHECK SIGN 
                                                setEquationNumber(mi, eq1,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                        // -- Equation 2 : imaginary part: 
                        //    -is* omega*omegaSign* Dx ur + c( Dxx ui + .5*Dyy ui ) = 0   
                                                mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                                coeffLocal(mi,i1m,i2m,i3m) =  abcCoeff2r(m1,m2,m3);
                                                setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                                mr  = M123CE(m1,m2,m3,ic1,eq2);                            // equation 2, component 1
                                                coeffLocal(mr,i1m,i2m,i3m) = +abcCoeff2i(m1,m2,m3);
                                                setEquationNumber(mr, eq2,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                            }
                                        } // end FOR_3D
                                    }
                                    else
                                    {
                    // **** CURVILINEAR 
                                        printF("solveHelmholtzDirect:: ADD EM CBC curvilinear"); 
                    // ---------------------------------------------------------
                    //     ----- Engquist Majda BC : curvilinear -----
                    // 
                    //   i omega D_n u = c*Dnn u + (.5*c)( L - Dnn ) u 
                    //    where 
                    //         u = ur + i ui 
                    // Real part: 
                    //     -omega* Dn ui = c*Dnn ur + .5*c*( L - Dnn) ur 
                    // Imag part:
                    //    +omega* Dn ur = c*Dnn ui + .5*c*( L - Dnn ) ui   
                    // ---------------------------------------------------------
                                        const int is = isv[axis];
                                        RealArray nCoeffr(Rw,Rw,Rw), nnCoeffr(Rw,Rw,Rw);
                                        nCoeffr=0.; nnCoeffr=0.; 
                                        mg.update(MappedGrid::THEinverseVertexDerivative );
                    // Real dr[3]={1.,1.,1.};
                    // // unit square grid spacings: 
                    // for( int dir=0; dir<3; dir++ )
                    // {
                    //   dr[dir]=mg.gridSpacing(dir);   
                    // }
                    // mg.update(MappedGrid::THEvertexBoundaryNormal);
                    // OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal);       
                                        OV_GET_SERIAL_ARRAY(Real,mg.inverseVertexDerivative(),rxLocal);
                    // macro to make the rxLocal array look 5-dimensional 
                                        #define DD(i1,i2,i3,m1,m2) rxLocal(i1,i2,i3,(m1)+numberOfDimensions*(m2))   
                                        Range R5 = Range(-2,2);
                                        RealArray rrrCoeff(R5), sssCoeff(R5);
                                        rrrCoeff=0.; sssCoeff=0.;
                    // D0(D+D-) stencil 
                                        rrrCoeff(-2) = -1./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff(-2) = -1./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff(-1) = +2./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff(-1) = +2./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff( 0) =  0.;                         sssCoeff( 0) =  0.;    
                                        rrrCoeff( 1) = -2./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff( 1) = -2./(2.*dr[1]*dr[1]*dr[1]);
                                        rrrCoeff( 2) =  1./(2.*dr[0]*dr[0]*dr[0]);  sssCoeff( 2) =  1./(2.*dr[1]*dr[1]*dr[1]);
                                        RealArray rrCoeff(R5), ssCoeff(R5);
                                        rrCoeff=0.; ssCoeff=0.;
                    // D+D-
                                        rrCoeff(-1) = 1./(dr[0]*dr[0]); ssCoeff(-1) = 1./(dr[1]*dr[1]); 
                                        rrCoeff( 0) =-2./(dr[0]*dr[0]); ssCoeff( 0) =-2./(dr[1]*dr[1]); 
                                        rrCoeff( 1) = 1./(dr[0]*dr[0]); ssCoeff( 1) = 1./(dr[1]*dr[1]); 
                                        RealArray rCoeff(R5), sCoeff(R5);
                                        rCoeff=0.; sCoeff=0.;
                    // Dz stencil 
                                        rCoeff(-1) = -1./(2.*dr[0]); sCoeff(-1) = -1./(2.*dr[1]); 
                                        rCoeff( 0) =  0.;            sCoeff( 0) =  0.;
                                        rCoeff( 1) =  1./(2.*dr[0]); sCoeff( 1) =  1./(2.*dr[1]); 
                    // Identity stencil 
                                        RealArray iCoeff(R5);
                                        iCoeff=0.;
                                        iCoeff(0)=1.;       
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            const int ghost=2; 
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // for( int m=0; m<numberOfDimensions; m++ )
                      // for( int n=0; n<numberOfDimensions; n++ )
                      //   rx(m,n) = DD(i1,i2,i3,m,n)
                      // cc(0,0) = rx(0,0)*rx(0,0) + rx(0,1)*rx(0,1); 
                      // cc(0,1) = rx(0,0)*rx(1,0) + rx(0,1)*rx(1,1);
                      // cc(1,1) = rx(1,0)*rx(1,0) + rx(1,1)*rx(1,1);
                      // // we need  rxx + ryy
                      // // Dn = || grad(r) || 
                      // if( axis==0 )
                      // {
                      //   DnDrr(m1,m2,m3) = gradrNorm*rrrCoeff(m1)*iCoeff(m2);
                      // }
                      // Specify that this a "real" equation on the second ghost line: 
                      // (A "real" equation has a possible non-zero right-hand-side)
                                            setClassify(eq1,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            setClassify(eq2,i1m,i2m,i3m, SparseRepForMGF::ghost2);              
                                            ForStencil(m1,m2,m3)
                                            {
                        // -- Equation 1 : Real part 
                        //     is* omega*omegaSign* DxD+D- ui + c( Dxxxx ur + .5*Dxxyy ur ) = 0 
                                                int mr  = M123CE(m1,m2,m3,ic1,eq1);                        // equation 1, component 1
                                                coeffLocal(mr,i1m,i2m,i3m) = abcCoeff2r(m1,m2,m3);
                                                int j1=i1+m1, j2=i2+m2, j3=i3+m3;                          // the stencil is centred on the boundary pt (i1,i2,i3)
                                                setEquationNumber(mr, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                                int mi  = M123CE(m1,m2,m3,ic2,eq1);                        // equation 1, component 2
                                                coeffLocal(mi,i1m,i2m,i3m) = -abcCoeff2i(m1,m2,m3);         // *CHECK SIGN 
                                                setEquationNumber(mi, eq1,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                        // -- Equation 2 : imaginary part: 
                        //    -is* omega*omegaSign* Dx ur + c( Dxx ui + .5*Dyy ui ) = 0   
                                                mi  = M123CE(m1,m2,m3,ic2,eq2);                            // equation 2, component 2
                                                coeffLocal(mi,i1m,i2m,i3m) =  abcCoeff2r(m1,m2,m3);
                                                setEquationNumber(mi, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );    
                                                mr  = M123CE(m1,m2,m3,ic1,eq2);                            // equation 2, component 1
                                                coeffLocal(mr,i1m,i2m,i3m) = +abcCoeff2i(m1,m2,m3);
                                                setEquationNumber(mr, eq2,i1m,i2m,i3m,  ic1,j1,j2,j3 );    
                                            }        
                                        }
                                        OV_ABORT("FINISH ME");        
                                    }
                                } // end useCBC
                // fill any extra ghost with extrapolation
                                int startGhost = orderOfAccuracy/2+1;
                                if( orderOfAccuracy==4 && !useCBC ) startGhost=orderOfAccuracy/2;
                                for( int ghost=startGhost; ghost<=numberOfGhostLines; ghost++ )
                                {
                                    {
                                        assert( ok );
                                        getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                        bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                        coeffLocal(M0,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // --- fill in the coefficients of the extrapolation formula ---
                                            for( int me=0; me<=extrapOrder; me++ )
                                            {
                                                int m0 = me + M0.getBase(); 
                                                coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                                int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                                setEquationNumber(m0, eq1,i1m,i2m,i3m,  ic1,j1,j2,j3 );      // macro to set equationNumber
                                            }
                                        } // end FOR_3D
                                    }
                                    {
                                        assert( ok );
                                        getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                        bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                        coeffLocal(M1,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                        FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                        {
                                            int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                      // --- fill in the coefficients of the extrapolation formula ---
                                            for( int me=0; me<=extrapOrder; me++ )
                                            {
                                                int m0 = me + M1.getBase(); 
                                                coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                                int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                                setEquationNumber(m0, eq2,i1m,i2m,i3m,  ic2,j1,j2,j3 );      // macro to set equationNumber
                                            }
                                        } // end FOR_3D
                                    }
                                } // end for ghost 

                        }
                        else if(  mg.boundaryCondition(side,axis)> 0 )
                        {
                            printF("solveHelmholtzDirect::ERROR: unknown boundaryCondition=%d \n",mg.boundaryCondition(side,axis));
                            OV_ABORT("error");

                        }
                    } // end if ok
                }   // end if for boundary
            }  // end for grid

        }
        else
        {
      // -- OLD WAY: 

      // Here are the boundary conditions we can impose with the high-level operators: 
            coeff.applyBoundaryConditionCoefficients(eq1,urc,BCTypes::dirichlet,  BCTypes::allBoundaries);
            coeff.applyBoundaryConditionCoefficients(eq1,urc,BCTypes::extrapolate,BCTypes::allBoundaries);

            coeff.applyBoundaryConditionCoefficients(eq2,uic,BCTypes::dirichlet,  BCTypes::allBoundaries);
            coeff.applyBoundaryConditionCoefficients(eq2,uic,BCTypes::extrapolate,BCTypes::allBoundaries);    

        }

        if( 1==1 ) // April 25, 2025
        {
            BoundaryConditionParameters extrapParams;
            extrapParams.orderOfExtrapolation=orderOfAccuracy+1;     

            coeff.finishBoundaryConditions(extrapParams); 
            printF("solveHelmholtzDirect: FILL IMP CORNER BCS -- EXTRAP TO ORDER %d\n",extrapParams.orderOfExtrapolation);
        }
        else
        {
            coeff.finishBoundaryConditions(); 
        }


    // ---- FILL IN RHS ---- 
    // OV_ABORT("**FINISH ME");

        Real amp,kx,ky,kz,phi; // for plane wave incident field
        if( solveForScatteredField && knownSolutionOption==planeWave )
        {
      // Get planeWave parameters: 
            amp   = cgWave.dbase.get<Real>("ampPlaneWave");
            kx    = cgWave.dbase.get<Real>("kxPlaneWave");
            ky    = cgWave.dbase.get<Real>("kyPlaneWave");
            kz    = cgWave.dbase.get<Real>("kzPlaneWave");
            phi   = cgWave.dbase.get<Real>("phiPlaneWave");

            Real omegaPlaneWave = cgWave.dbase.get<Real>("omegaPlaneWave");
            printF("\n solveHelmholtzDirect: omega=%14.6e, omegaPlaneWave=%14.6e\n",omega,omegaPlaneWave);
        }

    // Index I1,I2,I3; 
    // Index Ib1,Ib2,Ib3; 
    // Index Ig1,Ig2,Ig3; 
        for( int grid=0; grid<numberOfComponentGrids; grid++ )
        {
            MappedGrid & mg = cg[grid];
            OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);
            OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
            OV_GET_SERIAL_ARRAY(Real,fc[grid],fcLocal);

            getIndex(mg.dimension(),I1,I2,I3);
            bool ok=ParallelUtility::getLocalArrayBounds(f[grid],fLocal,I1,I2,I3);
            if( ok )
            {
        // -- make sure the RHS is zero at active points (unused points which are extrpolated for upwinding)
                FOR_3D(i1,i2,i3,I1,I2,I3)
                {
          // if( isnan(fcLocal(i1,i2,i3,0)) )
          // {
          //   printF("solveHelmholtzDirect: ERROR: fc(%d,%d,%d,0) isnan\n",i1,i2,i3);
          //   OV_ABORT("error");
          // }
                    if( maskLocal(i1,i2,i3) > 0 )
                        fcLocal(i1,i2,i3,0)=fLocal(i1,i2,i3);
                    else
                        fcLocal(i1,i2,i3,0)=0.;
                }
        // fcLocal(I1,I2,I3,0) = fLocal(I1,I2,I3);
                fcLocal(I1,I2,I3,1) = 0.;
            }

      // --- ASSIGN SPECIAL boundary conditions --- 
      //  Boundary conditions will be filled in by getHelmholtzForcing, but these are not all correct for the complex case

            ForBoundary(side,axis)
            {
                if( mg.boundaryCondition(side,axis)==CgWave::dirichlet )
                {
                    getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
          // OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
                    bool ok=ParallelUtility::getLocalArrayBounds(f[grid],fLocal,Ib1,Ib2,Ib3);

                    if( ok && solveForScatteredField && knownSolutionOption==planeWave )
                    {
                        OV_GET_SERIAL_ARRAY(Real,mg.vertex(),xLocal);

            // The INCIDENT field is 
            //    exp( i ( k.x - omega*t + phi ))
            //    phi = -pi/2 to change cos() into sin(), and sin into -cos() 
            //      --> The incident field for the wave solver is sin( k.x - omega*t) for some reason

            // we substract off the incident field of amp*[ sin( k.x+ phi ) - I cos( k.x + phi ) ]
                        if( mg.numberOfDimensions()==2 )
                        { // *check me*
                            fcLocal(Ib1,Ib2,Ib3,0)= -amp*sin( kx*xLocal(Ib1,Ib2,Ib3,0) + ky*xLocal(Ib1,Ib2,Ib3,1) + phi );
                            fcLocal(Ib1,Ib2,Ib3,1)=  amp*cos( kx*xLocal(Ib1,Ib2,Ib3,0) + ky*xLocal(Ib1,Ib2,Ib3,1) + phi );
                        }
                        else
                        {
                            fcLocal(Ib1,Ib2,Ib3,0)= -amp*sin( kx*xLocal(Ib1,Ib2,Ib3,0) + ky*xLocal(Ib1,Ib2,Ib3,1) + kz*xLocal(Ib1,Ib2,Ib3,2) + phi );
                            fcLocal(Ib1,Ib2,Ib3,1)= +amp*cos( kx*xLocal(Ib1,Ib2,Ib3,0) + ky*xLocal(Ib1,Ib2,Ib3,1) + kz*xLocal(Ib1,Ib2,Ib3,2) + phi );                  
                        }
                    }
                }
                else if( mg.boundaryCondition(side,axis)==CgWave::neumann )
                {
          // getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
          // bool ok=ParallelUtility::getLocalArrayBounds(f[grid],fLocal,Ib1,Ib2,Ib3);

                  if( solveForScatteredField )
                  {
                      printF("solveHelmholtzDirect:ERROR: Neumann BC for scattered filed not implemented yet : (side,axis,grid)=(%d,%d,%d)\n",side,axis,grid);
                      OV_ABORT("error");          
                  }


                }
                else if( mg.boundaryCondition(side,axis)==CgWave::absorbing || 
                                  mg.boundaryCondition(side,axis)==CgWave::abcEM2 )
                {
                    int numGhost=orderOfAccuracy/2;
                    Range R2(0,1);
                    for( int ghost=1; ghost<=numGhost; ghost++ )
                    {
                        getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                        bool ok=ParallelUtility::getLocalArrayBounds(f[grid],fLocal,Ig1,Ig2,Ig3);
                        if( ok )
                            fcLocal(Ig1,Ig2,Ig3,R2)=0.;
                    }

                }
                else if( mg.boundaryCondition(side,axis)>0 )
                {
                    printF("solveHelmholtzDirect:ERROR: unknown bc=%d on (side,axis,grid)=(%d,%d,%d)\n",mg.boundaryCondition(side,axis),side,axis,grid);
                    OV_ABORT("error");
                }
            } // end ForBoundary


      // 
      // *** CHECK that active points have a zero RHS ****
      // 
            bool checkActive=true; 
            if( checkActive && upwindHelmholtz )
            {
                SparseRepForMGF & sparse = *coeff[grid].sparse;
                intArray & classify = sparse.classify;
                OV_GET_SERIAL_ARRAY(int,classify,classifyLocal);
                int numActive=0;
                FOR_3D(i1,i2,i3,I1,I2,I3)
                {  
                    if( classifyLocal(i1,i2,i3,0)==SparseRepForMGF::active  )
                    {
                        numActive++;
                        if( fcLocal(i1,i2,i3,0)!=0. )  
                        {
                            printF("solveHelmDirect:ERROR: RHS fcLocal is NOT ZERO at an active point (unused points which are extrapolated for upwinding)\n");
                            OV_ABORT("ERROR");
                        } 
                    }   
                }
                printF("INFO: There are %d active points on grid=%d. (active points = unused points which are extrapolated for upwinding)\n",numActive,grid);

            }

      // if( solveForScatteredField )
      //   ::display(fcLocal,"solveHelmholtzDirect: fcLocal","%9.2e ");

        }


        Oges solver( cg );                     // create a solver
        solver.setCoefficientArray( coeff );   // supply coefficients

        if( true )
        {
                if( dbase.has_key("helmholtzOgesParameters") )
                {  
                    printF("solveHelmholtzDirect: OgesParameters found. Changing the direct Helmholtz solver parameters. \n");
                    OgesParameters & par = dbase.get<OgesParameters>("helmholtzOgesParameters");
                    solver.setOgesParameters(par);
                    #ifdef USE_PPP
                        int solverType;
                        solver.get(OgesParameters::THEsolverType,solverType); 
                        printF("solveHelmholtzDirect: solverType=%d, OgesParameters::yale=%d\n",solverType, (int)OgesParameters::yale);
                        if( solverType==OgesParameters::yale )
                        {
                            printF("solveHelmholtzDirect: solverType=yale does not work in parallel. Setting solverType = PETSc + bi-CG-Stab\n");
                            solverType = OgesParameters::PETScNew; // parallel
                            solver.set(OgesParameters::THEsolverType,solverType); 
                            solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                            int iluLevels=50;
                            solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                        }
                    #endif
                }
                else
                {
                    #ifndef USE_PPP
            // serial: by default use Yale solver
                        int solverType=OgesParameters::yale; 
                        solver.set(OgesParameters::THEsolverType,solverType); 
                    #else
                        int solverType = OgesParameters::PETScNew; // parallel
                        solver.set(OgesParameters::THEsolverType,solverType); 
                        solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                        int iluLevels=50;
                        solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                    #endif
          // solverType=OgesParameters::PETSc;
          // solverType=OgesParameters::PETScNew; // parallel
          // solver.set(OgesParameters::THEparallelSolverMethod,OgesParameters::gmres);
                    if( 1==0 )
                    {
                        solver.set(OgesParameters::THErelativeTolerance,REAL_EPSILON*10.);
                        solver.set(OgesParameters::THEabsoluteTolerance,REAL_EPSILON*10.);
                    }
          // solver.set(OgesParameters::THEmaximumNumberOfIterations,10000);
          // if( iluLevels>=0 )
          //   solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                }
                if( orderOfExtrapolation>0 )
                {
                    printF("\n $$$$$$$$$$ solveHelmholtzDirect: set orderOfExtrapolation=%d $$$$$$$$\n",orderOfExtrapolation);
                    solver.set(OgesParameters::THEorderOfExtrapolation,orderOfExtrapolation);
                }
                if( upwindHelmholtz )
                {
                    Real fillinRatio=0;
          //solver.get(OgesParameters::THEfillinRatio,fillinRatio );
          // printF("Current fillinRatio = %g\n",fillinRatio);
                    int stencilWidth = orderOfAccuracy+1;
                    int stencilSize=int( pow(stencilWidth,cg.numberOfDimensions())+1 );  // add 1 for interpolation equations
                    fillinRatio = (stencilSize+2)*2 + 20.; // what should this be ?
                    printF("Set new fillinRatio = %g\n",fillinRatio);
                    solver.set(OgesParameters::THEfillinRatio,fillinRatio );
                }
        }

        helmholtzSolverName = solver.parameters.getSolverName();
        printF("\n === Direct Helmholtz Solver (Complex) :\n %s\n =====\n",(const char*)helmholtzSolverName);    

        if( 1==0 )
            fc.display("fc: RHS before direct Helmholtz solve","%8.1e ");

        Real time0=getCPU();

        if( u.getComponentBound(0)==1 )
        {
            u=0.;  // initial guess for iterative solvers
            solver.solve( u,fc ); 
        }
        else
        {
      // u has extra components (e.g. polarization vectors in the GDM WaveHoltz iterate): solve for (ur,ui) and copy *new* Dec 5, 2026
            realCompositeGridFunction uc2(cg,all,all,all,numberOfComponents);
            uc2=0.;
            solver.solve( uc2,fc );
            u=0.;
            for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
            {
                OV_GET_SERIAL_ARRAY(Real,u[grid],uLocal);
                OV_GET_SERIAL_ARRAY(Real,uc2[grid],uc2Local);
                Index J1,J2,J3;
                getIndex(cg[grid].dimension(),J1,J2,J3);
                for( int ic=0; ic<numberOfComponents; ic++ )
                    uLocal(J1,J2,J3,ic)=uc2Local(J1,J2,J3,ic);
            }
        }


        Real time= ParallelUtility::getMaxValue(getCPU()-time0);
        helmholtzSolverIterations = solver.getNumberOfIterations();

        printF("\n*** omega=%.5g, solver-max-res=%8.2e, time for direct Helmholtz solve = %8.2e (s) (iterations=%i) ***\n",
                          omega,solver.getMaximumResidual(),time,helmholtzSolverIterations);

   // printF("=== Direct Helmholtz Solver: %s iterations=%d =====\n",(const char*)solver.parameters.getSolverName(),solver.getNumberOfIterations());

        bool checkResidual=true;
        if( checkResidual )
        {
            RealArray maxRes;
            int useAdjustedOmega=0;
            residual( u, maxRes, useAdjustedOmega );
        }
  

        bool plotSolution = false; // true; // for debugging we plot the solution

        if( plotSolution )
        {
            GL_GraphicsInterface & gi = (GL_GraphicsInterface&)(*Overture::getGraphicsInterface());

            if( useSuperGrid && adjustPlotsForSuperGrid )
            {
                printF("solveHelmholtzDirect: adjustPlotsForSuperGrid : WARNING: This will change the computed solution !!\n");

                cgWave.adjustSolutionForSuperGrid( u );
            }

            PlotStuffParameters psp;
            char buff[100];
            psp.set(GI_TOP_LABEL,sPrintF(buff,"Helmholtz (complex) omega=%g, d=%g, SG=%d",omega,damp,useSuperGrid));

            if( cg.numberOfDimensions()==2 )
                psp.set(GI_PLOT_CONTOUR_LINES,false);

      //  aString title=sPrintF("Super-grid functions: width=%g p=%g q=%g",superGridWidth,pSG,qSG);
            gi.erase();
            psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,false);
            PlotIt::contour( gi, u, psp );

        }
        



    }
    return 0;
}


// ===================================================================================================
/// \brief Solve the Helmholtz equation directly for a problem with material interfaces (multiple domains).
///        Real valued solutions, second or fourth-order accuracy.  *new* Dec 2, 2026 (order 4: Dec 3, 2026)
///
///  The equations, boundary conditions and interface conditions are filled into a sparse matrix (Oges does
///  not have predefined interface conditions). Each domain can have a different wave speed c and kappa.
///
///  Equations (assuming matching grid points on the interface):
///     Interior and boundary points :   c^2 Delta_h u + omega^2 u = f
///     Dirichlet boundaries         :   u = g, extrapolate the ghost
///     Neumann boundaries           :   n.grad_h u = g  (ghost row)
///  At each pair of interface points, with unknowns U1(0), U2(0), U1(-1), U2(-1) (grid1 and grid2 of InterfaceInfo):
///     row U1(0)  : Helmholtz equation on side 1 (the usual interior equation)
///     row U2(0)  : [u]=0 :  u2(0) - u1(0) = 0 
///     row U1(-1) : [kappa d_n u]=0 : kappa1 n1.grad_h u1 + kappa2 n2.grad_h u2 = 0 (outward normals n1=-n2)
///     row U2(-1) : Helmholtz equation on side 2 centred at U2(0)
///  At fourth order (two ghost lines) the derivatives are fourth-order accurate and the second ghost lines are extrapolated:
///     row U1(-2), U2(-2) : extrapolation (order 5) in the normal direction
///  Each row has a non-zero diagonal entry. The interface end points that lie on a Dirichlet boundary keep the
///  Dirichlet conditions and the interface ghost points there are extrapolated.
///  Note: The interface flux row only stores the non-zero entries (the derivative stencils only use the points on
///  the "cross" through the interface point) so that the stencil size can be the base stencil size plus one.
// ===================================================================================================
int CgWaveHoltz::
solveHelmholtzDirectMultiDomain( realCompositeGridFunction & u, realCompositeGridFunction & f )
{
    CgWave & cgWave                      = *dbase.get<CgWave*>("cgWave");
    const RealArray & kappa              = cgWave.dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                 = cgWave.dbase.get<RealArray>("cd");    // speed of sound in each domain
    const int & orderOfAccuracy          = cgWave.dbase.get<int>("orderOfAccuracy");
    const int & orderOfExtrapolation     = cgWave.dbase.get<int>("orderOfExtrapolation");
    const int & useSuperGrid             = cgWave.dbase.get<int>("useSuperGrid");
    const int & upwindHelmholtz          = cgWave.dbase.get<int>("upwindHelmholtz");  
    const int & solveForScatteredField   = cgWave.dbase.get<int>("solveForScatteredField");
    const Real & damp                    = cgWave.dbase.get<Real>("damp");
    const RealArray & betaw              = cgWave.dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
    const int & filterTimeDerivative     = cgWave.dbase.get<int>("filterTimeDerivative");
    const int & numberOfFrequencies      = dbase.get<int>("numberOfFrequencies");
    const RealArray & frequencyArray     = dbase.get<RealArray>("frequencyArray");
    const aString & knownSolutionOptionCgWave = cgWave.dbase.get<aString>("knownSolutionOption"); 
    int & helmholtzSolverIterations      = dbase.get<int>("helmholtzSolverIterations");
    aString & helmholtzSolverName        = dbase.get<aString>("helmholtzSolverName");

  // global equation number of component n at point (i1,i2,i3) (note: the parentheses avoid the indexToEquation macro)
    auto eqNum = []( SparseRepForMGF & sparse, int n, int i1, int i2, int i3 ){ return (sparse.indexToEquation)(n,i1,i2,i3); };

    CompositeGrid & cg = *u.getCompositeGrid();
    const int numberOfDimensions = cg.numberOfDimensions();
    const int numberOfComponentGrids = cg.numberOfComponentGrids();

  // --- check for options that are not implemented yet ---
    if( orderOfAccuracy!=2 && orderOfAccuracy!=4 )
    {
        printF("solveHelmholtzDirectMultiDomain:ERROR: orderOfAccuracy=%d is not implemented yet (only orders 2 and 4).\n",orderOfAccuracy);
        OV_ABORT("finish me");
    }
    if( upwindHelmholtz || useSuperGrid || solveForScatteredField )
    {
        printF("solveHelmholtzDirectMultiDomain:ERROR: upwindHelmholtz=%d, useSuperGrid=%d, solveForScatteredField=%d"
                      " are not implemented yet for interfaces.\n",upwindHelmholtz,useSuperGrid,solveForScatteredField);
        OV_ABORT("finish me");
    }

  // --- real (nc=1) or complex (nc=2: real and imaginary parts) solution --- *new* Dec 5, 2026
  //   Complex:  c_d^2 Delta ur + (omega^2*epsr_d - betaw_d)*ur + ( sigma*omega*d_d - omega^2*epsi_d )*ui = f
  //             c_d^2 Delta ui + (omega^2*epsr_d - betaw_d)*ui - ( sigma*omega*d_d - omega^2*epsi_d )*ur = 0
  //   (see CgWave::getHelmholtzCoefficients; the linear term betaw_d and damping d_d may depend on the domain)
  //   with epsHat_d = epsr_d + i epsi_d for dispersive (GDM) domains (=1 otherwise), time dependence exp(sigma*i*omega*t).
    const int nc = filterTimeDerivative ? 2 : 1;
    const Real sigma = -1.;  // SIGN FOR exp( sigma*I*omega*t) -- must match the value in residual (see solveHelmholtzDirect)
    bool hasDispersion=false;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        hasDispersion = hasDispersion || cgWave.isDispersive(grid);
    if( nc==1 && (damp!=0. || hasDispersion) )  // (damp=max over domains)
    {
        printF("solveHelmholtzDirectMultiDomain:ERROR: damping or dispersive materials require the complex solver"
                      " (filterTimeDerivative=1): damp=%g, hasDispersion=%d\n",damp,(int)hasDispersion);
        OV_ABORT("error");
    }
    if( nc==2 && numberOfFrequencies!=1 )
    {
        printF("solveHelmholtzDirectMultiDomain:ERROR: the complex solver requires numberOfFrequencies=1 (numberOfFrequencies=%d)\n",
                      numberOfFrequencies);
        OV_ABORT("error");
    }
    #ifdef USE_PPP
        OV_ABORT("solveHelmholtzDirectMultiDomain: finish me for parallel");
    #endif

    const int & gridHasMaterialInterfaces = cgWave.dbase.get<int>("gridHasMaterialInterfaces");
    assert( gridHasMaterialInterfaces );
    std::vector<InterfaceInfo> & interfaceInfo = cgWave.dbase.get< std::vector<InterfaceInfo> >("interfaceInfo");

    printF("\n ============ DIRECT SOLVE OF THE HELMHOLTZ EQUATION WITH INTERFACES (%s, order=%d) ============\n",
                  (nc==1 ? "real" : "complex"),orderOfAccuracy);
    for( int domain=0; domain<cg.numberOfDomains(); domain++ )
    {
        Real epsr=1., epsi=0.;
        cgWave.getEpsHat( domain, frequencyArray(0), sigma, epsr, epsi );
        printF("   domain=%d [%s]: c=%g, kappa=%g, epsHat=(%g,%g) (at omega=%g), betaw=%g, damp=%g\n",domain,(const char*)cg.getDomainName(domain),
                      cd(domain),kappa(domain),epsr,epsi,frequencyArray(0),betaw(domain),
                      cgWave.getDampingCoefficient(domain));
    }
    if( damp!=0. ) printF("   damp=%g\n",damp);
    printF("   number of interfaces=%d\n",(int)interfaceInfo.size());

  // --- extrapolation coefficients (for ghost points) ---
    const int extrapOrder = orderOfAccuracy+1;
    const Real extrapCoeff3[] = {1.,-3.,3.,-1.};
    const Real extrapCoeff5[] = {1.,-5.,10.,-10.,5.,-1.};
    const Real *extrapCoeff = orderOfAccuracy==2 ? extrapCoeff3 : extrapCoeff5;

  // --- stencil : base stencil plus 1 for interpolation equations (as in implicit.bC). The interface flux row holds
  //     the non-zero entries of the normal derivative stencils from both sides, which fit in this size.
  //     Note: with this stencil size the default equation numbering of SparseRep uses the width orderOfAccuracy+1.
    const int numberOfComponents=nc;
    const int stencilWidth = orderOfAccuracy+1;
    const int baseStencilSize = int( pow(stencilWidth,numberOfDimensions)+.5 );
    const int stencilSizeInterface = baseStencilSize + 1;
    const int numberOfGhost = orderOfAccuracy/2;

    CompositeGridOperators op(cg);
    op.setOrderOfAccuracy(orderOfAccuracy);
    op.setStencilSize(stencilSizeInterface);
    op.setNumberOfComponentsForCoefficients(numberOfComponents);

  // first coefficient for component c in equation e:
    auto ce = [&]( int c, int e ){ return stencilSizeInterface*(c+nc*e); };

    Range all;
    realCompositeGridFunction fc(cg,all,all,all,nc);  // RHS for one frequency
    realCompositeGridFunction uc(cg,all,all,all,nc);  // solution for one frequency

    Index Iv[3], &I1=Iv[0], &I2=Iv[1], &I3=Iv[2];
    Index Dv[3], &D1=Dv[0], &D2=Dv[1], &D3=Dv[2];
    Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];
    Index Jbv[3], &Jb1=Jbv[0], &Jb2=Jbv[1], &Jb3=Jbv[2];
    Index Igv[3], &Ig1=Igv[0], &Ig2=Igv[1], &Ig3=Igv[2];
    int isv[3], &is1=isv[0], &is2=isv[1], &is3=isv[2];   
    int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2]; 
    int m1,m2,m3;

    for( int freq=0; freq<numberOfFrequencies; freq++ )
    {
        const Real omega = frequencyArray(freq);

        realCompositeGridFunction coeff(cg,stencilSizeInterface*nc*nc,all,all,all); 
        coeff.setIsACoefficientMatrix(TRUE,stencilSizeInterface,numberOfGhost,numberOfComponents);
        coeff=0.;
        coeff.setOperators(op);

    // =================== RHS (interior, boundary and ghost) ======================
        for( int grid=0; grid<numberOfComponentGrids; grid++ )
        {
            MappedGrid & mg = cg[grid];
            OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);
            OV_GET_SERIAL_ARRAY(Real,f[grid],fLocal);
            OV_GET_SERIAL_ARRAY(Real,fc[grid],fcLocal);
            fcLocal=0.;
            getIndex(mg.gridIndexRange(),I1,I2,I3);
            {
                FOR_3D(i1,i2,i3,I1,I2,I3)
                {
                    if( maskLocal(i1,i2,i3)>0 )
                        fcLocal(i1,i2,i3,0)=fLocal(i1,i2,i3,freq);   // (imaginary part of the RHS is zero)
                }
            }
            ForBoundary(side,axis)
            {
                const int bc = mg.boundaryCondition(side,axis);
                if( bc==CgWave::dirichlet || bc==CgWave::exactBC )
                {
                    getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
                    if( knownSolutionOptionCgWave=="userDefinedKnownSolution" )
                    {
            // boundary values from the known solution (at t=0)
                        if( cgWave.isDispersive(grid) || nc==2 )
                            OV_ABORT("solveHelmholtzDirectMultiDomain: Finish me for dispersion or complex known solutions");
                        Real t=0.;
                        cgWave.getUserDefinedKnownSolution( t, grid, fc[grid], fc[grid], Ib1,Ib2,Ib3 );
                    }
                    else
                    {
                        fcLocal(Ib1,Ib2,Ib3,0)=fLocal(Ib1,Ib2,Ib3,freq);
                    }
                }
                else if( bc==CgWave::neumann )
                {
                    getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3);
                    fcLocal(Ig1,Ig2,Ig3,0)=fLocal(Ig1,Ig2,Ig3,freq);
                }
            }
        }

    // =================== Fill the equations: interior points ===========================
        for( int grid=0; grid<numberOfComponentGrids; grid++ )
        {
            MappedGrid & mg = cg[grid];
            realMappedGridFunction & coeffg = coeff[grid];
            MappedGridOperators & mgop      = op[grid];
            const int domain = cg.domainNumber(grid);
            const Real cSq = SQR(cd(domain));
            OV_GET_SERIAL_ARRAY(Real,coeffg,coeffLocal);

      // coefficients of the identity: a on the diagonal blocks, b1 (ui in ur eqn) and b2 (ur in ui eqn) for complex
      //  (include GDM, the linear term betaw and the damping in this domain) *new* Dec 10, 2026
            Real a, b1;
            cgWave.getHelmholtzCoefficients( domain, omega, sigma, a, b1 );
            const Real b2 = -b1;

            Range M0 = stencilSizeInterface;
            getIndex(mg.dimension(),D1,D2,D3);
            getIndex(mg.gridIndexRange(),I1,I2,I3);
      // Note: assignCoefficients only fills the first baseStencilSize entries of the stencilSizeInterface
      // entries so dCoeff must be zeroed (otherwise uninitialized values end up in the matrix).
            RealArray dCoeff(M0,D1,D2,D3);
            dCoeff=0.;
            mgop.assignCoefficients( MappedGridOperators::laplacianOperator,dCoeff,I1,I2,I3,0,0);
            for( int e=0; e<nc; e++ )
                coeffLocal(M0+ce(e,e),I1,I2,I3) = cSq*dCoeff(M0,I1,I2,I3);
            dCoeff=0.;
            mgop.assignCoefficients( MappedGridOperators::identityOperator,dCoeff,I1,I2,I3,0,0);
            for( int e=0; e<nc; e++ )
                coeffLocal(M0+ce(e,e),I1,I2,I3) += a*dCoeff(M0,I1,I2,I3);   // omega^2 epsr I 
            if( nc==2 )
            {
                coeffLocal(M0+ce(1,0),I1,I2,I3) = b1*dCoeff(M0,I1,I2,I3);   // b1*ui in ur eqn
                coeffLocal(M0+ce(0,1),I1,I2,I3) = b2*dCoeff(M0,I1,I2,I3);   // b2*ur in ui eqn
            }
        }

    // =================== Fill the equations: physical boundary conditions ===========================
        for( int grid=0; grid<numberOfComponentGrids; grid++ )
        {
            MappedGrid & mg = cg[grid];
            const bool isRectangular = mg.isRectangular();
            realMappedGridFunction & coeffg = coeff[grid];
            MappedGridOperators & mgop = *coeffg.getOperators();
              // SparseRepForMGF & sparse = *coeffg.sparse;
              // const int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
              // const int numberOfGhostLines                = sparse.numberOfGhostLines;
              // const int stencilSize                       = sparse.stencilSize;
              // const int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
              // const int equationOffset      = sparse.equationOffset;
              // IntegerArray & equationNumber = sparse.equationNumber;
              // IntegerArray & classify       = sparse.classify;
              // const int equationNumberBase1  =equationNumber.getBase(1);
              // const int equationNumberLength1=equationNumber.getLength(1);
              // const int equationNumberBase2  =equationNumber.getBase(2);
              // const int equationNumberLength2=equationNumber.getLength(2);
              // const int equationNumberBase3  =equationNumber.getBase(3);
              // const int orderOfAccuracy=mgop.getOrderOfAccuracy(); assert( orderOfAccuracy==2 );
              // // stencil width's and half-width's : 
              // // const int width = orderOfAccuracy+1;
              // const int width = stencilWidth;
              // const int halfWidth1 = (width-1)/2;
              // const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
              // const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                assert( coeffg.sparse!=NULL );
                SparseRepForMGF & sparse = *coeffg.sparse;
                int numberOfComponentsForCoefficients = sparse.numberOfComponents;  // size of the system of equations
                int numberOfGhostLines = sparse.numberOfGhostLines;
                int stencilSize = sparse.stencilSize;
                int stencilDim=stencilSize*numberOfComponentsForCoefficients; // number of coefficients per equation
                const int equationOffset=sparse.equationOffset;
                intArray & equationNumber = sparse.equationNumber;
                intArray & classify = sparse.classify;
                OV_GET_SERIAL_ARRAY(int,equationNumber,equationNumberLocal);
                OV_GET_SERIAL_ARRAY(int,classify,classifyLocal);  
                const int equationNumberBase1  =equationNumber.getBase(1);
                const int equationNumberLength1=equationNumber.getLength(1);
                const int equationNumberBase2  =equationNumber.getBase(2);
                const int equationNumberLength2=equationNumber.getLength(2);
                const int equationNumberBase3  =equationNumber.getBase(3);
                const int orderOfAccuracy=mgop.getOrderOfAccuracy(); 
        // stencil width's and half-width's :
                const int width = orderOfAccuracy+1;
        // const int width      = stencilWidth;
                const int halfWidth1 = (width-1)/2;
                const int halfWidth2 = numberOfDimensions>1 ? halfWidth1 : 0;
                const int halfWidth3 = numberOfDimensions>2 ? halfWidth1 : 0;
                Range M0 = stencilSize;  
                Range M = coeffg.dimension(0);
                Range M1 = M0 + CE(1,1); // for second equation
            OV_GET_SERIAL_ARRAY(Real,coeffg,coeffLocal);
            OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);
            const int mDiag = M123(0,0,0);   // index of diagonal entry

            ForBoundary(side,axis)
            {
                const int bc = mg.boundaryCondition(side,axis);
                getBoundaryIndex(mg.gridIndexRange(),side,axis,Ib1,Ib2,Ib3);
                bool ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ib1,Ib2,Ib3);
                if( !ok ) continue;
                is1=is2=is3=0;
                isv[axis]=1-2*side;   // +1 on left and -1 on right  

                if( bc==CgWave::dirichlet || bc==CgWave::exactBC )
                {
                    coeffLocal(     M,Ib1,Ib2,Ib3) = 0.0;  // zero out any existing equations
                    for( int e=0; e<nc; e++ )
                    {
                        coeffLocal(mDiag+CE(e,e),Ib1,Ib2,Ib3) = 1.0;            
                        const Range Mee = M0+CE(e,e);  // entries for component e in equation e
                        for( int ghost=1; ghost<=numberOfGhostLines; ghost++ )
                        {
                            {
                                assert( ok );
                                getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                coeffLocal(Mee,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                {
                                    int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                  // --- fill in the coefficients of the extrapolation formula ---
                                    for( int me=0; me<=extrapOrder; me++ )
                                    {
                                        int m0 = me + Mee.getBase(); 
                                        coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                        int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                        setEquationNumber(m0, e,i1m,i2m,i3m,  e,j1,j2,j3 );      // macro to set equationNumber
                                    }
                                } // end FOR_3D
                            }
                        }
                    }
                }
                else if( bc==CgWave::neumann )
                {
          // --- ghost row : n.grad_h u = g ---
                    mg.update(MappedGrid::THEvertexBoundaryNormal);
                    OV_GET_VERTEX_BOUNDARY_NORMAL(mg,side,axis,normal); 
                    RealArray xCoeff(M0,Ib1,Ib2,Ib3), yCoeff(M0,Ib1,Ib2,Ib3), zCoeff; 
                    mgop.assignCoefficients(MappedGridOperators::xDerivative ,xCoeff, Ib1,Ib2,Ib3,0,0);
                    mgop.assignCoefficients(MappedGridOperators::yDerivative ,yCoeff, Ib1,Ib2,Ib3,0,0);
                    if( numberOfDimensions==3 )
                    {
                        zCoeff.redim(M0,Ib1,Ib2,Ib3);
                        mgop.assignCoefficients(MappedGridOperators::zDerivative ,zCoeff, Ib1,Ib2,Ib3,0,0);
                    }
                    FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) 
                    {
                        const int i1m=i1-is1, i2m=i2-is2, i3m=i3-is3; //  ghost point 
                        coeffLocal(M,i1m,i2m,i3m)=0.;
                        for( int e=0; e<nc; e++ )
                        {
                            setClassify(e,i1m,i2m,i3m, SparseRepForMGF::ghost1);              
                            ForStencil(m1,m2,m3)
                            {
                                const int m = M123(m1,m2,m3);
                                Real nCoeff = normal(i1,i2,i3,0)*xCoeff(m,i1,i2,i3) + normal(i1,i2,i3,1)*yCoeff(m,i1,i2,i3);
                                if( numberOfDimensions==3 ) nCoeff += normal(i1,i2,i3,2)*zCoeff(m,i1,i2,i3);
                                coeffLocal(m+CE(e,e),i1m,i2m,i3m) = nCoeff;
                                setEquationNumber(m+CE(e,e), e,i1m,i2m,i3m,  e,i1+m1,i2+m2,i3+m3 );  // stencil is centred on the boundary point
                            }
                        }
                    }
          // fourth-order: extrapolate the second ghost line
                    for( int e=0; e<nc; e++ )
                    {
                        const Range Mee = M0+CE(e,e);  // entries for component e in equation e
                        for( int ghost=2; ghost<=numberOfGhostLines; ghost++ )
                        {
                            {
                                assert( ok );
                                getGhostIndex(mg.gridIndexRange(),side,axis,Ig1,Ig2,Ig3,ghost);
                                bool okg =ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ig1,Ig2,Ig3);
                                coeffLocal(Mee,Ig1,Ig2,Ig3) = 0.0; // zero all coeff to start
                                FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                {
                                    int i1m=i1-is1*ghost, i2m=i2-is2*ghost, i3m=i3-is3*ghost; //  ghost point is (i1m,i2m,i3m)
                  // --- fill in the coefficients of the extrapolation formula ---
                                    for( int me=0; me<=extrapOrder; me++ )
                                    {
                                        int m0 = me + Mee.getBase(); 
                                        coeffLocal(m0,i1m,i2m,i3m) = extrapCoeff[me];
                                        int j1=i1m + me*is1, j2=i2m + me*is2, j3=i3m + me*is3;     // index of point "m" in extrap formula is shifted in the direction (is1,is2,is3)
                                        setEquationNumber(m0, e,i1m,i2m,i3m,  e,j1,j2,j3 );      // macro to set equationNumber
                                    }
                                } // end FOR_3D
                            }
                        }
                    }
                }
                else if( bc==CgWave::interfaceBoundaryCondition )
                {
          // filled below
                }
                else if( bc>0 )
                {
                    printF("solveHelmholtzDirectMultiDomain:ERROR: boundaryCondition=%d is not implemented for (grid,side,axis)=(%d,%d,%d)\n",
                                  bc,grid,side,axis);
                    OV_ABORT("error");
                }
            } // end ForBoundary
        } // end for grid

    // =================== Fill the equations and RHS: interface conditions ===========================
    //  (shared with implicit time-stepping, see interfaceEquations.C)
        cgWave.fillInterfaceEquations( coeff, op );
        for( int c=0; c<nc; c++ )
            cgWave.fillInterfaceRHS( fc, c );

    // --- corners ---
        BoundaryConditionParameters extrapParams;
        extrapParams.orderOfExtrapolation=orderOfAccuracy+1;     
        coeff.finishBoundaryConditions(extrapParams); 

    // =================== Solve ===========================
        Oges solver( cg );
        solver.setCoefficientArray( coeff );
            if( dbase.has_key("helmholtzOgesParameters") )
            {  
                printF("solveHelmholtzDirect: OgesParameters found. Changing the direct Helmholtz solver parameters. \n");
                OgesParameters & par = dbase.get<OgesParameters>("helmholtzOgesParameters");
                solver.setOgesParameters(par);
                #ifdef USE_PPP
                    int solverType;
                    solver.get(OgesParameters::THEsolverType,solverType); 
                    printF("solveHelmholtzDirect: solverType=%d, OgesParameters::yale=%d\n",solverType, (int)OgesParameters::yale);
                    if( solverType==OgesParameters::yale )
                    {
                        printF("solveHelmholtzDirect: solverType=yale does not work in parallel. Setting solverType = PETSc + bi-CG-Stab\n");
                        solverType = OgesParameters::PETScNew; // parallel
                        solver.set(OgesParameters::THEsolverType,solverType); 
                        solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                        int iluLevels=50;
                        solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                    }
                #endif
            }
            else
            {
                #ifndef USE_PPP
          // serial: by default use Yale solver
                    int solverType=OgesParameters::yale; 
                    solver.set(OgesParameters::THEsolverType,solverType); 
                #else
                    int solverType = OgesParameters::PETScNew; // parallel
                    solver.set(OgesParameters::THEsolverType,solverType); 
                    solver.set(OgesParameters::THEsolverMethod,OgesParameters::biConjugateGradientStabilized);
                    int iluLevels=50;
                    solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
                #endif
        // solverType=OgesParameters::PETSc;
        // solverType=OgesParameters::PETScNew; // parallel
        // solver.set(OgesParameters::THEparallelSolverMethod,OgesParameters::gmres);
                if( 1==0 )
                {
                    solver.set(OgesParameters::THErelativeTolerance,REAL_EPSILON*10.);
                    solver.set(OgesParameters::THEabsoluteTolerance,REAL_EPSILON*10.);
                }
        // solver.set(OgesParameters::THEmaximumNumberOfIterations,10000);
        // if( iluLevels>=0 )
        //   solver.set(OgesParameters::THEnumberOfIncompleteLULevels,iluLevels);
            }
            if( orderOfExtrapolation>0 )
            {
                printF("\n $$$$$$$$$$ solveHelmholtzDirect: set orderOfExtrapolation=%d $$$$$$$$\n",orderOfExtrapolation);
                solver.set(OgesParameters::THEorderOfExtrapolation,orderOfExtrapolation);
            }
            if( upwindHelmholtz )
            {
                Real fillinRatio=0;
        //solver.get(OgesParameters::THEfillinRatio,fillinRatio );
        // printF("Current fillinRatio = %g\n",fillinRatio);
                int stencilWidth = orderOfAccuracy+1;
                int stencilSize=int( pow(stencilWidth,cg.numberOfDimensions())+1 );  // add 1 for interpolation equations
                fillinRatio = (stencilSize+2)*2 + 20.; // what should this be ?
                printF("Set new fillinRatio = %g\n",fillinRatio);
                solver.set(OgesParameters::THEfillinRatio,fillinRatio );
            }
        if( freq==0 )
        {
            helmholtzSolverName = solver.parameters.getSolverName();
            printF("\n === Direct Helmholtz Solver (interfaces):\n %s\n =====\n",(const char*)helmholtzSolverName);
        }

        Real time0=getCPU();
        uc=0.;  // initial guess for iterative solvers
        solver.solve( uc,fc ); 
        Real time= ParallelUtility::getMaxValue(getCPU()-time0);
        helmholtzSolverIterations += solver.getNumberOfIterations();
        printF("\n*** freq=%d: omega=%.5g, solver-max-res=%8.2e, time for direct Helmholtz solve = %8.2e (s) (iterations=%i) ***\n",
                      freq,omega,solver.getMaximumResidual(),time,helmholtzSolverIterations);

        for( int grid=0; grid<numberOfComponentGrids; grid++ )
        {
            OV_GET_SERIAL_ARRAY(Real,u[grid],uLocal);
            OV_GET_SERIAL_ARRAY(Real,uc[grid],ucLocal);
            getIndex(cg[grid].dimension(),I1,I2,I3);
            if( nc==1 )
                uLocal(I1,I2,I3,freq)=ucLocal(I1,I2,I3,0);
            else
            {
                uLocal(I1,I2,I3,0)=ucLocal(I1,I2,I3,0);   // real part
                uLocal(I1,I2,I3,1)=ucLocal(I1,I2,I3,1);   // imaginary part
            }
        }
    } // end for freq

    return 0;
}
