// This file automatically generated from residual.bC with bpp.
#include "CgWaveHoltz.h"
#include "CgWave.h"
#include "ParallelUtility.h"
#include "ParallelGridUtility.h"
#include "CompositeGridOperators.h"
// #include "PlotStuff.h"
#include "display.h"
#include "gridFunctionNorms.h"
// #include "Ogshow.h"  
// #include "ShowFileReader.h"
// #include "InterpolatePointsOnAGrid.h"
// #include "GridStatistics.h"
#include "SparseRep.h"


#define FOR_3D(i1,i2,i3,I1,I2,I3) for( int i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )

#define FOR_3(i1,i2,i3,I1,I2,I3) for( i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( i1=I1.getBase(); i1<=I1.getBound(); i1++ )  


#define ForBoundary(side,axis)   for( int axis=0; axis<cg.numberOfDimensions(); axis++ ) for( int side=0; side<=1; side++ )

#define FOR_3DN(i1,i2,i3,n,I1,I2,I3,N) for( int n=N.getBase(); n<=N.getBound(); n++ ) for( int i3=I3.getBase(); i3<=I3.getBound(); i3++ )  for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )  for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )

// =============================================================
// Macro: initialize the upwind coefficients
// =============================================================

// ============================================================================================
// ============================================================================================

// ============================================================================================
/// With superGrid there are two sets of metrics  
// ============================================================================================


// ================================================================================================
// Macro: check the jumps [v] and [kappa v.n] at an interface for component freq (frequency, or real/imaginary part)
//   Sets resLocal(Ib1,Ib2,Ib3,freq) to the jump [v] at the interface points. *new* Dec 5, 2026 (moved from getRealResidualMacro)
// ================================================================================================

// ================================================================================================
//
// Macro: compute the residual in the Helmholtz equations for the COMPLEX case    
//   
// NOTE:
//   --- RETURN THE relative residual : scale by 1/omega^2 ---                        
// ================================================================================================


// ================================================================================================
//
// Macro: compute the residual in the Helmholtz equations for the REAL case    
//   
// NOTE:
//   --- RETURN THE relative residual : scale by 1/omega^2 ---                        
// ================================================================================================


// ================================================================================================
/// \brief Compute the residual in the current solution
/// \param useAdjustedOmega (input) : 0 = use standard omega
///                                   1 = compute residual using the adjusted omega, 
///                                   2 = compute resdiual for both omega and adjusted omega.
/// \param maxRes (output) : maxRes(freq)
/// \return value : max(maxRes)
// ================================================================================================
real CgWaveHoltz::residual( RealArray & maxRes, int useAdjustedOmega /* = 2 */ )
{
    CgWave & cgWave               = *dbase.get<CgWave*>("cgWave");
    realCompositeGridFunction & v = cgWave.dbase.get<realCompositeGridFunction>("v");
    realCompositeGridFunction & f = cgWave.dbase.get<realCompositeGridFunction>("f");

    return residual( v, f, maxRes, useAdjustedOmega );
}



// ================================================================================================
/// \brief Compute the residual in the current solution
/// \param useAdjustedOmega (input) : 0 = use standard omega
///                                   1 = compute residual using the adjusted omega, 
///                                   2 = compute resdiual for both omega and adjusted omega.
/// \param maxRes (output) : maxRes(freq)
/// \return value : max(maxRes)
// ================================================================================================
real CgWaveHoltz::residual( RealCompositeGridFunction & v, RealArray & maxRes, int useAdjustedOmega /* = 2 */ )
{
    CgWave & cgWave               = *dbase.get<CgWave*>("cgWave");
    realCompositeGridFunction & f = cgWave.dbase.get<realCompositeGridFunction>("f");

    return residual( v, f, maxRes, useAdjustedOmega );
}


// ================================================================================================
/// \brief Compute the residual in the current solution
/// \param useAdjustedOmega (input) : 0 = use standard omega
///                                   1 = compute residual using the adjusted omega, 
///                                   2 = compute resdiual for both omega and adjusted omega.
/// \param maxRes (output) : maxRes(freq)
/// \return value : max(maxRes)
// ================================================================================================
real CgWaveHoltz::residual( RealCompositeGridFunction & v , RealCompositeGridFunction & f, RealArray & maxRes, int useAdjustedOmega /* = 2 */ )
{

    const int & debug                       = dbase.get<int>("debug");

    CgWave & cgWave                         = *dbase.get<CgWave*>("cgWave");
    const real & omegaCgWave                = cgWave.dbase.get<real>("omega");
    const int & adjustOmega                 = cgWave.dbase.get<int>("adjustOmega");  // 1 : choose omega from the symbol of D+t D-t 
        
    const real & dt                         = cgWave.dbase.get<real>("dt");
  // const real & c                       = cgWave.dbase.get<real>("c");
    const RealArray & rho                   = cgWave.dbase.get<RealArray>("rho");   // density
    const RealArray & kappa                 = cgWave.dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd                    = cgWave.dbase.get<RealArray>("cd");    // speed of sound in the domain  

    const real & damp                       = cgWave.dbase.get<real>("damp");
    const RealArray & betaw                 = cgWave.dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
    const int & orderOfAccuracy             = cgWave.dbase.get<int>("orderOfAccuracy");

    const int & useSuperGrid                = cgWave.dbase.get<int>("useSuperGrid");
    const IntegerArray & superGrid          = cgWave.dbase.get<IntegerArray>("superGrid");
    const int & adjustErrorsForSuperGrid    = cgWave.dbase.get<int>("adjustErrorsForSuperGrid");

    const int & upwind                      = cgWave.dbase.get<int>("upwind");
    const int & implicitUpwind              = cgWave.dbase.get<int>("implicitUpwind");
    const int & adjustHelmholtzForUpwinding = cgWave.dbase.get<int>("adjustHelmholtzForUpwinding");
    const int & computeEigenmodes           = cgWave.dbase.get<int>("computeEigenmodes");
    const int & numCompWaveHoltz            = cgWave.dbase.get<int>("numCompWaveHoltz");
    const int & filterTimeDerivative        = cgWave.dbase.get<int>("filterTimeDerivative"); 

    const int & numberOfFrequencies         = cgWave.dbase.get<int>("numberOfFrequencies");
    const RealArray & frequencyArray        = cgWave.dbase.get<RealArray>("frequencyArray");
    const RealArray & frequencyArrayAdjusted= cgWave.dbase.get<RealArray>("frequencyArrayAdjusted");
        
  // realCompositeGridFunction & v           = cgWave.dbase.get<realCompositeGridFunction>("v");
  // realCompositeGridFunction & f           = cgWave.dbase.get<realCompositeGridFunction>("f");
    CompositeGridOperators & operators      = cgWave.dbase.get<CompositeGridOperators>("operators");

    const CgWave::TimeSteppingMethodEnum & timeSteppingMethod = cgWave.dbase.get<CgWave::TimeSteppingMethodEnum>("timeSteppingMethod");  


    const int numberOfComponents = filterTimeDerivative ? 2 : numberOfFrequencies;

    Real omega = frequencyArray(0);
    const int numberOfDimensions = cg.numberOfDimensions();

    if( omegaCgWave!=omega )
    {
        printF("\n @@@@@@@ CgWaveHoltz::residual WARNING: omega (cgWave) =%g is NOT EQUAL TO frequencyArray(0)=%g @@@@@@@\n\n",omegaCgWave,omega);
    }

  // Symbol of D+t D-t : 
  // D+tD-t exp(i*omega*t^n) = -4*sin^2(omega*dt/2)/dt^2 * exp(i*omega*t^n )
  // 
  //  omegaTilde = (2/dt)*sin(omega*dt/2)
    const Real omegas = (2./dt)*sin(omega*dt/2.);

    const Real sigma     = -1.;       // SIGN FOR exp( sigma*I*omega*t)    ** FIX ME ***  
    const Real omegaSign = -1.;       // ** FIX ME ****************************************

  // bool computeResidualUsingDiscreteSymbol = true;
  // bool adjustOmega = true;
  // const Real omegar = adjustOmega ? omegas : omega; // omega to use for residual

  // printF("\n +++++ ENTERING CgWaveHoltz::residual +++++ \n");

  // printF("CgWaveHoltz::residual: c=%g, omega=%14.7e, omegas=%14.7e (from symbol of D+D-), dt=%12.6e, adjustOmega=%d, upwind=%d\n",c,omega,omegas,dt,adjustOmega,upwind);
    if( upwind && !adjustHelmholtzForUpwinding && !implicitUpwind )
    {
        printF("\n **** WARNING: upwinding is ON! Correcting omega for the discrete-time-symbol will not fully work to give a small residual ! *****\n\n");
    }
    realCompositeGridFunction & res = dbase.get<realCompositeGridFunction>("residual");

    Real upwindCoefficient[3]; // holds upwind-diss coeff
    int upwindWidth=5;
  // upwindWidth=3;    // ************USE LOWER ORDER UPWIND FOR NOW ********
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

  // RealArray maxRes(numCompWaveHoltz), maxResFromDiscreteSymbol(numCompWaveHoltz);
    RealArray maxResFromDiscreteSymbol(numCompWaveHoltz);
    maxRes.redim(numCompWaveHoltz);
    maxRes=0.;
    maxResFromDiscreteSymbol=0.;
    Real maxBoundaryForce=0;

    Index Iv[3], &I1=Iv[0], &I2=Iv[1], &I3=Iv[2];
    Index Ibv[3], &Ib1=Ibv[0], &Ib2=Ibv[1], &Ib3=Ibv[2];
    Index Igv[3], &Ig1=Igv[0], &Ig2=Igv[1], &Ig3=Igv[2];
    int isv[3], &is1=isv[0], &is2=isv[1], &is3=isv[2];    
    int ksv[3], &ks1=ksv[0], &ks2=ksv[1], &ks3=ksv[2];

    Index Jbv[3], &Jb1=Jbv[0], &Jb2=Jbv[1], &Jb3=Jbv[2];


  // If we have not adjusted omega, then final residual is with standard omega
  // If we have adjusted omega, then final residual is with the adjusted
    int numRes=1;  // number of residuals we compute 
    bool computeResidualWithAdjustedOmega[2] ={ false,false };

    if( useAdjustedOmega==0 || numberOfFrequencies>1 || computeEigenmodes )
    {
        numRes=1;  computeResidualWithAdjustedOmega[0]=false;
    }
    else if( useAdjustedOmega==1 )
    {
        numRes=1;  computeResidualWithAdjustedOmega[0]=true;
    }
    else
    {
        numRes=2; // compute redisuals in two ways
        if( adjustOmega )
        {
            computeResidualWithAdjustedOmega[0]=false;
            computeResidualWithAdjustedOmega[1]=true;
        }
        else
        {
            computeResidualWithAdjustedOmega[0]=true;
            computeResidualWithAdjustedOmega[1]=false;
        }
    }

    for( int ires=0; ires<numRes; ires++ )
    {
        RealArray lap; 
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
            MappedGrid & mg = cg[grid];
            const bool isRectangular = mg.isRectangular();

            const int domain = cg.domainNumber(grid);
            const Real & c = cd(domain);   
            const Real cSq = c*c;


            MappedGridOperators & mgop = operators[grid];
            const IntegerArray & gid = mg.gridIndexRange();

            OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);

            OV_GET_SERIAL_ARRAY(real,v[grid],vLocal);
            OV_GET_SERIAL_ARRAY(real,f[grid],fLocal);
            OV_GET_SERIAL_ARRAY(real,res[grid],resLocal);

            v[grid].updateGhostBoundaries(); // ** TEST ** Jul 23, 2024

                bool useOriginalMetrics = useSuperGrid && superGrid(grid) && !isRectangular;
                if( !useOriginalMetrics )
                    mg.update(MappedGrid::THEinverseVertexDerivative);
        // OV_GET_SERIAL_ARRAY_CONDITIONAL(Real,mg.inverseVertexDerivative(),rsxyLocal2,!useOriginalMetrics);
                OV_GET_SERIAL_ARRAY_CONDITIONAL(Real,mg.inverseVertexDerivative(),rsxyLocalNew,!useOriginalMetrics);
        // if( useSuperGrid && superGrid(grid) )
        // {
        //   // -- SuperGrid changes the metrics but upwinding uses the original metrics: 
        //   RealArray *& rxOriginal = cgWave.dbase.get<RealArray*>("rxOriginal");
        //   // rsxyLocal.reference(rxOriginal[grid]);
        // }
                RealArray & rsxyLocal = useOriginalMetrics ? cgWave.dbase.get<RealArray*>("rxOriginal")[grid] : rsxyLocalNew;

            IntegerArray indexRangeLocal(2,3), dimensionLocal(2,3),bcLocal(2,3);
            ParallelGridUtility::getLocalIndexBoundsAndBoundaryConditions( v[grid],indexRangeLocal,dimensionLocal,bcLocal );

            int extra=0; // -1;
            getIndex(cg[grid].gridIndexRange(),I1,I2,I3,extra); 
            
            resLocal=0.;

            bool includeParallelGhost=0; 
            bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost );      
            if( ok )
            {
                lap.redim(I1,I2,I3,numCompWaveHoltz); // include parallel ghost in lap
                operators[grid].derivative(MappedGridOperators::laplacianOperator,vLocal,lap,I1,I2,I3);
            }

            for( int freq=0; freq<numberOfFrequencies; freq++ )
            {
        // Real om = omega;
                Real om = frequencyArray(freq);
                if( computeResidualWithAdjustedOmega[ires] )
                {
          // --- Compute the residual using omegas (from discrete symbol) ---
                    if( grid==0 && debug & 1 )
                        printF("CgWaveHoltz::residual: compute residual with adjusted omegas=%20.12e\n",omegas);
                    om = omegas;
                }

          // --- Compute the residual ---
                if( computeEigenmodes )
                {
                    if( ok )
                    {
                        FOR_3D(i1,i2,i3,I1,I2,I3)
                        {
                            if( maskLocal(i1,i2,i3)>0 )
                            {
                // relative residual : scale by 1/omega^2
                                resLocal(i1,i2,i3,freq) = ( (c*c)/(om*om) )*lap(i1,i2,i3,freq) + vLocal(i1,i2,i3,freq);
                            }
                        }
                    }
                }
                else
                {

                    if( filterTimeDerivative==0 )
                    {
              // -- residual in real case ---
                            if( ok )
                            {
                                where( maskLocal(I1,I2,I3)>0 )
                                {
                  // include the linear term betaw *new* Dec 10, 2026
                                    resLocal(I1,I2,I3,freq) = (c*c)*lap(I1,I2,I3,freq) + (om*om - betaw(domain))*vLocal(I1,I2,I3,freq) - fLocal(I1,I2,I3,freq); 
                                }
                            }
                            Range all;
                            ForBoundary(side,axis)
                            {
                // set residual to zero on dirichlet boundaries 
                                if( mg.boundaryCondition(side,axis) == CgWave::dirichlet )
                                {
                                    getBoundaryIndex(mg.indexRange(),side,axis,Ib1,Ib2,Ib3);
                                    bool okb=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,Ib1,Ib2,Ib3);
                                    if( okb )
                                    {
                     // check size of the forcing on the boundary
                                          FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
                                          {
                                              if( maskLocal(i1,i2,i3)>0 )
                                              {
                                                  for( int freq=0; freq<numberOfFrequencies; freq++ )
                                                      maxBoundaryForce = max( maxBoundaryForce, fLocal(i1,i2,i3,freq) );
                                              }
                                          }
                                        resLocal(Ib1,Ib2,Ib3,all)=0.;
                                    }
                                }
                                else if( mg.boundaryCondition(side,axis) == CgWave::interfaceBoundaryCondition )
                                {
                                    {
                        // --- interface boundary condition ---
                                                const int grid1=grid, side1=side, dir1=axis;
                                                MappedGrid & mg1 = mg;
                                                int grid2, side2, dir2;
                                                cgWave.getAdjacentInterface( grid1, side1, dir1, grid2, side2, dir2 );
                        // printF("CgWaveHoltz:residual: interfaceBoundaryCondition for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) \n",grid1,side1,dir1,grid2,side2,dir2);
                                                assert( grid2>=0 && grid2<cg.numberOfComponentGrids() );
                                                const int domain1 = cg.domainNumber(grid1); 
                                                const int domain2 = cg.domainNumber(grid2); 
                                                Real kappa1 = kappa(domain1);
                                                Real kappa2 = kappa(domain2);
                                                MappedGrid & mg2 = cg[grid2];
                                                OV_GET_SERIAL_ARRAY(Real,v[grid2],v2Local);
                                                getBoundaryIndex(mg1.indexRange(),side1,dir1,Ib1,Ib2,Ib3);
                                                getBoundaryIndex(mg2.indexRange(),side2,dir2,Jb1,Jb2,Jb3);
                                                mg1.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg1,side1,dir1,normal1);       
                                                mg2.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg2,side2,dir2,normal2);       
                                                const int numberOfDimensions = cg.numberOfDimensions();
                                                Range Rf(freq,freq);  // derivatives of this frequency only
                                                RealArray vx1(Ib1,Ib2,Ib3,Rf), vy1(Ib1,Ib2,Ib3,Rf), vz1;
                                                RealArray vx2(Jb1,Jb2,Jb3,Rf), vy2(Jb1,Jb2,Jb3,Rf), vz2;
                                                RealArray resFlux(Ib1,Ib2,Ib3);
                                                resFlux=0.;  // values at points with mask<=0 are not assigned below 
                                                operators[grid ].derivative(MappedGridOperators::xDerivative,vLocal ,vx1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid ].derivative(MappedGridOperators::yDerivative,vLocal ,vy1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::xDerivative,v2Local,vx2,Jb1,Jb2,Jb3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::yDerivative,v2Local,vy2,Jb1,Jb2,Jb3,Rf);
                                                if( numberOfDimensions==3 )
                                                {
                                                    vz1.redim(Ib1,Ib2,Ib3,Rf); vz2.redim(Jb1,Jb2,Jb3,Rf);
                                                    operators[grid ].derivative(MappedGridOperators::zDerivative,vLocal ,vz1,Ib1,Ib2,Ib3,Rf);
                                                    operators[grid2].derivative(MappedGridOperators::zDerivative,v2Local,vz2,Jb1,Jb2,Jb3,Rf);
                                                }
                                                where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                {
                                                    resLocal(Ib1,Ib2,Ib3,freq) = vLocal(Ib1,Ib2,Ib3,freq) - v2Local(Jb1,Jb2,Jb3,freq);
                          // Note: "add" jumps since normals flip sign
                                                    resFlux(Ib1,Ib2,Ib3)       = kappa1*( normal1(Ib1,Ib2,Ib3,0)*vx1(Ib1,Ib2,Ib3,freq) + normal1(Ib1,Ib2,Ib3,1)*vy1(Ib1,Ib2,Ib3,freq) )
                                                                                                          + kappa2*( normal2(Jb1,Jb2,Jb3,0)*vx2(Jb1,Jb2,Jb3,freq) + normal2(Jb1,Jb2,Jb3,1)*vy2(Jb1,Jb2,Jb3,freq) );   
                                                }
                                                if( numberOfDimensions==3 )
                                                {
                          // add z-derivative terms (3D) *new* Dec 2, 2026
                                                    where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                    {
                                                        resFlux(Ib1,Ib2,Ib3) += kappa1*normal1(Ib1,Ib2,Ib3,2)*vz1(Ib1,Ib2,Ib3,freq) + kappa2*normal2(Jb1,Jb2,Jb3,2)*vz2(Jb1,Jb2,Jb3,freq);
                                                    }
                                                }
                                                Real maxJumpV    = max(fabs(resLocal(Ib1,Ib2,Ib3,freq)));
                                                Real maxJumpFlux = max(fabs(resFlux(Ib1,Ib2,Ib3)));
                        // size of the solution and normal derivative on the interface (to judge the size of the jumps) *new* Dec 2, 2026
                                                Real maxV=0., maxFlux=0.;
                                                FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
                                                {
                                                    if( maskLocal(i1,i2,i3)>0 )
                                                    {
                                                        maxV = max(maxV,fabs(vLocal(i1,i2,i3,freq)));
                                                        Real vn = normal1(i1,i2,i3,0)*vx1(i1,i2,i3,freq) + normal1(i1,i2,i3,1)*vy1(i1,i2,i3,freq);
                                                        if( numberOfDimensions==3 ) vn += normal1(i1,i2,i3,2)*vz1(i1,i2,i3,freq);
                                                        maxFlux = max(maxFlux,fabs(kappa1*vn));
                                                    }
                                                }
                                                if( filterTimeDerivative==0 )
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,maxV,maxFlux,maxJumpV,maxJumpFlux);
                                                else
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : %s part: max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,(freq==0 ? "real" : "imag"),maxV,maxFlux,maxJumpV,maxJumpFlux);
                                    }
                                }
                            }
              // --- RETURN THE relative residual : scale by 1/omega^2 ---
                            resLocal *= 1./(omega*omega);

                    }
                    else
                    {
            // --- residual for complex solution ---
            // (paralle communication here)
              // printF("TTTTT Check complex residual for : grid=%d TTTTT\n",grid);
                            const int numberOfComponents=2;
                            int includeParallelGhost=0;
              //    c^2 * Delta u + omega^2 u + sigma*omega*damp*v = f(x)
              //    c^2 * Delta v + omega^2 v - sigma*omega*damp*u = 0    
              // Real sigma = -1.;       // SIGN FOR exp( sigma*I*omega*t)    ** FIX ME ***   MUST MATCH VALUE IN solveHelmholtzDirect
              // *** FIX ME : NEED TO KNOW Whether we are solving the direct Helmoltz problem or not **********
              // Real viFactor = -sigma*dt/sin(frequencyArrayAdjusted(0)*dt); // adjust for D0t -- *check me*
              // Real viFactor;
              // if( useAdjustedOmega==0 )
              //   viFactor = -sigma*dt/sin(frequencyArraySave(0)*dt); 
              // else
              //   viFactor = -sigma*dt/sin(frequencyArrayAdjusted(0)*dt); // adjust for D0t 
              // Real viFactor = 1.; // Input function should not hold (ur,ui)
              // printF("CgWaveHoltz::residual: c=%g, omega=%16.8e, damp=%16.8e\n",c,omega,damp);
              // Dispersive (GDM) materials: c^2 Delta uHat + omega^2 epsHat uHat = f, epsHat=epsr + i epsi (=1 if non-dispersive) *new* Dec 5, 2026
              // include the linear term betaw and the damping in this domain (see CgWave::getHelmholtzCoefficients) *new* Dec 10, 2026
                            Real a1r, b1r;
                            cgWave.getHelmholtzCoefficients( domain, omega, sigma, a1r, b1r );   // b1r : coefficient of ui in the ur equation
                            const Real b2r = -b1r;                                               // coefficient of ur in the ui equation
                            if( !superGrid(grid)  || !isRectangular )
                            {
                // where( maskLocal(I1,I2,I3)>0 )
                // {
                                if( ok )
                                {
                                    resLocal(I1,I2,I3,0) = (c*c)*lap(I1,I2,I3,0) + a1r*vLocal(I1,I2,I3,0) + b1r*vLocal(I1,I2,I3,1) - fLocal(I1,I2,I3,freq); 
                                    resLocal(I1,I2,I3,1) = (c*c)*lap(I1,I2,I3,1) + a1r*vLocal(I1,I2,I3,1) + b2r*vLocal(I1,I2,I3,0); 
                                }
                // } 
                            }
                            else
                            {
                // ----- rectangular grid + superGrid ------
                                if( ires==numRes-1)
                                    printF("Check residual for Cartesian grid + superGrid : grid=%d\n",grid);
                                assert( superGrid(grid) && isRectangular );
                // macro to turn 4D array rxsyLocal(:,:,:,*) into 5D array RXLocal(:,:,:,m,n)
                                #define RXLocal(i1,i2,i3,m,n) rsxyLocal(i1,i2,i3,(m)+numberOfDimensions*(n))    
                                resLocal=0.;
                // useAbsorbingLayer(axis,grid) = 1 if this axis has a superGridLayer 
                                IntegerArray & useAbsorbingLayer = cgWave.dbase.get<IntegerArray>("useAbsorbingLayer");
                                getIndex(mg.dimension(),I1,I2,I3);
                                includeParallelGhost=0; 
                                bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost );    
                                const int numberOfComponents=2;
                                Range R2 = numberOfComponents;
                                RealArray ddDeriv, dDeriv;
                                if( ok )
                                {
                                    ddDeriv.redim(I1,I2,I3,R2); dDeriv.redim(I1,I2,I3,R2);
                                }
                                int extra=0; // -1;
                                getIndex(mg.indexRange(),I1,I2,I3,extra);
                                ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost );     
                                if( ok )
                                {
                  // --- Eval xx and x derivatives ---
                                    mgop.derivative( MappedGridOperators::xxDerivative,vLocal,ddDeriv,I1,I2,I3,R2);
                                    mgop.derivative( MappedGridOperators::xDerivative, vLocal, dDeriv,I1,I2,I3,R2);
                                    if( useAbsorbingLayer(0,grid) )
                                    {
                    // -- scale coefficients using superGrid functions --
                                        RealArray *& etaxSuperGrid = cgWave.dbase.get<RealArray*>("etaxSuperGrid" );
                                        RealArray & etax = etaxSuperGrid[grid];
                                        for( int i1=I1.getBase(); i1<=I1.getBound(); i1++ )
                                        {
                                            ddDeriv(i1,I2,I3,R2) *= etax(i1,0);  // scale by "(r.x)^2"
                                              dDeriv(i1,I2,I3,R2) *= etax(i1,1);  // scale by "r.xx"
                                        }
                                    }
                                    resLocal(I1,I2,I3,R2) = cSq*( ddDeriv(I1,I2,I3,R2) + dDeriv(I1,I2,I3,R2) );    // transformed xx derivative
                  // --- Eval yy and y derivatives ---
                                    mgop.derivative( MappedGridOperators::yyDerivative,vLocal,ddDeriv,I1,I2,I3,R2);
                                    mgop.derivative( MappedGridOperators::yDerivative, vLocal, dDeriv,I1,I2,I3,R2);
                                    if( useAbsorbingLayer(1,grid) )
                                    {
                    // -- scale coefficients using superGrid functions --  
                                        RealArray *& etaySuperGrid = cgWave.dbase.get<RealArray*>("etaySuperGrid" );
                                        RealArray & etay = etaySuperGrid[grid];
                                        for( int i2=I2.getBase(); i2<=I2.getBound(); i2++ )
                                        {
                                            ddDeriv(I1,i2,I3,R2) *= etay(i2,0);  
                                              dDeriv(I1,i2,I3,R2) *= etay(i2,1);  
                                        }
                                    }
                                    resLocal(I1,I2,I3,R2) += cSq*( ddDeriv(I1,I2,I3,R2) + dDeriv(I1,I2,I3,R2) );   
                                    resLocal(I1,I2,I3,R2) += a1r*vLocal(I1,I2,I3,R2);  // omega^2 epsr u 
                                    if( b1r!=0. || b2r!=0. )
                                    { // ---- damping and dispersive terms ---
                                        resLocal(I1,I2,I3,0) += b1r*vLocal(I1,I2,I3,1);  // b1*ui in ur eqn
                                        resLocal(I1,I2,I3,1) += b2r*vLocal(I1,I2,I3,0);  // b2*ur in ui eqn
                                    }
                                    resLocal(I1,I2,I3,0) -= fLocal(I1,I2,I3,0); 
                                } 
                                if( upwind ) 
                                {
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
                    // Here is the upwind prefactor : 
                    //    In 2D: betaUpwind = (sigma*omega*c)/( sqrt(2)* 8 )
                                        const Real dtUpwind=1.;
                                        const bool adjustForTimeStep=false; 
                                        Real upwindDissipationCoefficient = cgWave.getUpwindDissipationCoefficient( grid, dtUpwind,adjustForTimeStep );
                                        const Real betaUpwindOld = (omegaSign*omega*c)/( sqrt(1.*numberOfDimensions) * pow(2.,orderOfAccuracy+1) ); 
                                        const Real betaUpwind = (omegaSign*omega)*upwindDissipationCoefficient;
                                        if( true )
                                        {
                                            printF("residual: upwindDissipationCoefficient=%14.4e, betaUpwindOld=%.4g, betaUpwind=%.4g\n",
                                                upwindDissipationCoefficient,betaUpwindOld,betaUpwind );
                                        }
                    // betaUpwind =0.; // *** TEMP TEST
                                        if( isRectangular )
                                        {
                      // --- Here is the upwind coefficient for Cartesian grids ---
                      // const Real beta= (1./(8.*sqrt(2.)))*c;
                                            upwindCoefficient[0] = betaUpwind/dx[0];  
                                            upwindCoefficient[1] = betaUpwind/dx[1];
                                        } 
                                    FOR_3D(i1,i2,i3,I1,I2,I3) // loop over points on the grid
                                    {
                                        if( !isRectangular )
                                        {
                                            for( int dir=0; dir<numberOfDimensions; dir++ )
                                                upwindCoefficient[dir] = betaUpwind*sqrt( SQR(RXLocal(i1,i2,i3,dir,0)) + SQR(RXLocal(i1,i2,i3,dir,1)) )/dr[dir];
                                        }
                                        for( int m1=-upwindHalfWidth; m1<=upwindHalfWidth; m1++ )
                                        {
                                            resLocal(i1,i2,i3,0) += -upwindCoefficient[0]*upwindWeights(m1)*vLocal(i1+m1,i2,i3,1);  // x direction *NOTE* MINUS 
                                            resLocal(i1,i2,i3,0) += -upwindCoefficient[1]*upwindWeights(m1)*vLocal(i1,i2+m1,i3,1);  // y direction
                                            resLocal(i1,i2,i3,1) +=  upwindCoefficient[0]*upwindWeights(m1)*vLocal(i1+m1,i2,i3,0);
                                            resLocal(i1,i2,i3,1) +=  upwindCoefficient[1]*upwindWeights(m1)*vLocal(i1,i2+m1,i3,0);                
                                        }
                                    }
                                } // end if ok 
                                bool checkActivePoints=false;
                                if( checkActivePoints && implicitUpwind && cgWave.dbase.has_key("impCoeff") )
                                {
                  // -- check for "active" unused points ---
                                    realCompositeGridFunction & impCoeff = cgWave.dbase.get<realCompositeGridFunction>("impCoeff"); 
                                    SparseRepForMGF & sparse = *(impCoeff[grid].sparse);
                                    intArray & classify = sparse.classify;
                                    OV_GET_SERIAL_ARRAY(int,classify,classifyLocal);
                                    Index I1,I2,I3;
                                    getIndex(mg.dimension(),I1,I2,I3);
                                    ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost );     
                                    int numActive=0;
                                    if( ok )
                                    {
                                        FOR_3D(i1,i2,i3,I1,I2,I3) // loop over points on the grid
                                        {
                                            if( maskLocal(i1,i2,i3)==0 && classifyLocal(i1,i2,i3,0)==SparseRepForMGF::active )
                                            {
                                                numActive++;
                                                if( ires==numRes-1)
                                                    printF("residual: ACTIVE point found: grid=%d, (i1,i2,i3)=(%4d,%4d,%4d) value=[%12.4e,%12.4e]\n",grid,i1,i2,i3,vLocal(i1,i2,i3,0),vLocal(i1,i2,i3,1));
                                            }
                                        }
                                    }
                                    numActive = ParallelUtility::getSum(numActive);
                                    if( ires==numRes-1)
                                        printF("residual: %d ACTIVE unused points found on grid=%d\n",numActive, grid);
                                }
                            } 
                            if( false )
                            {
                // ::display(resLocal,"resLocal","%7.0e ");
                                Real maxRes = max(abs(resLocal(I1,I2,I3)));
                                printF("CgWaveHoltz::residual: grid=%d : maxRes=%9.2e (interior points)\n",grid,maxRes);
                            } 
                            Range all;
                            if( grid==0 )
                                printF("Check residual in absorbing BC: omega=%14.6e, c=%14.6e\n",omega,c);
                            ForBoundary(side,axis)
                            {
                                int is = 1 -2*side;
                                isv[0]=0; isv[1]= 0; isv[2]=0;  // holds direction to extrapolate 
                                isv[axis]=is; 
                // set residual to zero on dirichlet boundaries 
                                if( mg.boundaryCondition(side,axis) == CgWave::dirichlet )
                                {
                                  getBoundaryIndex(mg.indexRange(),side,axis,Ib1,Ib2,Ib3);
                                  bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,Ib1,Ib2,Ib3,1);
                                  if( ok )
                                      resLocal(Ib1,Ib2,Ib3,all)=0.;
                                }
                                else if( mg.boundaryCondition(side,axis) == CgWave::absorbing ||
                                                  mg.boundaryCondition(side,axis) == CgWave::abcEM2 )
                                {
                                    getBoundaryIndex(mg.indexRange(),side,axis,Ib1,Ib2,Ib3);
                                    getGhostIndex(mg.indexRange(),side,axis,Ig1,Ig2,Ig3,1);
                                    if( !isRectangular )
                                          mg.update(MappedGrid::THEinverseVertexDerivative );
                  // Real dr[3]={1.,1.,1.};
                  // // unit square grid spacings: 
                  // for( int dir=0; dir<3; dir++ )
                  // {
                  //   dr[dir]=mg.gridSpacing(dir);   
                  // }
                  // --- we scale some of the BC residuals ----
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
                                    const Real bcScale = isRectangular ? min(dx[0]*dx[0],dx[1]*dx[1]) : min(dr[0]*dr[0],dr[1]*dr[1]); 
                                    const Real cbcScale = bcScale*bcScale; //  scale residual by this amount : estimate of condition number in CBC        
                                    Real maxResBC1=0.;
                                    Real maxResBC2=0.;
                                    Real maxRHS   =0.;
                                    includeParallelGhost=0;
                                    bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,Ib1,Ib2,Ib3,includeParallelGhost);
                                    ok     =ParallelUtility::getLocalArrayBounds(v[grid],vLocal,Ig1,Ig2,Ig3,includeParallelGhost);
                                    if( ok ) 
                                    {
                    // EM2: BC: 
                    //     -is*(u).xt +  c( Dxx u + .5*Dyy u ) = 0
                    // => 
                    //   - is* i * omega*omegaSign* Dx u + c( Dxx u + .5*Dyy u ) = 0
                    //  
                    // u = ur + i*ui : 
                    //     is* omega*omegaSign* Dx ui + c( Dxx ur + .5*Dyy ur ) = 0 
                    //    -is* omega*omegaSign* Dx ur + c( Dxx ui + .5*Dyy ui ) = 0 
                    // 
                                        Range R2 = numberOfComponents;
                                        if( isRectangular )
                                        {
                                            RealArray ux(Ib1,Ib2,Ib3,R2), uy(Ib1,Ib2,Ib3,R2), uxx(Ib1,Ib2,Ib3,R2), uyy(Ib1,Ib2,Ib3,R2);
                                            mgop.derivative(MappedGridOperators::xDerivative,vLocal,ux,Ib1,Ib2,Ib3,R2);
                                            mgop.derivative(MappedGridOperators::yDerivative,vLocal,uy,Ib1,Ib2,Ib3,R2);
                                            mgop.derivative(MappedGridOperators::xxDerivative,vLocal,uxx,Ib1,Ib2,Ib3,R2);
                                            mgop.derivative(MappedGridOperators::yyDerivative,vLocal,uyy,Ib1,Ib2,Ib3,R2);
                                            if( axis==0 )
                                            {
                                                resLocal(Ig1,Ig2,Ig3,0) = +1.*(-is*omegaSign*omega*ux(Ib1,Ib2,Ib3,1)) - c*( uxx(Ib1,Ib2,Ib3,0) + .5*uyy(Ib1,Ib2,Ib3,0) );
                                                resLocal(Ig1,Ig2,Ig3,1) =     ( is*omegaSign*omega*ux(Ib1,Ib2,Ib3,0)) - c*( uxx(Ib1,Ib2,Ib3,1) + .5*uyy(Ib1,Ib2,Ib3,1) );
                                            }
                                            else
                                            {
                                                resLocal(Ig1,Ig2,Ig3,0) =  1.*( -is*omegaSign*omega*uy(Ib1,Ib2,Ib3,1) ) - c*( uyy(Ib1,Ib2,Ib3,0) + .5*uxx(Ib1,Ib2,Ib3,0) );
                                                resLocal(Ig1,Ig2,Ig3,1) =  1.*(  is*omegaSign*omega*uy(Ib1,Ib2,Ib3,0) ) - c*( uyy(Ib1,Ib2,Ib3,1) + .5*uxx(Ib1,Ib2,Ib3,1) );
                                            }
                                            if( numberOfDimensions==3 )
                                            {
                                                RealArray uz(Ib1,Ib2,Ib3,R2), uzz(Ib1,Ib2,Ib3,R2);
                                                mgop.derivative(MappedGridOperators::zDerivative, vLocal,uz ,Ib1,Ib2,Ib3,R2);
                                                mgop.derivative(MappedGridOperators::zzDerivative,vLocal,uzz,Ib1,Ib2,Ib3,R2);
                                                if( axis==0 || axis==1 )
                                                {
                                                    resLocal(Ig1,Ig2,Ig3,0) += -c*( .5*uzz(Ib1,Ib2,Ib3,0) );
                                                    resLocal(Ig1,Ig2,Ig3,1) += -c*( .5*uzz(Ib1,Ib2,Ib3,1) );
                                                }
                                                else
                                                {
                                                    resLocal(Ig1,Ig2,Ig3,0) =  1.*( -is*omegaSign*omega*uz(Ib1,Ib2,Ib3,1) ) - c*( uzz(Ib1,Ib2,Ib3,0) + .5*uxx(Ib1,Ib2,Ib3,0) + .5*uyy(Ib1,Ib2,Ib3,0) );
                                                    resLocal(Ig1,Ig2,Ig3,1) =  1.*(  is*omegaSign*omega*uz(Ib1,Ib2,Ib3,0) ) - c*( uzz(Ib1,Ib2,Ib3,1) + .5*uxx(Ib1,Ib2,Ib3,1) + .5*uyy(Ib1,Ib2,Ib3,1) );
                                                }
                                            } 
                                        }
                                        else
                                        {
                      // ---- curvilinear EM RBC ------
                                            OV_GET_SERIAL_ARRAY(Real,mg.inverseVertexDerivative(),rxLocal);
                      // macro to make the rxLocal array look 5-dimensional 
                                            #define DD(i1,i2,i3,m1,m2) rxLocal(i1,i2,i3,(m1)+numberOfDimensions*(m2))             
                                            RealArray ur(Ib1,Ib2,Ib3,R2), urr(Ib1,Ib2,Ib3,R2), uLap(Ib1,Ib2,Ib3,R2), un(Ib1,Ib2,Ib3,R2), unn(Ib1,Ib2,Ib3,R2);
                                            if( axis==0 )
                                            {
                                                ur(Ib1,Ib2,Ib3,R2)  = ( vLocal(Ib1+1,Ib2,Ib3,R2)                            - vLocal(Ib1-1,Ib2,Ib3,R2) )/(2.*dr[axis]);
                                                urr(Ib1,Ib2,Ib3,R2) = ( vLocal(Ib1+1,Ib2,Ib3,R2) -2.*vLocal(Ib1,Ib2,Ib3,R2) + vLocal(Ib1-1,Ib2,Ib3,R2) )/(dr[axis]*dr[axis]);
                                            }
                                            else if( axis==1 )
                                            {
                                                ur(Ib1,Ib2,Ib3,R2)  = ( vLocal(Ib1,Ib2+1,Ib3,R2)                            - vLocal(Ib1,Ib2-1,Ib3,R2) )/(2.*dr[axis]);
                                                urr(Ib1,Ib2,Ib3,R2) = ( vLocal(Ib1,Ib2+1,Ib3,R2) -2.*vLocal(Ib1,Ib2,Ib3,R2) + vLocal(Ib1,Ib2-1,Ib3,R2) )/(dr[axis]*dr[axis]);            
                                            }
                                            else
                                            {
                                                ur(Ib1,Ib2,Ib3,R2)  = ( vLocal(Ib1,Ib2,Ib3+1,R2)                            - vLocal(Ib1,Ib2,Ib3-1,R2) )/(2.*dr[axis]);
                                                urr(Ib1,Ib2,Ib3,R2) = ( vLocal(Ib1,Ib2,Ib3+1,R2) -2.*vLocal(Ib1,Ib2,Ib3,R2) + vLocal(Ib1,Ib2,Ib3-1,R2) )/(dr[axis]*dr[axis]);                    
                                            }
                                            mgop.derivative(MappedGridOperators::laplacianOperator,vLocal,uLap,Ib1,Ib2,Ib3,R2);
                                            FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3) // loop over points on the boundary
                                            {              
                                                Real normRx;
                                                if( numberOfDimensions==2 )
                                                    normRx = sqrt( SQR(DD(i1,i2,i3,axis,0)) + SQR(DD(i1,i2,i3,axis,1)) );
                                                else
                                                    normRx = sqrt( SQR(DD(i1,i2,i3,axis,0)) + SQR(DD(i1,i2,i3,axis,1)) + SQR(DD(i1,i2,i3,axis,2)) );
                                                un(i1,i2,i3,R2)  =   -is*normRx*ur(i1,i2,i3,R2);  // approximation to D_n 
                                                unn(i1,i2,i3,R2) = SQR(normRx)*urr(i1,i2,i3,R2);  // D_n^2 
                                            }
                                            resLocal(Ig1,Ig2,Ig3,0) = ( omegaSign*omega*un(Ib1,Ib2,Ib3,1)) - .5*c*( unn(Ib1,Ib2,Ib3,0) + uLap(Ib1,Ib2,Ib3,0) );
                                            resLocal(Ig1,Ig2,Ig3,1) = (-omegaSign*omega*un(Ib1,Ib2,Ib3,0)) - .5*c*( unn(Ib1,Ib2,Ib3,1) + uLap(Ib1,Ib2,Ib3,1) );
                                        }         
                    // -- zero residual at unused points ---
                                        where( maskLocal(Ib1,Ib2,Ib3) <=0  )   
                                        {
                                            resLocal(Ig1,Ig2,Ig3,0)=0.;
                                            resLocal(Ig1,Ig2,Ig3,1)=0.;
                                        } 
                    // scale residual in CBC by this amount : estimate of condition number in BC
                                        if( false )
                                            ::display(resLocal(Ig1,Ig2,Ig3,0)*bcScale,sPrintF("resLocal(Ig1,Ig2,Ig3,0)*bcSCale on ABC ghost (side,axis)=(%d,%d)",side,axis),"%9.2e");
                                        maxResBC1 = max(abs(resLocal(Ig1,Ig2,Ig3,0)))*bcScale;
                                        maxResBC2 = max(abs(resLocal(Ig1,Ig2,Ig3,1)))*bcScale;
                                        maxRHS = max(abs(fLocal(Ig1,Ig2,Ig3)));
                                    } // end if ok 
                                    maxResBC1 = ParallelUtility::getMaxValue( maxResBC1 );
                                    maxResBC2 = ParallelUtility::getMaxValue( maxResBC2 );
                                    maxRHS    = ParallelUtility::getMaxValue( maxRHS );
                                    if( ires==numRes-1)
                                        printF("residual: Radiation BC: (side,axis,grid)={%d,%d,%d) ghost 1: max-res=[%9.2e,%9.2e] (Re,Im) (scale=%9.2e), max|forcing(ghost)|=%9.2e\n",
                                            side,axis,grid,maxResBC1,maxResBC2,bcScale,maxRHS);
                  // --- ghost line 2 ---
                                    if( orderOfAccuracy==4 )
                                    {
                                        const bool useCBC = true;   // Dec 17, 2025 -- we now use CBC for explicit time-stepping (but one-sided u.xxyy)
                    // const bool useCBC = timeSteppingMethod==CgWave::implicitTimeStepping; // currently explicit EM order 4 uses extrap5
                                        if( useCBC)
                                        {
                      // *** CHECK CBC ***
                      // -- The CBC for EM2 at order 4 uses a one-sided approx to u.xxyy ---
                                            const bool useOneSidedXXYY = timeSteppingMethod==CgWave::explicitTimeStepping;
                                            ks1=0, ks2=0, ks3=0; // centered stencil
                                            if( useOneSidedXXYY ){ ks1=is1; ks2=is2; ks3=is3; } // shift stencil 
                                            Real maxResCBC1 =0.;
                                            Real maxResCBC2 =0.;            
                                            getGhostIndex(mg.indexRange(),side,axis,Ig1,Ig2,Ig3,2); // ghost 2
                                            includeParallelGhost=0;
                                            bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,Ig1,Ig2,Ig3,includeParallelGhost);  
                                            if( ok )  
                                            {        
                                                RealArray uxxyy(Ib1,Ib2,Ib3,2), uxxzz, uyyzz;
                                                Range R2(0,1);
                                                int i1,i2,i3;
                                                if( useOneSidedXXYY )
                                                {
                                                    FOR_3DN(j1,j2,j3,n,Ib1,Ib2,Ib3,R2)
                                                    {
                                                        i1=j1; i2=j2; i3=j3;
                            // shift stencil to avoid ghost points 
                                                        if( i1<=gid(0,0) ) i1++; 
                                                        if( i1>=gid(1,0) ) i1--; 
                                                        if( i2<=gid(0,1) ) i2++; 
                                                        if( i2>=gid(1,1) ) i2--; 
                                                        uxxyy(j1,j2,j3,n) = ( 
                                                                                                                vLocal(i1-1,i2-1,i3,n)  
                                                                                                              +vLocal(i1+1,i2-1,i3,n)  
                                                                                                        -2.*vLocal(i1  ,i2-1,i3,n)  
                                                                                                        -2.*vLocal(i1-1,i2  ,i3,n) 
                                                                                                        +4.*vLocal(i1  ,i2  ,i3,n) 
                                                                                                        -2.*vLocal(i1+1,i2  ,i3,n) 
                                                                                                        -2.*vLocal(i1  ,i2+1,i3,n)
                                                                                                              +vLocal(i1-1,i2+1,i3,n)  
                                                                                                              +vLocal(i1+1,i2+1,i3,n)  
                                                                                                    )/(dx[0]*dx[0]*dx[1]*dx[1]); 
                                                    }
                                                }
                                                else
                                                {
                                                    uxxyy(Ib1,Ib2,Ib3,R2) = ( 
                                                                                vLocal(Ib1-1,Ib2-1,Ib3,R2)  
                                                                              +vLocal(Ib1+1,Ib2-1,Ib3,R2)  
                                                                        -2.*vLocal(Ib1  ,Ib2-1,Ib3,R2)  
                                                                        -2.*vLocal(Ib1-1,Ib2  ,Ib3,R2) 
                                                                        +4.*vLocal(Ib1  ,Ib2  ,Ib3,R2) 
                                                                        -2.*vLocal(Ib1+1,Ib2  ,Ib3,R2) 
                                                                        -2.*vLocal(Ib1  ,Ib2+1,Ib3,R2)
                                                                              +vLocal(Ib1-1,Ib2+1,Ib3,R2)  
                                                                              +vLocal(Ib1+1,Ib2+1,Ib3,R2)  
                                                                    )/(dx[0]*dx[0]*dx[1]*dx[1]);                 
                                                }
                                                if( numberOfDimensions==3 )
                                                {
                                                    uxxzz.redim(Ib1,Ib2,Ib3,2); 
                                                    uyyzz.redim(Ib1,Ib2,Ib3,2); 
                                                    if( useOneSidedXXYY )
                                                    {
                                                        FOR_3DN(j1,j2,j3,n,Ib1,Ib2,Ib3,R2)
                                                        {
                                                            i1=j1; i2=j2; i3=j3;
                              // shift stencil to avoid ghost points 
                                                            if( i1<=gid(0,0) ) i1++; 
                                                            if( i1>=gid(1,0) ) i1--; 
                                                            if( i3<=gid(0,2) ) i3++; 
                                                            if( i3>=gid(1,2) ) i3--; 
                                                            uxxzz(j1,j2,j3,n) = ( 
                                                                                        vLocal(i1-1,i2,i3-1,n)  
                                                                                      +vLocal(i1+1,i2,i3-1,n)  
                                                                                -2.*vLocal(i1  ,i2,i3-1,n)  
                                                                                -2.*vLocal(i1-1,i2,i3  ,n) 
                                                                                +4.*vLocal(i1  ,i2,i3  ,n) 
                                                                                -2.*vLocal(i1+1,i2,i3  ,n) 
                                                                                -2.*vLocal(i1  ,i2,i3+1,n)
                                                                                      +vLocal(i1-1,i2,i3+1,n)  
                                                                                      +vLocal(i1+1,i2,i3+1,n)  
                                                                            )/(dx[0]*dx[0]*dx[2]*dx[2]);
                                                        }
                                                    }
                                                    else
                                                    {
                                                        uxxzz(Ib1,Ib2,Ib3,R2) = ( 
                                                                                    vLocal(Ib1-1,Ib2,Ib3-1,R2)  
                                                                                  +vLocal(Ib1+1,Ib2,Ib3-1,R2)  
                                                                            -2.*vLocal(Ib1  ,Ib2,Ib3-1,R2)  
                                                                            -2.*vLocal(Ib1-1,Ib2,Ib3  ,R2) 
                                                                            +4.*vLocal(Ib1  ,Ib2,Ib3  ,R2) 
                                                                            -2.*vLocal(Ib1+1,Ib2,Ib3  ,R2) 
                                                                            -2.*vLocal(Ib1  ,Ib2,Ib3+1,R2)
                                                                                  +vLocal(Ib1-1,Ib2,Ib3+1,R2)  
                                                                                  +vLocal(Ib1+1,Ib2,Ib3+1,R2)  
                                                                        )/(dx[0]*dx[0]*dx[2]*dx[2]);                      
                                                    }
                                                    if( useOneSidedXXYY )
                                                    {                
                                                        FOR_3DN(j1,j2,j3,n,Ib1,Ib2,Ib3,R2)
                                                        {
                                                            i1=j1; i2=j2; i3=j3;
                              // shift stencil to avoid ghost points 
                                                            if( i2<=gid(0,1) ) i2++; 
                                                            if( i2>=gid(1,1) ) i2--; 
                                                            if( i3<=gid(0,2) ) i3++; 
                                                            if( i3>=gid(1,2) ) i3--; 
                                                            uyyzz(j1,j2,j3,n) = ( 
                                                                                        vLocal(i1,i2-1,i3-1,n)  
                                                                                      +vLocal(i1,i2+1,i3-1,n)  
                                                                                -2.*vLocal(i1,i2  ,i3-1,n)  
                                                                                -2.*vLocal(i1,i2-1,i3  ,n) 
                                                                                +4.*vLocal(i1,i2  ,i3  ,n) 
                                                                                -2.*vLocal(i1,i2+1,i3  ,n) 
                                                                                -2.*vLocal(i1,i2  ,i3+1,n)
                                                                                      +vLocal(i1,i2-1,i3+1,n)  
                                                                                      +vLocal(i1,i2+1,i3+1,n)  
                                                                            )/(dx[1]*dx[1]*dx[2]*dx[2]);   
                                                        }
                                                    }
                                                    else
                                                    {
                                                        uyyzz(Ib1,Ib2,Ib3,R2) = ( 
                                                                                vLocal(Ib1,Ib2-1,Ib3-1,R2)  
                                                                              +vLocal(Ib1,Ib2+1,Ib3-1,R2)  
                                                                        -2.*vLocal(Ib1,Ib2  ,Ib3-1,R2)  
                                                                        -2.*vLocal(Ib1,Ib2-1,Ib3  ,R2) 
                                                                        +4.*vLocal(Ib1,Ib2  ,Ib3  ,R2) 
                                                                        -2.*vLocal(Ib1,Ib2+1,Ib3  ,R2) 
                                                                        -2.*vLocal(Ib1,Ib2  ,Ib3+1,R2)
                                                                              +vLocal(Ib1,Ib2-1,Ib3+1,R2)  
                                                                              +vLocal(Ib1,Ib2+1,Ib3+1,R2)  
                                                                    )/(dx[1]*dx[1]*dx[2]*dx[2]);                     
                                                    }
                                                } // end if nd==3
                                                const Real cxxyy=.5, cxxzz=.5, cyyzz=.5;
                        // const Real cxxyy=.5, cxxzz=.0, cyyzz=.0;  // ******** TEMP : TURN OFF CROSS TERMS IN EM CBC
                                                if( axis==0 )
                                                {
                                                    RealArray uxxx(Ib1,Ib2,Ib3,2);
                                                    RealArray uxxxx(Ib1,Ib2,Ib3,2);
                                                    uxxx =  (    -vLocal(Ib1-2,Ib2,Ib3,R2)  
                                                                        +2.*vLocal(Ib1-1,Ib2,Ib3,R2) 
                                                                        -2.*vLocal(Ib1+1,Ib2,Ib3,R2) 
                                                                              +vLocal(Ib1+2,Ib2,Ib3,R2)
                                                                    )/(2.*dx[0]*dx[0]*dx[0]);
                                                    uxxxx = (    +vLocal(Ib1-2,Ib2,Ib3,R2)  
                                                                        -4.*vLocal(Ib1-1,Ib2,Ib3,R2) 
                                                                        +6.*vLocal(Ib1  ,Ib2,Ib3,R2) 
                                                                        -4.*vLocal(Ib1+1,Ib2,Ib3,R2) 
                                                                              +vLocal(Ib1+2,Ib2,Ib3,R2)
                                                                    )/(dx[0]*dx[0]*dx[0]*dx[0]);              
                                                    if( numberOfDimensions==2 )
                                                    {
                                                        resLocal(Ig1,Ig2,Ig3,0) = +1.*(-is*omegaSign*omega*uxxx(Ib1,Ib2,Ib3,1)) - c*( uxxxx(Ib1,Ib2,Ib3,0) + .5*uxxyy(Ib1,Ib2,Ib3,0) );
                                                        resLocal(Ig1,Ig2,Ig3,1) =     ( is*omegaSign*omega*uxxx(Ib1,Ib2,Ib3,0)) - c*( uxxxx(Ib1,Ib2,Ib3,1) + .5*uxxyy(Ib1,Ib2,Ib3,1) );
                                                    }
                                                    else
                                                    {
                                                        resLocal(Ig1,Ig2,Ig3,0) = +1.*(-is*omegaSign*omega*uxxx(Ib1,Ib2,Ib3,1)) - c*( uxxxx(Ib1,Ib2,Ib3,0) + cxxyy*uxxyy(Ib1,Ib2,Ib3,0)+ cxxzz*uxxzz(Ib1,Ib2,Ib3,0) );
                                                        resLocal(Ig1,Ig2,Ig3,1) =     ( is*omegaSign*omega*uxxx(Ib1,Ib2,Ib3,0)) - c*( uxxxx(Ib1,Ib2,Ib3,1) + cxxyy*uxxyy(Ib1,Ib2,Ib3,1)+ cxxzz*uxxzz(Ib1,Ib2,Ib3,1) );
                                                    }
                                                }
                                                else if( axis==1 )
                                                {
                                                    RealArray uyyy(Ib1,Ib2,Ib3,2);
                                                    RealArray uyyyy(Ib1,Ib2,Ib3,2); 
                                                    uyyy =  (    -vLocal(Ib1,Ib2-2,Ib3,R2)  
                                                                        +2.*vLocal(Ib1,Ib2-1,Ib3,R2) 
                                                                        -2.*vLocal(Ib1,Ib2+1,Ib3,R2) 
                                                                              +vLocal(Ib1,Ib2+2,Ib3,R2)
                                                                    )/(2.*dx[1]*dx[1]*dx[1]);
                                                    uyyyy = (    +vLocal(Ib1,Ib2-2,Ib3,R2)  
                                                                        -4.*vLocal(Ib1,Ib2-1,Ib3,R2) 
                                                                        +6.*vLocal(Ib1,Ib2  ,Ib3,R2) 
                                                                        -4.*vLocal(Ib1,Ib2+1,Ib3,R2) 
                                                                              +vLocal(Ib1,Ib2+2,Ib3,R2)
                                                                    )/(dx[1]*dx[1]*dx[1]*dx[1]);  
                                                    if( numberOfDimensions==2 )
                                                    {
                                                        resLocal(Ig1,Ig2,Ig3,0) =  1.*( -is*omegaSign*omega*uyyy(Ib1,Ib2,Ib3,1) ) - c*( uyyyy(Ib1,Ib2,Ib3,0) + .5*uxxyy(Ib1,Ib2,Ib3,0) );
                                                        resLocal(Ig1,Ig2,Ig3,1) =  1.*(  is*omegaSign*omega*uyyy(Ib1,Ib2,Ib3,0) ) - c*( uyyyy(Ib1,Ib2,Ib3,1) + .5*uxxyy(Ib1,Ib2,Ib3,1) );
                                                    }
                                                    else
                                                    {
                                                        resLocal(Ig1,Ig2,Ig3,0) =  1.*( -is*omegaSign*omega*uyyy(Ib1,Ib2,Ib3,1) ) - c*( uyyyy(Ib1,Ib2,Ib3,0) + cxxyy*uxxyy(Ib1,Ib2,Ib3,0)+cyyzz*uyyzz(Ib1,Ib2,Ib3,0) );
                                                        resLocal(Ig1,Ig2,Ig3,1) =  1.*(  is*omegaSign*omega*uyyy(Ib1,Ib2,Ib3,0) ) - c*( uyyyy(Ib1,Ib2,Ib3,1) + cxxyy*uxxyy(Ib1,Ib2,Ib3,1)+cyyzz*uyyzz(Ib1,Ib2,Ib3,1) );
                                                    }
                                                }
                                                else 
                                                {
                                                    RealArray uzzz(Ib1,Ib2,Ib3,2);
                                                    RealArray uzzzz(Ib1,Ib2,Ib3,2); 
                                                    uzzz =  (    -vLocal(Ib1,Ib2,Ib3-2,R2)  
                                                                        +2.*vLocal(Ib1,Ib2,Ib3-1,R2) 
                                                                        -2.*vLocal(Ib1,Ib2,Ib3+1,R2) 
                                                                              +vLocal(Ib1,Ib2,Ib3+2,R2)
                                                                    )/(2.*dx[2]*dx[2]*dx[2]);
                                                    uzzzz = (    +vLocal(Ib1,Ib2,Ib3-2,R2)  
                                                                        -4.*vLocal(Ib1,Ib2,Ib3-1,R2) 
                                                                        +6.*vLocal(Ib1,Ib2,Ib3  ,R2) 
                                                                        -4.*vLocal(Ib1,Ib2,Ib3+1,R2) 
                                                                              +vLocal(Ib1,Ib2,Ib3+2,R2)
                                                                    )/(dx[2]*dx[2]*dx[2]*dx[2]);  
                                                    resLocal(Ig1,Ig2,Ig3,0) =  1.*( -is*omegaSign*omega*uzzz(Ib1,Ib2,Ib3,1) ) - c*( uzzzz(Ib1,Ib2,Ib3,0) + cxxzz*uxxzz(Ib1,Ib2,Ib3,0)+cyyzz*uyyzz(Ib1,Ib2,Ib3,0) );
                                                    resLocal(Ig1,Ig2,Ig3,1) =  1.*(  is*omegaSign*omega*uzzz(Ib1,Ib2,Ib3,0) ) - c*( uzzzz(Ib1,Ib2,Ib3,1) + cxxzz*uxxzz(Ib1,Ib2,Ib3,1)+cyyzz*uyyzz(Ib1,Ib2,Ib3,1) );
                                                }
                        // -- zero residual at unused points ---
                                                where( maskLocal(Ib1,Ib2,Ib3) <=0  )   
                                                {
                                                    resLocal(Ig1,Ig2,Ig3,0)=0.;
                                                    resLocal(Ig1,Ig2,Ig3,1)=0.;
                                                } 
                                                maxResCBC1 = max(abs(resLocal(Ig1,Ig2,Ig3,0)))*cbcScale;
                                                maxResCBC2 = max(abs(resLocal(Ig1,Ig2,Ig3,1)))*cbcScale;
                                            } // end if ok 
                                            maxResCBC1 = ParallelUtility::getMaxValue( maxResCBC1 );
                                            maxResCBC2 = ParallelUtility::getMaxValue( maxResCBC2 );
                                            if( ires==numRes-1)
                                                printF("residual: Radiation BC: (side,axis,grid)={%d,%d,%d) ghost 2: max-res=[%9.2e,%9.2e] (Re,Im) (scaled by %9.2e)\n",
                                                              side,axis,grid,maxResCBC1,maxResCBC2,cbcScale);
                                        }
                                        else // check extrapolation
                                        {
                      // ghost line 2 is extrapolated for order 4 for explicit time-stepping
                                            Real maxResExtrap1 = 0.;
                                            Real maxResExtrap2 = 0.;            
                                            getGhostIndex(mg.indexRange(),side,axis,Ig1,Ig2,Ig3,2); // ghost 2
                                            int includeParallelGhost=0;
                                            bool ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,Ig1,Ig2,Ig3,includeParallelGhost); 
                                            if( ok ) 
                                            {           
                                                for( int m=0; m<=1; m++ ) // real and imag parts
                                                {
                                                    resLocal(Ig1,Ig2,Ig3,m) =     vLocal(Ig1+0*is1,Ig2+0*is2,Ig3,m)
                                                                                                        -5.*vLocal(Ig1+1*is1,Ig2+1*is2,Ig3,m)
                                                                                                      +10.*vLocal(Ig1+2*is1,Ig2+2*is2,Ig3,m)
                                                                                                      -10.*vLocal(Ig1+3*is1,Ig2+3*is2,Ig3,m)
                                                                                                        +5.*vLocal(Ig1+4*is1,Ig2+4*is2,Ig3,m)
                                                                                                            - vLocal(Ig1+5*is1,Ig2+5*is2,Ig3,m);
                                                }
                                                maxResExtrap1 = max(abs(resLocal(Ig1,Ig2,Ig3,0)));
                                                maxResExtrap2 = max(abs(resLocal(Ig1,Ig2,Ig3,1)));
                                            }
                                            maxResExtrap1 = ParallelUtility::getMaxValue( maxResExtrap1 );
                                            maxResExtrap2 = ParallelUtility::getMaxValue( maxResExtrap2 );
                                            if( ires==numRes-1)
                                                printF("                                                 ghost line 2: max-res=[%9.2e,%9.2e] (extrapolation)\n",maxResExtrap1,maxResExtrap2);
                                        }
                                    }
                    // ::display(resLocal(Ig1,Ig2,Ig3,0),"resLocal(Ig1,Ig2,Ig3,0)","%8.1e ");
                    // ::display(resLocal(Ig1,Ig2,Ig3,1),"resLocal(Ig1,Ig2,Ig3,0)","%8.1e ");
                                }
                                else if( mg.boundaryCondition(side,axis) == CgWave::interfaceBoundaryCondition )
                                {
                  // --- interface: check the jumps in the real and imaginary parts --- *new* Dec 5, 2026
                                    {
                        // --- interface boundary condition ---
                                                const int grid1=grid, side1=side, dir1=axis;
                                                MappedGrid & mg1 = mg;
                                                int grid2, side2, dir2;
                                                cgWave.getAdjacentInterface( grid1, side1, dir1, grid2, side2, dir2 );
                        // printF("CgWaveHoltz:residual: interfaceBoundaryCondition for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) \n",grid1,side1,dir1,grid2,side2,dir2);
                                                assert( grid2>=0 && grid2<cg.numberOfComponentGrids() );
                                                const int domain1 = cg.domainNumber(grid1); 
                                                const int domain2 = cg.domainNumber(grid2); 
                                                Real kappa1 = kappa(domain1);
                                                Real kappa2 = kappa(domain2);
                                                MappedGrid & mg2 = cg[grid2];
                                                OV_GET_SERIAL_ARRAY(Real,v[grid2],v2Local);
                                                getBoundaryIndex(mg1.indexRange(),side1,dir1,Ib1,Ib2,Ib3);
                                                getBoundaryIndex(mg2.indexRange(),side2,dir2,Jb1,Jb2,Jb3);
                                                mg1.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg1,side1,dir1,normal1);       
                                                mg2.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg2,side2,dir2,normal2);       
                                                const int numberOfDimensions = cg.numberOfDimensions();
                                                Range Rf(0,0);  // derivatives of this frequency only
                                                RealArray vx1(Ib1,Ib2,Ib3,Rf), vy1(Ib1,Ib2,Ib3,Rf), vz1;
                                                RealArray vx2(Jb1,Jb2,Jb3,Rf), vy2(Jb1,Jb2,Jb3,Rf), vz2;
                                                RealArray resFlux(Ib1,Ib2,Ib3);
                                                resFlux=0.;  // values at points with mask<=0 are not assigned below 
                                                operators[grid ].derivative(MappedGridOperators::xDerivative,vLocal ,vx1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid ].derivative(MappedGridOperators::yDerivative,vLocal ,vy1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::xDerivative,v2Local,vx2,Jb1,Jb2,Jb3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::yDerivative,v2Local,vy2,Jb1,Jb2,Jb3,Rf);
                                                if( numberOfDimensions==3 )
                                                {
                                                    vz1.redim(Ib1,Ib2,Ib3,Rf); vz2.redim(Jb1,Jb2,Jb3,Rf);
                                                    operators[grid ].derivative(MappedGridOperators::zDerivative,vLocal ,vz1,Ib1,Ib2,Ib3,Rf);
                                                    operators[grid2].derivative(MappedGridOperators::zDerivative,v2Local,vz2,Jb1,Jb2,Jb3,Rf);
                                                }
                                                where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                {
                                                    resLocal(Ib1,Ib2,Ib3,0) = vLocal(Ib1,Ib2,Ib3,0) - v2Local(Jb1,Jb2,Jb3,0);
                          // Note: "add" jumps since normals flip sign
                                                    resFlux(Ib1,Ib2,Ib3)       = kappa1*( normal1(Ib1,Ib2,Ib3,0)*vx1(Ib1,Ib2,Ib3,0) + normal1(Ib1,Ib2,Ib3,1)*vy1(Ib1,Ib2,Ib3,0) )
                                                                                                          + kappa2*( normal2(Jb1,Jb2,Jb3,0)*vx2(Jb1,Jb2,Jb3,0) + normal2(Jb1,Jb2,Jb3,1)*vy2(Jb1,Jb2,Jb3,0) );   
                                                }
                                                if( numberOfDimensions==3 )
                                                {
                          // add z-derivative terms (3D) *new* Dec 2, 2026
                                                    where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                    {
                                                        resFlux(Ib1,Ib2,Ib3) += kappa1*normal1(Ib1,Ib2,Ib3,2)*vz1(Ib1,Ib2,Ib3,0) + kappa2*normal2(Jb1,Jb2,Jb3,2)*vz2(Jb1,Jb2,Jb3,0);
                                                    }
                                                }
                                                Real maxJumpV    = max(fabs(resLocal(Ib1,Ib2,Ib3,0)));
                                                Real maxJumpFlux = max(fabs(resFlux(Ib1,Ib2,Ib3)));
                        // size of the solution and normal derivative on the interface (to judge the size of the jumps) *new* Dec 2, 2026
                                                Real maxV=0., maxFlux=0.;
                                                FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
                                                {
                                                    if( maskLocal(i1,i2,i3)>0 )
                                                    {
                                                        maxV = max(maxV,fabs(vLocal(i1,i2,i3,0)));
                                                        Real vn = normal1(i1,i2,i3,0)*vx1(i1,i2,i3,0) + normal1(i1,i2,i3,1)*vy1(i1,i2,i3,0);
                                                        if( numberOfDimensions==3 ) vn += normal1(i1,i2,i3,2)*vz1(i1,i2,i3,0);
                                                        maxFlux = max(maxFlux,fabs(kappa1*vn));
                                                    }
                                                }
                                                if( filterTimeDerivative==0 )
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,maxV,maxFlux,maxJumpV,maxJumpFlux);
                                                else
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : %s part: max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,(0==0 ? "real" : "imag"),maxV,maxFlux,maxJumpV,maxJumpFlux);
                                    }
                                    {
                        // --- interface boundary condition ---
                                                const int grid1=grid, side1=side, dir1=axis;
                                                MappedGrid & mg1 = mg;
                                                int grid2, side2, dir2;
                                                cgWave.getAdjacentInterface( grid1, side1, dir1, grid2, side2, dir2 );
                        // printF("CgWaveHoltz:residual: interfaceBoundaryCondition for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) \n",grid1,side1,dir1,grid2,side2,dir2);
                                                assert( grid2>=0 && grid2<cg.numberOfComponentGrids() );
                                                const int domain1 = cg.domainNumber(grid1); 
                                                const int domain2 = cg.domainNumber(grid2); 
                                                Real kappa1 = kappa(domain1);
                                                Real kappa2 = kappa(domain2);
                                                MappedGrid & mg2 = cg[grid2];
                                                OV_GET_SERIAL_ARRAY(Real,v[grid2],v2Local);
                                                getBoundaryIndex(mg1.indexRange(),side1,dir1,Ib1,Ib2,Ib3);
                                                getBoundaryIndex(mg2.indexRange(),side2,dir2,Jb1,Jb2,Jb3);
                                                mg1.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg1,side1,dir1,normal1);       
                                                mg2.update(MappedGrid::THEvertexBoundaryNormal);
                                                OV_GET_VERTEX_BOUNDARY_NORMAL(mg2,side2,dir2,normal2);       
                                                const int numberOfDimensions = cg.numberOfDimensions();
                                                Range Rf(1,1);  // derivatives of this frequency only
                                                RealArray vx1(Ib1,Ib2,Ib3,Rf), vy1(Ib1,Ib2,Ib3,Rf), vz1;
                                                RealArray vx2(Jb1,Jb2,Jb3,Rf), vy2(Jb1,Jb2,Jb3,Rf), vz2;
                                                RealArray resFlux(Ib1,Ib2,Ib3);
                                                resFlux=0.;  // values at points with mask<=0 are not assigned below 
                                                operators[grid ].derivative(MappedGridOperators::xDerivative,vLocal ,vx1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid ].derivative(MappedGridOperators::yDerivative,vLocal ,vy1,Ib1,Ib2,Ib3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::xDerivative,v2Local,vx2,Jb1,Jb2,Jb3,Rf);
                                                operators[grid2].derivative(MappedGridOperators::yDerivative,v2Local,vy2,Jb1,Jb2,Jb3,Rf);
                                                if( numberOfDimensions==3 )
                                                {
                                                    vz1.redim(Ib1,Ib2,Ib3,Rf); vz2.redim(Jb1,Jb2,Jb3,Rf);
                                                    operators[grid ].derivative(MappedGridOperators::zDerivative,vLocal ,vz1,Ib1,Ib2,Ib3,Rf);
                                                    operators[grid2].derivative(MappedGridOperators::zDerivative,v2Local,vz2,Jb1,Jb2,Jb3,Rf);
                                                }
                                                where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                {
                                                    resLocal(Ib1,Ib2,Ib3,1) = vLocal(Ib1,Ib2,Ib3,1) - v2Local(Jb1,Jb2,Jb3,1);
                          // Note: "add" jumps since normals flip sign
                                                    resFlux(Ib1,Ib2,Ib3)       = kappa1*( normal1(Ib1,Ib2,Ib3,0)*vx1(Ib1,Ib2,Ib3,1) + normal1(Ib1,Ib2,Ib3,1)*vy1(Ib1,Ib2,Ib3,1) )
                                                                                                          + kappa2*( normal2(Jb1,Jb2,Jb3,0)*vx2(Jb1,Jb2,Jb3,1) + normal2(Jb1,Jb2,Jb3,1)*vy2(Jb1,Jb2,Jb3,1) );   
                                                }
                                                if( numberOfDimensions==3 )
                                                {
                          // add z-derivative terms (3D) *new* Dec 2, 2026
                                                    where( maskLocal(Ib1,Ib2,Ib3)>0 )
                                                    {
                                                        resFlux(Ib1,Ib2,Ib3) += kappa1*normal1(Ib1,Ib2,Ib3,2)*vz1(Ib1,Ib2,Ib3,1) + kappa2*normal2(Jb1,Jb2,Jb3,2)*vz2(Jb1,Jb2,Jb3,1);
                                                    }
                                                }
                                                Real maxJumpV    = max(fabs(resLocal(Ib1,Ib2,Ib3,1)));
                                                Real maxJumpFlux = max(fabs(resFlux(Ib1,Ib2,Ib3)));
                        // size of the solution and normal derivative on the interface (to judge the size of the jumps) *new* Dec 2, 2026
                                                Real maxV=0., maxFlux=0.;
                                                FOR_3D(i1,i2,i3,Ib1,Ib2,Ib3)
                                                {
                                                    if( maskLocal(i1,i2,i3)>0 )
                                                    {
                                                        maxV = max(maxV,fabs(vLocal(i1,i2,i3,1)));
                                                        Real vn = normal1(i1,i2,i3,0)*vx1(i1,i2,i3,1) + normal1(i1,i2,i3,1)*vy1(i1,i2,i3,1);
                                                        if( numberOfDimensions==3 ) vn += normal1(i1,i2,i3,2)*vz1(i1,i2,i3,1);
                                                        maxFlux = max(maxFlux,fabs(kappa1*vn));
                                                    }
                                                }
                                                if( filterTimeDerivative==0 )
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,maxV,maxFlux,maxJumpV,maxJumpFlux);
                                                else
                                                    printF("CgWaveHoltz:residual: interfaceBC for (grid,side,axis)=(%d,%d,%d) and (grid2,side2,dir2)=(%d,%d,%d) : %s part: max|v|=%8.2e, max|kappa v.n|=%8.2e, [v]=%8.2e, [kappa v.n]=%8.2e\n",
                                                              grid,side,axis,grid2,side2,dir2,(1==0 ? "real" : "imag"),maxV,maxFlux,maxJumpV,maxJumpFlux);
                                    }
                                }
                            } // end for boundary  
              // -- zero residual at unused points ---
                            Index I1,I2,I3;
                            getIndex(mg.dimension(),I1,I2,I3); 
                            includeParallelGhost=1;
                            ok=ParallelUtility::getLocalArrayBounds(v[grid],vLocal,I1,I2,I3,includeParallelGhost);   
                            if( ok ) 
                            {
                                where( maskLocal(I1,I2,I3) <=0  )   
                                {
                                    resLocal(I1,I2,I3,0)=0.;
                                    resLocal(I1,I2,I3,1)=0.;
                                } 
                            }
              // --- RETURN THE relative residual : scale by 1/omega^2 ---
                            resLocal *= 1./(omega*omega);

                    }

                }
            }

            getIndex(mg.dimension(),I1,I2,I3);
            includeParallelGhost=1;
            ok=ParallelUtility::getLocalArrayBounds(mg.mask(),maskLocal,I1,I2,I3,includeParallelGhost);
            if( ok )
            {
                where( maskLocal(I1,I2,I3) <=0  )   
                {
                    for( int ic=0; ic<numberOfComponents; ic++ )
                        resLocal(I1,I2,I3,ic)=0.;
                } 
            }

            if( false )
            {
        // ::display(resLocal,"resLocal","%7.0e ");
                Real maxRes = max(abs(resLocal(I1,I2,I3)));
                if( false && maxRes > .01 )
                {
                    ::display(resLocal,"resLocal","%7.0e ");
                }
                printF("CgWaveHoltz::residual: grid=%d : max-rel-res=%9.2e (all points)\n",grid,maxRes);
            }      
      // ::display(res[grid],"residual","%8.2e ");

            res[grid].periodicUpdate();
            res[grid].updateGhostBoundaries();

        } // end for grid

        

        if( useSuperGrid && adjustErrorsForSuperGrid )
        {
            printF("CgWaveHoltz::residual: INFO: Set residuals to zero in the SuperGrid layers\n");
            cgWave.adjustSolutionForSuperGrid( res );      
        }

        const int maskOption=1;  // maskOption=1 : check points with mask>0
        for( int freq=0; freq<numberOfFrequencies; freq++ )
        {
            if( computeResidualWithAdjustedOmega[ires]  )
                maxResFromDiscreteSymbol(freq) = maxNorm(res,freq,maskOption);
            else
                maxRes(freq)                   = maxNorm(res,freq,maskOption);
            if( filterTimeDerivative )
                maxRes(1)                      = maxNorm(res,1,maskOption);
        }
    }

    if( 1==0 )
        res.display("res","%8.1e ");

    for( int freq=0; freq<numberOfFrequencies; freq++ )
    {
        if( filterTimeDerivative  )
        {
            if( true || debug & 1)
                printF("CgWaveHoltz::residual (complex): omega=%14.9f, max-rel-res=[Re,Im]=[%9.3e,%9.3e].\n",frequencyArray(0),maxRes(0),maxRes(1));
        }
        else if( computeEigenmodes )
        {
              printF("CgWaveHoltz::residual: freq=%2d, omega=%8.3f, max-rel-res=%9.3e.\n",freq,frequencyArray(freq),maxRes(freq));
        }  
        else if( useAdjustedOmega==0 || numberOfFrequencies>1 || computeEigenmodes )
        {
              printF("CgWaveHoltz::residual: freq=%2d, omega=%8.3f, max-rel-res=%9.3e.\n",freq,frequencyArray(freq),maxRes(freq));
        }        
        else if( useAdjustedOmega==2 )
        {
            printF("CgWaveHoltz::residual: freq=%2d, omega=%8.3f, max-rel-res=%9.3e (using omega), max-rel-res=%9.3e (using omega from discrete symbol)\n",
                              freq,frequencyArray(freq),maxRes(freq),maxResFromDiscreteSymbol(freq));
        } 
        else
        {
            printF("CgWaveHoltz::residual: freq=%d, omega=%g, max-rel-res=%9.3e (using omega from discrete symbol)\n",freq,frequencyArray(freq),maxResFromDiscreteSymbol(freq));
        }

    }

    if( maxBoundaryForce>1e-10 )
    {
        printF("\n******************************************************************************\n"
                          "****** CgWaveHoltz::residual: WARNING: maxBoundaryForce=%9.2e is LARGE *******\n"
                          "****** Currently the forcing is not included in the boundary condition *******\n"
                          "******************************************************************************\n", maxBoundaryForce);

    }

    return max(maxRes);

}

