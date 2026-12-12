// This file automatically generated from assignInterfaceBoundaryConditions.bC with bpp.
//
//  INTERFACE BOUNDARY CONDITIONS 
//
//
// This file started from cg/mx/src/assignInterfaceBoundaryConditions.bC

#include "CgWave.h"

#include "InterfaceInfo.h"
#include "ParallelUtility.h"
#include "ParallelGridUtility.h"
#include "display.h"
#include "GridStatistics.h"
#include "OGPolyFunction.h"


#define interfaceWave EXTERN_C_NAME(interfacewave)

extern "C"
{

    void interfaceWave( const int&nd, 
                                            const int&nd1a,const int&nd1b,const int&nd2a,const int&nd2b,const int&nd3a,const int&nd3b,
                                            const int&gridIndexRange1, 
                                            real&u1, const real&u1n, const real&u1m, real& v1, 
                                            const int&mask1,const real&rsxy1, const real&xy1, 
                                            real&p1, const real&p1n, const real&p1m, 
                                            real&q1, const real&q1n, const real&q1m, 
                                            const int&boundaryCondition1, 
                                            const int&md1a,const int&md1b,const int&md2a,const int&md2b,const int&md3a,const int&md3b,
                                            const int&gridIndexRange2, 
                                            real&u2, const real&u2n, const real&u2m, real & v2,
                                            const int&mask2,const real&rsxy2, const real&xy2, 
                                            real&p2, const real&p2n, const real&p2m,  
                                            real&q2, const real&q2n, const real&q2m,  
                                            const int&boundaryCondition2,
                                            const int&ipar, const real&rpar, 
                                            real&aa2, real&aa4, real&aa8, 
                                            int&ipvt2, int&ipvt4, int&ipvt8,
                                            int&ierr );

}

int CgWave::
initializeInterfaces()
// =====================================================================================================
//   /Description:
//      Find the interfaces and initialize the work-space. 
// =====================================================================================================
{
    real time0=getCPU();
    if( true || debug & 4 )
        printF("Cgwave::initializeInterfaces....\n");

    const int & myid = dbase.get<int>("myid");
    const int & np = dbase.get<int>("np");

    const int & orderOfAccuracy       = dbase.get<int>("orderOfAccuracy");


    const int & debug  = dbase.get<int>("debug");
    FILE *& debugFile  = dbase.get<FILE*>("debugFile");
    FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");

    dbase.put< std::vector<InterfaceInfo> >("interfaceInfo");  // holds info and work-space for interfaces
    std::vector<InterfaceInfo> & interfaceInfo = dbase.get< std::vector<InterfaceInfo> >("interfaceInfo");

    const int numberOfDimensions = cg.numberOfDimensions();
    const int numberOfComponentGrids = cg.numberOfComponentGrids();


    Index Iv[3], &I1=Iv[0], &I2=Iv[1], &I3=Iv[2];
    Index Jv[3], &J1=Jv[0], &J2=Jv[1], &J3=Jv[2];

  // --- The matched array is used to avoid checking faces that have already been matched ---
  //       matched(side,axis,grid)=1 if this face has been natched to another.
    IntegerArray matched(2,cg.numberOfDimensions(),cg.numberOfComponentGrids());
    matched=0;

    for( int grid1=0; grid1<cg.numberOfComponentGrids(); grid1++ )
    {

        MappedGrid & mg1 = cg[grid1];
        const IntegerArray & bc1 = mg1.boundaryCondition();
        const IntegerArray & share1 = mg1.sharedBoundaryFlag();

    // check for interface boundary conditions
        for( int dir1=0; dir1<mg1.numberOfDimensions(); dir1++ )
        {
            for( int side1=0; side1<=1; side1++ )
            {
                if( bc1(side1,dir1)==interfaceBoundaryCondition && matched(side1,dir1,grid1)==0 )
                {
                    bool interfaceFound=false;
                    for( int grid2=grid1+1; grid2<cg.numberOfComponentGrids(); grid2++ ) // only check higher numbered grids
                    {
            // When there are multiple domains, matching interfaces grids should not be in the same domain:
                        if( cg.numberOfDomains()>1 && cg.domainNumber(grid1)==cg.domainNumber(grid2) )
                            continue;

                        MappedGrid & mg2 = cg[grid2];
                        const IntegerArray & bc2 = mg2.boundaryCondition();
                        const IntegerArray & share2 = mg2.sharedBoundaryFlag();

                        for( int dir2=0; dir2<mg2.numberOfDimensions(); dir2++ )
                        {
                            for( int side2=0; side2<=1; side2++ )
                            {
                                if( bc2(side2,dir2)==interfaceBoundaryCondition &&
                                        share1(side1,dir1)==share2(side2,dir2) && 
                                        matched(side2,dir2,grid2)==0 && 
                                        matched(side1,dir1,grid1)==0 )  
                                {
                  // ********************************************
                  // **** potential interface found *************
                  // ********************************************

                  // ---- Check that the interfaces are close in space ---- *wdh* 2017/05/06 
                                    Mapping & map1 = mg1.mapping().getMapping();
                                    Mapping & map2 = mg2.mapping().getMapping();
                                    
                                    RealArray r1(1,3), x1(1,3), r2(1,3), x2(1,3); x1=0.; x2=0.;
                                    r1=.5; r1(0,dir1)=side1;  // r-coords for a point on the middle of the face of grid1
                                    map1.mapS(r1,x1);           // x coords on grid 1
                                    r2=-1.;
                                    map2.inverseMapS(x1,r2);    // r-coords on grid 2
                                    map2.mapS(r2,x2);           // x-coords on grid 2
                                    real rDist=fabs( r2(0,dir2)-side2 );
                                    real xDist=fabs( x1(0,0)-x2(0,0) ) + fabs( x1(0,1)-x2(0,1) ) + fabs( x1(0,2)-x2(0,2) );
                                    const RealArray & bb = map1.getBoundingBox();
                                    real xNorm = fabs(bb(1,0)-bb(0,0)) + fabs(bb(1,1)-bb(0,1));
                                    if( numberOfDimensions==3 ) xNorm +=  fabs(bb(1,2)-bb(0,2));

                                    xDist /=max(REAL_MIN*100,xNorm);  // normalize x-distance 
                                    

                                    printF("--CgWAVE-- POTENTIAL Interface: %s=(grid1,side,dir1)=(%i,%i,%i) "
                                                  "AND %s=(grid2,side2,dir2)=(%i,%i,%i) share=%i\n",
                                                  (const char*)mg1.getName(),grid1,side1,dir1,
                                                  (const char*)mg2.getName(),grid2,side2,dir2,share1(side1,dir1));
                                    printF(" grid1: r1=[%8.2e,%8.2e,%8.2e] x1=[%8.2e,%8.2e,%8.2e]\n"
                                                  " grid2: r2=[%8.2e,%8.2e,%8.2e] x2=[%8.2e,%8.2e,%8.2e] .. rDist=%8.2e xDist=%8.2e, xNorm=%8.2e\n",
                                                  r1(0,0),r1(0,1),r1(0,2), x1(0,0),x1(0,1),x1(0,2), 
                                                  r2(0,0),r2(0,1),r2(0,2), x2(0,0),x2(0,1),x2(0,2), rDist, xDist, xNorm);

                  // --- tolerances for surfaces to match ---
                                    const real rTol=1.e-2;
                                    const real xTol=1.e-5;
                                      
                                    if( rDist<rTol && xDist < xTol )
                                    {
                                        if( interfaceFound )
                                        {
                      // -- ERROR a previous matching interface has already been found! ---

                                            printF("initializeInterfaces:ERROR: A second valid interface match has been found:\n"
                                                          " (grid1,side1,dir1,share1)=(%i,%i,%i,%i) also matches"
                                                          " (grid2,side2,dir2,share2)=(%i,%i,%i,%i).\n"
                                                          " Matching interface grids should be marked with distinct share values.\n",
                                                          grid1,side1,dir1,share1(side1,dir1), grid2,side2,dir2,share2(side2,dir2));
                                            OV_ABORT("error");
                                        }

                    // ---- ADD an interface to the list ----
                                        interfaceFound=true;
                                        matched(side1,dir1,grid1)=1; // indicates these faces have been matched
                                        matched(side2,dir2,grid2)=1;
                                        
                                        printF("--MX-- Interface found: %s=(grid1,side,dir1)=(%i,%i,%i) matches "
                                                      "%s=(grid2,side2,dir2)=(%i,%i,%i) share=%i\n",
                                                      (const char*)mg1.getName(),grid1,side1,dir1,
                                                      (const char*)mg2.getName(),grid2,side2,dir2,share1(side1,dir1));

                    // printF("interfaceInfo.size() = %d\n",interfaceInfo.size());
                    // int interfaceInfoSize=interfaceInfo.size();
                    // interfaceInfo.resize(interfaceInfoSize+1);
                    // interfaceInfo[interfaceInfoSize]=InterfaceInfo(grid1,side1,dir1, grid2,side2,dir2);
                                        
                                        interfaceInfo.push_back(InterfaceInfo(grid1,side1,dir1, grid2,side2,dir2));   

                    // InterfaceInfo & info12 = *(new InterfaceInfo(grid1,side1,dir1, grid2,side2,dir2));
                    // interfaceInfo.push_back(info12);
                                    
                    // ***** Check that the valid points match on the interface ******
                    //   *wdh* 2015/08/11
                                        const intArray & mask1 = mg1.mask();
                                        const intArray & mask2 = mg2.mask();
                                        OV_GET_SERIAL_ARRAY_CONST(int,mask1,mask1Local);
                                        OV_GET_SERIAL_ARRAY_CONST(int,mask2,mask2Local);
                    // *wdh* Nov 29, 2020
                    // getBoundaryIndex(mg1.dimension(),side1,dir1,I1,I2,I3);
                    // getBoundaryIndex(mg2.dimension(),side2,dir2,J1,J2,J3);
                    // Fixed: check boundary points *wdh* Nov 29, 2020
                                        getBoundaryIndex(mg1.gridIndexRange(),side1,dir1,I1,I2,I3);
                                        getBoundaryIndex(mg2.gridIndexRange(),side2,dir2,J1,J2,J3);

                                        if( debug & 8 )
                                        {
                                            fprintf(debugFile,"--MX-- Interface found: %s=(grid1,side,dir1)=(%i,%i,%i) matches "
                                                      "%s=(grid2,side2,dir2)=(%i,%i,%i) share=%i\n",
                                                      (const char*)mg1.getName(),grid1,side1,dir1,
                                                      (const char*)mg2.getName(),grid2,side2,dir2,share1(side1,dir1));

                                            displayMask(mask1,"mask1",debugFile);
                                            displayMask(mask2,"mask2",debugFile);

                                            fflush(debugFile);
                                        }

                                        if( true)
                                        {
                      // -- Check that interfaces have the same number of grid points -- 
                                            const int d1=cg.domainNumber(grid1), d2=cg.domainNumber(grid2);
                                            
                                            for( int dir=1; dir<mg1.numberOfDimensions(); dir++ )
                                            {
                                                int dir1p = (dir1+dir) % mg1.numberOfDimensions();
                                                int dir2p = (dir2+dir) % mg2.numberOfDimensions();
                                                if( Iv[dir1p].getLength()!=Jv[dir2p].getLength() )
                                                {
                                                    printF("initIterfaces:ERROR: The number of grid points on the two interfaces do not match\n"
                                                                  " (d1,grid1,side1,dir1,bc1)=(%i,%i,%i,%i,%i) Iv=[%i,%i][%i,%i][%i,%i]\n"
                                                                  " (d2,grid2,side2,dir2,bc2)=(%i,%i,%i,%i,%i) Jv=[%i,%i][%i,%i][%i,%i]\n",
                                                                  d1,grid1,side1,dir1,mg1.boundaryCondition(side1,dir1),
                                                                  I1.getBase(),I1.getBound(),I2.getBase(),I2.getBound(),I3.getBase(),I3.getBound(),  
                                                                  d2,grid2,side2,dir2,mg2.boundaryCondition(side2,dir2),
                                                                  J1.getBase(),J1.getBound(),J2.getBase(),J2.getBound(),J3.getBase(),J3.getBound());
                                                    printF("grid names are [%s] and [%s]\n",(const char*)mg1.getName(),(const char*)mg2.getName());
                                                    OV_ABORT("error");
                                                }
                                            }
                                            
                                            
                      // printf("initInterfaces:ERROR: the mask arrays do not match on the interface. This is currently required.\n");
                      // printf("  Try re-generating the grid with more lines in the normal direction, this sometimes fixes this problem.\n");
                      // if( debug & 1 )
                      // {
                      //   fprintf(pDebugFile,"initInterfaces:ERROR: the mask arrays are not distributed in the same way on the interface. "
                      //           "This is currently required.\n");
                      //   ::display(mask1Local,"mask1Local",pDebugFile);
                      //   ::display(mask2Local,"mask2Local",pDebugFile);
                      //   fflush(pDebugFile);
                                                
                      // }
                                            
                      // fflush(0);
                      // OV_ABORT("ERROR: masks do not match at interfaces");

                                        }

                                        int includeGhost=1;
                                        bool ok1 = ParallelUtility::getLocalArrayBounds(mask1,mask1Local,I1,I2,I3,includeGhost);
                                        bool ok2 = ParallelUtility::getLocalArrayBounds(mask2,mask2Local,J1,J2,J3,includeGhost);

                    // This next check does not always work in parallel -- fix me -- could add check when we create 
                    // copies of the mask array *fix me*
                                        if( ok1 && ok2 &&
                                                I1.getLength()==J1.getLength() &&  
                                                I2.getLength()==J2.getLength() &&
                                                I3.getLength()==J3.getLength() 
                                            )
                                        {
                      // ---- The check for parallel is now done in getLocalInterfaceArrays macro ---
                                            
                      // int maskDiff = max(abs(mask1Local(I1,I2,I3)-mask2Local(J1,J2,J3)));

                      // Check that both masks are discretization points (ignore isNeeded etc.) *wdh* Nov 29, 2020
                                            int maskDiff = max( (mask1Local(I1,I2,I3) & MappedGrid::ISdiscretizationPoint) -
                                                                                    (mask2Local(J1,J2,J3) & MappedGrid::ISdiscretizationPoint) );

                                            if( maskDiff > 0 )
                                            {
                                                printF("       ERROR: the mask arrays do not match on the interface. This is currently required.\n");
                                                printF("       Try re-generating the grid with more lines in the normal direction, this sometimes fixes this problem.\n");
                                                printF("       See debug file for more info if debug &2 \n");
                                                if( debug & 2 )
                                                {
                                                    displayMask(mask1Local(I1,I2,I3),"mask1Local(I1,I2,I3)",pDebugFile);
                                                    displayMask(mask2Local(J1,J2,J3),"mask2Local(J1,J2,J3)",pDebugFile);
                                                    IntegerArray md(I1,I2,I3);
                                                    md = ( (mask1Local(I1,I2,I3) & MappedGrid::ISdiscretizationPoint) -
                                                                  (mask2Local(J1,J2,J3) & MappedGrid::ISdiscretizationPoint) );
                                                    where( md>0 )
                                                    {
                                                        md=1;
                                                    }
                                                    
                                                  ::display(md,"difference)",pDebugFile,"%2i ");

                                                    fprintf(pDebugFile,"       INFO: interface grid points match: mask arrays agree on the interface.\n\n");
                                                }
                                                OV_ABORT("ERROR");
                                            }
                                            else
                                            {
                                                printF("       INFO: interface grid points match: mask arrays agree on the interface.\n\n");
                                                if( debug & 2 )
                                                {
                                                    displayMask(mask1Local(I1,I2,I3),"mask1Local(I1,I2,I3)",pDebugFile);
                                                    displayMask(mask2Local(J1,J2,J3),"mask2Local(J1,J2,J3)",pDebugFile);

                                                    fprintf(pDebugFile,"       INFO: interface grid points match: mask arrays agree on the interface.\n\n");
                                                }
                                                
                                            }
                                        }
                                    } // end if rDist < rTol and xDist < xTol 
                                    
                                }
                            }
                        }
                    } // end for grid 2
                    if( !interfaceFound )
                    { // if no interface was found, check that we haven't found a match already: 
                        for( int inter=0; inter < interfaceInfo.size(); inter++ )
                        {
                            InterfaceInfo & interface = interfaceInfo[inter]; 
                            if( (grid1==interface.grid1 && side1==interface.side1 && dir1==interface.dir1) ||
                                    (grid1==interface.grid2 && side1==interface.side2 && dir1==interface.dir2) )
                            {
                                interfaceFound=true;
                                break;
                            }
                        }
                        if( !interfaceFound )
                        {
                            printF("initializeInterfaces:ERROR: No matching interface found for (grid1,side,dir1)=(%i,%i,%i).\n",
                                          grid1,side1,dir1);
                            OV_ABORT("error");
                        }
                    }
                }
            }
        }
    }

  // ---- Allocate space for each interface ----
  // FINISH ME 
    if( true )
    {
        for( int inter=0; inter < interfaceInfo.size(); inter++ )
        {
            InterfaceInfo & interface = interfaceInfo[inter]; 

            interface.initialized=false; // *wdh* Nov 1, 2026

            const int grid1=interface.grid1, side1=interface.side1, dir1=interface.dir1;
            const int grid2=interface.grid2, side2=interface.side2, dir2=interface.dir2;
            
            MappedGrid & mg1 = cg[grid1];
            const IntegerArray & bc1 = mg1.boundaryCondition();
            const IntegerArray & share1 = mg1.sharedBoundaryFlag();

            MappedGrid & mg2 = cg[grid2];
            const IntegerArray & bc2 = mg2.boundaryCondition();
            const IntegerArray & share2 = mg2.sharedBoundaryFlag();
            
            const int extra=0; // orderOfAccuracy/2;
            getBoundaryIndex(mg1.dimension(),side1,dir1,I1,I2,I3,extra);
            getBoundaryIndex(mg2.dimension(),side2,dir2,J1,J2,J3,extra);

            intArray & mask1 = mg1.mask();
            intArray & mask2 = mg2.mask();
            #ifdef USE_PPP
              intSerialArray mask1Local; getLocalArrayWithGhostBoundaries(mask1,mask1Local);
              intSerialArray mask2Local; getLocalArrayWithGhostBoundaries(mask2,mask2Local);
            #else
              intSerialArray & mask1Local = mg1.mask();
              intSerialArray & mask2Local = mg2.mask();
            #endif

            int includeGhost=0;
            bool ok1 = ParallelUtility::getLocalArrayBounds(mask1,mask1Local,I1,I2,I3,includeGhost);
            bool ok2 = ParallelUtility::getLocalArrayBounds(mask2,mask2Local,J1,J2,J3,includeGhost);



            int ndf1=0, ndf2=0;
            if( ok1 )
                ndf1=I1.length()*I2.length()*I3.length();  // number of points on interface face 1
            if( ok2 )
                ndf2=J1.length()*J2.length()*J3.length();  // number of points on interface face 2
            
            interface.ndf1=ndf1; // number of points on face1 (is at most this value)
            interface.ndf2=ndf2;

            const int ndf=max(ndf1,ndf2);

      // allocate work-space
            int nrwk=0, niwk=0;
            if( orderOfAccuracy==2 )
            {
                if( !( mg1.numberOfDimensions()==3 ) )  // new 3D doesn't use work-space yet
                {
                    nrwk= 4*4*2*ndf;        // a4, matrix at each point is (4,4), we need 2 copies
                    niwk=  4*ndf;            // ipvt
                }
            }
            else if( orderOfAccuracy==4 )
            {
                                            
                nrwk= (8*8*2*ndf +       // a8, matrix at each point is (8,8), we need 2 copies
                              4*4*2*ndf );      // a4 (for Hz)
                niwk=  8*ndf + 4*ndf;    // ipvt8, ipvt4
                                            
            }
            else
            {
            }
            nrwk=max(1,nrwk);
            interface.rwk = new real [nrwk];
            niwk=max(1,niwk);
            interface.iwk = new int [niwk];

            if( true )
                printF("**** CGWAVE::initializeInterfaces: interface %i allocate rwk[%i], iwk[%i], initialized=%d ****\n",inter,nrwk,niwk,(int)interface.initialized);
                                        
        }
    }

  // ----- check for tall cells at interface -- these may cause instabilities for order=4 for CgWave, IS THIS TRUE FOR CgWAVE ----
  //              |
  //              +---------+---
  //            /\|         |
  //     t-dist   | n-dist  |        tall-cell-ratio = n-dist/t-dist 
  //            \/+<------->+---
  //              |         |
  //              |         |
  //              +---------+---
  //              |         |
  //              |         |
  //              +---------+---
  //              |
  //              ^
  //           interface
  // 
    bool checkForTallCells = orderOfAccuracy>=4;
    if( checkForTallCells )
    {
        
     // check for cells with normal-dist/tangential-dist > tallCellRatioBound
          const real & tallCellRatioBound = dbase.get<real>("tallCellRatioBound");
          GridStatistics::checkForTallCells( cg,interfaceInfo,tallCellRatioBound );

    }

    timing(timeForInterfaceBC)+=getCPU()-time0;


    return 0;
}



// ============================================================================
//   Assign the parameters for the optimized interface routines.
// 
//  OPTION: serial, parallel1, parallel2 
//    serial : solve on both grids simultaneously in serial
//    parallel1 : solve on grid 1 
//    parallel2 : solve on grid 2
// ============================================================================
// =============== end assignOptParameters() ==============


// ===============================================================================================
//   Call the optimized interface routines.
//
//  OPTION: serial, parallel1, parallel2 
//    serial : solve on both grids simultaneously in serial
//    parallel1 : solve on grid 1 
//    parallel2 : solve on grid 2
// ===============================================================================================
// ======================= end  assignOptInterface() ====================================


int CgWave::
assignInterfaceBoundaryConditions( int cur, real t, real dt, 
                                                                      bool assignInterfaceValues      /* = true */ ,
                                                                      bool assignInterfaceGhostValues /* = true */,
                                                                      bool assignWaveHoltzSolution    /* = false */ )
// =================================================================================================================
/// \brief Assign the boundary conditions at the interface between two different materials
///
/// \param cur (input) : current solution index, values are assigned on the "next" grid function.
/// \param t (input) : new time
/// \param dt (input) : current time-step
/// \param assignInterfaceValues (input) : if true, assign values on the interface itself to satisfy the
///                jump conditions (this step is usually done as a first stage before assigning ghost values).
/// \param assignInterfaceGhostValues (input) : if true, assign host values next to the interface (this step
///     is usually done as a second stage, after assigning interface values). 
/// \param assignWaveHoltzSolution (input) : if true assign the interfacee equations to the current WaveHoltz iterate
// ===================================================================================================================
{
    const int & gridHasMaterialInterfaces = dbase.get<int>("gridHasMaterialInterfaces");

    if( !gridHasMaterialInterfaces ) 
        return 0;

    assert( cg.numberOfDomains()> 1 ); // sanity check

    real time0=getCPU();
    const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored"); 
    const int prev= (cur-1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;
    const int next= (cur+1+numberOfTimeLevelsStored) % numberOfTimeLevelsStored;

    realCompositeGridFunction *& ucg = dbase.get<realCompositeGridFunction*>("ucg");

    realCompositeGridFunction & u  = ucg[next];
    realCompositeGridFunction & un = ucg[cur ];
    realCompositeGridFunction & um = ucg[prev];

  // int assignInterfaceValues=1;
  // int assignInterfaceGhostValues=1;

    const int & myid = dbase.get<int>("myid");
    const int & np = dbase.get<int>("np");

    const int & orderOfAccuracy                 = dbase.get<int>("orderOfAccuracy");
    int & addForcing                            = dbase.get<int>("addForcing");
    ForcingOptionEnum & forcingOption           = dbase.get<ForcingOptionEnum>("forcingOption");  
    const DispersionModelEnum & dispersionModel = dbase.get<DispersionModelEnum>("dispersionModel");    
    const int & upwind                          = dbase.get<int>("upwind");

    const bool useUpwindDissipation             = upwind!=0;
    const int & orderOfExtrapolation = dbase.get<int>("orderOfExtrapolation");

    BoundaryConditionParameters bcParams;  

    const int & debug  = dbase.get<int>("debug");
    FILE *& debugFile  = dbase.get<FILE*>("debugFile");
    FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");

    std::vector<InterfaceInfo> & interfaceInfo = dbase.get< std::vector<InterfaceInfo> >("interfaceInfo");


    if( debug & 4 )
        fprintf(pDebugFile," **** assignInterfaceBoundaryConditions: START t=%8.2e\n",t);


    const int numberOfDimensions = cg.numberOfDimensions();
    const int numberOfComponentGrids = cg.numberOfComponentGrids();

    const RealArray & rho             = dbase.get<RealArray>("rho");   // density
    const RealArray & kappa           = dbase.get<RealArray>("kappa"); // bulk modulus
    const RealArray & cd              = dbase.get<RealArray>("cd");    // speed of sound in the domain  

  // --- Discrete interface conditions: the interior scheme gives the same interface values on both sides at the next time-step.
  //     See the section on discrete (implicit-style) interface conditions for explicit time-stepping in cgWave.pdf  *new* Dec 11, 2026
    const int & interfaceConditionsOption = dbase.get<int>("interfaceConditionsOption");
    if( interfaceConditionsOption!=0 )
    {
        const int & orderOfAccuracyInTime = dbase.get<int>("orderOfAccuracyInTime");
        const int orderInTime = orderOfAccuracyInTime==-1 ? orderOfAccuracy : orderOfAccuracyInTime;
        aString reason="";
        if( interfaceConditionsOption!=1 )       reason="this value (it should be 0 or 1)";
        else if( orderOfAccuracy!=2 && orderOfAccuracy!=4 ) reason="this orderOfAccuracy (it should be 2 or 4)";
        else if( orderInTime!=2 )                reason="orderInTime!=2";
        else if( forcingOption==userForcing )    reason="user defined forcing";
        if( reason!="" )
        {
            printF("CgWave::assignInterfaceBoundaryConditions:ERROR: interfaceConditionsOption=%d is not available for %s.\n",
                          interfaceConditionsOption,(const char*)reason);
            OV_ABORT("ERROR");
        }
        #ifdef USE_PPP
            OV_ABORT("assignInterfaceBoundaryConditions: interfaceConditionsOption=1 : finish me for parallel");
        #endif
    }

    Index Iv[3], &I1=Iv[0], &I2=Iv[1], &I3=Iv[2];
    Index Jv[3], &J1=Jv[0], &J2=Jv[1], &J3=Jv[2];

    bool interpolateThisDomain=false;  // set to true if we need to interpolate again after setting the interface values

  //  ----------------------------------------------------------------------------
  //  ------------------------- loop over interfaces -----------------------------
  //  ----------------------------------------------------------------------------
    for( int inter=0; inter < interfaceInfo.size(); inter++ )
    {
        InterfaceInfo & interface = interfaceInfo[inter]; 

    // printF("**** assignInterfaceBoundaryConditions: inter=%d, initialized=%d ****\n",inter,(int)interface.initialized);    

        const int grid1=interface.grid1, side1=interface.side1, dir1=interface.dir1;
        const int grid2=interface.grid2, side2=interface.side2, dir2=interface.dir2;

        const int domain1 = cg.domainNumber(grid1);
        const int domain2 = cg.domainNumber(grid2);
        
        MappedGrid & mg1 = cg[grid1];
        const IntegerArray & bc1 = mg1.boundaryCondition();
        const IntegerArray & share1 = mg1.sharedBoundaryFlag();

        MappedGrid & mg2 = cg[grid2];
        const IntegerArray & bc2 = mg2.boundaryCondition();
        const IntegerArray & share2 = mg2.sharedBoundaryFlag();

        realArray & u1 = u[grid1];
        realArray & u2 = u[grid2];

        OV_GET_SERIAL_ARRAY(Real,u1,u1Local);    
        OV_GET_SERIAL_ARRAY(Real,u2,u2Local);    

        realArray & u1n = un[grid1];
        realArray & u2n = un[grid2];
        OV_GET_SERIAL_ARRAY(Real,u1n,u1nLocal);    
        OV_GET_SERIAL_ARRAY(Real,u2n,u2nLocal);        

    // solution at the previous time (used for the damping terms in the interface conditions) *new* Dec 10, 2026
        realArray & u1m = um[grid1];
        realArray & u2m = um[grid2];
        OV_GET_SERIAL_ARRAY(Real,u1m,u1mLocal);    
        OV_GET_SERIAL_ARRAY(Real,u2m,u2mLocal);        

    // ---- assign ghost values using the interface conditions ----
    //   [ c^2 Lap(u) ] = 0 
    //   [ kappa u.n ] = 0 
        const Real rho1   =   rho(domain1);
        const Real kappa1 = kappa(domain1);
        const Real c1     =    cd(domain1);

        const Real rho2   =   rho(domain2);
        const Real kappa2 = kappa(domain2);    
        const Real c2     =    cd(domain2);

    // ---- The interface conditions include the jump [betaw]*u_I and, at second-order, [d]*u_t,I (interfaceWave.bf90).
    //      At fourth-order the terms for a jump in the damping d are not included: the terms that were tried were unstable (see
    //      the section "Interface conditions for non-dispersive materials with damping and the linear term" in cgWave.pdf).
    //      With twilight-zone the fourth-order conditions without these terms are satisfied by the exact solution.
    //      *new* Dec 10, 2026
        if( orderOfAccuracy>2 && interfaceConditionsOption==0 && forcingOption!=twilightZoneForcing )
        {
            const RealArray & dampd = dbase.get<RealArray>("dampd");
            if( dampd(domain1)!=dampd(domain2) )
            {
                printF("CgWave::assignInterfaceBoundaryConditions:ERROR: damp jumps across the interface between\n"
                              "  domain %d (damp=%g) and domain %d (damp=%g).\n"
                              "  The compatibility interface conditions for a jump in damp are only implemented for orderOfAccuracy=2 (not %d).\n"
                              "  Use orderInTime=2 with interface conditions option 1 (discrete conditions), orderOfAccuracy=2 or the same value of damp in both domains.\n",
                              domain1,dampd(domain1),domain2,dampd(domain2),orderOfAccuracy);
                OV_ABORT("ERROR");
            }
        }

        if( debug & 4 )
            printF("Assign interface values for (grid1,side1,dir1,c1,kappa1)=(%d,%d,%d,%9.3e,%9.3e) and (grid2,side2,dir2,c2,kappa2)=(%d,%d,%d,%9.3e,%9.3e)\n",
                        grid1,side1,dir1,c1,kappa1, grid2,side2,dir2,c2,kappa2 );


        const int numParallelGhost = u1.getGhostBoundaryWidth(0);

        IntegerArray bc1Local(2,3), bc2Local(2,3);

        const int internalGhostBC=-9876; // set bc at internal parallel ghost to this value 
          
        ParallelGridUtility::getLocalBoundaryConditions( u[grid1],bc1Local,internalGhostBC );
        ParallelGridUtility::getLocalBoundaryConditions( u[grid2],bc2Local,internalGhostBC  );
    // ::display(bc1Local,"bc1Local");
    // ::display(bc2Local,"bc2Local");


        int extra=0; // orderOfAccuracy/2;
        getBoundaryIndex(mg1.gridIndexRange(),side1,dir1,I1,I2,I3,extra);
        getBoundaryIndex(mg2.gridIndexRange(),side2,dir2,J1,J2,J3,extra);

    // int includeGhost=0; 
    // bool ok;
    // ok = ParallelUtility::getLocalArrayBounds(u1,u1Local,I1,I2,I3,includeGhost);  
    // ok = ParallelUtility::getLocalArrayBounds(u2,u2Local,J1,J2,J3,includeGhost);        
    
    // --- check if there are interpolation points on the interface ----

        for( int dir=1; dir<mg1.numberOfDimensions(); dir++ )
        {
            int dir1p = (dir1+dir) % mg1.numberOfDimensions();
            int dir2p = (dir2+dir) % mg2.numberOfDimensions();
            if( Iv[dir1p].getLength()!=Jv[dir2p].getLength() )
            {
                printF("CgWave::applyInterfaceBC:ERROR: The number of grid points on the two interfaces do not match\n"
                              " (grid1,side1,dir1,bc1)=(%i,%i,%i,%i) Iv=[%i,%i][%i,%i][%i,%i]\n"
                              " (grid2,side2,dir2,bc2)=(%i,%i,%i,%i) Jv=[%i,%i][%i,%i][%i,%i]\n",
                              grid1,side1,dir1,mg1.boundaryCondition(side1,dir1),
                              I1.getBase(),I1.getBound(),I2.getBase(),I2.getBound(),I3.getBase(),I3.getBound(),  
                              grid2,side2,dir2,mg2.boundaryCondition(side2,dir2),
                              J1.getBase(),J1.getBound(),J2.getBase(),J2.getBound(),J3.getBase(),J3.getBound());
                printF("grid names are %s and %s\n",(const char*)mg1.getName(),(const char*)mg2.getName());
                OV_ABORT("error"); // this prints the file and line number and calls Overture::abort. 
            }

      // We need to interpolate the grid function if an interface has interpolation points on it:
            if( bc1(0,dir1p)==0 || bc1(1,dir1p)==0 )
            {
                interpolateThisDomain=true;
            }
            if( bc2(0,dir2p)==0 || bc2(1,dir2p)==0 )
            {
                interpolateThisDomain=true;
            }
        } // end for dir 
    

        intArray & mask1 = mg1.mask();
        intArray & mask2 = mg2.mask();
        OV_GET_SERIAL_ARRAY(int,mask1,mask1Local);
        OV_GET_SERIAL_ARRAY(int,mask2,mask2Local);

        bool isRectangular1= mg1.isRectangular();
        real dx1[3]={0.,0.,0.}; //
        if( isRectangular1 )
            mg1.getDeltaX(dx1);

        bool isRectangular2= mg2.isRectangular();
        real dx2[3]={0.,0.,0.}; //
        if( isRectangular2 )
            mg2.getDeltaX(dx2);

    // printF("\n >>> assignInterface: isRectangular1=%d, isRectangular2=%d\n",(int)isRectangular1,(int)isRectangular2);


/* ----- 
        if( orderOfAccuracy >=4 && useNewInterfaceRoutines )
        { 

            if( numberOfDimensions==3 && interfaceEquationsOption==0 && ( !isRectangular1 || !isRectangular2) )
            {
                printF("--MX--assignInterface:WARNING: interfaceEquationsOption=0 is NOT recommended"
                              " for order=4 in 3D (curvilinear)!! Use new routines: interfaceEquationsOption=1.\n");
                if( numberOfIterationsForInterfaceBC !=1 ) 
                {
                    printF("--MX--assignInterface: ERROR numberOfIterationsForInterfaceBC=%i should be 1"
                                  " for interfaceEquationsOption=0 (3D, order=4)\n",numberOfIterationsForInterfaceBC);
                    printf("This is a fatal error to make sure that you really wanted to use interfaceEquationsOption=0 \n");
                    OV_ABORT("error");
                }
                
            }

      // WARNING: Do not use the fourth-order rectangular grid interface conditions in interface3d.bf 
      //   since these require iterations which have not been implemented

            bool useFourthOrderRectangular = true;  // *wdh* Jan 18, 2021 -- this version now (being) implemented 
            
            if( !useFourthOrderRectangular )
            {
                if(  (isRectangular1 && isRectangular2) && t<= 1.5*dt  )
                {
          // printF("--MX-- assignInterfaceBC: INFO - using curvilinear version since iterations are required.\n");
                    printF("--MX-- assignInterfaceBC: INFO - grids are rectangular but using curvilinear interface version ...\n"
                                  "      ... for 4th-order since latest version not implemented for rectangular grids.\n");
                }
            
                isRectangular1=false;
                isRectangular2=false;
            }
            

        }
        ---- */


    // Nov 5, 2026: TURN OFF THIS CHECK -- we can now do order=4 rectangular in 3D
        if( false && numberOfDimensions==3 && (isRectangular1 || isRectangular2) )
        {
            if( t<= 1.5*dt  )
                printf("CgWave:assignInterfaceBCs: WARNING: 3D rectangular grids not implemented. Use curvilinear version instead\n");

            isRectangular1=false;
            isRectangular2=false;
            
        }


        if( !isRectangular1 )
        {
            mg1.update(MappedGrid::THEinverseVertexDerivative);
            mg2.update(MappedGrid::THEinverseVertexDerivative);
        }
                                    
        assert(isRectangular1==isRectangular2);

    // printF("\n &&& assignInterface: isRectangular1=%d, isRectangular2=%d\n",(int)isRectangular1,(int)isRectangular2);

        real tempValue;
        real *p1ptr = &tempValue;  // set default when not used
        real *p2ptr = &tempValue;  // set default when not used

        real *p1nptr = &tempValue;  // set default when not used
        real *p2nptr = &tempValue;  // set default when not used

        real *p1mptr = &tempValue;  // set default when not used
        real *p2mptr = &tempValue;  // set default when not used

  
        const bool centerNeeded = forcingOption==twilightZoneForcing;  // we need the grid points 


    // For dispersion materials, look up arrays of polarization vectors
    // The number of Pv vectors may be different on either side
        int numberOfPolarizationVectors1=0;
        int numberOfPolarizationVectors2=0; 

        if( dispersionModel!=noDispersion )
        {
      // --- Lookup info for the dispersion model ---
            const DispersiveMaterialParameters & dmp1 = getDispersiveMaterialParameters(grid1);
            numberOfPolarizationVectors1 = dmp1.numberOfPolarizationVectors; 

            const DispersiveMaterialParameters & dmp2 = getDispersiveMaterialParameters(grid2);
            numberOfPolarizationVectors2 = dmp2.numberOfPolarizationVectors; 

            const bool isDispersive = dmp1.isDispersiveMaterial() || dmp2.isDispersiveMaterial();
            if(  isDispersive && dispersionModel==noDispersion )
            {
        // Sanity check 
                printF("CgWave::assignInterfaceBC:ERROR: Some materials are dispersive but dispersionModel==noDispersion\n"
                              "  Something is wrong here\n");
                OV_ABORT("ERROR");
            }


            if( numberOfPolarizationVectors1>0 )
            {
                realMappedGridFunction & p1 = getDispersionModelMappedGridFunction( grid1,next );
                OV_GET_SERIAL_ARRAY(real,p1,p1Local);
                p1ptr=p1Local.getDataPointer();

                realMappedGridFunction & p1n = getDispersionModelMappedGridFunction( grid1,cur );
                OV_GET_SERIAL_ARRAY(real,p1n,p1nLocal);
                p1nptr=p1nLocal.getDataPointer();

                realMappedGridFunction & p1m = getDispersionModelMappedGridFunction( grid1,prev );
                OV_GET_SERIAL_ARRAY(real,p1m,p1mLocal);
                p1mptr=p1mLocal.getDataPointer();
            }
            if( numberOfPolarizationVectors2>0 )
            {
                realMappedGridFunction & p2 = getDispersionModelMappedGridFunction( grid2,next );
                OV_GET_SERIAL_ARRAY(real,p2,p2Local);
                p2ptr=p2Local.getDataPointer();

                realMappedGridFunction & p2n = getDispersionModelMappedGridFunction( grid2,cur );
                OV_GET_SERIAL_ARRAY(real,p2n,p2nLocal);
                p2nptr=p2nLocal.getDataPointer();

                realMappedGridFunction & p2m = getDispersionModelMappedGridFunction( grid2,prev );
                OV_GET_SERIAL_ARRAY(real,p2m,p2mLocal);
                p2mptr=p2mLocal.getDataPointer();
            }

        }

        realArray & p1  = numberOfPolarizationVectors1>0 ? getDispersionModelMappedGridFunction( grid1,next ) : u1;
        realArray & p1n = numberOfPolarizationVectors1>0 ? getDispersionModelMappedGridFunction( grid1,cur  ) : u1n;
        
        realArray & p2  = numberOfPolarizationVectors2>0 ? getDispersionModelMappedGridFunction( grid2,next ) : u2;
        realArray & p2n = numberOfPolarizationVectors2>0 ? getDispersionModelMappedGridFunction( grid2,cur  ) : u2n;
        

    // --- Get pointers to arrays for the nonlinear model ----
        real *q1ptr = &tempValue;   // set default when not used
        real *q2ptr = &tempValue;   // set default when not used

        real *q1nptr = &tempValue;  // set default when not used
        real *q2nptr = &tempValue;  // set default when not used

        real *q1mptr = &tempValue;  // set default when not used
        real *q2mptr = &tempValue;  // set default when not used

    // if( dmp1.isNonlinearMaterial() )
    // {
    //   realMappedGridFunction & q1 = getNonlinearModelMappedGridFunction( grid1,next );
    //   OV_GET_SERIAL_ARRAY(real,q1,q1Local);
    //   q1ptr=q1Local.getDataPointer();

    //   realMappedGridFunction & q1n = getNonlinearModelMappedGridFunction( grid1,current );
    //   OV_GET_SERIAL_ARRAY(real,q1n,q1nLocal);
    //   q1nptr=q1nLocal.getDataPointer();

    //   realMappedGridFunction & q1m = getNonlinearModelMappedGridFunction( grid1,prev );
    //   OV_GET_SERIAL_ARRAY(real,q1m,q1mLocal);
    //   q1mptr=q1mLocal.getDataPointer();
    // }
    // if( dmp2.isNonlinearMaterial() )
    // {
    //   realMappedGridFunction & q2 = getNonlinearModelMappedGridFunction( grid2,next );
    //   OV_GET_SERIAL_ARRAY(real,q2,q2Local);
    //   q2ptr=q2Local.getDataPointer();

    //   realMappedGridFunction & q2n = getNonlinearModelMappedGridFunction( grid2,current );
    //   OV_GET_SERIAL_ARRAY(real,q2n,q2nLocal);
    //   q2nptr=q2nLocal.getDataPointer();

    //   realMappedGridFunction & q2m = getNonlinearModelMappedGridFunction( grid2,prev );
    //   OV_GET_SERIAL_ARRAY(real,q2m,q2mLocal);
    //   q2mptr=q2mLocal.getDataPointer();
    // }

    // -- these are not used: clean this up 
        realArray & q1  = u1;
        realArray & q1n = u1n;
        realArray & q2  = u2;
        realArray & q2n = u2n;

    // ----------- PARALLEL COPY ---------
    //  Determine the local arrays that hold in the interface values.
    //  In parallel we build new local arrays with a copy of the values from the
    //  other side. 
    // bool ok1=true, ok2=true;
    // getLocalInterfaceArraysMacro();

    // if( debug & 4 ) 
    // {
    //   ::display(u1Local,sPrintF("u1Local before assignOptInterface grid1=%i, t=%8.2e",grid1,t),pDebugFile,"%9.2e ");
    //   ::display(u2Local,sPrintF("u2Local before assignOptInterface grid2=%i, t=%8.2e",grid2,t),pDebugFile,"%9.2e ");
    // }
    // if( debug & 4 )
    // {
    //   checkParallel.checkDiff(u1Local,sPrintF("u1Local before assignOptInterface grid1=%i, t=%8.2e",grid1,t),pDebugFile);
    //   checkParallel.checkDiff(u2Local,sPrintF("u2Local before assignOptInterface grid2=%i, t=%8.2e",grid2,t),pDebugFile);
    // }

      


        int n1a=I1.getBase(),n1b=I1.getBound(),
                n2a=I2.getBase(),n2b=I2.getBound(),
                n3a=I3.getBase(),n3b=I3.getBound();


        int m1a=J1.getBase(),m1b=J1.getBound(),
                m2a=J2.getBase(),m2b=J2.getBound(),
                m3a=J3.getBase(),m3b=J3.getBound();

    // printF("*** [n1a,n1b]=[%d,%d] [n2a,n2b]=[%d,%d]\n",n1a,n1b,n2a,n2b);
    // printF("*** [m1a,m1b]=[%d,%d] [m2a,m2b]=[%d,%d]\n",m1a,m1b,m2a,m2b);

        real temp;
        real *ptemp=&temp;

        int gridType = isRectangular1 ? 0 : 1;
        
        int useForcing = forcingOption==twilightZoneForcing;
        int useWhereMask=true;
        int parallel=0;
        #ifdef USE_PPP
            parallel=1;
        #endif

        real *u1p=u1Local.getDataPointer();
        real *u1np=u1nLocal.getDataPointer();
        real *u1mp=u1mLocal.getDataPointer();  // *fixed* Dec 10, 2026 (was u1np)
        real *prsxy1=isRectangular1 ? ptemp : mg1.inverseVertexDerivative().getLocalArray().getDataPointer();
        real *pxy1= centerNeeded ? mg1.center().getLocalArray().getDataPointer() : ptemp; 
        int *mask1p=mask1Local.getDataPointer();

        real *u2p=u2Local.getDataPointer();
        real *u2np=u2nLocal.getDataPointer();
        real *u2mp=u2mLocal.getDataPointer();  // *fixed* Dec 10, 2026 (was u1np)
        real *prsxy2=isRectangular2 ? ptemp : mg2.inverseVertexDerivative().getLocalArray().getDataPointer();
        real *pxy2= centerNeeded ? mg2.center().getLocalArray().getDataPointer() : ptemp; 
        int *mask2p=mask2Local.getDataPointer();

        #ifdef USE_PPP
     // pointers to copies of the interface geometry and mask data 
          int *pmask1b = interface.pmask1->getDataPointer();
          int *pmask2b = interface.pmask2->getDataPointer();
        
          real *prsxy1b = isRectangular1 ? ptemp : interface.prsxy1->getDataPointer();
          real *prsxy2b = isRectangular2 ? ptemp : interface.prsxy2->getDataPointer();
          
          real *pxy1b = !centerNeeded ? ptemp : interface.pxy1->getDataPointer();
          real *pxy2b = !centerNeeded ? ptemp : interface.pxy2->getDataPointer();
        #endif


     // We need some temp space for jacobi updates
    // const int & useJacobiInterfaceUpdate = dbase.get<int>("useJacobiInterfaceUpdate");

        bool useJacobiUpdate=false;
        if( orderOfAccuracy==4 )
        {
      // use the Jacobi update for 4th order which uses a 2nd-order predictor
            useJacobiUpdate = true;
        }
        RealArray v1,v2, v1b, v2b;
        real *v1p =u1p, *v2p =u2p; // default when not used
        real *v1bp=u1p, *v2bp=u2p; // default when not used
        if( useJacobiUpdate )
        {
      // --- allocate temp-space for Jacobi update -----

      // Do this for now -- we can optimize ----

            v1.redim(u1Local);         v2.redim(u2Local);
            v1p=v1.getDataPointer();   v2p=v2.getDataPointer();
      // Fix for parallel -- use u1Copy, u2Copy
            #ifdef USE_PPP
                v1b.redim(u1CopyLocal);         v2b.redim(u2CopyLocal);
                v1bp=v1b.getDataPointer();      v2bp=v2b.getDataPointer();
            #endif
        }


    // --- Discrete interface conditions: evaluate the forcing on the interface at the new time t. This is saved in component 1 of v1 and v2.
    //     The forcing is only needed if the damping jumps or the forcing jumps (or for GDM). Twilight-zone forcing is evaluated in interfaceWave.
    //     The Helmholtz forcing in domain k is f_k = -SUM f(x,freq)*cos(omega(freq)*t)  (see advWave.bf90)   *new* Dec 11, 2026
        int useInterfaceForcing=0;
    // GDM interfaces always use the discrete conditions (second order, and fourth order with orderInTime=2), so they need the forcing too
        const bool gdmInterface = numberOfPolarizationVectors1>0 || numberOfPolarizationVectors2>0;
        if( (interfaceConditionsOption==1 || gdmInterface) && assignInterfaceGhostValues && addForcing && forcingOption==helmholtzForcing )
        {
            useInterfaceForcing=1;
            realCompositeGridFunction & f    = dbase.get<realCompositeGridFunction>("f");
            const int & numberOfFrequencies  = dbase.get<int>("numberOfFrequencies");
            const RealArray & frequencyArray = dbase.get<RealArray>("frequencyArray");
            OV_GET_SERIAL_ARRAY(Real,f[grid1],f1Local);
            OV_GET_SERIAL_ARRAY(Real,f[grid2],f2Local);

            v1.redim(u1Local.dimension(0),u1Local.dimension(1),u1Local.dimension(2),2);
            v2.redim(u2Local.dimension(0),u2Local.dimension(1),u2Local.dimension(2),2);
            v1p=v1.getDataPointer();
            v2p=v2.getDataPointer();
            v1(I1,I2,I3,1)=0.;
            v2(J1,J2,J3,1)=0.;
            for( int freq=0; freq<numberOfFrequencies; freq++ )
            {
                const Real coswt = cos(frequencyArray(freq)*t);
                v1(I1,I2,I3,1) -= coswt*f1Local(I1,I2,I3,freq);
                v2(J1,J2,J3,1) -= coswt*f2Local(J1,J2,J3,freq);
            }
        }

    // if( debug & 16 )
    //   printF("\n &&& assignInterface: call assignOptInterface &&&\n\n");

        int ierr=0;
        int orderOfExtrapolation=orderOfAccuracy+1; 

        #ifdef USE_PPP
            assert( dir1==dir2 );
      // In parallel we solve the equations in serial on both sides of the interface
            if( ok1 )
            {
                orderOfExtrapolation=extrapolationWidth1+1;
         //   printF("**** assignInterface: assign optInterface option=parallel1...\n");
          // printF("**** assignInterface: assign opt params option=parallel1 interface.initialized=%d...\n",(int)interface.initialized);
          // Each grid may or may not have dispersion model: 
                    const DispersionModelEnum dispersionModel1 = numberOfPolarizationVectors1>0 ? dispersionModel : noDispersion;
                    const DispersionModelEnum dispersionModel2 = numberOfPolarizationVectors2>0 ? dispersionModel : noDispersion;
          // int dispersionModel1=0;
          // int dispersionModel2=0;
          //wdh const int nonlinearModel1 = dmp1.getNonlinearModel();
          //wdh const int nonlinearModel2 = dmp2.getNonlinearModel();
                    int interfaceEquationsOption=1;
                    int useImpedanceInterfaceProjection=1;
          // discrete interface conditions, order=4, curvilinear: number of Jacobi iterations after the predictor step  *new* Dec 11, 2026
                    const int & interfaceIterations = dbase.get<int>("interfaceIterations");
                    int numberOfIterationsForInterfaceBC = interfaceConditionsOption==1 ? interfaceIterations : 1;
                    int materialInterfaceOption=1;
                    int pxc=1;                              // offset for polarization components in the TZ solution
                    int knownSolutionOption=0;
                    int bcOrderOfAccuracy = orderOfAccuracy;
                    const int & interfaceFirstStep = dbase.get<int>("interfaceFirstStep");
          // GDM interfaces with orderOfAccuracy=4 and orderInTime=2 always use the discrete conditions (there are no compatibility conditions
          // for this case); otherwise use the option given  *new* Dec 11, 2026
                    const int & orderOfAccuracyInTimeIC = dbase.get<int>("orderOfAccuracyInTime");
                    const int orderInTimeIC = orderOfAccuracyInTimeIC==-1 ? orderOfAccuracy : orderOfAccuracyInTimeIC;
                    const int interfaceConditionsOptionThis =
                          ( (dispersionModel1!=noDispersion || dispersionModel2!=noDispersion) && orderOfAccuracy==4 && orderInTimeIC==2 ) ? 1 :
                                dbase.get<int>("interfaceConditionsOption");
                    int ipar[]={ //
                        side1, dir1, grid1,         // keep side1,dir1 since we don't reverse the points.
                            n1a,n1b,n2a,n2b,n3a,n3b,
                        side2, dir2, grid2,         //  keep side2,dir2 since we don't reverse the points.
                            n1a,n1b,n2a,n2b,n3a,n3b,  // use grid1 dimensions for grid2 when we solve on grid1
                        gridType,                       // ipar[18] 
                        bcOrderOfAccuracy,
                        orderOfExtrapolation,
                        useForcing,          
                        useWhereMask,       
                        debug,
                        numberOfIterationsForInterfaceBC,
                        materialInterfaceOption,
                        (int)interface.initialized,
                        myid,
                        parallel,
                        (int)forcingOption,
                        interfaceEquationsOption,
                        (int)assignInterfaceValues,
                        (int)assignInterfaceGhostValues,
                        dispersionModel1,                // ipar[33]
                        dispersionModel2,                // ipar[34]
                        pxc,                             // ipar[35]
                        knownSolutionOption,             // ipar[36]
                        numParallelGhost,                // ipar[37]
                        internalGhostBC,                 // ipar[38]
                        useInterfaceForcing,             // ipar[39] : 1 = v1,v2 (component 1) hold the forcing on the interface *new* Dec 11, 2026
                        useJacobiUpdate,                 // ipar[40]
                        interfaceFirstStep,              // ipar[41] : 1 = first time-step (um holds u_t, not u(t-dt)) *new* Dec 10, 2026
                        interfaceConditionsOptionThis,   // ipar[42] : 0 = compatibility conditions, 1=discrete conditions *new* Dec 11, 2026
                        0                                // ipar[43] : return value numberOfIterations (*fixed* Dec 10, 2026: was out of bounds)
                    };
        //wdh const real & rtolForInterfaceIterations = dbase.get<real>("rtolForInterfaceIterations");
        //wdh const real & atolForInterfaceIterations = dbase.get<real>("atolForInterfaceIterations");
                    Real rtolForInterfaceIterations=1e-5;
                    Real atolForInterfaceIterations=1e-5;
                    Real omegaForInterfaceIteration=1;
                    OGFunction *tz = dbase.get<OGFunction*>("tz");
                    const RealArray & betawOpt = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
                    Real rpar[]={ //
                    dx1[0],
                    dx1[1],
                    dx1[2],
                    mg1.gridSpacing(0),
                    mg1.gridSpacing(1),
                    mg1.gridSpacing(2),
                    dx2[0],
                    dx2[1],
                    dx2[2],
                    mg2.gridSpacing(0),
                    mg2.gridSpacing(1),
                    mg2.gridSpacing(2),
                    t,    
                    (real &)tz,  // twilight zone pointer
                    dt,    
                        rho(domain1),
                    kappa(domain1),   
                          cd(domain1),    
                        rho(domain2),  
                    kappa(domain2),   
                          cd(domain2),
                    omegaForInterfaceIteration,
                    0., // return value averageInterfaceConvergenceRate
                    0.,  // return value maxFinalResidual
                    rtolForInterfaceIterations,
                    atolForInterfaceIterations,
                    betawOpt(cg.domainNumber(grid1)),  // rpar[26] : betaw1, linear term  *new* Dec 10, 2026
                    betawOpt(cg.domainNumber(grid2)),  // rpar[27] : betaw2
                    getDampingCoefficient(cg.domainNumber(grid1)),  // rpar[28] : damp1, damping  *new* Dec 10, 2026
                    getDampingCoefficient(cg.domainNumber(grid2))   // rpar[29] : damp2
                };
        // work space: 
                real *rwk=interface.rwk;
                int *iwk=interface.iwk;
                assert( rwk!=NULL && iwk!=NULL );
                const int ndf = max(interface.ndf1,interface.ndf2); 
        // assign pointers into the work spaces
                int pa2=0,pa4=0,pa8=0, pipvt2=0,pipvt4=0,pipvt8=0;
                if( bcOrderOfAccuracy==2 )
                {
                    if( !( mg1.numberOfDimensions()==3 ) )  // new 3D doesn't use work-space yet
                    {
                        pa2=0; 
                        pa4=pa2 + 2*2*2*ndf;
                        pa8=0;  // not used
                        pipvt2=0;
                        pipvt4=pipvt2 + 2*ndf; 
                        pipvt8=0;
                    }
                }
                else if( bcOrderOfAccuracy==4 )
                {
                    pa2=0; // not used
                    pa4=0;
                    pa8=pa4+4*4*2*ndf;
                    pipvt2=0;
                    pipvt4=0;
                    pipvt8=pipvt4+4*ndf;
                }
          // Call fortran interface routines
                    interfaceWave( mg1.numberOfDimensions(), 
                                // --- serial case ---
                                                                u1Local.getBase(0),u1Local.getBound(0),
                                                                u1Local.getBase(1),u1Local.getBound(1),
                                                                u1Local.getBase(2),u1Local.getBound(2),
                                                                mg1.gridIndexRange(0,0), 
                                                                *u1p, *u1np, *u1mp, *v1p,
                                                                *mask1p,*prsxy1, *pxy1, 
                                                                *p1ptr,*p1nptr,*p1mptr,  
                                                                *q1ptr,*q1nptr,*q1mptr,   
                                                                bc1Local(0,0), 
                                                                u2CopyLocal.getBase(0),u2CopyLocal.getBound(0),
                                                                u2CopyLocal.getBase(1),u2CopyLocal.getBound(1),
                                                                u2CopyLocal.getBase(2),u2CopyLocal.getBound(2),
                                // note: use grid1 mesh data here ASSUMES GRIDS MATCH *FIX ME*
                                // mg1.gridIndexRange(0,0), *u2CopyLocal.getDataPointer(), *mask1p,*prsxy1, *pxy1, bc1Local(0,0),
                                // fixed version: but note bc1Local 
                                                                mg1.gridIndexRange(0,0), 
                                                                *u2CopyLocal.getDataPointer(),
                                // *u2np,
                                                                *u2nCopyLocal.getDataPointer(),
                                                                *u2mp, *v2bp,
                                                                *pmask2b,*prsxy2b,*pxy2b, 
                                // *p2ptr,*p2nptr,
                                                                *p2CopyLocal.getDataPointer(), *p2nCopyLocal.getDataPointer(), *p2mptr, 
                                                                *q2CopyLocal.getDataPointer(), *q2nCopyLocal.getDataPointer(), *q2mptr, 
                                                                bc1Local(0,0),
                                                            ipar[0], rpar[0], 
                                                            rwk[pa2],rwk[pa4],rwk[pa8], iwk[pipvt2],iwk[pipvt4],iwk[pipvt8],
                                                            ierr );
        // // sosup solves for E and E.t so we need to divide some counts by 2: 
        // const real numSolvesPerStep = method==sosup ? 2. : 1.;
        // interface.totalInterfaceIterations+=ipar[43]/numSolvesPerStep; // counts total number of interface iterations
        // interface.averageInterfaceConvergenceRate+=rpar[22]/numSolvesPerStep;
        // interface.maxFinalResidual=max(rpar[23],interface.maxFinalResidual);
        // interface.averageFinalResidual+=rpar[23]/numSolvesPerStep;  // keeps sums of residuals 
                if( debug & 16 )
                    ::display(u1Local,sPrintF("u1Local after assignOptInterface t=%8.2e",t),pDebugFile,"%5.2f ");
            }
            if( ok2 )
            {
                orderOfExtrapolation=extrapolationWidth2+1;
         //   printF("**** assignInterface: assign optInterface option=parallel2...\n");
          // printF("**** assignInterface: assign opt params option=parallel2 interface.initialized=%d...\n",(int)interface.initialized);
          // Each grid may or may not have dispersion model: 
                    const DispersionModelEnum dispersionModel1 = numberOfPolarizationVectors1>0 ? dispersionModel : noDispersion;
                    const DispersionModelEnum dispersionModel2 = numberOfPolarizationVectors2>0 ? dispersionModel : noDispersion;
          // int dispersionModel1=0;
          // int dispersionModel2=0;
          //wdh const int nonlinearModel1 = dmp1.getNonlinearModel();
          //wdh const int nonlinearModel2 = dmp2.getNonlinearModel();
                    int interfaceEquationsOption=1;
                    int useImpedanceInterfaceProjection=1;
          // discrete interface conditions, order=4, curvilinear: number of Jacobi iterations after the predictor step  *new* Dec 11, 2026
                    const int & interfaceIterations = dbase.get<int>("interfaceIterations");
                    int numberOfIterationsForInterfaceBC = interfaceConditionsOption==1 ? interfaceIterations : 1;
                    int materialInterfaceOption=1;
                    int pxc=1;                              // offset for polarization components in the TZ solution
                    int knownSolutionOption=0;
                    int bcOrderOfAccuracy = orderOfAccuracy;
                    const int & interfaceFirstStep = dbase.get<int>("interfaceFirstStep");
          // GDM interfaces with orderOfAccuracy=4 and orderInTime=2 always use the discrete conditions (there are no compatibility conditions
          // for this case); otherwise use the option given  *new* Dec 11, 2026
                    const int & orderOfAccuracyInTimeIC = dbase.get<int>("orderOfAccuracyInTime");
                    const int orderInTimeIC = orderOfAccuracyInTimeIC==-1 ? orderOfAccuracy : orderOfAccuracyInTimeIC;
                    const int interfaceConditionsOptionThis =
                          ( (dispersionModel1!=noDispersion || dispersionModel2!=noDispersion) && orderOfAccuracy==4 && orderInTimeIC==2 ) ? 1 :
                                dbase.get<int>("interfaceConditionsOption");
                    int ipar[]={ //
                        side1, dir1, grid1,         // keep side1,dir1 since we don't reverse the points.
                            m1a,m1b,m2a,m2b,m3a,m3b,  // use grid2 dimensions for grid1 when we solve on grid2
                        side2, dir2, grid2,         //  keep side2,dir2 since we don't reverse the points.
                            m1a,m1b,m2a,m2b,m3a,m3b,
                        gridType,                       // ipar[18] 
                        bcOrderOfAccuracy,
                        orderOfExtrapolation,
                        useForcing,          
                        useWhereMask,       
                        debug,
                        numberOfIterationsForInterfaceBC,
                        materialInterfaceOption,
                        (int)interface.initialized,
                        myid,
                        parallel,
                        (int)forcingOption,
                        interfaceEquationsOption,
                        (int)assignInterfaceValues,
                        (int)assignInterfaceGhostValues,
                        dispersionModel1,                // ipar[33]
                        dispersionModel2,                // ipar[34]
                        pxc,                             // ipar[35]
                        knownSolutionOption,             // ipar[36]
                        numParallelGhost,                // ipar[37]
                        internalGhostBC,                 // ipar[38]
                        useInterfaceForcing,             // ipar[39] : 1 = v1,v2 (component 1) hold the forcing on the interface *new* Dec 11, 2026
                        useJacobiUpdate,                 // ipar[40]
                        interfaceFirstStep,              // ipar[41] : 1 = first time-step (um holds u_t, not u(t-dt)) *new* Dec 10, 2026
                        interfaceConditionsOptionThis,   // ipar[42] : 0 = compatibility conditions, 1=discrete conditions *new* Dec 11, 2026
                        0                                // ipar[43] : return value numberOfIterations (*fixed* Dec 10, 2026: was out of bounds)
                    };
        //wdh const real & rtolForInterfaceIterations = dbase.get<real>("rtolForInterfaceIterations");
        //wdh const real & atolForInterfaceIterations = dbase.get<real>("atolForInterfaceIterations");
                    Real rtolForInterfaceIterations=1e-5;
                    Real atolForInterfaceIterations=1e-5;
                    Real omegaForInterfaceIteration=1;
                    OGFunction *tz = dbase.get<OGFunction*>("tz");
                    const RealArray & betawOpt = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
                    Real rpar[]={ //
                    dx1[0],
                    dx1[1],
                    dx1[2],
                    mg1.gridSpacing(0),
                    mg1.gridSpacing(1),
                    mg1.gridSpacing(2),
                    dx2[0],
                    dx2[1],
                    dx2[2],
                    mg2.gridSpacing(0),
                    mg2.gridSpacing(1),
                    mg2.gridSpacing(2),
                    t,    
                    (real &)tz,  // twilight zone pointer
                    dt,    
                        rho(domain1),
                    kappa(domain1),   
                          cd(domain1),    
                        rho(domain2),  
                    kappa(domain2),   
                          cd(domain2),
                    omegaForInterfaceIteration,
                    0., // return value averageInterfaceConvergenceRate
                    0.,  // return value maxFinalResidual
                    rtolForInterfaceIterations,
                    atolForInterfaceIterations,
                    betawOpt(cg.domainNumber(grid1)),  // rpar[26] : betaw1, linear term  *new* Dec 10, 2026
                    betawOpt(cg.domainNumber(grid2)),  // rpar[27] : betaw2
                    getDampingCoefficient(cg.domainNumber(grid1)),  // rpar[28] : damp1, damping  *new* Dec 10, 2026
                    getDampingCoefficient(cg.domainNumber(grid2))   // rpar[29] : damp2
                };
        // work space: 
                real *rwk=interface.rwk;
                int *iwk=interface.iwk;
                assert( rwk!=NULL && iwk!=NULL );
                const int ndf = max(interface.ndf1,interface.ndf2); 
        // assign pointers into the work spaces
                int pa2=0,pa4=0,pa8=0, pipvt2=0,pipvt4=0,pipvt8=0;
                if( bcOrderOfAccuracy==2 )
                {
                    if( !( mg1.numberOfDimensions()==3 ) )  // new 3D doesn't use work-space yet
                    {
                        pa2=0; 
                        pa4=pa2 + 2*2*2*ndf;
                        pa8=0;  // not used
                        pipvt2=0;
                        pipvt4=pipvt2 + 2*ndf; 
                        pipvt8=0;
                    }
                }
                else if( bcOrderOfAccuracy==4 )
                {
                    pa2=0; // not used
                    pa4=0;
                    pa8=pa4+4*4*2*ndf;
                    pipvt2=0;
                    pipvt4=0;
                    pipvt8=pipvt4+4*ndf;
                }
          // Call fortran interface routines
                    interfaceWave( mg1.numberOfDimensions(), 
                                                                u1CopyLocal.getBase(0),u1CopyLocal.getBound(0),
                                                                u1CopyLocal.getBase(1),u1CopyLocal.getBound(1),
                                                                u1CopyLocal.getBase(2),u1CopyLocal.getBound(2),
                                // note: use grid2 mesh data here  ASSUMES GRIDS MATCH *FIX ME*
                                // mg2.gridIndexRange(0,0), *u1CopyLocal.getDataPointer(), *mask2p,*prsxy2, *pxy2, bc2Local(0,0),
                                // fixed version: but note bc2Local 
                                                                mg2.gridIndexRange(0,0), 
                                                                *u1CopyLocal.getDataPointer(),   
                                // *u1np,
                                                                *u1nCopyLocal.getDataPointer(),
                                                                *u1mp, *v1bp, 
                                                                *pmask1b,*prsxy1b,*pxy1b, 
                                // *p1ptr,*p1nptr,
                                                                *p1CopyLocal.getDataPointer(), *p1nCopyLocal.getDataPointer(), *p1mptr,   
                                                                *q1CopyLocal.getDataPointer(), *q1nCopyLocal.getDataPointer(), *q1mptr,   
                                                                bc2Local(0,0),
                                // --- serial case ---
                                                                u2Local.getBase(0),u2Local.getBound(0),
                                                                u2Local.getBase(1),u2Local.getBound(1),
                                                                u2Local.getBase(2),u2Local.getBound(2),
                                                                mg2.gridIndexRange(0,0), 
                                                                *u2p, *u2np, *u2mp, *v2p,
                                                                *mask2p,*prsxy2, *pxy2, 
                                                                *p2ptr,*p2nptr,*p2mptr, 
                                                                *q2ptr,*q2nptr,*q2mptr, 
                                                                bc2Local(0,0), 
                                                            ipar[0], rpar[0], 
                                                            rwk[pa2],rwk[pa4],rwk[pa8], iwk[pipvt2],iwk[pipvt4],iwk[pipvt8],
                                                            ierr );
        // // sosup solves for E and E.t so we need to divide some counts by 2: 
        // const real numSolvesPerStep = method==sosup ? 2. : 1.;
        // interface.totalInterfaceIterations+=ipar[43]/numSolvesPerStep; // counts total number of interface iterations
        // interface.averageInterfaceConvergenceRate+=rpar[22]/numSolvesPerStep;
        // interface.maxFinalResidual=max(rpar[23],interface.maxFinalResidual);
        // interface.averageFinalResidual+=rpar[23]/numSolvesPerStep;  // keeps sums of residuals 
                if( debug & 16 )
                    ::display(u1Local,sPrintF("u2Local after assignOptInterface t=%8.2e",t),pDebugFile,"%5.2f ");
            }
        #else
      // serial
       //   printF("**** assignInterface: assign optInterface option=serial...\n");
        // printF("**** assignInterface: assign opt params option=serial interface.initialized=%d...\n",(int)interface.initialized);
        // Each grid may or may not have dispersion model: 
                const DispersionModelEnum dispersionModel1 = numberOfPolarizationVectors1>0 ? dispersionModel : noDispersion;
                const DispersionModelEnum dispersionModel2 = numberOfPolarizationVectors2>0 ? dispersionModel : noDispersion;
        // int dispersionModel1=0;
        // int dispersionModel2=0;
        //wdh const int nonlinearModel1 = dmp1.getNonlinearModel();
        //wdh const int nonlinearModel2 = dmp2.getNonlinearModel();
                int interfaceEquationsOption=1;
                int useImpedanceInterfaceProjection=1;
        // discrete interface conditions, order=4, curvilinear: number of Jacobi iterations after the predictor step  *new* Dec 11, 2026
                const int & interfaceIterations = dbase.get<int>("interfaceIterations");
                int numberOfIterationsForInterfaceBC = interfaceConditionsOption==1 ? interfaceIterations : 1;
                int materialInterfaceOption=1;
                int pxc=1;                              // offset for polarization components in the TZ solution
                int knownSolutionOption=0;
                int bcOrderOfAccuracy = orderOfAccuracy;
                const int & interfaceFirstStep = dbase.get<int>("interfaceFirstStep");
        // GDM interfaces with orderOfAccuracy=4 and orderInTime=2 always use the discrete conditions (there are no compatibility conditions
        // for this case); otherwise use the option given  *new* Dec 11, 2026
                const int & orderOfAccuracyInTimeIC = dbase.get<int>("orderOfAccuracyInTime");
                const int orderInTimeIC = orderOfAccuracyInTimeIC==-1 ? orderOfAccuracy : orderOfAccuracyInTimeIC;
                const int interfaceConditionsOptionThis =
                      ( (dispersionModel1!=noDispersion || dispersionModel2!=noDispersion) && orderOfAccuracy==4 && orderInTimeIC==2 ) ? 1 :
                            dbase.get<int>("interfaceConditionsOption");
                int ipar[]={ //
                    side1, dir1, grid1,         // keep side1,dir1 since we don't reverse the points.
                        n1a,n1b,n2a,n2b,n3a,n3b,
                    side2, dir2, grid2,         //  keep side2,dir2 since we don't reverse the points.
                        m1a,m1b,m2a,m2b,m3a,m3b,
                    gridType,                       // ipar[18] 
                    bcOrderOfAccuracy,
                    orderOfExtrapolation,
                    useForcing,          
                    useWhereMask,       
                    debug,
                    numberOfIterationsForInterfaceBC,
                    materialInterfaceOption,
                    (int)interface.initialized,
                    myid,
                    parallel,
                    (int)forcingOption,
                    interfaceEquationsOption,
                    (int)assignInterfaceValues,
                    (int)assignInterfaceGhostValues,
                    dispersionModel1,                // ipar[33]
                    dispersionModel2,                // ipar[34]
                    pxc,                             // ipar[35]
                    knownSolutionOption,             // ipar[36]
                    numParallelGhost,                // ipar[37]
                    internalGhostBC,                 // ipar[38]
                    useInterfaceForcing,             // ipar[39] : 1 = v1,v2 (component 1) hold the forcing on the interface *new* Dec 11, 2026
                    useJacobiUpdate,                 // ipar[40]
                    interfaceFirstStep,              // ipar[41] : 1 = first time-step (um holds u_t, not u(t-dt)) *new* Dec 10, 2026
                    interfaceConditionsOptionThis,   // ipar[42] : 0 = compatibility conditions, 1=discrete conditions *new* Dec 11, 2026
                    0                                // ipar[43] : return value numberOfIterations (*fixed* Dec 10, 2026: was out of bounds)
                };
      //wdh const real & rtolForInterfaceIterations = dbase.get<real>("rtolForInterfaceIterations");
      //wdh const real & atolForInterfaceIterations = dbase.get<real>("atolForInterfaceIterations");
                Real rtolForInterfaceIterations=1e-5;
                Real atolForInterfaceIterations=1e-5;
                Real omegaForInterfaceIteration=1;
                OGFunction *tz = dbase.get<OGFunction*>("tz");
                const RealArray & betawOpt = dbase.get<RealArray>("betaw");  // linear term coefficient in each domain
                Real rpar[]={ //
                dx1[0],
                dx1[1],
                dx1[2],
                mg1.gridSpacing(0),
                mg1.gridSpacing(1),
                mg1.gridSpacing(2),
                dx2[0],
                dx2[1],
                dx2[2],
                mg2.gridSpacing(0),
                mg2.gridSpacing(1),
                mg2.gridSpacing(2),
                t,    
                (real &)tz,  // twilight zone pointer
                dt,    
                    rho(domain1),
                kappa(domain1),   
                      cd(domain1),    
                    rho(domain2),  
                kappa(domain2),   
                      cd(domain2),
                omegaForInterfaceIteration,
                0., // return value averageInterfaceConvergenceRate
                0.,  // return value maxFinalResidual
                rtolForInterfaceIterations,
                atolForInterfaceIterations,
                betawOpt(cg.domainNumber(grid1)),  // rpar[26] : betaw1, linear term  *new* Dec 10, 2026
                betawOpt(cg.domainNumber(grid2)),  // rpar[27] : betaw2
                getDampingCoefficient(cg.domainNumber(grid1)),  // rpar[28] : damp1, damping  *new* Dec 10, 2026
                getDampingCoefficient(cg.domainNumber(grid2))   // rpar[29] : damp2
            };
      // work space: 
            real *rwk=interface.rwk;
            int *iwk=interface.iwk;
            assert( rwk!=NULL && iwk!=NULL );
            const int ndf = max(interface.ndf1,interface.ndf2); 
      // assign pointers into the work spaces
            int pa2=0,pa4=0,pa8=0, pipvt2=0,pipvt4=0,pipvt8=0;
            if( bcOrderOfAccuracy==2 )
            {
                if( !( mg1.numberOfDimensions()==3 ) )  // new 3D doesn't use work-space yet
                {
                    pa2=0; 
                    pa4=pa2 + 2*2*2*ndf;
                    pa8=0;  // not used
                    pipvt2=0;
                    pipvt4=pipvt2 + 2*ndf; 
                    pipvt8=0;
                }
            }
            else if( bcOrderOfAccuracy==4 )
            {
                pa2=0; // not used
                pa4=0;
                pa8=pa4+4*4*2*ndf;
                pipvt2=0;
                pipvt4=0;
                pipvt8=pipvt4+4*ndf;
            }
        // Call fortran interface routines
                interfaceWave( mg1.numberOfDimensions(), 
                              // --- serial case ---
                                                            u1Local.getBase(0),u1Local.getBound(0),
                                                            u1Local.getBase(1),u1Local.getBound(1),
                                                            u1Local.getBase(2),u1Local.getBound(2),
                                                            mg1.gridIndexRange(0,0), 
                                                            *u1p, *u1np, *u1mp, *v1p,
                                                            *mask1p,*prsxy1, *pxy1, 
                                                            *p1ptr,*p1nptr,*p1mptr,  
                                                            *q1ptr,*q1nptr,*q1mptr,   
                                                            bc1Local(0,0), 
                              // --- serial case ---
                                                            u2Local.getBase(0),u2Local.getBound(0),
                                                            u2Local.getBase(1),u2Local.getBound(1),
                                                            u2Local.getBase(2),u2Local.getBound(2),
                                                            mg2.gridIndexRange(0,0), 
                                                            *u2p, *u2np, *u2mp, *v2p,
                                                            *mask2p,*prsxy2, *pxy2, 
                                                            *p2ptr,*p2nptr,*p2mptr, 
                                                            *q2ptr,*q2nptr,*q2mptr, 
                                                            bc2Local(0,0), 
                                                        ipar[0], rpar[0], 
                                                        rwk[pa2],rwk[pa4],rwk[pa8], iwk[pipvt2],iwk[pipvt4],iwk[pipvt8],
                                                        ierr );
      // // sosup solves for E and E.t so we need to divide some counts by 2: 
      // const real numSolvesPerStep = method==sosup ? 2. : 1.;
      // interface.totalInterfaceIterations+=ipar[43]/numSolvesPerStep; // counts total number of interface iterations
      // interface.averageInterfaceConvergenceRate+=rpar[22]/numSolvesPerStep;
      // interface.maxFinalResidual=max(rpar[23],interface.maxFinalResidual);
      // interface.averageFinalResidual+=rpar[23]/numSolvesPerStep;  // keeps sums of residuals 
            
        #endif

    // wait to set initialized=true until ghost values have been assigned the first time : 
        if( assignInterfaceGhostValues )
            interface.initialized=true;

        if( assignInterfaceGhostValues && useUpwindDissipation ) // new Nov 29, 2026 -- is this right?
        {

            const int ghost = orderOfAccuracy/2 + 1; // extrapolate an extra ghost
            if( debug & 4 )
                printF("After assign interface: extrapolate an extra ghost point for upwinding, ghost=%d\n",ghost);

            bcParams.ghostLineToAssign=ghost;
            bcParams.orderOfExtrapolation=orderOfExtrapolation;
            u[grid1].applyBoundaryCondition(0,BCTypes::extrapolate,interfaceBoundaryCondition,0.,t,bcParams); 
            u[grid2].applyBoundaryCondition(0,BCTypes::extrapolate,interfaceBoundaryCondition,0.,t,bcParams); 
            bcParams.ghostLineToAssign=1; // reset  
        }      

/* ------      


        
    // In some cases we have an optimized periodic update implemented
        bool updatePeriodic = mg1.numberOfDimensions()==3; 
        #ifdef USE_PPP
      // in parallel we cannot use the optimized periodic update in the interface routines.
            updatePeriodic=true;
        #endif
        if(  updatePeriodic )
        {
      // printF("After assign interfaces: periodic update...\n");
            
            cgfields[next][grid1].periodicUpdate(); 
            cgfields[next][grid2].periodicUpdate();
            u1.updateGhostBoundaries(); // *wdh* 081127 
            u2.updateGhostBoundaries();
        }
        
        if( debug & 4 )
            fprintf(pDebugFile," **** After assigning interfaces t=%8.2e, tz=%i\n",t,(tz==NULL ? 0 : 1));
        
        if( debug & 4 ) 
        {
            if( tz!=NULL && pDebugFile!=NULL )
            {
                realArray & x1 = mg1.center();
                realArray & x2 = mg2.center();
                #ifdef USE_PPP
                    realSerialArray x1Local; getLocalArrayWithGhostBoundaries(x1,x1Local);
                    realSerialArray x2Local; getLocalArrayWithGhostBoundaries(x2,x2Local);
                #else
                    realSerialArray & x1Local = x1;
                    realSerialArray & x2Local = x2;
                #endif
                                        
                OGFunction & e = *tz;
                Range E(ex,ex+numberOfDimensions-1);
                int isRectangular=0;
                getGhostIndex(mg1.gridIndexRange(),side1,dir1,I1,I2,I3);

                int includeGhost=0; 
                bool ok = ParallelUtility::getLocalArrayBounds(u1,u1Local,I1,I2,I3,includeGhost);
                if( ok )
                {
                    realSerialArray err(I1,I2,I3,E);
                    realSerialArray ue(I1,I2,I3,E);
                                    
          // err=u1(I1,I2,I3,ex)-e(mg1,I1,I2,I3,ex,t);


                    e.gd( ue  ,x1Local,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,E,t);
                    err=u1Local(I1,I2,I3,E)-ue(I1,I2,I3,E);
                    ::display(u1Local(I1,I2,I3,E),sPrintF("u1 (ghost) (grid1=%i) after interface, t=%e",grid1,t),pDebugFile,"%8.1e ");
                    ::display(err,sPrintF("err in u1 (ghost) (grid1=%i) after interface, t=%e",grid1,t),pDebugFile,"%8.1e ");

          // getGhostIndex(mg1.gridIndexRange(),side1,dir1,I1,I2,I3,-1);
          // err=u1(I1,I2,I3,ex)-e(mg1,I1,I2,I3,ex,t);
          // ::display(err,sPrintF("err in u1 (ex,line 1) after interface, t=%e",t),pDebugFile,"%8.1e ");
                }
                

                getGhostIndex(mg2.gridIndexRange(),side2,dir2,I1,I2,I3);
                ok = ParallelUtility::getLocalArrayBounds(u2,u2Local,I1,I2,I3,includeGhost);
                if( ok )
                {
                    realSerialArray err(I1,I2,I3,E);
                    realSerialArray ue(I1,I2,I3,E);
                  
                    e.gd( ue  ,x2Local,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,E,t);
                    err=u2Local(I1,I2,I3,E)-ue(I1,I2,I3,E);
                    ::display(u2Local(I1,I2,I3,E),sPrintF("u2 (ghost) (grid2=%i) after interface, t=%e",grid2,t),pDebugFile,"%8.1e ");
                    ::display(err,sPrintF("err in u2 (ghost) (grid2=%i) after interface, t=%e",grid2,t),pDebugFile,"%8.1e ");

          // err=u2(I1,I2,I3,ex)-e(mg2,I1,I2,I3,ex,t);
          // ::display(err,sPrintF("err in u2 (ex,ghost) after interface, t=%e",t),pDebugFile,"%8.1e ");
          // getGhostIndex(mg2.gridIndexRange(),side2,dir2,I1,I2,I3,-1);
          // err=u2(I1,I2,I3,ex)-e(mg2,I1,I2,I3,ex,t);
          // ::display(err,sPrintF("err in u2 (ex,line 1) after interface, t=%e",t),pDebugFile,"%8.1e ");
                }
                
            }
        }
        
        if( debug & 4 ) 
        {
            ::display(u1Local,sPrintF("u1Local after assignOptInterface grid1=%i, t=%8.2e",grid1,t),pDebugFile,"%9.2e ");
            ::display(u2Local,sPrintF("u2Local after assignOptInterface grid2=%i, t=%8.2e",grid2,t),pDebugFile,"%9.2e ");
        }
        if( debug & 4 )
        {
            checkParallel.checkDiff(u1Local,sPrintF("u1Local after assignOptInterface grid1=%i, t=%8.2e",grid1,t),pDebugFile);
            checkParallel.checkDiff(u2Local,sPrintF("u2Local after assignOptInterface grid2=%i, t=%8.2e",grid2,t),pDebugFile);
        }
        
        ----   */ 

    } // end for inter
    

   // **** NOTE: I think this is needed because we do not check the mask array when assigning
  //            interface points and thus over-write interpolation points.
  // -- this has been fixed for interface3d
    if( interpolateThisDomain && cg.numberOfDimensions()==2 )
    {
        if( true || debug & 8 )
            printF("\n ++++++++++  CgWave:assignInterfaceBoundaryConditions: Interpolate after assigning the "
                          "interface values t=%9.3e +++++++++++++++\n",t);
        u.interpolate();
    }



    
    if( debug & 4 )
        printF("\n ++++++++++  CgWave:assignInterfaceBoundaryConditions: DONE t=%8.2e +++++++++\n",t);
    
    timing(timeForInterfaceBC)+=getCPU()-time0;



  // printF("assignInterfaceBoundaryConditions: STOP HERE FOR NOW\n");
  // OV_ABORT("Stop here for now");

    return 0;
}
