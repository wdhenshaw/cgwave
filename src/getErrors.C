#include "CgWave.h"
#include "OGFunction.h"
#include "ParallelUtility.h"
#include "gridFunctionNorms.h"

// ======================================================================================================
/// \brief Compute errors
// ======================================================================================================
real CgWave::
getErrors( realCompositeGridFunction & u, real t, int cur )
{
  real cpu0=getCPU();

  const int & debug  = dbase.get<int>("debug");
  FILE *& debugFile  = dbase.get<FILE*>("debugFile");
  FILE *& pDebugFile = dbase.get<FILE*>("pDebugFile");

  if( debug>1 )
    printF("+++++++++++ getErrors t=%9.3e cur=%d +++++++++++\n",t,cur);  

  const int & numberOfFrequencies   = dbase.get<int>("numberOfFrequencies");
  
  const RealArray & frequencyArray  = dbase.get<RealArray>("frequencyArray");
  // printF("\n >>> CgWave::getErrors: numberOfFrequencies=%d\n",numberOfFrequencies);

  Real & maxError             = dbase.get<Real>("maxError");              // save max-error here (used for check file)
  Real & solutionNorm         = dbase.get<Real>("solutionNorm");          // save solution norm here
  Real & maxPolarizationError = dbase.get<Real>("maxPolarizationError");  // save max polarization error here (used for check file)
  Real & maxPolarizationNorm  = dbase.get<Real>("maxPolarizationNorm");      // save polarization norm here (used for check file)

  const DispersionModelEnum & dispersionModel = dbase.get<DispersionModelEnum>("dispersionModel");  
  realCompositeGridFunction **& dmgf          = dbase.get<realCompositeGridFunction**>("dmgf");          // pointer to Dispersive Materials Grid functions  

  maxError=0.;
  maxPolarizationError=0.;
  maxPolarizationNorm=0.;


  const int & addForcing = dbase.get<int>("addForcing");
  const ForcingOptionEnum & forcingOption = dbase.get<ForcingOptionEnum>("forcingOption");
  const aString & knownSolutionOption = dbase.get<aString>("knownSolutionOption");

  bool twilightZone = addForcing && forcingOption==twilightZoneForcing;

  int & computeErrors       = dbase.get<int>("computeErrors");
  // int & plotHelmholtzErrors = dbase.get<int>("plotHelmholtzErrors");

  computeErrors = computeErrors && (twilightZone || knownSolutionOption=="userDefinedKnownSolution");
  
  //  computeErrors = twilightZone || knownSolutionOption=="userDefinedKnownSolution";
  
  // compute the solution norm
  solutionNorm = maxNorm(u);

  if( computeErrors )
  {
    Range all;
    realCompositeGridFunction & error = dbase.get<realCompositeGridFunction>("error");
    error.updateToMatchGrid(cg,all,all,all,numberOfFrequencies);
    for( int freq=0; freq<numberOfFrequencies; freq++ )
      error.setName(sPrintF("err%d",freq),freq);


    // --- For dispersive models keep track of the maxium errors in the polarization vector per domain -- 
    RealArray & polarizationNorm   =  dbase.get<RealArray>("polarizationNorm");
    RealArray & maxErrPolarization =  dbase.get<RealArray>("maxErrPolarization");
    
    if( polarizationNorm.getLength(0)!=cg.numberOfDomains() || maxErrPolarization.getLength(0)!=cg.numberOfDomains())
    {
      polarizationNorm.redim(cg.numberOfDomains());
      maxErrPolarization.redim(cg.numberOfDomains());
    }
    polarizationNorm=0.;
    maxErrPolarization=0.; 

    const int numberOfDimensions = cg.numberOfDimensions();
    Index I1,I2,I3;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
      MappedGrid & mg = cg[grid];
      const int domain = cg.domainNumber(grid);
    
      // get the local serial arrays
      OV_GET_SERIAL_ARRAY(real,u[grid],uLocal);
      OV_GET_SERIAL_ARRAY(real,error[grid],errLocal);
      errLocal=0.;

      int numberOfPolarizationVectors = 0;
      if( dispersionModel!=noDispersion )
      {
        const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
        numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;         
      } 
      const DispersionModelEnum localDispersionModel = numberOfPolarizationVectors>0 ? dispersionModel : noDispersion;

      realMappedGridFunction & pCur = numberOfPolarizationVectors>0  ? getDispersionModelMappedGridFunction( grid,cur ) : u[grid];
      OV_GET_SERIAL_ARRAY(Real, pCur,pLocal);    


      // --- Get grid function that holds the error in the polarization vector ----
      bool getErrorGridFunction=true;
      realMappedGridFunction & pErr = getDispersionModelMappedGridFunction( grid,cur,getErrorGridFunction );

      // RealArray errPolarization;
      OV_GET_SERIAL_ARRAY_CONDITIONAL(Real, pErr,pErrLocal,numberOfPolarizationVectors>0 );


      getIndex(cg[grid].dimension(),I1,I2,I3); // assign all points including ghost points.


      if( knownSolutionOption=="userDefinedKnownSolution" )
      {
        // printF("+++++++++++ getErrors for userDefinedKnownSolution +++++++++++\n");

        getUserDefinedKnownSolution( t, grid, error[grid], pErr, I1,I2,I3 ); // store true solution in error[grid]

        // ::display(error[grid],"known solution","%9.2e ");
        // ::display(uLocal,"computed solution","%9.2e ");

        const int includeGhost=1;
        bool ok=ParallelUtility::getLocalArrayBounds(u[grid],uLocal,I1,I2,I3,includeGhost);
        if( ok )
        {
          errLocal(I1,I2,I3,all) -= uLocal(I1,I2,I3,all);

          if( localDispersionModel!=noDispersion )
          {
            pErr(I1,I2,I3,all) -= pLocal(I1,I2,I3,all);
          }
        }
      
      }
      else
      {
        // ----- Twilight zone ------
        assert( numberOfFrequencies==1 ); // **FIX ME**

        assert( dbase.get<OGFunction*>("tz")!=NULL );
        OGFunction & e = *dbase.get<OGFunction*>("tz");

        mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter );
        OV_GET_SERIAL_ARRAY(real,mg.vertex(),xLocal);


        const int includeGhost=1;
        bool ok=ParallelUtility::getLocalArrayBounds(u[grid],uLocal,I1,I2,I3,includeGhost);
        if( ok )
        {
          int numberOfComponents=1;
          Range C=numberOfComponents;
          int isRectangular=0;
          RealArray ue(I1,I2,I3);
          e.gd( ue ,xLocal,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,C,t);

          errLocal(I1,I2,I3) = ue(I1,I2,I3) - uLocal(I1,I2,I3);

          if( localDispersionModel!=noDispersion )
          {
            const int numPolarizationTerms = numberOfPolarizationVectors;

            int pcStart=1, pcEnd=pcStart+numPolarizationTerms-1;  // assign using these TZ components 
            
            Range Pe(pcStart,pcEnd); // P components in TZ function 
            RealArray pe(I1,I2,I3,Pe);
            Range Pc=numPolarizationTerms;

            e.gd( pe ,xLocal,numberOfDimensions,isRectangular,0,0,0,0,I1,I2,I3,Pe,t);

            pErrLocal(I1,I2,I3,Pc) = pe(I1,I2,I3,Pe) - pLocal(I1,I2,I3,Pc);

            // printF("GET ERRORS: t=%9.2e, cur=%d\n",t,cur);
            // ::display(pLocal,"pLocal","%10.4e ");
            // ::display(pe,"pe","%10.4e ");
            // ::display(pErrLocal,"pErrLocal","%8.2e ");

          }

        }

 

      }

      if( localDispersionModel!=noDispersion )
      {
        Range P = numberOfPolarizationVectors;
        Real maxErrP=0., maxNormP=0.;
        for( int m=0; m<numberOfPolarizationVectors; m++ )
        {
          Real maxErrPm  = maxNorm(pErr,m);
          Real maxNormPm = maxNorm(pCur,m);
          maxErrP = max(maxErrP,maxErrPm);
          maxNormP= max(maxNormP,maxNormPm);
        }

        maxErrPolarization(domain) = max(maxErrPolarization(domain),maxErrP);
        polarizationNorm(domain)   = max(polarizationNorm(domain),maxNormP);
      }


      if( debug & 16 )
      {
        OV_GET_SERIAL_ARRAY(int,mg.mask(),maskLocal);
        where( maskLocal(I1,I2,I3)==0 )
        {
          errLocal(I1,I2,I3)=0.; 
        }
        ::display(errLocal,sPrintF("\nError on grid=%d t=%9.3e",grid,t),debugFile,"%10.2e ");
      }
      

    } // end for grid 

    for( int freq=0; freq<numberOfFrequencies; freq++ )
    {
      Real maxErrFreq = maxNorm(error,freq);
      maxError = max(maxError,maxErrFreq);

      Real maxRelErr = maxErrFreq/solutionNorm;

      Real l2RelErrFreq = l2Norm(error,freq)/solutionNorm;

      if( 1==1 || numberOfFrequencies>1  )
        printF("CgWave::getErrors: t=%9.3e, freq=%3d, omega=%8.3f, maxRelErr=%9.3e, l2RelErr=%9.3e\n",t,freq,frequencyArray(freq),maxErrFreq,l2RelErrFreq);
    }

    // if( localDispersionModel!=noDispersion )
    // {
    //   Real maxErrP = maxNorm(pErr);

    //   maxErrPolarization =max(maxErrPolarization,maxErrP);
    // } 
    // maxError = maxNorm(error);
    // printF("getErrors: t=%9.3e, maxError=%9.3e\n",t,maxError);


  

    // ----------------------------------------------------------------------------
    // -------- PRINT ERRORS IN POLARIZATION VECTORS FOR DISPERSIVE MODELS --------
    // ----------------------------------------------------------------------------
    
    if( dispersionModel != noDispersion )
    {
      for( int domain=0; domain<cg.numberOfDomains(); domain++ )
      {
        DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
        const int & numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;
        
        // These next lines are not needed, I think...
        // maxErrPolarization(domain) = ParallelUtility::getMaxValue(maxErrPolarization(domain)); // fix me -- could do all at once
        // polarizationNorm(domain)   = ParallelUtility::getMaxValue(polarizationNorm(domain)); // fix me -- could do all at once

        if( numberOfPolarizationVectors>0 )
        {
          maxPolarizationError = max(maxPolarizationError,maxErrPolarization(domain));  // save for check file
          maxPolarizationNorm  = max(maxPolarizationNorm,    polarizationNorm(domain)  );

          printF("                 : domain=%i (%s) numPolarizationVectors=%i P-norm=%9.3e max-err = %9.3e\n",
                 domain,(const char*)cg.getDomainName(domain), numberOfPolarizationVectors,polarizationNorm(domain),maxErrPolarization(domain));
        }
      }
    
  }

  }// end computeErrors 

  timing(timeForGetError)+= getCPU()-cpu0;

  return maxError;


}