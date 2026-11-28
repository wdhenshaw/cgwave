//
//  ---------------------------------------------------------
//  ----- Setup grid functions for dispersive materials -----
//  ---------------------------------------------------------
//
#include "CgWave.h"
#include "CompositeGridOperators.h"  

int CgWave::setupDispersiveGridFunctions()
{
  const DispersionModelEnum & dispersionModel = dbase.get<DispersionModelEnum>("dispersionModel");
  if( dispersionModel==noDispersion )
    return 0;

  printF("\n =========== setupDispersiveGridFunctions ==========\n");

  const int & numberOfDimensions     = cg.numberOfDimensions();
  const int & numberOfComponentGrids = cg.numberOfComponentGrids ();
  const int & numberOfDomains        = cg.numberOfDomains();

  CompositeGridOperators & operators   = dbase.get<CompositeGridOperators>("operators");

  int & numberOfComponentsForTZ        = dbase.get<int>("numberOfComponentsForTZ");
  const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    

  int & maxNumberOfPolarizationVectors = dbase.get<int>("maxNumberOfPolarizationVectors");
  maxNumberOfPolarizationVectors=0;
  
  // max number of extries on a grid (for TZ) for bamx
  int & maxNumberOfPolarizationComponents = dbase.get<int>("maxNumberOfPolarizationComponents");
  maxNumberOfPolarizationComponents=0;

  // total number of polarization components per grid 
  IntegerArray & totalNumberOfPolarizationComponents =
  dbase.get<IntegerArray>("totalNumberOfPolarizationComponents");
  totalNumberOfPolarizationComponents.redim(cg.numberOfComponentGrids());
  totalNumberOfPolarizationComponents=0;

  IntegerArray & numberOfMaterials = dbase.get<IntegerArray>("numberOfMaterials");
  std::vector<IntegerArray> & materialList = dbase.get<std::vector<IntegerArray> >("materialList");  

  // -- add Grid functions to hold the data for the dispersion models ---
  //    We only create grid functions on domains that are dispersive
  realCompositeGridFunction **& dmgf = dbase.get<realCompositeGridFunction**>("dmgf");          // pointer to Dispersive Materials Grid functions
  assert( dmgf==NULL );
  assert( numberOfDomains>=1 );
  
  // dispersionModelGridFunction[domain][numTimeLevels] : 
  dmgf = new realCompositeGridFunction* [numberOfDomains];

  cg.update(GridCollection::THEdomain); // create CG's for each domain
  
  maxNumberOfPolarizationVectors=0; // keep track of the max number of polarization vectors for TZ

  // We need the mapping from global "grid" number to the domain grid number
  //       cg[grid] <-> cg.domain[domainGridNumber(grid)]
  IntegerArray & domainGridNumber = dbase.put<IntegerArray>("domainGridNumber");
  domainGridNumber.redim(numberOfComponentGrids);
  IntegerArray nG(numberOfDomains); nG=0;  // nG = counts grids per domain 
  for( int grid=0; grid<numberOfComponentGrids; grid++ ) 
  {
    int d = cg.domainNumber(grid);      // domain number 
    domainGridNumber(grid) = nG(d);     //  gc[grid] <-> gc.domain[domainGridNumber(grid)]
    nG(d)++;
  }

  // ------------------------- START DOMAIN --------------------------------
  for( int domain=0; domain<cg.numberOfDomains(); domain++ ) 
  {
    dmgf[domain]=NULL;  // default 
    
    const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
    const int numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;
    maxNumberOfPolarizationVectors=max(maxNumberOfPolarizationVectors,numberOfPolarizationVectors);

    if( true )
        printF("setupDispersiveGF: domain=%d: numberOfPolarizationVectors=%d\n",domain,numberOfPolarizationVectors);
    

    if( numberOfPolarizationVectors>0 )
    {
      dmgf[domain] = new realCompositeGridFunction [numberOfTimeLevelsStored];

      CompositeGrid & cgd = cg.domain[domain]; // Here is the CompositeGrid for just this domain
      for( int n=0; n<numberOfTimeLevelsStored; n++ )
      {
        
        realCompositeGridFunction & p = dmgf[domain][n];
        const int numComp = numberOfPolarizationVectors;
        Range all;
        p.updateToMatchGrid(cgd,all,all,all,numComp);
        p=0.;
        for( int iv=0; iv<numberOfPolarizationVectors; iv++ )
        {
          int pc = iv;
          p.setName(sPrintF("P%i",iv),pc);   pc++;
        }

        int g=0; 
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
          const int d = cg.domainNumber(grid);
          if( d==domain )
          {
             p[g].setOperators(operators[grid]);  
             g++;  
          }
        }


      }
      
    }

    // pxc=numberOfComponents;
    // pyc=pxc+1;
    // if( numberOfDimensions==3 ) pzc=pyc+1;
  

  } // ----- end for domain ------
    

  numberOfComponentsForTZ += maxNumberOfPolarizationVectors; 

    

  printf("\n +++++++ setupDispersiveGridFunctions: numberOfDomains=%d, maxNumberOfPolarizationVectors=%d, numberOfComponentsForTZ=%d\n",
         numberOfDomains,maxNumberOfPolarizationVectors,numberOfComponentsForTZ);
  



  printF("\n >>>>>>>>>>> setupGridFunctions: numberOfDomains=%i\n",numberOfDomains);
  if( numberOfDomains>1 )
  {
    for( int domain=0; domain<cg.numberOfDomains(); domain++ )
    {
      const DispersiveMaterialParameters & dmp = getDomainDispersiveMaterialParameters(domain);
        const int numberOfPolarizationVectors = dmp.numberOfPolarizationVectors;

        printF(" Domain %i (%s) number of polarization vectors=%i\n",domain,(const char*)cg.getDomainName(domain),numberOfPolarizationVectors);
    }
  }




  return 0;

}