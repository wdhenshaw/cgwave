//
//  Setup grid functions 
//
#include "CgWave.h"
#include "CompositeGridOperators.h"  

int CgWave::setupGridFunctions()
{

  printF("\n $$$$$$$$$$$ setupGridFunctions $$$$$$$$$$\n");

  const int & numberOfDimensions = cg.numberOfDimensions();

  CompositeGridOperators & operators   = dbase.get<CompositeGridOperators>("operators");
  const int & numberOfTimeLevelsStored = dbase.get<int>("numberOfTimeLevelsStored");    
  realCompositeGridFunction *& ucg     = dbase.get<realCompositeGridFunction*>("ucg");

  Range all;
  for( int i=0; i<numberOfTimeLevelsStored; i++ )
  {
    ucg[i].updateToMatchGrid(cg,all,all,all);
    ucg[i]=0.; 
    ucg[i].setOperators(operators);                                 
    ucg[i].setName("u");                       // name the grid function
  }

  // setup grid functions for polarization vectors stored in dmgf[]
  setupDispersiveGridFunctions();


  return 0;

}