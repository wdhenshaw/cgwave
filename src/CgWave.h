#ifndef CG_WAVE_H
#define CG_WAVE_H

// ====================== Composite Grid Wave Equation Solver Class =====================

#include "Overture.h"
#include "DispersiveMaterialParameters.h"

#define KK_DEBUG
#include "DBase.hh"
using namespace DBase;

class LcbcData;
class CompositeGridOperators;

// Function declaration for arguments to timeIntegralByQuadrature
typedef Real (*TimeFunc)( Real omega, Real lambda, Real t );

class CgWave
{

public:

enum BoundaryConditionEnum
{
  periodic                   =-1,
  interpolation              = 0,
  dirichlet                  = 1,
  neumann                    = 2,
  evenSymmetry               = 3,
  radiation                  = 4,
  exactBC                    = 5,  // Set exact values on boundary and ghost
  abcEM2                     = 6,  // absorbing BC, Engquist-Majda order 2  
  characteristic             = 7,  // characteristic BC
  absorbing                  = 8,   // for SuperGrid
  interfaceBoundaryCondition = 9 // material interface
};

enum InitialConditionOptionEnum
{
  zeroInitialCondition=0,
  twilightZoneInitialCondition,
  knownSolutionInitialCondition,
  pulseInitialCondition,
  randomInitialCondition
};

enum ForcingOptionEnum
{
  noForcing=0,
  twilightZoneForcing,
  userForcing,
  helmholtzForcing
};
    
enum TwilightZoneEnum
{
  polynomial,
  trigonometric
};


enum StepOptionEnum
{
  firstStep=0,
  middleStep,
  lastStep
};

enum PlottingOptionsEnum
{
  noPlotting =0,
  plotAndWait=1,
  plotNoWait =2
};

enum TimeSteppingMethodEnum
{
  explicitTimeStepping=0,
  implicitTimeStepping=1
};

enum BoundaryConditionApproachEnum
{
  defaultBoundaryConditionApproach=0,
  useOneSidedBoundaryConditions,
  useCompatibilityBoundaryConditions,
  useLocalCompatibilityBoundaryConditions
};

enum AssignInterpolationNeighboursEnum
{
  defaultAssignInterpNeighbours=0,
  extrapolateInterpNeighbours,
  interpolateInterpNeighbours
};

enum ModifiedEquationApproachEnum
{
  standardModifiedEquation=0,
  hierarchicalModifiedEquation,
  stencilModifiedEquation
};

enum EigenSolverEnum
{
  defaultEigenSolver=0,
  KrylovSchurEigenSolver,
  ArnoldiEigenSolver,
  ArpackEigenSolver,
  fixedPointEigenSolver,
  powerEigenSolver,
  inverseIterationEigenSolver,
  JacobiDavidsonEigenSolver,
  subspaceIterationEigenSolver
};

enum EigenSolverInitialConditionEnum
{
  defaultEigenSolverInitialCondition=0, // this means let the eigensolver choose the initial condition
  randomEigenSolverInitialCondition,
  sineEigenSolverInitialCondition,
  sumOfEigenvectorsInitialCondition
};

enum DispersionModelEnum
{
  noDispersion=0,
  drude,
  GDM,
};

CgWave(CompositeGrid & cg, GenericGraphicsInterface & gi);
~CgWave();

int adjustEigenWaveFrequency();

int adjustSolutionForSuperGrid( realCompositeGridFunction & q, Real superGridLayerValue = 0. );

// Adjust time step and frequencies for WaveHoltz
int adjustTimeStepAndFrequencies( const int it, Real & nextTimeToPlot );

// advance the solution 
int advance( int it );

// advance the solution -- old version --
int advanceOld( int it );

int applyBoundaryConditions( int cur, Real t, realCompositeGridFunction & u,  
                             realCompositeGridFunction & un,  
                             bool applyExplicitBoundaryConditions = false,
                             bool fillImplicitBoundaryConditions = false );

// Apply BC's to an eigenfunction
int applyEigenFunctionBoundaryConditions( realCompositeGridFunction & u );

int assignLCBC( realMappedGridFunction & u, Real t, Real dt, int grid );

//  Evaluate the WaveHoltz beta function (single frequency)
static Real betaWaveHoltz( Real lambda, Real omega, Real T );

// Evaluate the discrete WaveHoltz beta function (single frequency)
static Real betaDiscreteWaveHoltz( Real lambda, Real omega, Real T, Real dt );

int buildDispersionParametersDialog(DialogData & dialog );

int buildRunTimeDialog();

int buildSuperGrid( );

bool adjustBoundsForAbsorbingLayer( MappedGrid & mg, Index Iv[3], int extra =0 );

int assignInterfaceBoundaryConditions( int cur, real t, real dt, 
                                       bool assignInterfaceValues      = true ,
                                       bool assignInterfaceGhostValues = true,
                                       bool assignWaveHoltzSolution    = false );

int checkDeflation();

// check parameters for consistency
int checkParameters(); 

int correctEigenfunction();

static Real coscd( Real x, Real T, Real dt );

static Real coscdPrime( Real x, Real T, Real dt );

Real cosFilter( int freq, Real lam );
Real cosFilterPrime( int freq, Real lam );

int editDispersionParameters( const aString & domainName );

// deflate the WaveHoltz solution (or forcing)
int deflateSolution( int deflateOption= 0 );

void displayBoundaryConditions( FILE *file = stdout );

Real evalBetaFunction( const Real lam, const int freq, Real dt );

int formImplicitTimeSteppingMatrix();

// interface equations in sparse matrices (direct Helmholtz solver and implicit time-stepping) *new* Dec 4, 2026
int fillInterfaceEquations( realCompositeGridFunction & coeff, CompositeGridOperators & op );

int fillInterfaceRHS( realCompositeGridFunction & rhs, int component=0, bool addTwilightZone=false, Real t=0. );

// find the grid face adjacent to (grid1,side1,axis1) on an interface
int getAdjacentInterface( const int grid1, const int side1, const int dir1, int & grid2, int & side2, int & dir2 );

int getAdjustedBoundaryIndex( MappedGrid & mg, int side, int axis, Index & Ib1, Index & Ib2, Index & Ib3 );

realCompositeGridFunction& getAugmentedSolution(int current, realCompositeGridFunction & v, const real t);

Real getAverageNumberOfIterationsPerImplicitSolve() const;

realCompositeGridFunction& getCurrentSolution();

DispersiveMaterialParameters & getDispersiveMaterialParameters( const int grid );

DispersiveMaterialParameters & getDomainDispersiveMaterialParameters( const int domain );

realMappedGridFunction & getDispersionModelMappedGridFunction( const int grid, const int timeLevel, const bool getErrorGridFunction =false );

realCompositeGridFunction* getDispersionModelCompositeGridFunction( const int domain, const int timeLevel, const bool getErrorGridFunction =false );
  
// Compute the residual in the eigenvalue equation:  || L v + lambda^2 v ||/lambda^2 
Real getEigenPairResidual( Real lambda, realCompositeGridFunction & v, realCompositeGridFunction & res, int component /* =0 */ );

Real getEnergyNorm( int cur, Real t );

real getErrors( realCompositeGridFunction & u, real t, int cur );

// compute errors in the eigenvalues/eigenvectors (when the true values are known)
int getErrorsInEigenmodes( Real & relErrEigenvalue, Real & relErrEigenvector, bool checkRayleighRitz=false );

// compute errors in a single eigenvalue, eigenvector pair (when the true values are known)
int getErrorInEigenPair( const Real lambda, realCompositeGridFunction & eigVector, const int component, 
                         Real & lambdaTrue, Real & relErrEigenvalue, Real & relErrEigenvector, 
                         int & eigIndex, int & multipleEigIndex, bool saveErrors = false );

// Get weights for WaveHoltz filters
int getFilterWeights( int Nt, Real dt, int numFreq, const RealArray & Tv, int orderOfAccuracy, RealArray & sigma, RealArray & filterWeights );

// Fill RHS for direct Helmholtz solver
int getHelmholtzForcing( realCompositeGridFunction & f  );

// void getLcbcData(MappedGrid & mg, Real **&fn, Real **&gn, RealArray tmpGn[], RealArray tmpFn[], Real t );
void getLcbcData(MappedGrid & mg, LcbcData *&fn, LcbcData *&gn, RealArray tmpGn[], RealArray tmpFn[], Real t );

void getInitialConditions( int current, real t, bool getTimeDerivative = false );

int getIntegrationWeights( int Nt, int numFreq, const RealArray & Tv, int orderOfAccuracy, RealArray & sigma );

aString getMethodName() const;

int getMultiFrequencyWaveHoltzMatrix( RealArray & A, bool useAdjusted = true  );

int getNumberOfPolarizationVectors( int grid );

Real getRayleighQuotient( realCompositeGridFunction & v, int component =0 );


int getTimeStep();
  
void getTimeSteppingLabel( real dt, aString & label ) const;

Real getUpwindDissipationCoefficient( int grid, Real dtUpwind = -1., bool adjustForTimeStep = true );

int getUserDefinedKnownSolution( real t, int grid, realArray & ua, realArray & pa, const Index & I1a, const Index &I2a, const Index &I3a, 
				int numberOfTimeDerivatives = 0 );

int getWaveHoltzIterationEigenvalue( RealArray & lambda, RealArray & mu, bool useAdjusted = true  );

// Check if two composite grids match
static bool compositeGridsMatch( CompositeGrid & cg, CompositeGrid & cgsf );

Real idFilter( int freq, Real lam );
Real idFilterPrime( int freq, Real lam );

// inflate WaveHoltz solution
int inflateSolution();

// Initialize time-step and forcing 
int initialize();

// Initialize deflation for WaveHoltz
int initializeDeflation();

int initializeDispersionParameters( const aString & domainName );

// initialize interfaces
int initializeInterfaces();

// Initialize local compatbility boundart conditions
int initializeLCBC();

// Initialize PETSc as needed
int initializePETSc( int argc = 0 , char **args = NULL );

// Initialize the time integral used by WaveHoltz
int initializeTimeIntegral( Real dt );

// return true if this grid is a dispersive material
bool isDispersive( const int grid );

// Implicit time-stepping with GDM: coefficients gam_m in P_m^{n+1} = gam_m U^{n+1} + R_m, and the extra diagonal term in the matrix
int getImplicitGDMCoefficients( const int grid, const bool firstStep, RealArray & gam, Real & alphaP );
Real getImplicitGDMDiagonal( const int grid );
// Implicit time-stepping with GDM: evaluate P_m^{n+1} = gam_m U^{n+1} + R_m after the implicit solve (R_m is stored in P^{n+1})
int updateImplicitPolarization( const int next, const bool firstStep );

// Evaluate epsHat(omega) = 1 + sum_m chiHat_m( sigma*i*omega ) for the GDM model in a domain (=1 for non-dispersive domains)
int getEpsHat( const int domain, const Real omega, const Real sigma, Real & epsr, Real & epsi );

// Coefficients of the time-harmonic (Helmholtz) problem in a domain (includes GDM, the linear term betaw and damping):
//    c^2 Delta ur + a*ur + b1*ui = f,   c^2 Delta ui + a*ui - b1*ur = 0
Real getDampingCoefficient( const int domain ) const;
int getHelmholtzCoefficients( const int domain, const Real omega, const Real sigma, Real & a, Real & b1 );

// Assign parameters 
int interactiveUpdate();

int normalizeEigenvector( int eigNumber );

int optFilterParameters( const RealArray & frequencyArray, const RealArray & periodArray, const Real dt, int & Nlam, Real & muMin, Real & muMax);
void outputHeader();

// Output results (e.g. errors to the checkFile)
int outputResults( int current, real t );

int printStatistics(FILE *file = stdout );

int plot( int current, real t, real dt );

// plot the WaveHoltz filter beta and any eigenvalues 
int plotFilter( RealArray & eigenValues );

int plotPolarization( int current, real t, real dt );

int adjustFrequencyArrays();

int resetFrequencyArrays();

// Reset CPU timings to zero:
int resetTimings();

// Re-initialize deflation (if the number of vectors to deflate has changed, for example)
int reinitializeDeflation();

int readCheckPoint( int solution, RealCompositeGridFunction & v );

int saveCheckPoint( int solution, RealCompositeGridFunction & v );

int readDispersionParameters( const aString & domainName, const aString & materialFile, int numberOfPolarizationVectors, int modeGDM );

int saveSequenceInfo( real t0, RealArray & sequenceData );

int saveSequencesToShowFile();

int saveShow( int current, Real t, Real dt );

int setDispersionParameters( const aString & domainName, int modeGDM );

int setDispersionParameters( const aString & domainName, real alphaP );

int setDispersionParameters( const aString & domainName, int numberOfPolarizationVectors, int eqn, real a0, real a1, real b0, real b1, int modeGDM );

int setNameOfGridFile( aString & nameOfOGFile );

// Setup grids and grid functions
int setup();

int setupUserDefinedForcing();

static Real sincd( Real x, Real T, Real dt );

static Real sincdPrime( Real x, Real T, Real dt );

Real sinFilter( int freq, Real lam );
Real sinFilterPrime( int freq, Real lam );

// utility array
static int sortArray( RealArray & eigenValues, IntegerArray & iperm );

int takeFirstStep( int cur, real t );

int takeFirstStepHelmholtz( int cur, real t );

// Old way: 
int takeFirstBackwardStep( int cur, real t );

int takeImplicitStep( Real t );

Real timeIntegralByQuadrature( TimeFunc g, Real lambda, int freq );

int updateEigenmodes();

// update time-integral for Helmholtz projection
int updateTimeIntegral( int step, StepOptionEnum stepOption, Real t, Real dt, realCompositeGridFunction& u, int timeLevel=-1 );

int updateUserDefinedKnownSolution();

int userDefinedForcing( realArray & f, int iparam[], real rparam[] );

int writeDispersionParameters( const aString & domainName, const aString & materialFile );

// ---- functions for matrix free routines ----
int getActivePointIndex( MappedGrid & mg, Index *Iv );
int initializeGlobalIndexing( bool checkMask = true );
int gridFunctionToVector( const realCompositeGridFunction & u, Real *v, int iStart, int iEnd );
int vectorToGridFunction( const Real *v, realCompositeGridFunction & u, int iStart, int iEnd );

  enum TimingEnum
  { 
    totalTime=0,
    timeForInitialize,
    timeForInitializeBCs,
    timeForInitialConditions,
    timeForAdvance,
    timeForAdvanceRectangularGrids,
    timeForAdvanceCurvilinearGrids,
    timeForImplicitSolve,
    timeForDissipation,
    timeForBoundaryConditions,
    timeForInterfaceBC,
    timeForInterpolate,
    timeForUpdateGhostBoundaries,
    timeForForcing,
    timeForUserDefinedKnownSolution,
    timeForTimeIntegral,
    timeForDeflation,
    timeForGetError,
    timeForPlotting,
    timeForOutputResults,
    timeForWaiting,
    maximumNumberOfTimings      // number of entries in this list
  };
  RealArray timing;                                     // for timings, cpu time for some function
  aString timingName[maximumNumberOfTimings];           // name of the function being timed

// The database is used to hold parameters
mutable DataBase dbase;

CompositeGrid & cg;
GenericGraphicsInterface & gi;


protected:

  int buildDomainOptionsDialog(DialogData & dialog );
  int buildBoundaryConditionOptionsDialog(DialogData & dialog );
  int buildEigenWaveOptionsDialog(DialogData & dialog );
  int buildWaveHoltzOptionsDialog(DialogData & dialog );

  int getDomainOption(const aString & answer, DialogData & dialog );
  int getBoundaryConditionOption(const aString & answer, DialogData & dialog,IntegerArray & bcOrig );
  int getEigenWaveOption(const aString & answer, DialogData & dialog );
  int getWaveHoltzOption(const aString & answer, DialogData & dialog );

  int setupGridFunctions();
  int setupDispersiveGridFunctions();


};



#endif  
