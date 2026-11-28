// ====================================================================================
///  \file testExact.C
///  \brief test program for exact solutions 
// ===================================================================================


#include "Overture.h"
#include "PlotStuff.h"
#include "DispersiveMaterialParameters.h"
#include "display.h"


// #include "SphereExactSolutions.h"

#include "PlaneInterfaceExactSolution.h"

// #include "SlabsExactSolution.h"

// #include "NonlinearExactSolution.h"

typedef ::real LocalReal;
typedef ::real OV_real;

int computeS( const LocalReal epsHat[2], const LocalReal muHat[2], const LocalReal br,
              LocalReal & sr, LocalReal & si, LocalReal & kr, LocalReal & ki  );

int 
main(int argc, char *argv[]) 
{
  Overture::start(argc,argv);  // initialize Overture and A++/P++

  printF("Usage: testExact -option=[0|1|2|3|4|5|6|7] -g=<grid>  -dm=[none|gdm] -nlm=mla -matFile1=<s> -matFile2=<> ...\n"
         "              -computeOption=[0|1}  -kx=<f> -ky=<f> -kz=<f> -npv1=[0|1] -npv2=[0|1]\n"
         "  option =  0 : pec sphere\n"
         "            1 : dispersive sphere\n"
         "            2 : plane interface 2d\n"
         "            3 : plane interface 3d\n"
         "            4 : BA plane interface 2d\n"
         "            5 : BA plane interface 2d\n"
         "            6 : slabs\n"
         "            7 : Nonlinear Multilevel Atomic System\n"
         " computeOption : for BA plane interface, 0=computeComplexFrequency, 1=computeComplexWaveNumber\n"
         " [kx,ky,kz] : wave-number for BA plane interface\n"
         " Plane interface (options 2,3) for the scalar wave equation:\n"
         "   -npv1=[0|1] -npv2=[0|1] : number of polarization vectors in domain 1 and 2 (with -dm=gdm)\n"
         "   -jump=[t|n] : tangential jump conditions [u]=0 or normal jump conditions [rho u + rho alphaP P]=0\n"
         "   -rho1=<f> -kappa1=<f> -rho2=<f> -kappa2=<f> : material parameters in domain 1 and 2\n"
          );

  const int pecSphere=0, dispersiveSphere=1, planeInterface2D=2, planeInterface3D=3, BAplaneInterface2D=4,
    BAplaneInterface3D=5, slabs=6, nonlinearSlabs=7;
  int option = pecSphere;  
  option = dispersiveSphere;

  option=planeInterface2D;

  aString nameOfGridFile="";

  int plotOption=true;
  const int none=0, gdm=1, mla=1;
  int dispersionModel =none;
  int nonlinearModel = none;

  int npv1=1;  // number of polarization vectors in domain 1
  int npv2=1;  // number of polarization vectors in domain 2
  aString jumpOption="t"; // plane interface: t=tangential, n=normal jump conditions
  real rho1=1., kappa1=1., rho2=2., kappa2=1.;  // plane interface: material parameters
  
  aString matFile1="baAir.txt";
  aString matFile2="baAir.txt";
  int computeOption=0; // for BA, 0=computeComplexFrequency, 1=computeComplexWaveNumber
  real kx=1., ky=1., kz=0.;
  
  int numSlabs=1;  // for SlabsExactSolution
     
  // char buff[180];
  int len=0;
  if( argc > 1 )
  { // look at arguments for "-noplot" or "-cfl=<value>"
    aString line;
    for( int i=1; i<argc; i++ )
    {
      line=argv[i];
      if( line=="-noplot" || line=="noplot" )
      {
        plotOption=false;
      }
      else if( len=line.matches("-option=") )
      {
        sScanF(line(len,line.length()-1),"%i",&option);
        printF("option = %i\n",option);
      }
      else if( len=line.matches("-numSlabs=") )
      {
        sScanF(line(len,line.length()-1),"%i",&numSlabs);
        printF("numSlabs = %i\n",numSlabs);
      }
      else if( len=line.matches("-computeOption=") )
      {
        sScanF(line(len,line.length()-1),"%i",&computeOption);
        printF("computeOption = %i\n",computeOption);
      }
      else if( len=line.matches("-matFile1=") )
      {
        matFile1=line(len,line.length()-1);
        printF("matFile1 = %s\n",(const char*)matFile1);
      }
      else if( len=line.matches("-matFile2=") )
      {
        matFile2=line(len,line.length()-1);
        printF("matFile2 = %s\n",(const char*)matFile2);
      }
      else if( len=line.matches("-kx=") )
      {
        sScanF(line(len,line.length()-1),"%e",&kx);
        printF("kx = %g\n",kx);
      }
      else if( len=line.matches("-ky=") )
      {
        sScanF(line(len,line.length()-1),"%e",&ky);
        printF("ky = %g\n",ky);
      }
      else if( len=line.matches("-kz=") )
      {
        sScanF(line(len,line.length()-1),"%e",&kz);
        printF("kz = %g\n",kz);
      }
      else if( len=line.matches("-g=") )
      {
        nameOfGridFile=line(len,line.length()-1);
        printF("nameOfGridFile=[%s]\n",(const char*)nameOfGridFile);
      }
      else if( len=line.matches("-dm=gdm") )
      {
        dispersionModel=gdm;
        printF("Setting dispersionModel=gdm\n");
      }
      else if( len=line.matches("-npv1=") )
      {
        sScanF(line(len,line.length()-1),"%i",&npv1);
        printF("npv1 = %i\n",npv1);
      } 
      else if( len=line.matches("-npv2=") )
      {
        sScanF(line(len,line.length()-1),"%i",&npv2);
        printF("npv2 = %i\n",npv2);
      }              
      else if( len=line.matches("-jump=") )
      {
        jumpOption=line(len,line.length()-1);
        printF("jumpOption = %s\n",(const char*)jumpOption);
      }
      else if( len=line.matches("-rho1=") )
      {
        sScanF(line(len,line.length()-1),"%e",&rho1);
        printF("rho1 = %g\n",rho1);
      }
      else if( len=line.matches("-kappa1=") )
      {
        sScanF(line(len,line.length()-1),"%e",&kappa1);
        printF("kappa1 = %g\n",kappa1);
      }
      else if( len=line.matches("-rho2=") )
      {
        sScanF(line(len,line.length()-1),"%e",&rho2);
        printF("rho2 = %g\n",rho2);
      }
      else if( len=line.matches("-kappa2=") )
      {
        sScanF(line(len,line.length()-1),"%e",&kappa2);
        printF("kappa2 = %g\n",kappa2);
      }
      else if( len=line.matches("-nlm=mla") )
      {
        nonlinearModel=mla;
        printF("Setting nonlinearModel=mla\n");
      }
     
    }
  }





  if( nameOfGridFile == "" )
  {
    // -- default grid names ---
    if( option==pecSphere )
      nameOfGridFile="sphereInABoxGride2.order2.hdf";
    else if( option==dispersiveSphere )
      nameOfGridFile="solidSphereInABoxe2.order2.hdf";
    else if( option==planeInterface2D || option== BAplaneInterface2D )
      nameOfGridFile="twoSquaresInterfacee8.order2.hdf";
    else if( option==planeInterface3D || option==BAplaneInterface3D )
      nameOfGridFile= "twoBoxesInterfacee4.order2.hdf";
    else if( option==slabs )
    {
      if( numSlabs==1 )
      {
        nameOfGridFile="slabsGrid2d1Blockse4.order4.hdf";
      }
      else if( numSlabs==2 )
      {
        nameOfGridFile="slabsGrid2d2Blockse4.order4.hdf";
      }
      else if( numSlabs==3 )
      {
        nameOfGridFile="slabsGrid2d3Blockse4.order4.hdf";
      }
      else if( numSlabs==4 )
      {
        nameOfGridFile="slabsGrid2d4Blockse4.order4.hdf";
      }
      else
      {
              OV_ABORT("ERROR: numSlabs");
      }
       // nameOfGridFile= "blockGride4.order2.hdf";   
    }
    else if (option==nonlinearSlabs) // 
    {
      if (numSlabs==1)
      {
        nameOfGridFile="square8.order2.hdf";
      }
      else
      {
        OV_ABORT("ERROR: numSlabs");
      }
    }
    else
    {
      OV_ABORT("ERROR: unknown option");
    }
  }
  


  CompositeGrid cg;
  getFromADataBase(cg,nameOfGridFile); // read in the grid with the default loadBalancer

  cg.update(MappedGrid::THEmask | GridCollection::THEdomain); // create CG's for each domain
    

  real a=1.;  // radius

  real k=1;  // wave number 
  real kr = twoPi*k, ki=0.;
  real sr=0., si = -kr;  // s = sr + I*si 
  
  if( option==dispersiveSphere )
  {
    sr=.1;  // TEST complex s 
  }

  real sc[2]={sr,si};   // real and imaginary parts

  real kc[2]={kr,ki};   // real and imaginary parts
  
  // Outside: 
  real eps0[2]={1.,0.1};   // real and imaginary parts
  real mu0[2] ={1.,0.};   // real and imaginary parts

  // Inside: 
  // real eps1[2]={4.,0.};   // real and imaginary parts
  real eps1[2]={.25,0.};   // real and imaginary parts
  real mu1[2] ={1.,0.};   // real and imaginary parts


  if( option==pecSphere || option==dispersiveSphere )
  {
    /* ------
    SphereExactSolutions ses;
    

    // --- Scattering from a PEC sphere currently assumes beta = real
    // 
    //      beta^2 = (m k)^2 = - s^2 epsHat muHat = br^2  = REAL 
    // Then s^2 = kr/sqrt( -epsHat*muHat )
    if( option==pecSphere )
    {
      real betar = kr;

      computeS( eps0, mu0, betar, sr,si, kr,ki );
      sc[0]=sr; sc[1]=si;
      kc[0]=kr; kc[1]=ki;
    
      printF("PEC sphere: s=[%g,%g]\n",sr,si);

    }
  
    
    ses.initialize( cg.numberOfDomains(), a, sc,kc, eps0, mu0, eps1, mu1 );

    if( true )
    {
      real x[3] ={1.,1.,1.}; // 
      real Ev[6], Hv[6];
      ses.eval( x,Ev,Hv );
      printF("\n RESULT: x=(%g,%g,%g) Ev=(%g,%g,%g,%g,%g,%g)\n",x[0],x[1],x[2],Ev[0],Ev[1],Ev[2],Ev[3],Ev[4],Ev[5]);
      printF("                        Hv=(%g,%g,%g,%g,%g,%g)\n",               Hv[0],Hv[1],Hv[2],Hv[3],Hv[4],Hv[5]);
    }
    if( true )
    {
      real x[3] ={.5,.5,.5}; // 
      real Ev[6], Hv[6];
      ses.eval( x,Ev,Hv );
      printF("\n RESULT: x=(%g,%g,%g) Ev=(%g,%g,%g,%g,%g,%g)\n",x[0],x[1],x[2],Ev[0],Ev[1],Ev[2],Ev[3],Ev[4],Ev[5]);
      printF("                        Hv=(%g,%g,%g,%g,%g,%g)\n",               Hv[0],Hv[1],Hv[2],Hv[3],Hv[4],Hv[5]);
  
    }
  
    // --- check the solution ---
    ses.check();

    Range all;
    int nc=6;  // real and imaginary parts of [Ex,Ey,Ez] 
    realCompositeGridFunction u(cg,all,all,all,nc);
    u=0.;
  
    u.setName("E");
    u.setName("Exr",0);
    u.setName("Eyr",1);
    u.setName("Ezr",2);

    u.setName("Exi",3);
    u.setName("Eyi",4);
    u.setName("Ezi",5);
  
    u=0.;

    real time0=getCPU();
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
      ses.eval( u[grid], cg.domainNumber(grid),grid  );
    }
    real time=getCPU()-time0;
    printF("Time to evaluate on the grid = %10.2e (s)\n",time);

    // GenericGraphicsInterface & gi = *Overture::getGraphicsInterface("texact",plotOption,argc,argv);

    bool openGraphicsWindow=TRUE;
    PlotStuff gi(openGraphicsWindow,"texact");  // create a PlotStuff object
    PlotStuffParameters psp;                      // This object is used to change plotting parameters
  

    psp.set(GI_TOP_LABEL,sPrintF("Dielectric Sphere"));
    // PlotIt::plot(gi,cg,psp);

    PlotIt::contour(gi,u,psp);

    ---- */
  }
  else if( option==planeInterface2D || option==planeInterface3D )
  {
    // --------------- PLANE MATERIAL INTERFACE (scalar wave equation) ---------------
    
    PlaneInterfaceExactSolution pes;
   
    DispersiveMaterialParameters dmp1, dmp2;

    // incident wave vector (in cycles), we need n.k > 0 
    real kv[3]={1.,.5,0.};
    if( cg.numberOfDimensions()==3 )
      kv[2]=.5;

    if( dispersionModel==gdm )
    {
      // Note: only 0 or 1 polarization vectors are currently supported in testExact
      if( npv1<0 || npv1>1 || npv2<0 || npv2>1 )
      {
        printF("testExact:ERROR: npv1=%d and npv2=%d must be 0 or 1\n",npv1,npv2);
        OV_ABORT("error");
      }
      int eqn=0;
      if( npv1>0 )
      {
        int numPolarizationVectors1=1;
        real a0=1., a1=.1, b0=1.5, b1=.05;
        dmp1.setNumberOfPolarizationVectors( numPolarizationVectors1 );
        dmp1.setParameters( eqn,a0,a1,b0,b1 );       
      }
       
      if( npv2>0 )  
      {   
        int numPolarizationVectors2=1;
        real a0=1.5, a1=.2, b0=1.25, b1=.1;
        dmp2.setNumberOfPolarizationVectors( numPolarizationVectors2 );
        dmp2.setParameters( eqn,a0,a1,b0,b1 );    
      }   
    }

    PlaneInterfaceExactSolution::JumpConditionsEnum jumpConditions = 
      jumpOption=="n" ? PlaneInterfaceExactSolution::normalJumpConditions :
                        PlaneInterfaceExactSolution::tangentialJumpConditions;
    real amp=1.;
    if( dispersionModel==gdm )
      pes.initialize( cg, dmp1,dmp2, rho1,kappa1, rho2,kappa2, kv, amp, jumpConditions );
    else
      pes.initialize( cg, rho1,kappa1, rho2,kappa2, kv, amp, jumpConditions );  // non-dispersive version

    int numFailed = pes.check();

    Range all;
    realCompositeGridFunction u(cg,all,all,all,1);
    u=0.;
    u.setName("u");
    u.setName("u",0);
    
    const int npvMax=max(1,max(npv1,npv2));
    realCompositeGridFunction pv(cg,all,all,all,npvMax);
    pv=0.;
    pv.setName("P");

    // evaluate the solution on the grid 
    real t=0.;
    real uMax=0.;
    for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
    {
      Index I1,I2,I3;
      getIndex(cg[grid].dimension(),I1,I2,I3);
      pes.eval( t, cg, grid, u[grid], pv[grid],I1,I2,I3 );
      OV_GET_SERIAL_ARRAY(real,u[grid],uLocal);
      uMax=max(uMax,max(fabs(uLocal)));
    }
    printF("testExact: plane interface: max |u| on the grid at t=%g is %9.3e\n",t,uMax);
    printF("testExact: plane interface: %s\n",(numFailed==0 ? "check PASSED" : "check FAILED"));

    if( plotOption )
    {
      bool openGraphicsWindow=TRUE;
      PlotStuff gi(openGraphicsWindow,"texact");  // create a PlotStuff object
      PlotStuffParameters psp;                      // This object is used to change plotting parameters

      real dt=.1;
      const int numSteps=11;
      for( int step=0; step<numSteps; step++ )
      {
        real t = dt*step;
       
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
          Index I1,I2,I3;
          getIndex(cg[grid].dimension(),I1,I2,I3);
          pes.eval( t, cg, grid, u[grid], pv[grid],I1,I2,I3 );
        }
       
        gi.erase();
        psp.set(GI_TOP_LABEL,sPrintF("Plane Material Interface t=%g",t));
        if( step==0 || step==(numSteps-1) )
          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,false);      
        else
          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,true);      

        PlotIt::contour(gi,u,psp);

        gi.redraw(TRUE);
      }
    }

  }


  else if( option==slabs )
  {
    /* -----

    bool openGraphicsWindow=false;
    PlotStuff gi(openGraphicsWindow,"texactSlabs");  // create a PlotStuff object


    // ses.evalTest();
    // ** old ** ses.initialize();

    // MxParameters parameters;  // parameters class

    // New way: compute solution in C++ code  **finish me**
    // parameters.dbase.put<std::vector<DispersiveMaterialParameters> >("dispersiveMaterialParameters");

    // std::vector<DispersiveMaterialParameters> & dispersiveMaterialParameters =
    //        parameters.dbase.get<std::vector<DispersiveMaterialParameters> >("dispersiveMaterialParameters");

    std::vector<DispersiveMaterialParameters> dispersiveMaterialParameters;

    int numberOfDomains= numSlabs+2; 
    aString matFile[10];
    matFile[                0]="baMatIsoEps1.txt";
    matFile[                1]="baMatIsoEps2.txt";
    matFile[                2]="baMatIsoEps8.txt";
    matFile[                3]="baMatIsoEps3.txt";
    matFile[                4]="baMatIsoEps5.txt";
    matFile[numberOfDomains-1]="baMatIsoEps1.txt";
    
    // ={ "baMatIsoEps1.txt", "baMatIsoEps2.txt", "baMatIsoEps1.txt" };  // 


    dispersiveMaterialParameters.resize(numberOfDomains);
    for( int m=0; m<numberOfDomains; m++ )
    {
      DispersiveMaterialParameters & dmp = dispersiveMaterialParameters[m];
      // aString materialType = "bianisotropic";
      dmp.setMaterialType( DispersiveMaterialParameters::bianisotropic );
      // dmp.setScales( velocityScale,lengthScale );
      dmp.readFromFile( matFile[m] );
    }
    

    RealArray kvI(3); kvI=0.;
    LocalReal kx=1., ky=.5;
    kvI(0)=kx*twoPi; kvI(1)=ky*twoPi;
    
    real omega = twoPi;  // is this correct ? 
    int solveForAllFields=0;

    SlabsExactSolution ses;
    ses.initialize( cg,numberOfDomains,dispersiveMaterialParameters,omega,kvI,solveForAllFields );
    

    // ---- plot the solution over time ----
    if( true )
    {
      gi.createWindow("texactSlabs");

      PlotStuffParameters psp;                      // This object is used to change plotting parameters
  
      int numberOfTimeDerivatives=0;
    
      cg.update(MappedGrid::THEvertex | MappedGrid::THEcenter);

      Range all;
      int nc= cg.numberOfDimensions()==2 ? 3 : 6;  //  [Ex,Ey,Hz] or [Ex,Ey,Ez, Hx,Hy,Hz ] 
      realCompositeGridFunction u(cg,all,all,all,nc);
      u=0.;
  
      u.setName("E");
      u.setName("Ex",0);
      u.setName("Ey",1);
      if( cg.numberOfDimensions()==2 )
        u.setName("Hz",2);
      else
      {
        u.setName("Ez",2);
        u.setName("Hx",3);
        u.setName("Hy",4);
        u.setName("Hz",5);
      }
     
      int npvMax=4;
      realCompositeGridFunction pv(cg,all,all,all,npvMax);


      real dt=.1;
      const int numSteps=11;
      for( int step=0; step<numSteps; step++ )
      {
        real t = dt*step;
     
        for( int grid=0; grid<cg.numberOfComponentGrids(); grid++ )
        {
          Index I1,I2,I3;
          getIndex(cg[grid].dimension(),I1,I2,I3);

          bool computeMagneticField=true;
          // ses.eval( t, cg, grid, u[grid], pv[grid],I1,I2,I3, 0, computeMagneticField);
          realArray pvg;
          ses.eval( t, cg, grid, u[grid], pvg,I1,I2,I3, 0, computeMagneticField);

        }

        gi.erase();
        psp.set(GI_TOP_LABEL,sPrintF("SLAB Solution t=%5.2f",t));
        // PlotIt::plot(gi,cg,psp);
        if( step==0 || step==(numSteps-1) )
          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,false);      
        else
          psp.set(GI_PLOT_THE_OBJECT_AND_EXIT,true);      

        PlotIt::contour(gi,u,psp);

        gi.redraw(TRUE);
      
      }
    }
    ---- */

  }
  else
  {
    OV_ABORT("error: unknown option");
  }
  
  Overture::finish(); 
  return 0;
   
}



// Include complex down here to minimize name conflicts
#include <complex>


// ====================================================================================
/// \brief Given a real value for beta (PEC sphere case), compute complex k and s
// 
// Compute (sr,si) = beta/sqrt(eps*mu) (Complex) 
//   beta^2 = - s^2 eps*mu
//   beta = k*m
// 
//   m = sqrt(eps*mu) 
//   s = +- beta/sqrt( -eps*mu )
//   k = beta/m; 
// ====================================================================================
int computeS( const LocalReal epsHat[2], const LocalReal muHat[2], const LocalReal beta,
              LocalReal & sr, LocalReal & si,  LocalReal & kr, LocalReal & ki  )
{
  std::complex<LocalReal> m,eps,mu,s,k;

  std::complex<LocalReal> I(0.0,1.0);
   
  eps = epsHat[0] + I*epsHat[1]; // complex eps 
  mu  = muHat[0]  + I*muHat[1];
  
  s = beta/sqrt(-eps*mu);  
  if( std::imag(s)>0. ){ s=-s; } // choose root with si < 0 
   
  sr = std::real(s);
  si = std::imag(s);

  m = sqrt( eps*mu );  // complex index of refraction 
  k = beta/m;
  
  kr = std::real(k);
  ki = std::imag(k);
}
