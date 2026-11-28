// This file automatically generated from PlaneWaveExactSolution.bC with bpp.
// ===============================================================================
// Class to define exact solutions 
// 
//   Plane Wave or Gaussina Plane Wave Exact Solution
//
// ===============================================================================

#include "PlaneWaveExactSolution.h"

#include "ParallelUtility.h"



#define FOR_3D(i1,i2,i3,I1,I2,I3)                                       int I1Base =I1.getBase(),   I2Base =I2.getBase(),  I3Base =I3.getBase(); int I1Bound=I1.getBound(),  I2Bound=I2.getBound(), I3Bound=I3.getBound(); for(i3=I3Base; i3<=I3Bound; i3++)                                       for(i2=I2Base; i2<=I2Bound; i2++)                                     for(i1=I1Base; i1<=I1Bound; i1++)



#define evalMaterialInterfaceSolution3d EXTERN_C_NAME(evalmaterialinterfacesolution3d)
extern "C"
{

void  evalMaterialInterfaceSolution3d( const real&sr,const real&si, 
                                                                              const real&chiSum1r, const real&chiSum1i, const real&chiSum2r, const real&chiSum2i,
                                                                              const real&av,const real&nv,const real&kv,
                                                                              const real&eps1,const real&eps2,
                                                                              const real&mu1,const real&mu2,
                                                                              const real&krr,const real&kri,
                                                                              const real&ktr,const real&kti,
                                                                              real & arr, real & ari, real & atr, real & ati );

}




// ===============================================================================
/// \brief  Constructor ß
// ===============================================================================
PlaneWaveExactSolution::
PlaneWaveExactSolution()
{

  // dbase.put<int>("numberOfDimensions");

  // dbase.put<real>("amp");

  // dbase.put<real[2]>("s"); 

  // dbase.put<real>("eps1"); 
  // dbase.put<real>("mu1"); 

  // dbase.put<real>("eps2"); 
  // dbase.put<real>("mu2"); 

    
  // dbase.put<real[3]>("av");

  // dbase.put<real[3]>("arr");
  // dbase.put<real[3]>("ari");
  // dbase.put<real[3]>("atr");
  // dbase.put<real[3]>("ati");

  // dbase.put<real[3]>("krr");
  // dbase.put<real[3]>("kri");
  // dbase.put<real[3]>("ktr");
  // dbase.put<real[3]>("kti");

  // dbase.put<real[3]>("kv");
  // dbase.put<real[3]>("kvr");
  // dbase.put<real[3]>("kvi");

  // dbase.put<real[3]>("kpvr");
  // dbase.put<real[3]>("kpvi");


  // dbase.put<int>("numberOfPolarizationVectors1");

  // dbase.put<int>("numberOfPolarizationVectors2");

  // dbase.put<real>("eps1Hatr");
  // dbase.put<real>("eps1Hati");

  // dbase.put<real>("eps2Hatr");
  // dbase.put<real>("eps2Hati");

  // dbase.put<real>("chiSum1r");
  // dbase.put<real>("chiSum1i");

  // dbase.put<real>("chiSum2r");
  // dbase.put<real>("chiSum2i");

  // dbase.put<real[10]>("chi1r");
  // dbase.put<real[10]>("chi1i");

  // dbase.put<real[10]>("chi2r");
  // dbase.put<real[10]>("chi2i");

  // dbase.put<real[3]>("normalPlaneMaterialInterface");
  // dbase.put<real[3]>("x0PlaneMaterialInterface");
    
}


// ===============================================================================
/// \brief destructor 
// ===============================================================================
PlaneWaveExactSolution::
~PlaneWaveExactSolution()
{
}


// ============================================================================
// Macro to compute the (x,y) coordinates - optimized for rectangular grids
// ============================================================================

// ================================================================================================================
// Macro: assign a plane wave initial condition
// ================================================================================================================

// ===================================================================================
/// \brief Evaluate the frequency space solution (complex valued) at a single point.
/// \param x[3] (input): point to evaluate the solution
/// 
/// \param E[6] (output):  real and imaginary parts of E : [Exr,Eyr,Ezr,Exi,Eyi,Ezi]
/// \param H[6] (output):  optionally compute real and imaginary parts of H : [Hxr,Hyr,Hzr,Hxi,Hyi,Hzi]
///
/// \note: This may not be so efficient.
// ===================================================================================
// int PlaneWaveExactSolution::
// eval( real xv[3], real *Ev, real *Hv /*= NULL */  )
// {
//   const int & numberOfDimensions = dbase.get<int>("numberOfDimensions");

//   bool computeMagneticField = Hv != NULL;
//   // printF("PIES:eval: computeMagneticField=%i, numberOfDimensions=%i\n",(int)computeMagneticField,numberOfDimensions);
    
//   // const int numVars = computeMagneticField ? 12 : 6;

//   const real & a = dbase.get<real>("amp");

//   real (&normalPlaneMaterialInterface)[3] = dbase.get<real[3]>("normalPlaneMaterialInterface");
//   real (&x0PlaneMaterialInterface)[3] = dbase.get<real[3]>("x0PlaneMaterialInterface");

//   real *nv = normalPlaneMaterialInterface;
//   real *x0 = x0PlaneMaterialInterface;

//   // Here we assume that the normal points from domain 1 into domain 2
//   real nDotX = nv[0]*(xv[0]-x0[0]) + nv[1]*(xv[1]-x0[1]) + nv[2]*(xv[2]-x0[2]);
    
//   const int myDomain = nDotX > 0. ? 1 : 0;
    
//   LocalReal (&s)[2] = dbase.get<LocalReal[2]>("s");

//   real & sr = s[0], &si = s[1];
//   real (&av)[3] = dbase.get<real[3]>("av");

//   real (&kv)[3] = dbase.get<real[3]>("kv");

//   real & eps1 = dbase.get<real>("eps1");
//   real & eps2 = dbase.get<real>("eps2");
//   real & mu1 = dbase.get<real>("mu1");
//   real & mu2 = dbase.get<real>("mu2");

//   // -- these are needed to compute P : 
//   // int & numberOfPolarizationVectors1 = dbase.get<int>("numberOfPolarizationVectors1");
//   // int & numberOfPolarizationVectors2 = dbase.get<int>("numberOfPolarizationVectors2");

//   // real (&chi1r)[10] = dbase.get<real[10]>("chi1r");
//   // real (&chi1i)[10] = dbase.get<real[10]>("chi1i");

//   // real (&chi2r)[10] = dbase.get<real[10]>("chi2r");
//   // real (&chi2i)[10] = dbase.get<real[10]>("chi2i");



//   real t=0.;
//   // const real & a = dbase.get<real>("amp");
    
//   real x=xv[0]-x0[0], y=xv[1]-x0[1], z=xv[2]-x0[2]; // *** NOTE: shift point 

//   if( numberOfDimensions==2 )
//   {

//     // -- for 2d eval: 
//     real (&kvr)[3] = dbase.get<real[3]>("kvr");
//     real (&kvi)[3] = dbase.get<real[3]>("kvi");

//     real (&kpvr)[3] = dbase.get<real[3]>("kpvr");
//     real (&kpvi)[3] = dbase.get<real[3]>("kpvi");

//     real &kxr =kvr[0], &kxi=kvi[0], &kyr=kvr[1], &kyi=kvi[1];   // Incident wave number (complex)
//     real &kxpr =kpvr[0], &kxpi=kpvi[0], &kypr=kpvr[1], &kypi=kvi[1];   // 


//     // -- un-rotate the point (x,y) to the reference space and evaluate the solution 
//     real ct= nv[0], st=nv[1];  // cos(theta), sin(theta)
//     // real xa=x-x0[0], ya=y-x0[1];
//     real xa=x, ya=y;
//     x =  ct*xa + st*ya;
//     y = -st*xa + ct*ya;
                    

//     // Here are the statements to eval the solution: 
// #Include "dispersivePlaneWaveInterface.h"

//     // ---- rotate the field from the reference space to the rotated space ---
//     real Exra, Eyra;
//     real Exia, Eyia;
//     if( myDomain==0 )
//     {
//       Exra=Exr, Eyra=Eyr;
//       Exia=Exi, Eyia=Eyi;
//     }
//     else
//     {
//       Exra=Expr, Eyra=Eypr;
//       Exia=Expi, Eyia=Eypi;
//     }
//     Exr =  ct*Exra - st*Eyra;
//     Eyr =  st*Exra + ct*Eyra;
                    
//     Exi =  ct*Exia - st*Eyia;
//     Eyi =  st*Exia + ct*Eyia;
    
//     Ev[0]=Exr; Ev[1]=Eyr; Ev[2]=0.;
//     Ev[3]=Exi; Ev[4]=Eyi; Ev[5]=0.;
        
//     if( computeMagneticField )
//     {
//       for( int i=0; i<6; i++ ){ Hv[i]=0.; }  
//       if( myDomain==0 )
//       {
//         Hv[2]=Hzr;
//         Hv[5]=Hzi;
//       }
//       else
//       {
//         Hv[2]=Hzpr;
//         Hv[5]=Hzpi;
//       }
            
//     }
        
//   }
//   else
//   {
//     // -- for 3d eval: 

//     real (&arr)[3] = dbase.get<real[3]>("arr");
//     real (&ari)[3] = dbase.get<real[3]>("ari");
//     real (&atr)[3] = dbase.get<real[3]>("atr");
//     real (&ati)[3] = dbase.get<real[3]>("ati");

//     real (&krr)[3] = dbase.get<real[3]>("krr");
//     real (&kri)[3] = dbase.get<real[3]>("kri");
//     real (&ktr)[3] = dbase.get<real[3]>("ktr");
//     real (&kti)[3] = dbase.get<real[3]>("kti");
//     const real &ax=av[0], &ay=av[1], &az=av[2]; 

//     // These need to be set for the solution evaluation below:
//     real axr=ax, axi=0., ayr=ay, ayi=0., azr=az, azi=0.;
//     real arxr=arr[0], arxi=ari[0], aryr=arr[1], aryi=ari[1], arzr=arr[2], arzi=ari[2];
//     real atxr=atr[0], atxi=ati[0], atyr=atr[1], atyi=ati[1], atzr=atr[2], atzi=ati[2];
                    
//     // real kxr=twoPi*kx, kxi=0., kyr=twoPi*ky, kyi=0., kzr=twoPi*kz, kzi=0.;
//     real kxr=kv[0], kxi=0., kyr=kv[1], kyi=0., kzr=kv[2], kzi=0.;
//     real krxr=krr[0], krxi=kri[0], kryr=krr[1], kryi=kri[1], krzr=krr[2], krzi=kri[2];
//     real ktxr=ktr[0], ktxi=kti[0], ktyr=ktr[1], ktyi=kti[1], ktzr=ktr[2], ktzi=kti[2];
        

//     // Here are the statements to eval the solution: 
//     if( true )
//     {
//       // *** NOTE: Frequency domain: 
//       //*WDH Nov 2026 #Include "dispersivePlaneWaveInterfaceFreqE3d.h"
//       OV_ABORT("finish me for cgWave");


//       #Include "dispersivePlaneWaveInterface3d.h"

//       if( myDomain==0 )
//       {
//         Ev[0]=Exr; Ev[1]=Eyr; Ev[2]=Ezr;
//         Ev[3]=Exi; Ev[4]=Eyi; Ev[5]=Ezi;
//       }
//       else
//       {
//         Ev[0]=Etxr; Ev[1]=Etyr; Ev[2]=Etzr;
//         Ev[3]=Etxi; Ev[4]=Etyi; Ev[5]=Etzi;
//       }
//     }
        
//     if( computeMagneticField )
//     {
//       // Here is the computation of H 
//       // *** NOTE: Frequency domain: 
//       // wdh Nov 2026 #Include "dispersivePlaneWaveInterfaceFreqH3d.h"
//       OV_ABORT("finish me for cgWave");

//       // old #Include "dispersivePlaneWaveInterfaceH3d.h"

//       // printF(" myDomain=%i: Hz=(%g,%g) Htz=(%g,%g)\n",myDomain,Hzr,Hzi,Htzr,Htzi);
            
//       // if( myDomain==0 )
//       // {
//       //   Hv[0]=Hxr; Hv[1]=Hyr; Hv[2]=Hzr;
//       //   Hv[3]=Hxi; Hv[4]=Hyi; Hv[5]=Hzi;
//       // }
//       // else
//       // {
//       //   Hv[0]=Htxr; Hv[1]=Htyr; Hv[2]=Htzr;
//       //   Hv[3]=Htxi; Hv[4]=Htyi; Hv[5]=Htzi;
//       // }

//     }

        
//   }
        
//   return 0;
// }







// ==========================================================================================
/// \brief  Evaluate the solution and save in an array.
///
/// \param numberOfTimeDerivatives (input) : evaluate this many time-derivatives of the solution.
// ==========================================================================================
int PlaneWaveExactSolution::
eval(real t, CompositeGrid & cg, int grid, 
          realArray & ua, realArray & pv,
          const Index & I1a, const Index &I2a, const Index &I3a, 
          int numberOfTimeDerivatives /* = 0 */ )
{

  // domain number for this grid: 
    const int myDomain = cg.domainNumber(grid);


    if( t <= 0. )
        printF("--PlaneWaveExactSolution--  eval on grid=%i, domain=%i, at t=%9.3e\n",grid,myDomain,t);

    MappedGrid & mg = cg[grid];
    const int numberOfDimensions = cg.numberOfDimensions();
    
    
    OV_GET_SERIAL_ARRAY(real,ua,uLocal);

    Index I1=I1a, I2=I2a, I3=I3a;
    bool ok = ParallelUtility::getLocalArrayBounds(ua,uLocal,I1,I2,I3,1);   
    if( !ok ) return 0;  // no points on this processor (NOTE: no communication should be done after this point)

  // -- we optimize for Cartesian grids (we can avoid creating the vertex array)
    const bool isRectangular=mg.isRectangular();
    if( !isRectangular )
        mg.update(MappedGrid::THEvertex | MappedGrid::THEcenter);

    OV_GET_SERIAL_ARRAY_CONDITIONAL(real,mg.center(),xLocal,!isRectangular); // *wdh* added conditional, Nov 21, 2020

    real dvx[3]={1.,1.,1.}, xab[2][3]={{0.,0.,0.},{0.,0.,0.}};
    int iv0[3]={0,0,0}; //
    int iv[3], &i1=iv[0], &i2=iv[1], &i3=iv[2];  // NOTE: iv[0]==i1, iv[1]==i2, iv[2]==i3
    real xv[3]={0.,0.,0.};
    if( isRectangular )
    {
        mg.getRectangularGridParameters( dvx, xab );
        for( int dir=0; dir<mg.numberOfDimensions(); dir++ )
        {
            iv0[dir]=mg.gridIndexRange(0,dir);
            if( mg.isAllCellCentered() )
                xab[0][dir]+=.5*dvx[dir];  // offset for cell centered
        }
    }
  // This macro defines the grid points for rectangular grids:
#undef XC
#define XC(iv,axis) (xab[0][axis]+dvx[axis]*(iv[axis]-iv0[axis]))

    
const real & a = dbase.get<real>("amp");

//   LocalReal (&s)[2] = dbase.get<LocalReal[2]>("s");

//   real & sr = s[0], &si = s[1];
//   real (&av)[3] = dbase.get<real[3]>("av");

//   real (&kv)[3] = dbase.get<real[3]>("kv");

//   real & eps1 = dbase.get<real>("eps1");
//   real & eps2 = dbase.get<real>("eps2");
//   real & mu1 = dbase.get<real>("mu1");
//   real & mu2 = dbase.get<real>("mu2");

//   // -- for 2d eval: 

//   real (&kvr)[3] = dbase.get<real[3]>("kvr");
//   real (&kvi)[3] = dbase.get<real[3]>("kvi");

//   real (&kpvr)[3] = dbase.get<real[3]>("kpvr");
//   real (&kpvi)[3] = dbase.get<real[3]>("kpvi");

//   real &kxr =kvr[0], &kxi=kvi[0], &kyr=kvr[1], &kyi=kvi[1];   // Incident wave number (complex)
//   real &kxpr =kpvr[0], &kxpi=kpvi[0], &kypr=kpvr[1], &kypi=kvi[1];   // 


//   int & numberOfPolarizationVectors1 = dbase.get<int>("numberOfPolarizationVectors1");
//   int & numberOfPolarizationVectors2 = dbase.get<int>("numberOfPolarizationVectors2");

//   real (&chi1r)[10] = dbase.get<real[10]>("chi1r");
//   real (&chi1i)[10] = dbase.get<real[10]>("chi1i");

//   real (&chi2r)[10] = dbase.get<real[10]>("chi2r");
//   real (&chi2i)[10] = dbase.get<real[10]>("chi2i");

//   // -- for 3d eval: 

//   real (&arr)[3] = dbase.get<real[3]>("arr");
//   real (&ari)[3] = dbase.get<real[3]>("ari");
//   real (&atr)[3] = dbase.get<real[3]>("atr");
//   real (&ati)[3] = dbase.get<real[3]>("ati");

//   real (&krr)[3] = dbase.get<real[3]>("krr");
//   real (&kri)[3] = dbase.get<real[3]>("kri");
//   real (&ktr)[3] = dbase.get<real[3]>("ktr");
//   real (&kti)[3] = dbase.get<real[3]>("kti");



//   real (&normalPlaneMaterialInterface)[3] = dbase.get<real[3]>("normalPlaneMaterialInterface");
//   real (&x0PlaneMaterialInterface)[3] = dbase.get<real[3]>("x0PlaneMaterialInterface");

//   real *nv = normalPlaneMaterialInterface;
//   real *x0 = x0PlaneMaterialInterface;


//   // -- Store components here: 
//   const int ex=0, ey=1, ez=2;
//   const int hx=3, hy=4, hz=numberOfDimensions==2 ? 2 :  5;

//   if( computeMagneticField && numberOfDimensions==3 && ua.getLength(3)<6 )
//   {
//     printF(" PlaneWaveExactSolution::ERROR: Not enough spacein ua to hold the H field\n");
//     OV_ABORT("error");
//   }
    

//   // --- Get Arrays for the dispersive model ----

//   // realMappedGridFunction & pCur = getDispersionModelMappedGridFunction( grid,current );
//   RealArray pLocal;
//   if( (myDomain==0 && numberOfPolarizationVectors1>0) ||
//       (myDomain==1 && numberOfPolarizationVectors2>0)  )
//   {
//     OV_GET_SERIAL_ARRAY(real, pv,pLoc);
//     pLocal.reference(pLoc);
//   }

        
//   real x,y,z=0.;
//   if( numberOfTimeDerivatives==0 )
//   {
//     if( numberOfDimensions==2 )
//     {
//       // ----------- 2D --------------
//       FOR_3D(i1,i2,i3,I1,I2,I3)
//       {
//         if( !isRectangular )
//         {
//           x= xLocal(i1,i2,i3,0)-x0[0];   // shift point to reference coordinates 
//           y= xLocal(i1,i2,i3,1)-x0[1];
//         }
//         else
//         {
//           x=XC(iv,0)-x0[0];
//           y=XC(iv,1)-x0[1];
//         }

//         // -- un-rotate the point (x,y) to the reference space and evaluate the solution 
//         real ct= nv[0], st=nv[1];  // cos(theta), sin(theta)
//         // real xa=x-x0[0], ya=y-x0[1];
//         real xa=x, ya=y;
//         x =  ct*xa + st*ya;
//         y = -st*xa + ct*ya;
                    

//         // Here are the statements to eval the solution: 
// #Include "dispersivePlaneWaveInterface.h"

//         // ---- rotate the field from the reference space to the rotated space ---
//         real Exra=Exr, Eyra=Eyr;
//         Exr =  ct*Exra - st*Eyra;
//         Eyr =  st*Exra + ct*Eyra;
                    
//         real Exia=Exi, Eyia=Eyi;
//         Exi =  ct*Exia - st*Eyia;
//         Eyi =  st*Exia + ct*Eyia;
                    
//         real Expra=Expr, Eypra=Eypr;
//         Expr =  ct*Expra - st*Eypra;
//         Eypr =  st*Expra + ct*Eypra;
                    
//         real Expia=Expi, Eypia=Eypi;
//         Expi =  ct*Expia - st*Eypia;
//         Eypi =  st*Expia + ct*Eypia;
                    

                    
//         if( false )
//         {
//           printF("(i1,i2)=(%3i,%3i): kNorm=%g, kpNorm=%g, kappa=(%g,%g) beta=(%g,%g)\n",
//                  i1,i2,kNorm,kpNorm,kappar,kappai,betar,betai);
//           printF("    : eps1=%g, eps2=%g, r=(%g,%g) tau=(%g,%g) \n",eps1,eps2,rr,ri,taur,taui);
//           // printF("    : chiSum1=(%g,%g) chiSum2=(%g,%g) \n",chiSum1r,chiSum1i,chiSum2r,chiSum2i);
//           printF("    : Exr=%g, Eyr=%g, Exi=%g, Eyi=%g Hzr=%g Hzi=%g\n",Exr,Eyr,Exi,Eyi,Hzr,Hzi);
//           printF("    : Expr=%g, Eypr=%g, Expi=%g, Eypi=%g Hzpr=%g Hzpi=%g\n",Expr,Eypr,Expi,Eypi,Hzpr,Hzpi);

//           OV_ABORT("finish me");
//         }
                    

//         if( myDomain==0 )
//         {
//           uLocal(i1,i2,i3,ex) = Exr;
//           uLocal(i1,i2,i3,ey) = Eyr;
//           uLocal(i1,i2,i3,hz) = Hzr;

//           for( int iv=0; iv<numberOfPolarizationVectors1; iv++ )
//           {
//             const int pc= iv*numberOfDimensions;
//             pLocal(i1,i2,i3,pc  ) = eps1*( chi1r[iv]*Exr - chi1i[iv]*Exi );
//             pLocal(i1,i2,i3,pc+1) = eps1*( chi1r[iv]*Eyr - chi1i[iv]*Eyi );
//           }

//         }
//         else
//         {
//           uLocal(i1,i2,i3,ex) = Expr;
//           uLocal(i1,i2,i3,ey) = Eypr;
//           uLocal(i1,i2,i3,hz) = Hzpr;
//           for( int iv=0; iv<numberOfPolarizationVectors2; iv++ )
//           {
//             const int pc= iv*numberOfDimensions;
//             pLocal(i1,i2,i3,pc  ) = eps2*( chi2r[iv]*Expr - chi2i[iv]*Expi );
//             pLocal(i1,i2,i3,pc+1) = eps2*( chi2r[iv]*Eypr - chi2i[iv]*Eypi );
//           }
//         }

//       }
//     }
//     else
//     {
//       // -----------------------------
//       // ----------- 3D --------------
//       // -----------------------------

//       const real &ax=av[0], &ay=av[1], &az=av[2]; 

//       // These need to be set for the solution evaluation below:
//       real axr=ax, axi=0., ayr=ay, ayi=0., azr=az, azi=0.;
//       real arxr=arr[0], arxi=ari[0], aryr=arr[1], aryi=ari[1], arzr=arr[2], arzi=ari[2];
//       real atxr=atr[0], atxi=ati[0], atyr=atr[1], atyi=ati[1], atzr=atr[2], atzi=ati[2];
                    
//       // real kxr=twoPi*kx, kxi=0., kyr=twoPi*ky, kyi=0., kzr=twoPi*kz, kzi=0.;
//       real kxr=kv[0], kxi=0., kyr=kv[1], kyi=0., kzr=kv[2], kzi=0.;
//       real krxr=krr[0], krxi=kri[0], kryr=krr[1], kryi=kri[1], krzr=krr[2], krzi=kri[2];
//       real ktxr=ktr[0], ktxi=kti[0], ktyr=ktr[1], ktyi=kti[1], ktzr=ktr[2], ktzi=kti[2];


//       FOR_3D(i1,i2,i3,I1,I2,I3)
//       { 
//         if( !isRectangular )
//         {
//           x= xLocal(i1,i2,i3,0)-x0[0];
//           y= xLocal(i1,i2,i3,1)-x0[1];
//           z= xLocal(i1,i2,i3,2)-x0[2];
//         }
//         else
//         {
//           x=XC(iv,0)-x0[0];
//           y=XC(iv,1)-x0[1];
//           z=XC(iv,2)-x0[2];
//         }

//         // Here are the statements to eval the time-dependent solution: 
//         #Include "dispersivePlaneWaveInterface3d.h"

//         if( myDomain==0 )
//         {
//           uLocal(i1,i2,i3,ex) = Exr;
//           uLocal(i1,i2,i3,ey) = Eyr;
//           uLocal(i1,i2,i3,ez) = Ezr;

//           for( int iv=0; iv<numberOfPolarizationVectors1; iv++ )
//           {
//             const int pc= iv*numberOfDimensions;
//             pLocal(i1,i2,i3,pc  ) = eps1*( chi1r[iv]*Exr - chi1i[iv]*Exi );
//             pLocal(i1,i2,i3,pc+1) = eps1*( chi1r[iv]*Eyr - chi1i[iv]*Eyi );
//             pLocal(i1,i2,i3,pc+2) = eps1*( chi1r[iv]*Ezr - chi1i[iv]*Ezi );
//           }

//         }
//         else
//         {
//           uLocal(i1,i2,i3,ex) = Etxr;
//           uLocal(i1,i2,i3,ey) = Etyr;
//           uLocal(i1,i2,i3,ez) = Etzr;
//           for( int iv=0; iv<numberOfPolarizationVectors2; iv++ )
//           {
//             const int pc= iv*numberOfDimensions;
//             pLocal(i1,i2,i3,pc  ) = eps2*( chi2r[iv]*Etxr - chi2i[iv]*Etxi );
//             pLocal(i1,i2,i3,pc+1) = eps2*( chi2r[iv]*Etyr - chi2i[iv]*Etyi );
//             pLocal(i1,i2,i3,pc+2) = eps2*( chi2r[iv]*Etzr - chi2i[iv]*Etzi );
//           }
//         }
                    

//         if( computeMagneticField )
//         {
//           // Here are the statements to eval the time-dependent solution: 
//           // wdh Nov 2026 #Include "dispersivePlaneWaveInterfaceH3d.h"
//           OV_ABORT("finish me for CgWave");
//           // if( myDomain==0 )
//           // {
//           //   uLocal(i1,i2,i3,hx) = Hxr;
//           //   uLocal(i1,i2,i3,hy) = Hyr;
//           //   uLocal(i1,i2,i3,hz) = Hzr;
//           // }
//           // else
//           // {
//           //   uLocal(i1,i2,i3,hx) = Htxr;
//           //   uLocal(i1,i2,i3,hy) = Htyr;
//           //   uLocal(i1,i2,i3,hz) = Htzr;
//           // }
//         }
                

//       } // end FOR
            

                
//     }
//   }
//   else
//   {
//     OV_ABORT("ERROR: numberOfTimeDerivatives != 0 ");
        
//   } // end if number of time derivatives 
        
    

    return 0;

}






