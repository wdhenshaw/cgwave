#ifndef PLANE_INTERFACE_EXACT_SOLUTIONS
#define PLANE_INTERFACE_EXACT_SOLUTIONS


// ===============================================================================
// Class to define exact solutions to the scalar wave equation (dispersive or not)
//
//   Scattering of a plane wave from a plane material interface in 2D and 3D.
//
//   Governing equations in each material (see cgWave.tex, Section "Plane interface exact solution"):
//       rho u_tt = kappa Delta(u) - rho alphaP P_tt - rho d u_t - rho betaw u ,   P = sum_m P_m
//   (the damping d and linear term betaw are only supported for non-dispersive materials)
//       P_m,tt + b1m P_m,t + b0m P_m = (a0m u + a1m u_t)/alphaP
//
//   Jump conditions at the interface (two options):
//      tangentialJumpConditions :  [ u ] = 0,                   [ kappa u.n ] = 0
//      normalJumpConditions     :  [ rho u + rho alphaP P ] = 0, [ kappa u.n ] = 0
//
//   The solution is the imaginary part of the complex solution
//       u = a exp(i k.(x-x0)) exp(s t) + r exp(i kr.(x-x0)) exp(s t),   left (domain 0)
//       u = tau exp(i kt.(x-x0)) exp(s t),                               right (domain 1)
//       P_m = chiHat_m(s) u/alphaP
// ===============================================================================

#include "CgWave.h"
#include "DispersiveMaterialParameters.h"
// Note: <complex> is not included here since std::real would conflict with Overture's real

#define KK_DEBUG
#include "DBase.hh"
using namespace DBase;

typedef ::real LocalReal;

class PlaneInterfaceExactSolution
{

public:

enum JumpConditionsEnum
{
  tangentialJumpConditions=0,  // [u]=0, [kappa u.n]=0
  normalJumpConditions         // [rho u + rho alphaP P]=0, [kappa u.n]=0
};

PlaneInterfaceExactSolution();

~PlaneInterfaceExactSolution();

// Initialize the solution.
//   kv[3] : incident wave vector in cycles, the wave number is 2*pi*kv. We require n.kv > 0
int initialize( CompositeGrid & cg,
                DispersiveMaterialParameters & dmp1, DispersiveMaterialParameters & dmp2,
                real rho1, real kappa1, real rho2, real kappa2,
                const real *kv, real amp = 1.,
                JumpConditionsEnum jumpConditions = tangentialJumpConditions );

// Initialize the solution for the non-dispersive case (no DispersiveMaterialParameters needed).
int initialize( CompositeGrid & cg,
                real rho1, real kappa1, real rho2, real kappa2,
                const real *kv, real amp = 1.,
                JumpConditionsEnum jumpConditions = tangentialJumpConditions );

// Set the damping coefficients d and linear term coefficients betaw for the left (0) and right (1) domains
//   rho u_tt = kappa Delta(u) - rho d u_t - rho betaw u    (non-dispersive only). Call before initialize.
int setDampingAndLinearTerm( real d0, real betaw0, real d1, real betaw1 );

// Check that the solution satisfies the equations and the interface conditions
int check();

// evaluate the solution u (and polarization vectors P_m) on a grid
int eval(real t, CompositeGrid & cg, int grid,
	 realArray & ua, realArray & pv,
	 const Index & I1a, const Index &I2a, const Index &I3a,
	 int numberOfTimeDerivatives = 0 );

// evaluate the complex solution at a point x (the real solution is the imaginary part)
//    side = 0 (left) or 1 (right), or side=-1 to choose the side from the position of x 
//    u[2] (output) : real and imaginary parts of u
//    P[2*m+0], P[2*m+1] (output, optional) : real and imaginary parts of the polarization vector P_m
int evalPoint( const real x[3], real t, real u[2], int side=-1, int numberOfTimeDerivatives=0, real *P=NULL ) const;

// print the parameters that define the solution
int display() const;

private:

  // The database is a place to store parameters
  mutable DataBase dbase;

};


#endif
