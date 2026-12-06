#ifndef DISK_SCATTERING_EXACT_SOLUTION_H
#define DISK_SCATTERING_EXACT_SOLUTION_H

// ===============================================================================
// Class to define the exact solution for the scattering of a plane wave from a
// material disk (two domains), for the scalar wave equation, dispersive (GDM) or not.
//
//   See cgWave.tex, Section "Scattering of a plane wave from a material disk".
//
//   Domain 0 : outer domain r>a  (rho_1, kappa_1 in the documentation)
//   Domain 1 : inner domain r<a  (rho_2, kappa_2 in the documentation)
//
//   Interface conditions (CgWave):  [u]=0, [kappa u_r]=0  at r=a
//
//   u   = amp*Re( uHat(r,theta) exp(s t) ),
//   P_m = (amp/alphaP)*Re( chi_m(s) uHat(r,theta) exp(s t) ),
//
//   uHat = exp(i k x) + sum_n eps_n i^n a_n H_n(k r) cos(n theta) ,   r>a   (H_n = H_n^(1))
//   uHat = sum_n eps_n i^n b_n J_n(K2 r) cos(n theta) ,                r<a
//
//   Non-dispersive: s = -i c_1 k, K2 = c_1 k/c_2.
//   Dispersive    : s = root of the outer GDM dispersion relation, K2 complex.
//
//   *new* Nov 29, 2026
// ===============================================================================

#include "CgWave.h"
#include "DispersiveMaterialParameters.h"
// Note: <complex> is not included here since std::real would conflict with Overture's real

class DiskScatteringExactSolution
{
public:

DiskScatteringExactSolution();
~DiskScatteringExactSolution();

// Initialize the solution.
//   dmp0, dmp1 : dispersive material parameters for the outer (0) and inner (1) domains,
//                 (pass NULL for non-dispersive materials)
//   kx : wave number in cycles (k = 2*pi*kx), the incident wave travels in the +x direction
//   radius : radius of the disk, amp : amplitude
int initialize( DispersiveMaterialParameters *dmp0, DispersiveMaterialParameters *dmp1,
                real rho0, real kappa0, real rho1, real kappa1,
                real kx, real radius, real amp = 1. );

// Evaluate the solution u (and the polarization vectors P_m) on a grid
int eval( real t, CompositeGrid & cg, int grid,
          realArray & ua, realArray & pv,
          const Index & I1a, const Index &I2a, const Index &I3a,
          int numberOfTimeDerivatives = 0 );

// Evaluate the real solution at a point (x,y) in a given domain (0=outer, 1=inner)
//    u (output), P[m] (output, optional)
int evalPoint( real x, real y, real t, int domain, real & u, real *P=NULL, int numberOfTimeDerivatives=0 ) const;

// Check the interface conditions [u]=0, [kappa u_r]=0 (returns the max jump)
real check() const;

// print the parameters that define the solution
int display() const;

// number of polarization vectors in domain
int getNumberOfPolarizationVectors( int domain ) const { return npv[domain]; }

static const int maxNumberOfPolarizationVectors=10;
static const int maxNumberOfTerms=80;

private:

// Evaluate uHat (complex) and optionally d(uHat)/dr at (r,theta) in domain.
void evalUHat( real r, real theta, int domain, real uHat[2], real uHatr[2]=NULL ) const;

real k, a, amp;
real rho[2], kappa[2], c[2], alphaP[2];
int npv[2];
int numberOfTerms;    // use n=0,1,...,numberOfTerms-1
real sr, si;          // s = sr + i si
real K2r, K2i;        // inner wave number
real chir[2][maxNumberOfPolarizationVectors], chii[2][maxNumberOfPolarizationVectors];
real anr[maxNumberOfTerms], ani[maxNumberOfTerms];  // coefficients a_n
real bnr[maxNumberOfTerms], bni[maxNumberOfTerms];  // coefficients b_n
bool initialized;

};

#endif
