!         -*- mode: F90 -*-
! *************************************************************************************
! ********** MACROS FOR GDM (DISPERSIVE) INTERFACE CONDITIONS : SCALAR WAVE ***********
!
!  This file is included into interfaceWave.bf90
!
!  Governing equations in each domain (c^2 = kappa/rho, a0,a1 already scaled by 1/alphaP):
!     u_tt = c^2 Delta(u) - alphaP * P_tt + f
!     P_m,tt + b1_m P_m,t + b0_m P_m = a0_m u + a1_m u_t ,   P = sum_m P_m
!
!  Interface conditions:
!     [ u ] = 0
!     [ kappa u.n ] = 0
!     [ u_tt ] = 0  -->  [ c^2 Delta(u) - alphaP*P_tt + f ] = 0
!
!  At second-order, P_tt (at the new time) is written as
!     P_tt = c2PttLE * c^2 Delta(u) + fp
!  where fp holds the terms involving u, P, and the forcings (see interfaceAdeGdmOrder2.h).
!  Thus the second jump condition is
!     [ beta*c^2*Delta(u) - alphaP*fp + fe ] = 0 ,   beta = 1 - alphaP*sum_m c2PttLE_m
!
!  Storage:
!     u is component hz of u1, u2 (hz=0 for cgWave)
!     P_m is component m of p1, p2  (m=0,1,...,numberOfPolarizationVectors-1)
!     TZ component for P_m is pxc+m  (pxc=1 since P follows u)
!
!  The Maxwell-shaped arrays fp1(0:2), fev1(0:2), fpv1(0:2,0:*) are used with first index 0.
!
!  *new* Nov 27, 2026
! *************************************************************************************


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM terms needed for P_tt at second-order.
!   This macro can be used to eval values in either domain 1 or domain 2.
!
! Input:
!   u,un : u at the new time and current time
!   p,pn : P at the new time and current time
!   fev  : forcing on u equation (TZ)  u_tt = c^2 Delta(u) - alphaP*P_tt + fev
!   fpv(0,m) : forcing on equation for P_m (TZ)
! Output:
!   fp   : value of S=sum_m P_m,tt without the term involving c^2*Delta(u)
!   beta : 1 - alphaP*C_L  where S = C_L*c^2*Delta(u) + fp
!
! Coupling of the polarization vectors (*fixed* Nov 28, 2026 for numberOfPolarizationVectors>1):
!   The coefficients in interfaceAdeGdmOrder2.h were derived for a single P using u_tt = LE - alpha*P_tt + fE.
!   With several P_m we have u_tt = LE - alpha*S + fE, S = sum_k P_k,tt. Evaluating the formula with alpha=0 gives
!      P_m,tt = Q_m - q_m*S,   q_m = alphaP*c2PttLE_m(alpha=0),
!   where Q_m is the alpha=0 formula. Summing over m gives
!      S = sum_m Q_m / ( 1 + alphaP*sum_m c2PttLE_m(alpha=0) ).
!   For one polarization vector this is identical to the original formula.
! -------------------------------------------------------------------------------------
#beginMacro getGDMForcingOrder2(k1,k2,k3, fp, fpv,fev, p,pn, u,un, numberOfPolarizationVectors,alphaP,beta,a0v,a1v,b0v,b1v)

  fp=0.
  Csum=0.
  do jv=0,numberOfPolarizationVectors-1

    a0=a0v(jv)
    a1=a1v(jv)
    b0=b0v(jv)
    b1=b1v(jv)
    alpha=0.   ! coupling through alphaP*S is accounted for below

    !  Second-order coefficients:
    !  Ptt = c2PttLE*LE + c2PttE*E + c2PttEm*Em + c2PttP*P + c2PttPm*Pm + c2PttfE*fE + c2PttfP*fP
    #Include interfaceAdeGdmOrder2.h

    Csum = Csum + c2PttLE

    ! leave off the term c2PttLE*LE
    fp = fp + c2PttE*u(k1,k2,k3,hz) + c2PttEm*un(k1,k2,k3,hz) + c2PttP*p(k1,k2,k3,jv) + c2PttPm*pn(k1,k2,k3,jv) \
            + c2PttfE*fev + c2PttfP*fpv(0,jv)

  end do

  ! account for the coupling of the P_m through u_tt = LE - alphaP*S + fE :
  denomP = 1. + alphaP*Csum
  Csum = Csum/denomP
  fp   = fp/denomP

  beta = 1. - alphaP*Csum

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the twilight-zone forcing for the GDM equations in 2D (at time t)
!
! Output:
!   fpv(0,m) : RHS to P_m equation
!   fev      : RHS to u equation
! -------------------------------------------------------------------------------------
#beginMacro evalTZForcingGDM2d(xy,i1,i2,i3,numberOfPolarizationVectors,c,alphaP,a0v,a1v,b0v,b1v,fpv,fev)

  call ogderiv(ep, 0,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,hz, es(0)   )
  call ogderiv(ep, 1,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,hz, est(0)  )
  call ogderiv(ep, 2,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,hz, estt(0) )
  call ogderiv(ep, 0,2,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,hz, esxx(0) )
  call ogderiv(ep, 0,0,2,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,hz, esyy(0) )

  pvtt=0.  ! holds sum of P_m,tt
  do jv=0,numberOfPolarizationVectors-1
    pc = pxc + jv   ! TZ component for P_jv
    call ogderiv(ep, 0,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,pc, pe(0)   )
    call ogderiv(ep, 1,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,pc, pet(0)  )
    call ogderiv(ep, 2,0,0,0, xy(i1,i2,i3,0),xy(i1,i2,i3,1),0.,t,pc, pett(0) )

    fpv(0,jv) = pett(0) + b1v(jv)*pet(0) + b0v(jv)*pe(0) - a0v(jv)*es(0) - a1v(jv)*est(0)
    pvtt = pvtt + pett(0)
  end do

  ! u_tt - c^2 Delta(u) + alphaP*P_tt = fev
  fev = estt(0) - c**2*( esxx(0) + esyy(0) ) + alphaP*pvtt

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM interface jump conditions, 2D, order 2
!   f(0) = [ kappa u.n ]
!   f(1) = [ beta*c^2*Delta(u) - alphaP*fp + fe ]
!  Note: the forcings fev1, fev2 are zero unless twilightZone=1
! -------------------------------------------------------------------------------------
#beginMacro eval2dJumpGDMOrder2()

 f(0) = (an1*w1x+an2*w1y)*kappa1 -\
        (an1*w2x+an2*w2y)*kappa2
 f(1) = ( beta1*c1**2*w1Lap - alphaP1*fp1(0) + fev1(0) ) - \
        ( beta2*c2**2*w2Lap - alphaP2*fp2(0) + fev2(0) )

 if( twilightZone.eq.1 )then
   call ogderiv(ep, 0,1,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wex  )
   call ogderiv(ep, 0,0,1,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wey  )
   f(0) = f(0) - (an1*wex+an2*wey)*( kappa1 - kappa2 )
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=2, ORDER=2, GRID=Rectangular
!
!  Unknowns: u1(-1), u2(-1)
!    [ kappa u.n ] = 0
!    [ beta*c^2*Delta(u) - alphaP*fp + fe ] = 0
!
!  beta1, beta2 depend only on dt and the GDM parameters so the matrix is the
!  same at all points on the interface.
! -------------------------------------------------------------------------------------
!  OPTION : PREDICT_ORDER_4 = predictor (Stage I) for the 4th-order scheme: the jump conditions
!           are evaluated with 4th-order accurate derivatives of u (the matrix and the GDM
!           terms are still the 2nd-order ones).
#beginMacro assignGDMInterfaceGhost22r(OPTION)

 ! ****************************************************
 ! ********  2D, ORDER=2, RECTANGULAR, GDM ************
 ! ****************************************************

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost22r : t,dt=",2e10.2)') t,dt
 end if

 ! For rectangular, both sides must have axis1==axis2:
 if( axis1.ne.axis2 )then
   write(*,'("assignGDMInterfaceGhost22r: ERROR: axis1.ne.axis2")')
   stop 8826
 end if

 an1=an1Cartesian
 an2=an2Cartesian

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fev2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
 end do

 ! --- beta1, beta2 : evaluate at the first point (they do not depend on the point) ---
 beta1=1.
 beta2=1.
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
 getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

 ! -- Form matrix for u ----
 a2h(0,0)=-is*kappa1*(1./(2.*dx1(axis1)))       ! coeff of u1(-1) in [kappa* u.n]=0
 a2h(0,1)= js*kappa2*(1./(2.*dx2(axis2)))       ! coeff of u2(-1) in [kappa* u.n]=0
 a2h(1,0)=   beta1*c1**2/(dx1(axis1)**2 )      ! coeff of u1(-1) in [beta*c^2*Lap(u) + ...]=0
 a2h(1,1)=  -beta2*c2**2/(dx2(axis2)**2 )      ! coeff of u2(-1) in [beta*c^2*Lap(u) + ...]=0
 do m2=0,1
   do m1=0,1
     a2hf(m1,m2)=a2h(m1,m2)  ! holds factored version
   end do
 end do

 if( debug.ge.2 .and. t.le.5*dt )then
   write(*,'(" gdm22r: beta1,beta2=",2(1pe12.4)," alphaP1,alphaP2=",2(1pe10.2))') beta1,beta2,alphaP1,alphaP2
   write(*,*) "gdm22r: Matrix a2h"
   do n=0,1
     write(*,'(2(1pe10.2))') (a2h(n,nn),nn=0,1)
   end do
 end if

 call dgeco( a2hf(0,0), 2, 2, ipivot2h(0),rcond,work(0))

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask2d()

   ! --- first evaluate the equations we want to solve with the wrong values at the ghost points: ----
   #If #OPTION eq "PREDICT_ORDER_4"
     evalMagneticDerivsOrder4(2)
   #Else
     evalMagneticFieldInterfaceDerivatives2d()
   #End

   if( twilightZone.eq.1 )then
     evalTZForcingGDM2d(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fpv1,fev1(0))
     evalTZForcingGDM2d(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fpv2,fev2(0))
   end if

   ! eval dispersive forcings for domain 1 and 2
   getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
   getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

   eval2dJumpGDMOrder2()



   q(0) = u1(i1-is1,i2-is2,i3,hz)
   q(1) = u2(j1-js1,j2-js2,j3,hz)

  if( debug.gt.1 )then ! **temp**
    write(*,'(" gdm22r: (i1,i2)=",2i3," f=",2(1pe10.2)," q=",2(1pe8.1))') i1,i2,f(0),f(1),q(0),q(1)
  end if   

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,1
     f(n) = (a2h(n,0)*q(0)+a2h(n,1)*q(1)) - f(n)
   end do

   job=0
   call dgesl( a2hf(0,0), 2, 2, ipivot2h(0), f(0), job)

   u1(i1-is1,i2-is2,i3,hz)=f(0)
   u2(j1-js1,j2-js2,j3,hz)=f(1)

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3,0),xy1(i1-is1,i2-is2,i3,1),0.,t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3,0),xy2(j1-js1,j2-js2,j3,1),0.,t, hz, uv(1) )

     evv(0)=u1(i1-is1,i2-is2,i3,hz)-uv(0)
     evv(1)=u2(j1-js1,j2-js2,j3,hz)-uv(1)

     write(*,'(" gdm22r: ghost: (i1-is1,i2-is2)=",2i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') i1-is1,i2-is2,uv(0), evv(0)
     write(*,'(" gdm22r: ghost: (j1-js1,j2-js2)=",2i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') j1-js1,j2-js2,uv(1), evv(1)
   end if

 endLoopsMask2d()

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=2, ORDER=2, GRID=Curvilinear
!
!  Unknowns: u1(-1), u2(-1)
!    [ kappa u.n ] = 0
!    [ beta*c^2*Delta(u) - alphaP*fp + fe ] = 0
!
!  The normal and the Laplacian stencil vary along the interface so the 2x2 matrix
!  is formed at each point. beta1, beta2 depend only on dt and the GDM parameters.
!  *new* Nov 27, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost22c()

 ! ****************************************************
 ! ********  2D, ORDER=2, CURVILINEAR, GDM ************
 ! ****************************************************

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost22c : t,dt=",2e10.2)') t,dt
 end if

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fev2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
 end do

 ! --- beta1, beta2 : evaluate at the first point (they do not depend on the point) ---
 beta1=1.
 beta2=1.
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
 getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

 if( debug.ge.2 .and. t.le.5*dt )then
   write(*,'(" gdm22c: beta1,beta2=",2(1pe12.4)," alphaP1,alphaP2=",2(1pe10.2))') beta1,beta2,alphaP1,alphaP2
 end if

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask2d()

   ! here is the normal (assumed to be the same on both sides)
   an1=rsxy1(i1,i2,i3,axis1,0)
   an2=rsxy1(i1,i2,i3,axis1,1)
   aNorm=max(epsx,sqrt(an1**2+an2**2))
   an1=an1/aNorm
   an2=an2/aNorm

   ! --- first evaluate the equations we want to solve with the wrong values at the ghost points: ----
   opEvalJacobianDerivatives(rsxy1,i1,i2,i3,aj1,1)
   opEvalJacobianDerivatives(rsxy2,j1,j2,j3,aj2,1)
   evalMagneticFieldInterfaceDerivatives2d()

   if( twilightZone.eq.1 )then
     evalTZForcingGDM2d(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fpv1,fev1(0))
     evalTZForcingGDM2d(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fpv2,fev2(0))
   end if

   ! eval dispersive forcings for domain 1 and 2
   getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
   getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

   eval2dJumpGDMOrder2()

   ! --- form the matrix ---
   rxx1(0,0,0)=aj1rxx
   rxx1(1,0,0)=aj1sxx
   rxx1(0,1,1)=aj1ryy
   rxx1(1,1,1)=aj1syy

   rxx2(0,0,0)=aj2rxx
   rxx2(1,0,0)=aj2sxx
   rxx2(0,1,1)=aj2ryy
   rxx2(1,1,1)=aj2syy

   ! clap1 : coeff of u(-1) from lap = u.xx + u.yy
   clap1=(rsxy1(i1,i2,i3,axis1,0)**2+rsxy1(i1,i2,i3,axis1,1)**2)/(dr1(axis1)**2) \
             -is*(rxx1(axis1,0,0)+rxx1(axis1,1,1))/(2.*dr1(axis1))
   clap2=(rsxy2(j1,j2,j3,axis2,0)**2+rsxy2(j1,j2,j3,axis2,1)**2)/(dr2(axis2)**2) \
             -js*(rxx2(axis2,0,0)+rxx2(axis2,1,1))/(2.*dr2(axis2))

   a2(0,0)=-is*kappa1*(an1*rsxy1(i1,i2,i3,axis1,0)+an2*rsxy1(i1,i2,i3,axis1,1))/(2.*dr1(axis1))
   a2(0,1)= js*kappa2*(an1*rsxy2(j1,j2,j3,axis2,0)+an2*rsxy2(j1,j2,j3,axis2,1))/(2.*dr2(axis2))

   a2(1,0)= beta1*clap1*c1**2
   a2(1,1)=-beta2*clap2*c2**2

   q(0) = u1(i1-is1,i2-is2,i3,hz)
   q(1) = u2(j1-js1,j2-js2,j3,hz)

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,1
     f(n) = (a2(n,0)*q(0)+a2(n,1)*q(1)) - f(n)
   end do

   call dgeco( a2(0,0), 2, 2, ipvt(0),rcond,work(0))
   job=0
   call dgesl( a2(0,0), 2, 2, ipvt(0), f(0), job)

   u1(i1-is1,i2-is2,i3,hz)=f(0)
   u2(j1-js1,j2-js2,j3,hz)=f(1)

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3,0),xy1(i1-is1,i2-is2,i3,1),0.,t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3,0),xy2(j1-js1,j2-js2,j3,1),0.,t, hz, uv(1) )

     evv(0)=u1(i1-is1,i2-is2,i3,hz)-uv(0)
     evv(1)=u2(j1-js1,j2-js2,j3,hz)-uv(1)

     write(*,'(" gdm22c: ghost: (i1-is1,i2-is2)=",2i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') i1-is1,i2-is2,uv(0), evv(0)
     write(*,'(" gdm22c: ghost: (j1-js1,j2-js2)=",2i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') j1-js1,j2-js2,uv(1), evv(1)
   end if

 endLoopsMask2d()

#endMacro


! =====================================================================================
! ========================== FOURTH-ORDER GDM INTERFACE ===============================
! =====================================================================================
!
!  Interface conditions (u1(-1),u2(-1),u1(-2),u2(-2) are the unknowns):
!   0: [ kappa u.n ] = 0
!   1: [ u_tt ]           = [ c^2 Delta(u) - alphaP*P_tt + fe ] = 0                    (P_tt to 4th-order)
!   2: [ kappa u_tt.n ]   = [ kappa*( c^2 Delta(u).n - alphaP*P_tt.n + fe.n ) ] = 0      (2nd-order)
!   3: [ u_tttt ]         = [ c^4 Delta^2(u) - alphaP*( c^2 Delta(P_tt) + P_tttt ) + c^2 Delta(fe) + fe_tt ] = 0  (2nd-order)
!
!  Notation (as in interfaceAdeGdmOrder2.h, interfaceAdeGdmOrder4New.h):
!     LE  = c^2 Delta(u),  LLE = c^4 Delta^2(u),  LEm = c^2 Delta(u^n)
!     LP  = c^2 Delta(P),  LPm = c^2 Delta(P^n)
!     LfE = c^2 Delta(fE), LfP = c^2 Delta(fP),  fEt, fEtt, fPt, fPtt : time derivatives of the forcings
!
!  Storage (Maxwell-shaped arrays used with first index 0):
!     fp1(0)     : P_tt (4th-order)
!     fPttx1(0)  : n.grad(P_tt)  (2nd-order)
!     fLPtt1(0)  : c^2 Delta(P_tt) (2nd-order)
!     fPtttt1(0) : P_tttt (2nd-order)
!     LE1(0), LLE1(0), LE1m(0), LEx1(0)=n.grad(LE), evx1(0)=u.n, evnx1(0)=u^n.n
!
!  *new* Nov 27, 2026
! =====================================================================================


! -------------------------------------------------------------------------------------
! Macro: set ghost unknown m (0..3) to the value val, 2D (used to form the matrix)
!   m=0: u1(-1), m=1: u2(-1), m=2: u1(-2), m=3: u2(-2)
! -------------------------------------------------------------------------------------
#beginMacro setGhostUnknown24(m,val)
  if( m.eq.0 )then
    u1(i1-  is1,i2-  is2,i3,hz)=val
  else if( m.eq.1 )then
    u2(j1-  js1,j2-  js2,j3,hz)=val
  else if( m.eq.2 )then
    u1(i1-2*is1,i2-2*is2,i3,hz)=val
  else
    u2(j1-2*js1,j2-2*js2,j3,hz)=val
  end if
#endMacro


! -------------------------------------------------------------------------------------
! Macro: twilight-zone forcings (and derivatives) for the GDM equations, 2D, 4th-order
!
!  u_tt - c^2 Delta(u) + alphaP*P_tt = fe
!  P_m,tt + b1 P_m,t + b0 P_m - a0 u - a1 u_t = fp_m
!
! Output (first index 0):
!  fev,fevx,fevy,fEt,fEtt,LfE  : fe, fe.x, fe.y, fe.t, fe.tt, c^2*Delta(fe)
!  fpv,fpvx,fpvy,fPt,fPtt,LfP  : fp_m, fp_m.x, fp_m.y, fp_m.t, fp_m.tt, c^2*Delta(fp_m)
! -------------------------------------------------------------------------------------
#beginMacro evalTZForcingGDM2dOrder4(xy,i1,i2,i3,numberOfPolarizationVectors,cc,alphaP,a0v,a1v,b0v,b1v,fev,fevx,fevy,fEt,fEtt,LfE,fpv,fpvx,fpvy,fPt,fPtt,LfP)

  xe0=xy(i1,i2,i3,0)
  ye0=xy(i1,i2,i3,1)

  ! --- derivatives of u ---
  do m=0,4
    call ogderiv(ep, m,0,0,0, xe0,ye0,0.,t,hz, tze(m) )
  end do
  do m=0,2
    call ogderiv(ep, m,1,0,0, xe0,ye0,0.,t,hz, tzex(m) )
    call ogderiv(ep, m,0,1,0, xe0,ye0,0.,t,hz, tzey(m) )
    call ogderiv(ep, m,2,0,0, xe0,ye0,0.,t,hz, tzxx )
    call ogderiv(ep, m,0,2,0, xe0,ye0,0.,t,hz, tzyy )
    tzeLap(m) = tzxx + tzyy
  end do
  call ogderiv(ep, 0,3,0,0, xe0,ye0,0.,t,hz, tzxxx )
  call ogderiv(ep, 0,1,2,0, xe0,ye0,0.,t,hz, tzxyy )
  call ogderiv(ep, 0,2,1,0, xe0,ye0,0.,t,hz, tzxxy )
  call ogderiv(ep, 0,0,3,0, xe0,ye0,0.,t,hz, tzyyy )
  tzeLapx = tzxxx + tzxyy
  tzeLapy = tzxxy + tzyyy
  call ogderiv(ep, 0,4,0,0, xe0,ye0,0.,t,hz, tzxxxx )
  call ogderiv(ep, 0,2,2,0, xe0,ye0,0.,t,hz, tzxxyy )
  call ogderiv(ep, 0,0,4,0, xe0,ye0,0.,t,hz, tzyyyy )
  tzeLapSq = tzxxxx + 2.*tzxxyy + tzyyyy

  ! --- derivatives of P_m ---
  tzpSum2=0.     ! sum of P_m,tt
  tzpSum3=0.     ! sum of P_m,ttt
  tzpSum4=0.     ! sum of P_m,tttt
  tzpSumx=0.     ! sum of P_m,ttx
  tzpSumy=0.     ! sum of P_m,tty
  tzpSumLap=0.   ! sum of Delta(P_m,tt)
  do jv=0,numberOfPolarizationVectors-1
    pc = pxc + jv   ! TZ component for P_jv
    do m=0,4
      call ogderiv(ep, m,0,0,0, xe0,ye0,0.,t,pc, tzp(m) )
    end do
    do m=0,2
      call ogderiv(ep, m,1,0,0, xe0,ye0,0.,t,pc, tzpx(m) )
      call ogderiv(ep, m,0,1,0, xe0,ye0,0.,t,pc, tzpy(m) )
      call ogderiv(ep, m,2,0,0, xe0,ye0,0.,t,pc, tzxx )
      call ogderiv(ep, m,0,2,0, xe0,ye0,0.,t,pc, tzyy )
      tzpLap(m) = tzxx + tzyy
    end do

    fpv(0,jv)  = tzp(2)  + b1v(jv)*tzp(1)  + b0v(jv)*tzp(0)  - a0v(jv)*tze(0)  - a1v(jv)*tze(1)
    fpvx(0,jv) = tzpx(2) + b1v(jv)*tzpx(1) + b0v(jv)*tzpx(0) - a0v(jv)*tzex(0) - a1v(jv)*tzex(1)
    fpvy(0,jv) = tzpy(2) + b1v(jv)*tzpy(1) + b0v(jv)*tzpy(0) - a0v(jv)*tzey(0) - a1v(jv)*tzey(1)
    fPt(0,jv)  = tzp(3)  + b1v(jv)*tzp(2)  + b0v(jv)*tzp(1)  - a0v(jv)*tze(1)  - a1v(jv)*tze(2)
    fPtt(0,jv) = tzp(4)  + b1v(jv)*tzp(3)  + b0v(jv)*tzp(2)  - a0v(jv)*tze(2)  - a1v(jv)*tze(3)
    LfP(0,jv)  = cc**2*( tzpLap(2) + b1v(jv)*tzpLap(1) + b0v(jv)*tzpLap(0) - a0v(jv)*tzeLap(0) - a1v(jv)*tzeLap(1) )

    tzpSum2   = tzpSum2   + tzp(2)
    tzpSum3   = tzpSum3   + tzp(3)
    tzpSum4   = tzpSum4   + tzp(4)
    tzpSumx   = tzpSumx   + tzpx(2)
    tzpSumy   = tzpSumy   + tzpy(2)
    tzpSumLap = tzpSumLap + tzpLap(2)
  end do

  fev(0)  = tze(2)  - cc**2*tzeLap(0) + alphaP*tzpSum2
  fevx(0) = tzex(2) - cc**2*tzeLapx   + alphaP*tzpSumx
  fevy(0) = tzey(2) - cc**2*tzeLapy   + alphaP*tzpSumy
  fEt(0)  = tze(3)  - cc**2*tzeLap(1) + alphaP*tzpSum3
  fEtt(0) = tze(4)  - cc**2*tzeLap(2) + alphaP*tzpSum4
  LfE(0)  = cc**2*( tzeLap(2) - cc**2*tzeLapSq + alphaP*tzpSumLap )

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM terms for the 4th-order interface conditions on one side.
!   FACE = LEFT (domain 1) or RIGHT (domain 2)
!
! Input: LE(0), LLE(0), LEm(0), LEx(0)=n.grad(LE), evx(0)=u.n, evnx(0)=u^n.n  and the forcings
! Output (S = sum_m P_m,tt):
!   fp(0)     : S                    (4th-order)
!   fPttn(0)  : n.grad(S)            (2nd-order)
!   fLPtt(0)  : c^2 Delta(S)         (2nd-order)
!   fPtttt(0) : sum_m P_m,tttt       (2nd-order)
!
! *new* Nov 28, 2026 -- valid for any number of polarization vectors:
!  (1) Second-order values of u_t, P_m,t, P_m,tt at t^{n+1} from
!        w_t = (w-w^n)/dt + dt/2 w_tt,  u_tt = LE - alphaP*S + fE,  P_m,tt = -b1 P_m,t - b0 P_m + a0 u + a1 u_t + fP_m
!      Using the coefficients of interfaceAdeGdmOrder2.h evaluated with alpha=0 (Q_m) gives
!        P_m,tt = Q_m - q_m*S,  S = sum_m Q_m/(1+sum_m q_m),  q_m = alphaP*c2PttLE_m(alpha=0).
!      Since the coefficients are constant in space the same formula applied to Laplacians and normal derivatives
!      gives c^2 Lap(S), c^2 Lap(u_t) and n.grad(S).
!  (2) u_ttt, u_tttt, P_m,ttt, P_m,tttt from the equations using the values in (1) (second-order accurate).
!  (3) S to fourth-order from the formula in (1) with w^n replaced by w^n + dt^3/6 w_ttt - dt^4/24 w_tttt
!      (the next terms in the Taylor expansion), for w=u and w=P_m.
!  For one polarization vector this agrees with the previous (maple generated) formulas c4Ptt*, c2Ptttt*
!  to O(dt^4) (c2Ptttt is reproduced exactly).
! -------------------------------------------------------------------------------------
#beginMacro getGDMForcingOrder4(DIM,FACE,k1,k2,k3,numberOfPolarizationVectors,alphaP,a0v,a1v,b0v,b1v,\
                                fev,fevx,fevy,fevz,fEt,fEtt,LfE,fpv,fpvx,fpvy,fpvz,fPt,fPtt,LfP,LE,LLE,LEm,LEx,evx,evnx,\
                                fp,fPttn,fLPtt,fPtttt)

  ! *new version* Nov 28, 2026 : valid for any number of polarization vectors (the P_m are coupled
  ! through u_tt = LE - alphaP*sum_m P_m,tt + fE). See the comments above.

  ! ---- Stage A: P values, derivatives and alpha=0 second-order coefficients for each P_m ----
  do jv=0,numberOfPolarizationVectors-1

    a0=a0v(jv)
    a1=a1v(jv)
    b0=b0v(jv)
    b1=b1v(jv)
    alpha=0.   ! the coupling through alphaP*S is accounted for below
    #Include interfaceAdeGdmOrder2.h
    gc0LE(jv)=c2PttLE
    gc0E(jv) =c2PttE
    gc0Em(jv)=c2PttEm
    gc0P(jv) =c2PttP
    gc0Pm(jv)=c2PttPm
    gc0fE(jv)=c2PttfE
    gc0fP(jv)=c2PttfP

    ! --- derivatives of P at the new and current times (these use the extrapolated ghost values of P) ---
    #perl $ORDER=4;
    #If #FACE eq "LEFT"
      opEvalJacobianDerivatives(rsxy1,k1,k2,k3,aj1,1)
      #If #DIM eq "2"
        evalSecondDerivs(rsxy1,aj1,p1,k1,k2,k3,jv,uu1,p1)
        evalSecondDerivs(rsxy1,aj1,p1n,k1,k2,k3,jv,uu1,p1n)
        gpvx(jv)  = an1*p1x +an2*p1y     ! n.grad(P)
        gpvnx(jv) = an1*p1nx+an2*p1ny    ! n.grad(P^n)
      #Else
        evalSecondDerivs3d(rsxy1,aj1,p1,k1,k2,k3,jv,uu1,p1)
        evalSecondDerivs3d(rsxy1,aj1,p1n,k1,k2,k3,jv,uu1,p1n)
        gpvx(jv)  = an1*p1x +an2*p1y +an3*p1z
        gpvnx(jv) = an1*p1nx+an2*p1ny+an3*p1nz
      #End
      gLP(jv)  = c1**2*p1Lap
      gLPm(jv) = c1**2*p1nLap
      gpv(jv)  = p1(k1,k2,k3,jv)
      gpvn(jv) = p1n(k1,k2,k3,jv)
    #Elif #FACE eq "RIGHT"
      opEvalJacobianDerivatives(rsxy2,k1,k2,k3,aj2,1)
      #If #DIM eq "2"
        evalSecondDerivs(rsxy2,aj2,p2,k1,k2,k3,jv,uu2,p2)
        evalSecondDerivs(rsxy2,aj2,p2n,k1,k2,k3,jv,uu2,p2n)
        gpvx(jv)  = an1*p2x +an2*p2y
        gpvnx(jv) = an1*p2nx+an2*p2ny
      #Else
        evalSecondDerivs3d(rsxy2,aj2,p2,k1,k2,k3,jv,uu2,p2)
        evalSecondDerivs3d(rsxy2,aj2,p2n,k1,k2,k3,jv,uu2,p2n)
        gpvx(jv)  = an1*p2x +an2*p2y +an3*p2z
        gpvnx(jv) = an1*p2nx+an2*p2ny+an3*p2nz
      #End
      gLP(jv)  = c2**2*p2Lap
      gLPm(jv) = c2**2*p2nLap
      gpv(jv)  = p2(k1,k2,k3,jv)
      gpvn(jv) = p2n(k1,k2,k3,jv)
    #Else
      write(*,'("getGDMForcingOrder4:ERROR: unknown FACE")')
      stop 7777
    #End
    #If #DIM eq "2"
      gfpn(jv) = an1*fpvx(0,jv)+an2*fpvy(0,jv)                    ! n.grad(fp)
    #Else
      gfpn(jv) = an1*fpvx(0,jv)+an2*fpvy(0,jv)+an3*fpvz(0,jv)
    #End
  end do

  #If #FACE eq "LEFT"
    ev  = u1(k1,k2,k3,hz)
    evn = u1n(k1,k2,k3,hz)
  #Else
    ev  = u2(k1,k2,k3,hz)
    evn = u2n(k1,k2,k3,hz)
  #End
  #If #DIM eq "2"
    fen = an1*fevx(0)+an2*fevy(0)              ! n.grad(fe)
  #Else
    fen = an1*fevx(0)+an2*fevy(0)+an3*fevz(0)
  #End

  ! ---- Stage B: coupled second-order values ----
  !   P_m,tt = Q_m - q_m*S,  S = sum_m Q_m/(1+sum_m q_m),  q_m = alphaP*gc0LE(m)
  gqSum=0.
  gS2=0.     ! S   = sum P_m,tt          (from values)
  gLS=0.     ! c^2 Lap(S)                (from Laplacians)
  gnS=0.     ! n.grad(S)                 (from normal derivatives)
  do jv=0,numberOfPolarizationVectors-1
    gqSum = gqSum + alphaP*gc0LE(jv)
    gQv(jv) = gc0LE(jv)*LE(0)  + gc0E(jv)*ev     + gc0Em(jv)*evn     + gc0P(jv)*gpv(jv)  + gc0Pm(jv)*gpvn(jv)  + gc0fE(jv)*fev(0) + gc0fP(jv)*fpv(0,jv)
    gLQv(jv)= gc0LE(jv)*LLE(0) + gc0E(jv)*LE(0)  + gc0Em(jv)*LEm(0)  + gc0P(jv)*gLP(jv)  + gc0Pm(jv)*gLPm(jv)  + gc0fE(jv)*LfE(0) + gc0fP(jv)*LfP(0,jv)
    gnQ     = gc0LE(jv)*LEx(0) + gc0E(jv)*evx(0) + gc0Em(jv)*evnx(0) + gc0P(jv)*gpvx(jv) + gc0Pm(jv)*gpvnx(jv) + gc0fE(jv)*fen    + gc0fP(jv)*gfpn(jv)
    gS2 = gS2 + gQv(jv)
    gLS = gLS + gLQv(jv)
    gnS = gnS + gnQ
  end do
  gS2 = gS2/(1.+gqSum)
  gLS = gLS/(1.+gqSum)
  gnS = gnS/(1.+gqSum)

  gutt = LE(0) - alphaP*gS2 + fev(0)               ! u_tt
  gut  = (ev-evn)/dt + .5*dt*gutt                   ! u_t
  gLutt= LLE(0) - alphaP*gLS + LfE(0)               ! c^2 Lap(u_tt)
  gLut = (LE(0)-LEm(0))/dt + .5*dt*gLutt            ! c^2 Lap(u_t)

  ! ---- Stage C: explicit higher time derivatives (second-order accurate) ----
  gSum3=0.
  do jv=0,numberOfPolarizationVectors-1
    gPtt(jv) = gQv(jv) - alphaP*gc0LE(jv)*gS2                              ! P_m,tt
    gPt(jv)  = (gpv(jv)-gpvn(jv))/dt + .5*dt*gPtt(jv)                      ! P_m,t
    gPttt(jv)= -b1v(jv)*gPtt(jv) - b0v(jv)*gPt(jv) + a0v(jv)*gut + a1v(jv)*gutt + fPt(0,jv)
    gSum3 = gSum3 + gPttt(jv)
  end do
  guttt = gLut - alphaP*gSum3 + fEt(0)                                      ! u_ttt
  gSum4=0.
  do jv=0,numberOfPolarizationVectors-1
    gPtttt(jv) = -b1v(jv)*gPttt(jv) - b0v(jv)*gPtt(jv) + a0v(jv)*gutt + a1v(jv)*guttt + fPtt(0,jv)
    gSum4 = gSum4 + gPtttt(jv)
  end do
  gutttt = LLE(0) - alphaP*gLS + LfE(0) - alphaP*gSum4 + fEtt(0)          ! u_tttt

  ! ---- Stage D: fourth-order S from the second-order formula with corrected differences ----
  !   (w-w^n)/dt = w_t - dt/2 w_tt + dt^2/6 w_ttt - dt^3/24 w_tttt  ->  replace w^n by w^n + dt^3/6 w_ttt - dt^4/24 w_tttt
  evnEff = evn + dt**3/6.*guttt - dt**4/24.*gutttt
  gS4=0.
  do jv=0,numberOfPolarizationVectors-1
    pvnEff = gpvn(jv) + dt**3/6.*gPttt(jv) - dt**4/24.*gPtttt(jv)
    gS4 = gS4 + gc0LE(jv)*LE(0) + gc0E(jv)*ev + gc0Em(jv)*evnEff + gc0P(jv)*gpv(jv) + gc0Pm(jv)*pvnEff + gc0fE(jv)*fev(0) + gc0fP(jv)*fpv(0,jv)
  end do
  gS4 = gS4/(1.+gqSum)

  fp(0)     = gS4      ! S = sum P_m,tt       (4th-order)
  fPttn(0)  = gnS      ! n.grad(S)            (2nd-order)
  fLPtt(0)  = gLS      ! c^2 Lap(S)           (2nd-order)
  fPtttt(0) = gSum4    ! sum P_m,tttt         (2nd-order)

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM interface jump conditions, 2D, order 4
!  (the forcings are zero unless twilightZone=1)
! -------------------------------------------------------------------------------------
#beginMacro eval2dJumpGDMOrder4()

 f(0) = evx1(0)*kappa1 - evx2(0)*kappa2
 f(1) = ( LE1(0) - alphaP1*fp1(0) + fev1(0) ) - \
        ( LE2(0) - alphaP2*fp2(0) + fev2(0) )
 f(2) = kappa1*( LEx1(0) - alphaP1*fPttx1(0) + an1*fevx1(0)+an2*fevy1(0) ) - \
        kappa2*( LEx2(0) - alphaP2*fPttx2(0) + an1*fevx2(0)+an2*fevy2(0) )
 f(3) = ( LLE1(0) - alphaP1*( fLPtt1(0) + fPtttt1(0) ) + LfE1(0) + fEtt1(0) ) - \
        ( LLE2(0) - alphaP2*( fLPtt2(0) + fPtttt2(0) ) + LfE2(0) + fEtt2(0) )

 if( twilightZone.eq.1 )then
   ! The TZ solution has [u_n]=0 and [u_ttn]=0, so [kappa u_n] and [kappa u_ttn] are not zero when kappa1 != kappa2:
   call ogderiv(ep, 0,1,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wex  )
   call ogderiv(ep, 0,0,1,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wey  )
   f(0) = f(0) - (an1*wex+an2*wey)*( kappa1 - kappa2 )
   call ogderiv(ep, 2,1,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wex  )
   call ogderiv(ep, 2,0,1,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),0.,t, hz, wey  )
   f(2) = f(2) - (an1*wex+an2*wey)*( kappa1 - kappa2 )
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the 4th-order GDM interface equations at (i1,i2,i3), (j1,j2,j3)
!   (assumes the forcings have been set)
! -------------------------------------------------------------------------------------
#beginMacro evalGDMInterfaceEquations24()

 ! derivatives of u at the new time (4th-order: u.x, Lap(u);  2nd-order: Lap(u).x, Lap^2(u) )
 evalMagneticDerivsOrder4(2)

 ! 4th-order derivatives of u at the current time
 #perl $ORDER=4;
 opEvalJacobianDerivatives(rsxy1,i1,i2,i3,aj1,1)
 evalSecondDerivs(rsxy1,aj1,u1n,i1,i2,i3,hz,uu1,u1n)
 opEvalJacobianDerivatives(rsxy2,j1,j2,j3,aj2,1)
 evalSecondDerivs(rsxy2,aj2,u2n,j1,j2,j3,hz,uu2,u2n)

 LE1(0)  = c1**2*w1Lap
 LLE1(0) = c1**4*w1LapSq
 LE1m(0) = c1**2*u1nLap
 LEx1(0) = c1**2*( an1*(w1xxx+w1xyy) + an2*(w1xxy+w1yyy) )
 evx1(0) = an1*w1x +an2*w1y
 evnx1(0)= an1*u1nx+an2*u1ny

 LE2(0)  = c2**2*w2Lap
 LLE2(0) = c2**4*w2LapSq
 LE2m(0) = c2**2*u2nLap
 LEx2(0) = c2**2*( an1*(w2xxx+w2xyy) + an2*(w2xxy+w2yyy) )
 evx2(0) = an1*w2x +an2*w2y
 evnx2(0)= an1*u2nx+an2*u2ny

 getGDMForcingOrder4(2,LEFT,i1,i2,i3,numberOfPolarizationVectors1,alphaP1,a0v1,a1v1,b0v1,b1v1,\
                     fev1,fevx1,fevy1,fevz1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fpvz1,fPt1,fPtt1,LfP1,LE1,LLE1,LE1m,LEx1,evx1,evnx1,\
                     fp1,fPttx1,fLPtt1,fPtttt1)
 getGDMForcingOrder4(2,RIGHT,j1,j2,j3,numberOfPolarizationVectors2,alphaP2,a0v2,a1v2,b0v2,b1v2,\
                     fev2,fevx2,fevy2,fevz2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fpvz2,fPt2,fPtt2,LfP2,LE2,LLE2,LE2m,LEx2,evx2,evnx2,\
                     fp2,fPttx2,fLPtt2,fPtttt2)

 eval2dJumpGDMOrder4()

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=2, ORDER=4, GRID=Rectangular  (STAGE II)
!
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The discrete jump conditions are linear in the unknowns with coefficients that depend only on
!  dx, dt, the material and the GDM parameters. The 4x4 matrix is formed by perturbing each unknown
!  at the first interface point and re-evaluating the jump conditions, and is then factored once.
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost24r()

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost24r : useJacobiUpdate=",i2," t,dt=",2e10.2)') useJacobiUpdate,t,dt
 end if

 ! For rectangular, both sides must have axis1==axis2:
 if( axis1.ne.axis2 )then
   write(*,'("assignGDMInterfaceGhost24r: ERROR: axis1.ne.axis2")')
   stop 8827
 end if

 an1=an1Cartesian
 an2=an2Cartesian

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fevx1(0)=0.
 fevy1(0)=0.
 fEt1(0)=0.
 fEtt1(0)=0.
 LfE1(0)=0.
 fev2(0)=0.
 fevx2(0)=0.
 fevy2(0)=0.
 fEt2(0)=0.
 fEtt2(0)=0.
 LfE2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
   fpvx1(0,jv)=0.
   fpvy1(0,jv)=0.
   fPt1(0,jv)=0.
   fPtt1(0,jv)=0.
   LfP1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
   fpvx2(0,jv)=0.
   fpvy2(0,jv)=0.
   fPt2(0,jv)=0.
   fPtt2(0,jv)=0.
   LfP2(0,jv)=0.
 end do

 ! ---- Form the matrix by perturbing the unknowns at the first point ----
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 q(0) = u1(i1-  is1,i2-  is2,i3,hz)
 q(1) = u2(j1-  js1,j2-  js2,j3,hz)
 q(2) = u1(i1-2*is1,i2-2*is2,i3,hz)
 q(3) = u2(j1-2*js1,j2-2*js2,j3,hz)

 evalGDMInterfaceEquations24()
 do n=0,3
   f0(n)=f(n)
 end do
 delta=1.
 do m2=0,3
   setGhostUnknown24(m2,q(m2)+delta)
   evalGDMInterfaceEquations24()
   do m1=0,3
     a4h(m1,m2)=(f(m1)-f0(m1))/delta
     a4hf(m1,m2)=a4h(m1,m2)  ! holds factored version
   end do
   setGhostUnknown24(m2,q(m2))   ! restore
 end do

 call dgeco( a4hf(0,0), 4, 4, ipivot4h(0),rcond,work(0))
 if( debug.gt.1 .and. t.le.5*dt )then
   write(*,'(" gdm24r: rcond=",e10.2," matrix a4h:")') rcond
   do m1=0,3
     write(*,'(4(1pe12.4))') (a4h(m1,m2),m2=0,3)
   end do
 end if

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask2d()

   if( twilightZone.eq.1 )then
     evalTZForcingGDM2dOrder4(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fev1,fevx1,fevy1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fPt1,fPtt1,LfP1)
     evalTZForcingGDM2dOrder4(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fev2,fevx2,fevy2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fPt2,fPtt2,LfP2)
   end if

   ! first evaluate the equations we want to solve with the wrong values at the ghost points:
   evalGDMInterfaceEquations24()
   if( debug.gt.2 )then
     write(*,'(" gdm24r: (i1,i2)=",2i3," residual f=",4(1pe10.2))') i1,i2,(f(n),n=0,3)
   end if

   q(0) = u1(i1-  is1,i2-  is2,i3,hz)
   q(1) = u2(j1-  js1,j2-  js2,j3,hz)
   q(2) = u1(i1-2*is1,i2-2*is2,i3,hz)
   q(3) = u2(j1-2*js1,j2-2*js2,j3,hz)

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,3
     f(n) = (a4h(n,0)*q(0)+a4h(n,1)*q(1)+a4h(n,2)*q(2)+a4h(n,3)*q(3)) - f(n)
   end do

   job=0
   call dgesl( a4hf(0,0), 4, 4, ipivot4h(0), f(0), job)

   if( useJacobiUpdate.eq.0 )then
     u1(i1-  is1,i2-  is2,i3,hz)=f(0)
     u2(j1-  js1,j2-  js2,j3,hz)=f(1)
     u1(i1-2*is1,i2-2*is2,i3,hz)=f(2)
     u2(j1-2*js1,j2-2*js2,j3,hz)=f(3)
   else
     ! Jacobi update -- save answer in work space
     wk1(i1-  is1,i2-  is2,i3,hz)=f(0)
     wk2(j1-  js1,j2-  js2,j3,hz)=f(1)
     wk1(i1-2*is1,i2-2*is2,i3,hz)=f(2)
     wk2(j1-2*js1,j2-2*js2,j3,hz)=f(3)
   end if

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3,0),xy1(i1-is1,i2-is2,i3,1),0.,t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3,0),xy2(j1-js1,j2-js2,j3,1),0.,t, hz, uv(1) )
     call ogderiv(ep, 0,0,0,0, xy1(i1-2*is1,i2-2*is2,i3,0),xy1(i1-2*is1,i2-2*is2,i3,1),0.,t, hz, uv(2) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-2*js1,j2-2*js2,j3,0),xy2(j1-2*js1,j2-2*js2,j3,1),0.,t, hz, uv(3) )

     evv(0)=f(0)-uv(0)
     evv(1)=f(1)-uv(1)
     evv(2)=f(2)-uv(2)
     evv(3)=f(3)-uv(3)

     write(*,'(" gdm24r: ghost: (i1,i2)=",2i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,uv(0),uv(2), evv(0),evv(2)
     write(*,'(" gdm24r: ghost: (j1,j2)=",2i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,uv(1),uv(3), evv(1),evv(3)
   end if

 endLoopsMask2d()

 if( useJacobiUpdate.ne.0 )then
   ! Jacobi-update: now fill in values
   beginLoopsMask2d()
     u1(i1-  is1,i2-  is2,i3,hz)=wk1(i1-  is1,i2-  is2,i3,hz)
     u2(j1-  js1,j2-  js2,j3,hz)=wk2(j1-  js1,j2-  js2,j3,hz)
     u1(i1-2*is1,i2-2*is2,i3,hz)=wk1(i1-2*is1,i2-2*is2,i3,hz)
     u2(j1-2*js1,j2-2*js2,j3,hz)=wk2(j1-2*js1,j2-2*js2,j3,hz)
   endLoopsMask2d()
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=2, ORDER=4, GRID=Curvilinear  (STAGE II)
!
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The normal and the metric terms vary along the interface so the 4x4 matrix is formed at each
!  point by perturbing each unknown and re-evaluating the jump conditions. Ghost values at
!  neighbouring (tangential) points (from cross-derivative terms) are treated explicitly (Jacobi).
!  The update uses the relaxation parameter omega as in assignInterfaceGhost24c.
!  *new* Nov 27, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost24c()

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost24c : useJacobiUpdate=",i2," t,dt=",2e10.2)') useJacobiUpdate,t,dt
 end if

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fevx1(0)=0.
 fevy1(0)=0.
 fEt1(0)=0.
 fEtt1(0)=0.
 LfE1(0)=0.
 fev2(0)=0.
 fevx2(0)=0.
 fevy2(0)=0.
 fEt2(0)=0.
 fEtt2(0)=0.
 LfE2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
   fpvx1(0,jv)=0.
   fpvy1(0,jv)=0.
   fPt1(0,jv)=0.
   fPtt1(0,jv)=0.
   LfP1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
   fpvx2(0,jv)=0.
   fpvy2(0,jv)=0.
   fPt2(0,jv)=0.
   fPtt2(0,jv)=0.
   LfP2(0,jv)=0.
 end do

 err=0.
 nn=-1 ! counts points on the interface
 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask2d()

   nn=nn+1

   ! here is the normal (assumed to be the same on both sides)
   an1=rsxy1(i1,i2,i3,axis1,0)
   an2=rsxy1(i1,i2,i3,axis1,1)
   aNorm=max(epsx,sqrt(an1**2+an2**2))
   an1=an1/aNorm
   an2=an2/aNorm

   if( twilightZone.eq.1 )then
     evalTZForcingGDM2dOrder4(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fev1,fevx1,fevy1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fPt1,fPtt1,LfP1)
     evalTZForcingGDM2dOrder4(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fev2,fevx2,fevy2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fPt2,fPtt2,LfP2)
   end if

   q(0) = u1(i1-  is1,i2-  is2,i3,hz)
   q(1) = u2(j1-  js1,j2-  js2,j3,hz)
   q(2) = u1(i1-2*is1,i2-2*is2,i3,hz)
   q(3) = u2(j1-2*js1,j2-2*js2,j3,hz)

   ! first evaluate the equations we want to solve with the wrong values at the ghost points:
   evalGDMInterfaceEquations24()
   do n=0,3
     f0(n)=f(n)
   end do
   if( debug.gt.2 )then
     write(*,'(" gdm24c: (i1,i2)=",2i3," residual f=",4(1pe10.2))') i1,i2,(f0(n),n=0,3)
   end if

   ! ---- Form the matrix at this point by perturbing the unknowns ----
   delta=1.
   do m2=0,3
     setGhostUnknown24(m2,q(m2)+delta)
     evalGDMInterfaceEquations24()
     do m1=0,3
       a4h(m1,m2)=(f(m1)-f0(m1))/delta
       a4hf(m1,m2)=a4h(m1,m2)  ! holds factored version
     end do
     setGhostUnknown24(m2,q(m2))   ! restore
   end do

   call dgeco( a4hf(0,0), 4, 4, ipivot4h(0),rcond,work(0))
   if( nn.eq.0 .and. debug.gt.1 .and. t.le.5*dt )then
     write(*,'(" gdm24c: (i1,i2)=",2i3," rcond=",e10.2," matrix a4h:")') i1,i2,rcond
     do m1=0,3
       write(*,'(4(1pe12.4))') (a4h(m1,m2),m2=0,3)
     end do
   end if

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,3
     f(n) = (a4h(n,0)*q(0)+a4h(n,1)*q(1)+a4h(n,2)*q(2)+a4h(n,3)*q(3)) - f0(n)
   end do

   job=0
   call dgesl( a4hf(0,0), 4, 4, ipivot4h(0), f(0), job)

   if( useJacobiUpdate.eq.0 )then
     u1(i1-  is1,i2-  is2,i3,hz)=(1.-omega)*q(0) + omega*f(0)
     u2(j1-  js1,j2-  js2,j3,hz)=(1.-omega)*q(1) + omega*f(1)
     u1(i1-2*is1,i2-2*is2,i3,hz)=(1.-omega)*q(2) + omega*f(2)
     u2(j1-2*js1,j2-2*js2,j3,hz)=(1.-omega)*q(3) + omega*f(3)
   else
     ! Jacobi update -- save answer in work space
     wk1(i1-  is1,i2-  is2,i3,hz)=(1.-omega)*q(0) + omega*f(0)
     wk2(j1-  js1,j2-  js2,j3,hz)=(1.-omega)*q(1) + omega*f(1)
     wk1(i1-2*is1,i2-2*is2,i3,hz)=(1.-omega)*q(2) + omega*f(2)
     wk2(j1-2*js1,j2-2*js2,j3,hz)=(1.-omega)*q(3) + omega*f(3)
   end if

   ! maximum change in the ghost values (for the interface iteration)
   do n=0,3
     err=max(err,abs(q(n)-f(n)))
   end do

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3,0),xy1(i1-is1,i2-is2,i3,1),0.,t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3,0),xy2(j1-js1,j2-js2,j3,1),0.,t, hz, uv(1) )
     call ogderiv(ep, 0,0,0,0, xy1(i1-2*is1,i2-2*is2,i3,0),xy1(i1-2*is1,i2-2*is2,i3,1),0.,t, hz, uv(2) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-2*js1,j2-2*js2,j3,0),xy2(j1-2*js1,j2-2*js2,j3,1),0.,t, hz, uv(3) )

     evv(0)=f(0)-uv(0)
     evv(1)=f(1)-uv(1)
     evv(2)=f(2)-uv(2)
     evv(3)=f(3)-uv(3)

     write(*,'(" gdm24c: ghost: (i1,i2)=",2i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,uv(0),uv(2), evv(0),evv(2)
     write(*,'(" gdm24c: ghost: (j1,j2)=",2i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,uv(1),uv(3), evv(1),evv(3)
   end if

 endLoopsMask2d()

 if( useJacobiUpdate.ne.0 )then
   ! Jacobi-update: now fill in values
   beginLoopsMask2d()
     u1(i1-  is1,i2-  is2,i3,hz)=wk1(i1-  is1,i2-  is2,i3,hz)
     u2(j1-  js1,j2-  js2,j3,hz)=wk2(j1-  js1,j2-  js2,j3,hz)
     u1(i1-2*is1,i2-2*is2,i3,hz)=wk1(i1-2*is1,i2-2*is2,i3,hz)
     u2(j1-2*js1,j2-2*js2,j3,hz)=wk2(j1-2*js1,j2-2*js2,j3,hz)
   endLoopsMask2d()
 end if

#endMacro


! =====================================================================================
! ======================= THREE-DIMENSIONAL GDM INTERFACE =============================
! =====================================================================================


! -------------------------------------------------------------------------------------
! Macro: Evaluate the twilight-zone forcing for the GDM equations in 3D (at time t)
!
! Output:
!   fpv(0,m) : RHS to P_m equation
!   fev      : RHS to u equation
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro evalTZForcingGDM3d(xy,i1,i2,i3,numberOfPolarizationVectors,c,alphaP,a0v,a1v,b0v,b1v,fpv,fev)

  xe0=xy(i1,i2,i3,0)
  ye0=xy(i1,i2,i3,1)
  ze0=xy(i1,i2,i3,2)
  call ogderiv(ep, 0,0,0,0, xe0,ye0,ze0,t,hz, es(0)   )
  call ogderiv(ep, 1,0,0,0, xe0,ye0,ze0,t,hz, est(0)  )
  call ogderiv(ep, 2,0,0,0, xe0,ye0,ze0,t,hz, estt(0) )
  call ogderiv(ep, 0,2,0,0, xe0,ye0,ze0,t,hz, esxx(0) )
  call ogderiv(ep, 0,0,2,0, xe0,ye0,ze0,t,hz, esyy(0) )
  call ogderiv(ep, 0,0,0,2, xe0,ye0,ze0,t,hz, eszz(0) )

  pvtt=0.  ! holds sum of P_m,tt
  do jv=0,numberOfPolarizationVectors-1
    pc = pxc + jv   ! TZ component for P_jv
    call ogderiv(ep, 0,0,0,0, xe0,ye0,ze0,t,pc, pe(0)   )
    call ogderiv(ep, 1,0,0,0, xe0,ye0,ze0,t,pc, pet(0)  )
    call ogderiv(ep, 2,0,0,0, xe0,ye0,ze0,t,pc, pett(0) )

    fpv(0,jv) = pett(0) + b1v(jv)*pet(0) + b0v(jv)*pe(0) - a0v(jv)*es(0) - a1v(jv)*est(0)
    pvtt = pvtt + pett(0)
  end do

  ! u_tt - c^2 Delta(u) + alphaP*P_tt = fev
  fev = estt(0) - c**2*( esxx(0) + esyy(0) + eszz(0) ) + alphaP*pvtt

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM interface jump conditions, 3D, order 2
!   f(0) = [ kappa u.n ]
!   f(1) = [ beta*c^2*Delta(u) - alphaP*fp + fe ]
!  Note: the forcings fev1, fev2 are zero unless twilightZone=1
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro eval3dJumpGDMOrder2()

 f(0) = (an1*w1x+an2*w1y+an3*w1z)*kappa1 -\
        (an1*w2x+an2*w2y+an3*w2z)*kappa2
 f(1) = ( beta1*c1**2*w1Lap - alphaP1*fp1(0) + fev1(0) ) - \
        ( beta2*c2**2*w2Lap - alphaP2*fp2(0) + fev2(0) )

 if( twilightZone.eq.1 )then
   ! The TZ solution has [u_n]=0 so [kappa u_n] is not zero when kappa1 != kappa2:
   call ogderiv(ep, 0,1,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wex  )
   call ogderiv(ep, 0,0,1,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wey  )
   call ogderiv(ep, 0,0,0,1, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wez  )
   f(0) = f(0) - (an1*wex+an2*wey+an3*wez)*( kappa1 - kappa2 )
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=3, ORDER=2, GRID=Rectangular
!
!  Unknowns: u1(-1), u2(-1)
!    [ kappa u.n ] = 0
!    [ beta*c^2*Delta(u) - alphaP*fp + fe ] = 0
!
!  beta1, beta2 depend only on dt and the GDM parameters so the matrix is the
!  same at all points on the interface (formed and factored once).
!
!  OPTION : PREDICT_ORDER_4 = predictor (Stage I) for the 4th-order scheme: the jump conditions
!           are evaluated with 4th-order accurate derivatives of u (the matrix and the GDM
!           terms are still the 2nd-order ones).
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost32r(OPTION)

 ! ****************************************************
 ! ********  3D, ORDER=2, RECTANGULAR, GDM ************
 ! ****************************************************

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost32r : t,dt=",2e10.2)') t,dt
 end if

 ! For rectangular, both sides must have axis1==axis2:
 if( axis1.ne.axis2 )then
   write(*,'("assignGDMInterfaceGhost32r: ERROR: axis1.ne.axis2")')
   stop 8836
 end if

 an1=an1Cartesian
 an2=an2Cartesian
 an3=an3Cartesian

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fev2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
 end do

 ! --- beta1, beta2 : evaluate at the first point (they do not depend on the point) ---
 beta1=1.
 beta2=1.
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
 getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

 ! -- Form matrix for u (same as 23r with the second row scaled by beta) ----
 a2h(0,0)=-is*kappa1*(1./(2.*dx1(axis1)))       ! coeff of u1(-1) in [kappa* u.n]=0
 a2h(0,1)= js*kappa2*(1./(2.*dx2(axis2)))       ! coeff of u2(-1) in [kappa* u.n]=0
 a2h(1,0)=   beta1*c1**2/(dx1(axis1)**2 )      ! coeff of u1(-1) in [beta*c^2*Lap(u) + ...]=0
 a2h(1,1)=  -beta2*c2**2/(dx2(axis2)**2 )      ! coeff of u2(-1) in [beta*c^2*Lap(u) + ...]=0
 do m2=0,1
   do m1=0,1
     a2hf(m1,m2)=a2h(m1,m2)  ! holds factored version
   end do
 end do

 if( debug.ge.2 .and. t.le.5*dt )then
   write(*,'(" gdm32r: beta1,beta2=",2(1pe12.4)," alphaP1,alphaP2=",2(1pe10.2))') beta1,beta2,alphaP1,alphaP2
   write(*,*) "gdm32r: Matrix a2h"
   do n=0,1
     write(*,'(2(1pe10.2))') (a2h(n,nn),nn=0,1)
   end do
 end if

 call dgeco( a2hf(0,0), 2, 2, ipivot2h(0),rcond,work(0))

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask3d()

   ! --- first evaluate the equations we want to solve with the wrong values at the ghost points: ----
   #If #OPTION eq "PREDICT_ORDER_4"
     #perl $ORDER=4;
     evalInterfaceDerivatives3d()
   #Else
     evalInterfaceDerivatives3d()
   #End

   if( twilightZone.eq.1 )then
     evalTZForcingGDM3d(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fpv1,fev1(0))
     evalTZForcingGDM3d(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fpv2,fev2(0))
   end if

   ! eval dispersive forcings for domain 1 and 2
   getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
   getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

   eval3dJumpGDMOrder2()

   q(0) = u1(i1-is1,i2-is2,i3-is3,hz)
   q(1) = u2(j1-js1,j2-js2,j3-js3,hz)

   if( debug.gt.2 )then
     write(*,'(" gdm32r: (i1,i2,i3)=",3i3," residual f=",2(1pe10.2)," q=",2(1pe10.2))') i1,i2,i3,f(0),f(1),q(0),q(1)
   end if

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,1
     f(n) = (a2h(n,0)*q(0)+a2h(n,1)*q(1)) - f(n)
   end do

   job=0
   call dgesl( a2hf(0,0), 2, 2, ipivot2h(0), f(0), job)

   u1(i1-is1,i2-is2,i3-is3,hz)=f(0)
   u2(j1-js1,j2-js2,j3-js3,hz)=f(1)

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3-is3,0),xy1(i1-is1,i2-is2,i3-is3,1),xy1(i1-is1,i2-is2,i3-is3,2),t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3-js3,0),xy2(j1-js1,j2-js2,j3-js3,1),xy2(j1-js1,j2-js2,j3-js3,2),t, hz, uv(1) )

     evv(0)=u1(i1-is1,i2-is2,i3-is3,hz)-uv(0)
     evv(1)=u2(j1-js1,j2-js2,j3-js3,hz)-uv(1)

     write(*,'(" gdm32r: ghost: (i1,i2,i3)=",3i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') i1-is1,i2-is2,i3-is3,uv(0), evv(0)
     write(*,'(" gdm32r: ghost: (j1,j2,j3)=",3i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') j1-js1,j2-js2,j3-js3,uv(1), evv(1)
   end if

 endLoopsMask3d()

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=3, ORDER=2, GRID=Curvilinear
!
!  Unknowns: u1(-1), u2(-1)
!    [ kappa u.n ] = 0
!    [ beta*c^2*Delta(u) - alphaP*fp + fe ] = 0
!
!  The normal and the Laplacian stencil vary along the interface so the 2x2 matrix
!  is formed at each point (same as 23c with the Laplacian row scaled by beta).
!  beta1, beta2 depend only on dt and the GDM parameters.
!  Note: the derivatives are evaluated to order $ORDER (set by the caller), so this
!  macro can also be used as the Stage I predictor for the 4th-order scheme.
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost32c()

 ! ****************************************************
 ! ********  3D, ORDER=2, CURVILINEAR, GDM ************
 ! ****************************************************

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost32c : t,dt=",2e10.2)') t,dt
 end if

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fev2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
 end do

 ! --- beta1, beta2 : evaluate at the first point (they do not depend on the point) ---
 beta1=1.
 beta2=1.
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
 getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

 if( debug.ge.2 .and. t.le.5*dt )then
   write(*,'(" gdm32c: beta1,beta2=",2(1pe12.4)," alphaP1,alphaP2=",2(1pe10.2))') beta1,beta2,alphaP1,alphaP2
 end if

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask3d()

   ! here is the normal (assumed to be the same on both sides)
   an1=rsxy1(i1,i2,i3,axis1,0)
   an2=rsxy1(i1,i2,i3,axis1,1)
   an3=rsxy1(i1,i2,i3,axis1,2)
   aNorm=max(epsx,sqrt(an1**2+an2**2+an3**2))
   an1=an1/aNorm
   an2=an2/aNorm
   an3=an3/aNorm

   ! --- first evaluate the equations we want to solve with the wrong values at the ghost points: ----
   evalInterfaceDerivatives3d()

   if( twilightZone.eq.1 )then
     evalTZForcingGDM3d(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fpv1,fev1(0))
     evalTZForcingGDM3d(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fpv2,fev2(0))
   end if

   ! eval dispersive forcings for domain 1 and 2
   getGDMForcingOrder2(i1,i2,i3, fp1(0), fpv1,fev1(0), p1,p1n, u1,u1n, numberOfPolarizationVectors1,alphaP1,beta1,a0v1,a1v1,b0v1,b1v1)
   getGDMForcingOrder2(j1,j2,j3, fp2(0), fpv2,fev2(0), p2,p2n, u2,u2n, numberOfPolarizationVectors2,alphaP2,beta2,a0v2,a1v2,b0v2,b1v2)

   eval3dJumpGDMOrder2()

   ! --- form the matrix ---
   rxx1(0,0,0)=aj1rxx
   rxx1(0,1,1)=aj1ryy
   rxx1(0,2,2)=aj1rzz
   rxx1(1,0,0)=aj1sxx
   rxx1(1,1,1)=aj1syy
   rxx1(1,2,2)=aj1szz
   rxx1(2,0,0)=aj1txx
   rxx1(2,1,1)=aj1tyy
   rxx1(2,2,2)=aj1tzz

   rxx2(0,0,0)=aj2rxx
   rxx2(0,1,1)=aj2ryy
   rxx2(0,2,2)=aj2rzz
   rxx2(1,0,0)=aj2sxx
   rxx2(1,1,1)=aj2syy
   rxx2(1,2,2)=aj2szz
   rxx2(2,0,0)=aj2txx
   rxx2(2,1,1)=aj2tyy
   rxx2(2,2,2)=aj2tzz

   ! clap1 : coeff of u(-1) from lap = u.xx + u.yy + u.zz
   clap1=(rsxy1(i1,i2,i3,axis1,0)**2+rsxy1(i1,i2,i3,axis1,1)**2+rsxy1(i1,i2,i3,axis1,2)**2)/(dr1(axis1)**2) \
             -is*(rxx1(axis1,0,0)+rxx1(axis1,1,1)+rxx1(axis1,2,2))/(2.*dr1(axis1))
   clap2=(rsxy2(j1,j2,j3,axis2,0)**2+rsxy2(j1,j2,j3,axis2,1)**2+rsxy2(j1,j2,j3,axis2,2)**2)/(dr2(axis2)**2) \
             -js*(rxx2(axis2,0,0)+rxx2(axis2,1,1)+rxx2(axis2,2,2))/(2.*dr2(axis2))

   a2(0,0)=-is*kappa1*(an1*rsxy1(i1,i2,i3,axis1,0)+an2*rsxy1(i1,i2,i3,axis1,1)+an3*rsxy1(i1,i2,i3,axis1,2))/(2.*dr1(axis1))
   a2(0,1)= js*kappa2*(an1*rsxy2(j1,j2,j3,axis2,0)+an2*rsxy2(j1,j2,j3,axis2,1)+an3*rsxy2(j1,j2,j3,axis2,2))/(2.*dr2(axis2))

   a2(1,0)= beta1*clap1*c1**2
   a2(1,1)=-beta2*clap2*c2**2

   q(0) = u1(i1-is1,i2-is2,i3-is3,hz)
   q(1) = u2(j1-js1,j2-js2,j3-js3,hz)

   if( debug.gt.2 )then
     write(*,'(" gdm32c: (i1,i2,i3)=",3i3," residual f=",2(1pe10.2)," q=",2(1pe10.2))') i1,i2,i3,f(0),f(1),q(0),q(1)
   end if

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,1
     f(n) = (a2(n,0)*q(0)+a2(n,1)*q(1)) - f(n)
   end do

   call dgeco( a2(0,0), 2, 2, ipvt(0),rcond,work(0))
   job=0
   call dgesl( a2(0,0), 2, 2, ipvt(0), f(0), job)

   u1(i1-is1,i2-is2,i3-is3,hz)=f(0)
   u2(j1-js1,j2-js2,j3-js3,hz)=f(1)

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3-is3,0),xy1(i1-is1,i2-is2,i3-is3,1),xy1(i1-is1,i2-is2,i3-is3,2),t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3-js3,0),xy2(j1-js1,j2-js2,j3-js3,1),xy2(j1-js1,j2-js2,j3-js3,2),t, hz, uv(1) )

     evv(0)=u1(i1-is1,i2-is2,i3-is3,hz)-uv(0)
     evv(1)=u2(j1-js1,j2-js2,j3-js3,hz)-uv(1)

     write(*,'(" gdm32c: ghost: (i1,i2,i3)=",3i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') i1-is1,i2-is2,i3-is3,uv(0), evv(0)
     write(*,'(" gdm32c: ghost: (j1,j2,j3)=",3i3," uTrue= ",(1pe10.2)," uErr= ",(1pe8.1))') j1-js1,j2-js2,j3-js3,uv(1), evv(1)
   end if

 endLoopsMask3d()

#endMacro


! =====================================================================================
! ===================== THREE-DIMENSIONAL FOURTH-ORDER GDM INTERFACE ==================
! =====================================================================================


! -------------------------------------------------------------------------------------
! Macro: twilight-zone forcings (and derivatives) for the GDM equations, 3D, 4th-order
!
!  u_tt - c^2 Delta(u) + alphaP*P_tt = fe
!  P_m,tt + b1 P_m,t + b0 P_m - a0 u - a1 u_t = fp_m
!
! Output (first index 0):
!  fev,fevx,fevy,fevz,fEt,fEtt,LfE  : fe, grad(fe), fe.t, fe.tt, c^2*Delta(fe)
!  fpv,fpvx,fpvy,fpvz,fPt,fPtt,LfP  : fp_m, grad(fp_m), fp_m.t, fp_m.tt, c^2*Delta(fp_m)
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro evalTZForcingGDM3dOrder4(xy,i1,i2,i3,numberOfPolarizationVectors,cc,alphaP,a0v,a1v,b0v,b1v,fev,fevx,fevy,fevz,fEt,fEtt,LfE,fpv,fpvx,fpvy,fpvz,fPt,fPtt,LfP)

  xe0=xy(i1,i2,i3,0)
  ye0=xy(i1,i2,i3,1)
  ze0=xy(i1,i2,i3,2)

  ! --- derivatives of u ---
  do m=0,4
    call ogderiv(ep, m,0,0,0, xe0,ye0,ze0,t,hz, tze(m) )
  end do
  do m=0,2
    call ogderiv(ep, m,1,0,0, xe0,ye0,ze0,t,hz, tzex(m) )
    call ogderiv(ep, m,0,1,0, xe0,ye0,ze0,t,hz, tzey(m) )
    call ogderiv(ep, m,0,0,1, xe0,ye0,ze0,t,hz, tzez(m) )
    call ogderiv(ep, m,2,0,0, xe0,ye0,ze0,t,hz, tzxx )
    call ogderiv(ep, m,0,2,0, xe0,ye0,ze0,t,hz, tzyy )
    call ogderiv(ep, m,0,0,2, xe0,ye0,ze0,t,hz, tzzz )
    tzeLap(m) = tzxx + tzyy + tzzz
  end do
  call ogderiv(ep, 0,3,0,0, xe0,ye0,ze0,t,hz, tzxxx )
  call ogderiv(ep, 0,1,2,0, xe0,ye0,ze0,t,hz, tzxyy )
  call ogderiv(ep, 0,1,0,2, xe0,ye0,ze0,t,hz, tzxzz )
  call ogderiv(ep, 0,2,1,0, xe0,ye0,ze0,t,hz, tzxxy )
  call ogderiv(ep, 0,0,3,0, xe0,ye0,ze0,t,hz, tzyyy )
  call ogderiv(ep, 0,0,1,2, xe0,ye0,ze0,t,hz, tzyzz )
  call ogderiv(ep, 0,2,0,1, xe0,ye0,ze0,t,hz, tzxxz )
  call ogderiv(ep, 0,0,2,1, xe0,ye0,ze0,t,hz, tzyyz )
  call ogderiv(ep, 0,0,0,3, xe0,ye0,ze0,t,hz, tzzzz )
  tzeLapx = tzxxx + tzxyy + tzxzz
  tzeLapy = tzxxy + tzyyy + tzyzz
  tzeLapz = tzxxz + tzyyz + tzzzz
  call ogderiv(ep, 0,4,0,0, xe0,ye0,ze0,t,hz, tzxxxx )
  call ogderiv(ep, 0,0,4,0, xe0,ye0,ze0,t,hz, tzyyyy )
  call ogderiv(ep, 0,0,0,4, xe0,ye0,ze0,t,hz, tzzzzz )
  call ogderiv(ep, 0,2,2,0, xe0,ye0,ze0,t,hz, tzxxyy )
  call ogderiv(ep, 0,2,0,2, xe0,ye0,ze0,t,hz, tzxxzz )
  call ogderiv(ep, 0,0,2,2, xe0,ye0,ze0,t,hz, tzyyzz )
  tzeLapSq = tzxxxx + tzyyyy + tzzzzz + 2.*( tzxxyy + tzxxzz + tzyyzz )

  ! --- derivatives of P_m ---
  tzpSum2=0.     ! sum of P_m,tt
  tzpSum3=0.     ! sum of P_m,ttt
  tzpSum4=0.     ! sum of P_m,tttt
  tzpSumx=0.     ! sum of P_m,ttx
  tzpSumy=0.     ! sum of P_m,tty
  tzpSumz=0.     ! sum of P_m,ttz
  tzpSumLap=0.   ! sum of Delta(P_m,tt)
  do jv=0,numberOfPolarizationVectors-1
    pc = pxc + jv   ! TZ component for P_jv
    do m=0,4
      call ogderiv(ep, m,0,0,0, xe0,ye0,ze0,t,pc, tzp(m) )
    end do
    do m=0,2
      call ogderiv(ep, m,1,0,0, xe0,ye0,ze0,t,pc, tzpx(m) )
      call ogderiv(ep, m,0,1,0, xe0,ye0,ze0,t,pc, tzpy(m) )
      call ogderiv(ep, m,0,0,1, xe0,ye0,ze0,t,pc, tzpz(m) )
      call ogderiv(ep, m,2,0,0, xe0,ye0,ze0,t,pc, tzxx )
      call ogderiv(ep, m,0,2,0, xe0,ye0,ze0,t,pc, tzyy )
      call ogderiv(ep, m,0,0,2, xe0,ye0,ze0,t,pc, tzzz )
      tzpLap(m) = tzxx + tzyy + tzzz
    end do

    fpv(0,jv)  = tzp(2)  + b1v(jv)*tzp(1)  + b0v(jv)*tzp(0)  - a0v(jv)*tze(0)  - a1v(jv)*tze(1)
    fpvx(0,jv) = tzpx(2) + b1v(jv)*tzpx(1) + b0v(jv)*tzpx(0) - a0v(jv)*tzex(0) - a1v(jv)*tzex(1)
    fpvy(0,jv) = tzpy(2) + b1v(jv)*tzpy(1) + b0v(jv)*tzpy(0) - a0v(jv)*tzey(0) - a1v(jv)*tzey(1)
    fpvz(0,jv) = tzpz(2) + b1v(jv)*tzpz(1) + b0v(jv)*tzpz(0) - a0v(jv)*tzez(0) - a1v(jv)*tzez(1)
    fPt(0,jv)  = tzp(3)  + b1v(jv)*tzp(2)  + b0v(jv)*tzp(1)  - a0v(jv)*tze(1)  - a1v(jv)*tze(2)
    fPtt(0,jv) = tzp(4)  + b1v(jv)*tzp(3)  + b0v(jv)*tzp(2)  - a0v(jv)*tze(2)  - a1v(jv)*tze(3)
    LfP(0,jv)  = cc**2*( tzpLap(2) + b1v(jv)*tzpLap(1) + b0v(jv)*tzpLap(0) - a0v(jv)*tzeLap(0) - a1v(jv)*tzeLap(1) )

    tzpSum2   = tzpSum2   + tzp(2)
    tzpSum3   = tzpSum3   + tzp(3)
    tzpSum4   = tzpSum4   + tzp(4)
    tzpSumx   = tzpSumx   + tzpx(2)
    tzpSumy   = tzpSumy   + tzpy(2)
    tzpSumz   = tzpSumz   + tzpz(2)
    tzpSumLap = tzpSumLap + tzpLap(2)
  end do

  fev(0)  = tze(2)  - cc**2*tzeLap(0) + alphaP*tzpSum2
  fevx(0) = tzex(2) - cc**2*tzeLapx   + alphaP*tzpSumx
  fevy(0) = tzey(2) - cc**2*tzeLapy   + alphaP*tzpSumy
  fevz(0) = tzez(2) - cc**2*tzeLapz   + alphaP*tzpSumz
  fEt(0)  = tze(3)  - cc**2*tzeLap(1) + alphaP*tzpSum3
  fEtt(0) = tze(4)  - cc**2*tzeLap(2) + alphaP*tzpSum4
  LfE(0)  = cc**2*( tzeLap(2) - cc**2*tzeLapSq + alphaP*tzpSumLap )

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the GDM interface jump conditions, 3D, order 4
!  (the forcings are zero unless twilightZone=1)
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro eval3dJumpGDMOrder4()

 f(0) = evx1(0)*kappa1 - evx2(0)*kappa2
 f(1) = ( LE1(0) - alphaP1*fp1(0) + fev1(0) ) - \
        ( LE2(0) - alphaP2*fp2(0) + fev2(0) )
 f(2) = kappa1*( LEx1(0) - alphaP1*fPttx1(0) + an1*fevx1(0)+an2*fevy1(0)+an3*fevz1(0) ) - \
        kappa2*( LEx2(0) - alphaP2*fPttx2(0) + an1*fevx2(0)+an2*fevy2(0)+an3*fevz2(0) )
 f(3) = ( LLE1(0) - alphaP1*( fLPtt1(0) + fPtttt1(0) ) + LfE1(0) + fEtt1(0) ) - \
        ( LLE2(0) - alphaP2*( fLPtt2(0) + fPtttt2(0) ) + LfE2(0) + fEtt2(0) )

 if( twilightZone.eq.1 )then
   ! The TZ solution has [u_n]=0 and [u_ttn]=0, so [kappa u_n] and [kappa u_ttn] are not zero when kappa1 != kappa2:
   xe0=xy1(i1,i2,i3,0)
   ye0=xy1(i1,i2,i3,1)
   ze0=xy1(i1,i2,i3,2)
   call ogderiv(ep, 0,1,0,0, xe0,ye0,ze0,t, hz, wex  )
   call ogderiv(ep, 0,0,1,0, xe0,ye0,ze0,t, hz, wey  )
   call ogderiv(ep, 0,0,0,1, xe0,ye0,ze0,t, hz, wez  )
   f(0) = f(0) - (an1*wex+an2*wey+an3*wez)*( kappa1 - kappa2 )
   call ogderiv(ep, 2,1,0,0, xe0,ye0,ze0,t, hz, wex  )
   call ogderiv(ep, 2,0,1,0, xe0,ye0,ze0,t, hz, wey  )
   call ogderiv(ep, 2,0,0,1, xe0,ye0,ze0,t, hz, wez  )
   f(2) = f(2) - (an1*wex+an2*wey+an3*wez)*( kappa1 - kappa2 )
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Evaluate the 4th-order GDM interface equations at (i1,i2,i3), (j1,j2,j3), 3D
!   (assumes the forcings have been set)
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro evalGDMInterfaceEquations34()

 ! derivatives of u at the new time (4th-order: grad(u), Lap(u);  2nd-order: Lap(u).x, Lap^2(u) )
 evalMagneticDerivsOrder4(3)

 ! 4th-order derivatives of u at the current time
 #perl $ORDER=4;
 opEvalJacobianDerivatives(rsxy1,i1,i2,i3,aj1,1)
 evalSecondDerivs3d(rsxy1,aj1,u1n,i1,i2,i3,hz,uu1,u1n)
 opEvalJacobianDerivatives(rsxy2,j1,j2,j3,aj2,1)
 evalSecondDerivs3d(rsxy2,aj2,u2n,j1,j2,j3,hz,uu2,u2n)

 LE1(0)  = c1**2*w1Lap
 LLE1(0) = c1**4*w1LapSq
 LE1m(0) = c1**2*u1nLap
 LEx1(0) = c1**2*( an1*(w1xxx+w1xyy+w1xzz) + an2*(w1xxy+w1yyy+w1yzz) + an3*(w1xxz+w1yyz+w1zzz) )
 evx1(0) = an1*w1x +an2*w1y +an3*w1z
 evnx1(0)= an1*u1nx+an2*u1ny+an3*u1nz

 LE2(0)  = c2**2*w2Lap
 LLE2(0) = c2**4*w2LapSq
 LE2m(0) = c2**2*u2nLap
 LEx2(0) = c2**2*( an1*(w2xxx+w2xyy+w2xzz) + an2*(w2xxy+w2yyy+w2yzz) + an3*(w2xxz+w2yyz+w2zzz) )
 evx2(0) = an1*w2x +an2*w2y +an3*w2z
 evnx2(0)= an1*u2nx+an2*u2ny+an3*u2nz

 getGDMForcingOrder4(3,LEFT,i1,i2,i3,numberOfPolarizationVectors1,alphaP1,a0v1,a1v1,b0v1,b1v1,\
                     fev1,fevx1,fevy1,fevz1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fpvz1,fPt1,fPtt1,LfP1,LE1,LLE1,LE1m,LEx1,evx1,evnx1,\
                     fp1,fPttx1,fLPtt1,fPtttt1)
 getGDMForcingOrder4(3,RIGHT,j1,j2,j3,numberOfPolarizationVectors2,alphaP2,a0v2,a1v2,b0v2,b1v2,\
                     fev2,fevx2,fevy2,fevz2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fpvz2,fPt2,fPtt2,LfP2,LE2,LLE2,LE2m,LEx2,evx2,evnx2,\
                     fp2,fPttx2,fLPtt2,fPtttt2)

 eval3dJumpGDMOrder4()

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=3, ORDER=4, GRID=Rectangular  (STAGE II)
!
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The discrete jump conditions are linear in the unknowns with coefficients that depend only on
!  dx, dt, the material and the GDM parameters. The 4x4 matrix is formed by perturbing each unknown
!  at the first interface point and re-evaluating the jump conditions, and is then factored once.
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost34r()

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost34r : useJacobiUpdate=",i2," t,dt=",2e10.2)') useJacobiUpdate,t,dt
 end if

 ! For rectangular, both sides must have axis1==axis2:
 if( axis1.ne.axis2 )then
   write(*,'("assignGDMInterfaceGhost34r: ERROR: axis1.ne.axis2")')
   stop 8837
 end if

 an1=an1Cartesian
 an2=an2Cartesian
 an3=an3Cartesian

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fevx1(0)=0.
 fevy1(0)=0.
 fevz1(0)=0.
 fEt1(0)=0.
 fEtt1(0)=0.
 LfE1(0)=0.
 fev2(0)=0.
 fevx2(0)=0.
 fevy2(0)=0.
 fevz2(0)=0.
 fEt2(0)=0.
 fEtt2(0)=0.
 LfE2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
   fpvx1(0,jv)=0.
   fpvy1(0,jv)=0.
   fpvz1(0,jv)=0.
   fPt1(0,jv)=0.
   fPtt1(0,jv)=0.
   LfP1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
   fpvx2(0,jv)=0.
   fpvy2(0,jv)=0.
   fpvz2(0,jv)=0.
   fPt2(0,jv)=0.
   fPtt2(0,jv)=0.
   LfP2(0,jv)=0.
 end do

 ! ---- Form the matrix by perturbing the unknowns at the first point ----
 i1=n1a
 i2=n2a
 i3=n3a
 j1=m1a
 j2=m2a
 j3=m3a
 q(0) = u1(i1-  is1,i2-  is2,i3-  is3,hz)
 q(1) = u2(j1-  js1,j2-  js2,j3-  js3,hz)
 q(2) = u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
 q(3) = u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)

 evalGDMInterfaceEquations34()
 do n=0,3
   f0(n)=f(n)
 end do
 delta=1.
 do m2=0,3
   setGhostUnknown34(m2,q(m2)+delta)
   evalGDMInterfaceEquations34()
   do m1=0,3
     a4h(m1,m2)=(f(m1)-f0(m1))/delta
     a4hf(m1,m2)=a4h(m1,m2)  ! holds factored version
   end do
   setGhostUnknown34(m2,q(m2))   ! restore
 end do

 call dgeco( a4hf(0,0), 4, 4, ipivot4h(0),rcond,work(0))
 if( debug.gt.1 .and. t.le.5*dt )then
   write(*,'(" gdm34r: rcond=",e10.2," matrix a4h:")') rcond
   do m1=0,3
     write(*,'(4(1pe12.4))') (a4h(m1,m2),m2=0,3)
   end do
 end if

 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask3d()

   if( twilightZone.eq.1 )then
     evalTZForcingGDM3dOrder4(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fev1,fevx1,fevy1,fevz1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fpvz1,fPt1,fPtt1,LfP1)
     evalTZForcingGDM3dOrder4(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fev2,fevx2,fevy2,fevz2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fpvz2,fPt2,fPtt2,LfP2)
   end if

   ! first evaluate the equations we want to solve with the wrong values at the ghost points:
   evalGDMInterfaceEquations34()
   if( debug.gt.2 )then
     write(*,'(" gdm34r: (i1,i2,i3)=",3i3," residual f=",4(1pe10.2))') i1,i2,i3,(f(n),n=0,3)
   end if

   q(0) = u1(i1-  is1,i2-  is2,i3-  is3,hz)
   q(1) = u2(j1-  js1,j2-  js2,j3-  js3,hz)
   q(2) = u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
   q(3) = u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,3
     f(n) = (a4h(n,0)*q(0)+a4h(n,1)*q(1)+a4h(n,2)*q(2)+a4h(n,3)*q(3)) - f(n)
   end do

   job=0
   call dgesl( a4hf(0,0), 4, 4, ipivot4h(0), f(0), job)

   if( useJacobiUpdate.eq.0 )then
     u1(i1-  is1,i2-  is2,i3-  is3,hz)=f(0)
     u2(j1-  js1,j2-  js2,j3-  js3,hz)=f(1)
     u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=f(2)
     u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=f(3)
   else
     ! Jacobi update -- save answer in work space
     wk1(i1-  is1,i2-  is2,i3-  is3,hz)=f(0)
     wk2(j1-  js1,j2-  js2,j3-  js3,hz)=f(1)
     wk1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=f(2)
     wk2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=f(3)
   end if

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3-is3,0),xy1(i1-is1,i2-is2,i3-is3,1),xy1(i1-is1,i2-is2,i3-is3,2),t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3-js3,0),xy2(j1-js1,j2-js2,j3-js3,1),xy2(j1-js1,j2-js2,j3-js3,2),t, hz, uv(1) )
     call ogderiv(ep, 0,0,0,0, xy1(i1-2*is1,i2-2*is2,i3-2*is3,0),xy1(i1-2*is1,i2-2*is2,i3-2*is3,1),xy1(i1-2*is1,i2-2*is2,i3-2*is3,2),t, hz, uv(2) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-2*js1,j2-2*js2,j3-2*js3,0),xy2(j1-2*js1,j2-2*js2,j3-2*js3,1),xy2(j1-2*js1,j2-2*js2,j3-2*js3,2),t, hz, uv(3) )

     evv(0)=f(0)-uv(0)
     evv(1)=f(1)-uv(1)
     evv(2)=f(2)-uv(2)
     evv(3)=f(3)-uv(3)

     write(*,'(" gdm34r: ghost: (i1,i2,i3)=",3i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,i3,uv(0),uv(2), evv(0),evv(2)
     write(*,'(" gdm34r: ghost: (j1,j2,j3)=",3i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,j3,uv(1),uv(3), evv(1),evv(3)
   end if

 endLoopsMask3d()

 if( useJacobiUpdate.ne.0 )then
   ! Jacobi-update: now fill in values
   beginLoopsMask3d()
     u1(i1-  is1,i2-  is2,i3-  is3,hz)=wk1(i1-  is1,i2-  is2,i3-  is3,hz)
     u2(j1-  js1,j2-  js2,j3-  js3,hz)=wk2(j1-  js1,j2-  js2,j3-  js3,hz)
     u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=wk1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
     u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=wk2(j1-2*js1,j2-2*js2,j3-2*js3,hz)
   endLoopsMask3d()
 end if

#endMacro


! -------------------------------------------------------------------------------------
! Macro: Assign interface ghost values for GDM, DIM=3, ORDER=4, GRID=Curvilinear  (STAGE II)
!
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The normal and the metric terms vary along the interface so the 4x4 matrix is formed at each
!  point by perturbing each unknown and re-evaluating the jump conditions. Ghost values at
!  neighbouring (tangential) points (from cross-derivative terms) are treated explicitly (Jacobi).
!  The update uses the relaxation parameter omega as in assignGDMInterfaceGhost24c.
!  Note: the matrices are not cached since they depend on dt through the GDM coefficients.
!  *new* Nov 28, 2026
! -------------------------------------------------------------------------------------
#beginMacro assignGDMInterfaceGhost34c()

 if( t.le.5*dt .and. debug.gt.1 )then
   write(*,'("macro: assignGDMInterfaceGhost34c : useJacobiUpdate=",i2," t,dt=",2e10.2)') useJacobiUpdate,t,dt
 end if

 ! --- initialize forcing functions (these remain zero unless TZ) ---
 fev1(0)=0.
 fevx1(0)=0.
 fevy1(0)=0.
 fevz1(0)=0.
 fEt1(0)=0.
 fEtt1(0)=0.
 LfE1(0)=0.
 fev2(0)=0.
 fevx2(0)=0.
 fevy2(0)=0.
 fevz2(0)=0.
 fEt2(0)=0.
 fEtt2(0)=0.
 LfE2(0)=0.
 do jv=0,numberOfPolarizationVectors1-1
   fpv1(0,jv)=0.
   fpvx1(0,jv)=0.
   fpvy1(0,jv)=0.
   fpvz1(0,jv)=0.
   fPt1(0,jv)=0.
   fPtt1(0,jv)=0.
   LfP1(0,jv)=0.
 end do
 do jv=0,numberOfPolarizationVectors2-1
   fpv2(0,jv)=0.
   fpvx2(0,jv)=0.
   fpvy2(0,jv)=0.
   fpvz2(0,jv)=0.
   fPt2(0,jv)=0.
   fPtt2(0,jv)=0.
   LfP2(0,jv)=0.
 end do

 err=0.
 nn=-1 ! counts points on the interface
 ! ----------------- START LOOP OVER INTERFACE -------------------------
 beginLoopsMask3d()

   nn=nn+1

   ! here is the normal (assumed to be the same on both sides)
   an1=rsxy1(i1,i2,i3,axis1,0)
   an2=rsxy1(i1,i2,i3,axis1,1)
   an3=rsxy1(i1,i2,i3,axis1,2)
   aNorm=max(epsx,sqrt(an1**2+an2**2+an3**2))
   an1=an1/aNorm
   an2=an2/aNorm
   an3=an3/aNorm

   if( twilightZone.eq.1 )then
     evalTZForcingGDM3dOrder4(xy1,i1,i2,i3,numberOfPolarizationVectors1,c1,alphaP1,a0v1,a1v1,b0v1,b1v1,fev1,fevx1,fevy1,fevz1,fEt1,fEtt1,LfE1,fpv1,fpvx1,fpvy1,fpvz1,fPt1,fPtt1,LfP1)
     evalTZForcingGDM3dOrder4(xy2,j1,j2,j3,numberOfPolarizationVectors2,c2,alphaP2,a0v2,a1v2,b0v2,b1v2,fev2,fevx2,fevy2,fevz2,fEt2,fEtt2,LfE2,fpv2,fpvx2,fpvy2,fpvz2,fPt2,fPtt2,LfP2)
   end if

   q(0) = u1(i1-  is1,i2-  is2,i3-  is3,hz)
   q(1) = u2(j1-  js1,j2-  js2,j3-  js3,hz)
   q(2) = u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
   q(3) = u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)

   ! first evaluate the equations we want to solve with the wrong values at the ghost points:
   evalGDMInterfaceEquations34()
   do n=0,3
     f0(n)=f(n)
   end do
   if( debug.gt.2 )then
     write(*,'(" gdm34c: (i1,i2,i3)=",3i3," residual f=",4(1pe10.2))') i1,i2,i3,(f0(n),n=0,3)
   end if

   ! ---- Form the matrix at this point by perturbing the unknowns ----
   delta=1.
   do m2=0,3
     setGhostUnknown34(m2,q(m2)+delta)
     evalGDMInterfaceEquations34()
     do m1=0,3
       a4h(m1,m2)=(f(m1)-f0(m1))/delta
       a4hf(m1,m2)=a4h(m1,m2)  ! holds factored version
     end do
     setGhostUnknown34(m2,q(m2))   ! restore
   end do

   call dgeco( a4hf(0,0), 4, 4, ipivot4h(0),rcond,work(0))
   if( nn.eq.0 .and. debug.gt.1 .and. t.le.5*dt )then
     write(*,'(" gdm34c: (i1,i2,i3)=",3i3," rcond=",e10.2," matrix a4h:")') i1,i2,i3,rcond
     do m1=0,3
       write(*,'(4(1pe12.4))') (a4h(m1,m2),m2=0,3)
     end do
   end if

   ! subtract off the contributions from the wrong values at the ghost points:
   do n=0,3
     f(n) = (a4h(n,0)*q(0)+a4h(n,1)*q(1)+a4h(n,2)*q(2)+a4h(n,3)*q(3)) - f0(n)
   end do

   job=0
   call dgesl( a4hf(0,0), 4, 4, ipivot4h(0), f(0), job)

   if( useJacobiUpdate.eq.0 )then
     u1(i1-  is1,i2-  is2,i3-  is3,hz)=(1.-omega)*q(0) + omega*f(0)
     u2(j1-  js1,j2-  js2,j3-  js3,hz)=(1.-omega)*q(1) + omega*f(1)
     u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=(1.-omega)*q(2) + omega*f(2)
     u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=(1.-omega)*q(3) + omega*f(3)
   else
     ! Jacobi update -- save answer in work space
     wk1(i1-  is1,i2-  is2,i3-  is3,hz)=(1.-omega)*q(0) + omega*f(0)
     wk2(j1-  js1,j2-  js2,j3-  js3,hz)=(1.-omega)*q(1) + omega*f(1)
     wk1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=(1.-omega)*q(2) + omega*f(2)
     wk2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=(1.-omega)*q(3) + omega*f(3)
   end if

   ! maximum change in the ghost values (for the interface iteration)
   do n=0,3
     err=max(err,abs(q(n)-f(n)))
   end do

   if( debug.gt.1 .and. twilightZone.eq.1 )then
     ! check errors
     call ogderiv(ep, 0,0,0,0, xy1(i1-is1,i2-is2,i3-is3,0),xy1(i1-is1,i2-is2,i3-is3,1),xy1(i1-is1,i2-is2,i3-is3,2),t, hz, uv(0) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-js1,j2-js2,j3-js3,0),xy2(j1-js1,j2-js2,j3-js3,1),xy2(j1-js1,j2-js2,j3-js3,2),t, hz, uv(1) )
     call ogderiv(ep, 0,0,0,0, xy1(i1-2*is1,i2-2*is2,i3-2*is3,0),xy1(i1-2*is1,i2-2*is2,i3-2*is3,1),xy1(i1-2*is1,i2-2*is2,i3-2*is3,2),t, hz, uv(2) )
     call ogderiv(ep, 0,0,0,0, xy2(j1-2*js1,j2-2*js2,j3-2*js3,0),xy2(j1-2*js1,j2-2*js2,j3-2*js3,1),xy2(j1-2*js1,j2-2*js2,j3-2*js3,2),t, hz, uv(3) )

     evv(0)=f(0)-uv(0)
     evv(1)=f(1)-uv(1)
     evv(2)=f(2)-uv(2)
     evv(3)=f(3)-uv(3)

     write(*,'(" gdm34c: ghost: (i1,i2,i3)=",3i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,i3,uv(0),uv(2), evv(0),evv(2)
     write(*,'(" gdm34c: ghost: (j1,j2,j3)=",3i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,j3,uv(1),uv(3), evv(1),evv(3)
   end if

 endLoopsMask3d()

 if( useJacobiUpdate.ne.0 )then
   ! Jacobi-update: now fill in values
   beginLoopsMask3d()
     u1(i1-  is1,i2-  is2,i3-  is3,hz)=wk1(i1-  is1,i2-  is2,i3-  is3,hz)
     u2(j1-  js1,j2-  js2,j3-  js3,hz)=wk2(j1-  js1,j2-  js2,j3-  js3,hz)
     u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=wk1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
     u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=wk2(j1-2*js1,j2-2*js2,j3-2*js3,hz)
   endLoopsMask3d()
 end if

#endMacro
