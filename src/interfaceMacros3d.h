!         -*- mode: F90 -*-
! --------------------------------------------------------------------------
! ******** define some interface macros for 3D *********
! --------------------------------------------------------------------------


! --------------------------------------------------------------------------
!   Apply interface jump conditions, 3D order 2
! --------------------------------------------------------------------------
#beginMacro eval3dJumpOrder2()

 ! [ kappa w.n ] = 0,  [ c^2 Lap(w) - betaw w ] = 0  (linear term -betaw*w)  *new* Dec 10, 2026
 wI = u1(i1,i2,i3,hz)  ! interface value (the same on both sides)
 f(0) = (an1*w1x+an2*w1y+an3*w1z)*kappa1 -\
        (an1*w2x+an2*w2y+an3*w2z)*kappa2
 f(1) = w1Lap*cSqL1 - w2Lap*cSqL2 - betawJump*wI   ! see evalMagneticField2dJumpOrder2
 if( dampJump.ne.0. )then
   getInterfaceTimeDerivative()   ! damping term [d]*u_t,I  *new* Dec 10, 2026
   f(1) = f(1) - dampJump*wIt
 end if
 if( useInterfaceForcing.eq.1 )then
   f(1) = f(1) + lapWt1*wk1(i1,i2,i3,1) - lapWt2*wk2(j1,j2,j3,1)  ! forcing (discrete conditions)
 end if

 ! write(*,'(" an1,an2,an3=",3(1pe10.2)," w1x,w1y,w1z,w1Lap=",4(1pe10.2))') an1,an2,an3,w1x,w1y,w1z,w1Lap

 if( twilightZone.eq.1 )then
   call ogderiv(ep, 0,1,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wex  )
   call ogderiv(ep, 0,0,1,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wey  )
   call ogderiv(ep, 0,0,0,1, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wez  )

   call ogderiv(ep, 0,2,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wexx )
   call ogderiv(ep, 0,0,2,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, weyy )
   call ogderiv(ep, 0,0,0,2, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, wezz )
   call ogderiv(ep, 0,0,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, weI )
   weLap = wexx + weyy + wezz
   f(0) = f(0) - (an1*wex +an2*wey +an3*wez)*( kappa1 - kappa2 )
   f(1) = f(1) - ( weLap*( cSqL1 - cSqL2 ) - betawJump*weI )
   if( dampJump.ne.0. )then
     call ogderiv(ep, 1,0,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, weIt )
     f(1) = f(1) + dampJump*weIt
     if( interfaceConditionsOption.eq.1 )then
       call ogderiv(ep, 2,0,0,0, xy1(i1,i2,i3,0),xy1(i1,i2,i3,1),xy1(i1,i2,i3,2),t, hz, weItt )
       f(1) = f(1) + (lapWt1-lapWt2)*weItt   ! forcing (discrete conditions)
     end if
   end if
 end if

#endMacro

! ----------------------------------------------------------------------------------
!  Macro:
!    Evaluate the interface equations for checking the coefficients
! ----------------------------------------------------------------------------------
#beginMacro evalInterfaceEquations23c()
 evalInterfaceDerivatives3d()
 eval3dJumpOrder2()
#endMacro


! --------------------------------------------------------------------------
! Macro: Assign interface ghost values, DIM=3, ORDER=2, GRID=Curvilinear
! 
! --------------------------------------------------------------------------
#beginMacro assignInterfaceGhost23c()

  ! ----- scalar wave JUMP CONDITIONS ------
  !    [ kappa u.n ] = 0 
  !    [ c^2 Lap(u) ] = 0 

  if( t.le.2*dt .and. debug.gt.1 )then
    write(*,'("assignInterfaceGhost23c ...")')
  end if

  beginLoopsMask3d()

    ! here is the normal (assumed to be the same on both sides)
    an1=rsxy1(i1,i2,i3,axis1,0)   ! normal (an1,an2)
    an2=rsxy1(i1,i2,i3,axis1,1)
    an3=rsxy1(i1,i2,i3,axis1,2)
    aNorm=max(epsx,sqrt(an1**2+an2**2+an3**2))
    an1=an1/aNorm
    an2=an2/aNorm
    an3=an3/aNorm

    ! --- first evaluate the equations we want to solve with the wrong values at the ghost points:

    evalInterfaceDerivatives3d()
    eval3dJumpOrder2()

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

    a2(1,0)= clap1*cSqL1
    a2(1,1)=-clap2*cSqL2

    q(0) = u1(i1-is1,i2-is2,i3-is3,hz)
    q(1) = u2(j1-js1,j2-js2,j3-js3,hz)

    ! write(*,'(" (i1,i2)=",2i3," an1,an2= ",2(1pe10.2)," q(0:1)=",2(1pe8.1)," clap1,clap2=",2(1pe10.2))') i1,i2,an1,an2,q(0),q(1),cLap1,cLap2

    ! write(*,'(" 23c: (i1,i2,i3)=",3i3," cLap1,cLap2=",2(1pe10.2)," a2=",4(1pe10.2)," f=",2(1pe10.2))') i1,i2,i3,cLap1,cLap2,a2(0,0),a2(1,0),a2(0,1),a2(1,1),f(0),f(1)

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

      ! write(*,'("22r: i1,i2,i3=",3i4," t=",e9.3)') i1,i2,i3,t
      write(*,'(" 23c:ghost: (i1-is1,i2-is2,i3-is3)=",3i3," u-true= ",(1pe10.2)," u-err= ",(1pe8.1))') i1-is1,i2-is2,i3-is3,uv(0), evv(0)
      write(*,'(" 23c:ghost: (j1-js1,j2-js2,j3-js3)=",3i3," u-true= ",(1pe10.2)," u-err= ",(1pe8.1))') j1-js1,j2-js2,j3-js3,uv(1), evv(1)
    
    end if    

  endLoopsMask3d()


#endMacro         


! --------------------------------------------------------------------------
! Macro: Assign interface ghost values, DIM=3, ORDER=2, GRID=Rectangular
!
!  Scalar wave jump conditions:
!    [ kappa u.n ] = 0
!    [ c^2 Lap(u) ] = 0
!  Unknowns: u1(-1), u2(-1) (first ghost point on each side)
!
!  For rectangular grids the 2x2 matrix is constant so it is formed and factored once.
!  *new* Nov 25, 2026
! --------------------------------------------------------------------------
!
!  OPTION : PREDICT_ORDER_4 = predictor (Stage I) for the 4th-order scheme: the jump conditions
!           are evaluated with 4th-order accurate derivatives (the matrix is still the 2nd-order one).
#beginMacro assignInterfaceGhost23r(OPTION)

  if( t.le.2*dt .and. debug.gt.1 )then
    write(*,'("assignInterfaceGhost23r ...")')
  end if

  an1=an1Cartesian
  an2=an2Cartesian
  an3=an3Cartesian

  ! -- Form the matrix (constant for rectangular grids) --
  a2h(0,0)=-is*kappa1*(1./(2.*dx1(axis1)))   ! coeff of u1(-1) in [kappa*u.n]=0
  a2h(0,1)= js*kappa2*(1./(2.*dx2(axis2)))   ! coeff of u2(-1) in [kappa*u.n]=0
  a2h(1,0)=   1.*cSqL1/(dx1(axis1)**2 )      ! coeff of u1(-1) in [c^2*Lap(u)]=0
  a2h(1,1)=  -1.*cSqL2/(dx2(axis2)**2 )      ! coeff of u2(-1) in [c^2*Lap(u)]=0
  do m2=0,1
    do m1=0,1
      a2hf(m1,m2)=a2h(m1,m2)  ! holds factored version
    end do
  end do
  call dgeco( a2hf(0,0), 2, 2, ipivot2h(0),rcond,work(0))

  beginLoopsMask3d()

    ! --- first evaluate the equations we want to solve with the wrong values at the ghost points:
    #If #OPTION eq "PREDICT_ORDER_4"
      #perl $ORDER=4;
      evalInterfaceDerivatives3d()
    #Else
      evalInterfaceDerivatives3d()
    #End
    eval3dJumpOrder2()

    ! if( debug.gt.1 )then
    !   write(debugFile,'(" 23r: (i1,i2,i3)=",3i3," w1x,w1y,w1z,w1lap=",4(1pe10.2)," f=",2(1pe10.2))') i1,i2,i3,w1x,w1y,w1z,w1lap,f(0),f(1)
    ! end if

    q(0) = u1(i1-is1,i2-is2,i3-is3,hz)
    q(1) = u2(j1-js1,j2-js2,j3-js3,hz)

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

      write(*,'(" 23r:ghost: (i1-is1,i2-is2,i3-is3)=",3i3," uStart=",(1pe10.2)," uTrue,u= ",2(1pe10.2)," u-err= ",(1pe8.1))') i1-is1,i2-is2,i3-is3,q(0),uv(0),f(0), evv(0)
      write(*,'(" 23r:ghost: (j1-js1,j2-js2,j3-js3)=",3i3," uStart=",(1pe10.2)," uTrue,u= ",2(1pe10.2)," u-err= ",(1pe8.1))') j1-js1,j2-js2,j3-js3,q(1),uv(1),f(1), evv(1)
    end if

  endLoopsMask3d()

#endMacro


! =====================================================================================================
!  Macro:
!     Initialize various variables and loop bounds
!     Called by interface3d.bf and interface3dOrder4.bf 
! =====================================================================================================
! --------------------------------------------------------------------------
! Macro: Assign interface ghost values, DIM=3, ORDER=4, GRID=Rectangular  (Stage II)
!
!  Scalar wave jump conditions:
!    [ kappa u.n          ] = 0
!    [ c^2 Lap(u)         ] = 0
!    [ kappa c^2 Lap(u).n ] = 0
!    [ c^4 Lap^2(u)       ] = 0
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The mixed derivatives u.ntt use the first ghost line at neighbouring tangential
!  points; these are assumed to have been assigned to 2nd-order by Stage I.
!  For rectangular grids the 4x4 matrix is constant so it is formed and factored once.
!  *new* Nov 25, 2026
! --------------------------------------------------------------------------
#beginMacro assignInterfaceGhost34r()

  if( t.le.5*dt .and. debug.gt.1 )then
    write(*,'("macro: assignInterfaceGhost34r useJacobiUpdate=",i2," t,dt=",2e10.2)') useJacobiUpdate,t,dt
  end if

  an1=an1Cartesian
  an2=an2Cartesian
  an3=an3Cartesian

  ! --------------------------------------------------
  ! ---- form the matrix for the jump conditions  ----
  !   n = axis1, tangential directions t1=axis1p1, t2=axis1p2
  ! --------------------------------------------------

  ! 0: [ kappa u.n ] = 0  (4th-order D0 in the normal direction)
  a0 = dx141(axis1)*kappa1
  b0 = dx241(axis2)*kappa2
  a4h(0,0) = -is*8.*a0
  a4h(0,2) =  is*   a0
  a4h(0,1) =  js*8.*b0
  a4h(0,3) = -js*   b0

  ! 1: [ c^2 Lap(u) ] = 0  (4th-order D+D- in the normal direction)
  aLap0=16.*dx142(axis1)  ! coeff of u1(-1)
  aLap1=-1.*dx142(axis1)  ! coeff of u1(-2)
  bLap0=16.*dx242(axis2)  ! coeff of u2(-1)
  bLap1=-1.*dx242(axis2)  ! coeff of u2(-2)

  a4h(1,0) = aLap0*c1**2
  a4h(1,2) = aLap1*c1**2
  a4h(1,1) =-bLap0*c2**2
  a4h(1,3) =-bLap1*c2**2

  ! 2: [ kappa c^2 Lap(u).n ] = 0 : u.nnn + u.nt1t1 + u.nt2t2 (2nd-order)
  a4h(2,0)=  is*(  1./(dx1(axis1)**3) +1./(dx1(axis1)*dx1(axis1p1)**2) +1./(dx1(axis1)*dx1(axis1p2)**2) )*kappa1*c1**2  ! coeff of u1(-1)
  a4h(2,2)=  is*( -.5/(dx1(axis1)**3) )*kappa1*c1**2                                                                    ! coeff of u1(-2)

  a4h(2,1)= -js*(  1./(dx2(axis2)**3) +1./(dx2(axis2)*dx2(axis2p1)**2) +1./(dx2(axis2)*dx2(axis2p2)**2) )*kappa2*c2**2  ! coeff of u2(-1)
  a4h(2,3)= -js*( -.5/(dx2(axis2)**3) )*kappa2*c2**2                                                                    ! coeff of u2(-2)

  ! 3: [ c^4 Lap^2(u) ] = 0 : u.nnnn + 2 u.nnt1t1 + 2 u.nnt2t2 + (tangential terms) (2nd-order)
  aLapSq0= ( -4./(dx1(axis1)**4) -4./(dx1(axis1)**2*dx1(axis1p1)**2) -4./(dx1(axis1)**2*dx1(axis1p2)**2) )
  aLapSq1= (  1./(dx1(axis1)**4) )
  bLapSq0= ( -4./(dx2(axis2)**4) -4./(dx2(axis2)**2*dx2(axis2p1)**2) -4./(dx2(axis2)**2*dx2(axis2p2)**2) )
  bLapSq1= (  1./(dx2(axis2)**4) )
  a4h(3,0) = aLapSq0*c1**4
  a4h(3,2) = aLapSq1*c1**4
  a4h(3,1) =-bLapSq0*c2**4
  a4h(3,3) =-bLapSq1*c2**4

  addBetawToMatrixOrder4(a4h(0,m2),a4h(1,m2),a4h(2,m2),a4h(3,m2))

  do m2=0,3
    do m1=0,3
      a4hf(m1,m2)=a4h(m1,m2)  ! holds factored version
    end do
  end do

  ! factor the matrix (ONCE)
  call dgeco( a4hf(0,0), 4, 4, ipivot4h(0),rcond,work(0))
  if( debug.gt.3 )then
    write(*,'(" 34r: a4h=",4(e10.2,1x))') ((a4h(m1,m2),m2=0,3),m1=0,3)
    write(*,'(" 34r: rcond=",e10.2)') rcond
  end if

  beginLoopsMask3d() ! =============== start loops =======================

    ! first evaluate the equations we want to solve with the wrong values at the ghost points:
    evalMagneticDerivsOrder4(3)
    evalMagneticFieldJumpOrder4()

    q(0) = u1(i1-  is1,i2-  is2,i3-  is3,hz)
    q(1) = u2(j1-  js1,j2-  js2,j3-  js3,hz)
    q(2) = u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
    q(3) = u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)

    ! if( debug.gt.4 )then ! TEMP DEBUG
    !   write(*,'(" 34r:TEMP (i1,i2,i3)=",3i3," q=",4(1pe10.2)," f=",4(1pe10.2))') i1,i2,i3,(q(n),n=0,3),(f(n),n=0,3)
    !   write(*,'("    w1: x,y,z,Lap=",4(1pe10.2)," xxx,xyy,xzz=",3(1pe10.2)," LapSq=",1pe10.2)') w1x,w1y,w1z,w1Lap,w1xxx,w1xyy,w1xzz,w1LapSq
    !   do m2=-1,1
    !     write(*,'("    u1(i1-1:i1+2,i2+",i2,",i3)=",4(1pe12.4))') m2,(u1(i1+m1,i2+m2,i3,hz),m1=-1,2)
    !   end do
    ! end if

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

      write(*,'(" 34r:ghost: (i1,i2,i3)=",3i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,i3,uv(0),uv(2), evv(0),evv(2)
      write(*,'(" 34r:ghost: (j1,j2,j3)=",3i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,j3,uv(1),uv(3), evv(1),evv(3)
    end if

  endLoopsMask3d()
  ! =============== end loops =======================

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

! --------------------------------------------------------------------------
! Macro: set ghost unknown m (0..3) to the value val (used to form the 34c matrix)
!   m=0: u1(-1), m=1: u2(-1), m=2: u1(-2), m=3: u2(-2)
! --------------------------------------------------------------------------
#beginMacro setGhostUnknown34(m,val)
  if( m.eq.0 )then
    u1(i1-  is1,i2-  is2,i3-  is3,hz)=val
  else if( m.eq.1 )then
    u2(j1-  js1,j2-  js2,j3-  js3,hz)=val
  else if( m.eq.2 )then
    u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)=val
  else
    u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)=val
  end if
#endMacro

! --------------------------------------------------------------------------
! Macro: Assign interface ghost values, DIM=3, ORDER=4, GRID=Curvilinear
!
!  Scalar wave jump conditions:
!    [ kappa u.n          ] = 0
!    [ c^2 Lap(u)         ] = 0
!    [ kappa c^2 Lap(u).n ] = 0
!    [ c^4 Lap^2(u)       ] = 0
!  Unknowns: u1(-1), u2(-1), u1(-2), u2(-2)
!
!  The discrete jump conditions are linear in the unknowns. The 4x4 matrix at each point
!  is formed by perturbing each unknown and re-evaluating the jump conditions (so it is the
!  exact matrix for the discrete equations). The matrix and its factorization are computed
!  the first time through (initialized=0) and saved in aa4(:,:,0:1,nn) and ipvt4(:,nn).
!
!  The mixed derivatives u.ntt use the first ghost line at neighbouring tangential
!  points; these are assumed to have been assigned to 2nd-order by Stage I.
!  *new* Nov 26, 2026
! --------------------------------------------------------------------------
#beginMacro assignInterfaceGhost34c()

  if( t.le.5*dt .and. debug.gt.1 )then
    write(*,'("macro: assignInterfaceGhost34c useJacobiUpdate=",i2," initialized=",i2," t,dt=",2e10.2)') useJacobiUpdate,initialized,t,dt
  end if

  nn=-1 ! counts points on the interface
  beginLoopsMask3d() ! =============== start loops =======================

    nn=nn+1

    ! here is the normal (assumed to be the same on both sides)
    an1=rsxy1(i1,i2,i3,axis1,0)
    an2=rsxy1(i1,i2,i3,axis1,1)
    an3=rsxy1(i1,i2,i3,axis1,2)
    aNorm=max(epsx,sqrt(an1**2+an2**2+an3**2))
    an1=an1/aNorm
    an2=an2/aNorm
    an3=an3/aNorm

    q(0) = u1(i1-  is1,i2-  is2,i3-  is3,hz)
    q(1) = u2(j1-  js1,j2-  js2,j3-  js3,hz)
    q(2) = u1(i1-2*is1,i2-2*is2,i3-2*is3,hz)
    q(3) = u2(j1-2*js1,j2-2*js2,j3-2*js3,hz)

    if( initialized.eq.0 )then
      ! ---- form the matrix by perturbing the unknowns ----
      evalMagneticDerivsOrder4(3)
      evalMagneticFieldJumpOrder4()
      do n=0,3
        f0(n)=f(n)
      end do
      delta=1.
      do m2=0,3
        setGhostUnknown34(m2,q(m2)+delta)
        evalMagneticDerivsOrder4(3)
        evalMagneticFieldJumpOrder4()
        do m1=0,3
          aa4(m1,m2,0,nn)=(f(m1)-f0(m1))/delta
          aa4(m1,m2,1,nn)=aa4(m1,m2,0,nn)  ! save a copy of the matrix
        end do
        setGhostUnknown34(m2,q(m2))   ! restore
      end do

      ! factor the matrix and save
      call dgeco( aa4(0,0,0,nn), 4, 4, ipvt4(0,nn),rcond,work(0))
      if( debug.gt.3 )then
        write(*,'(" 34c: (i1,i2,i3)=",3i4," rcond=",e10.2," a4=",16(e10.2,1x))') i1,i2,i3,rcond,((aa4(m1,m2,1,nn),m2=0,3),m1=0,3)
      end if
    end if

    ! first evaluate the equations we want to solve with the wrong values at the ghost points:
    evalMagneticDerivsOrder4(3)
    evalMagneticFieldJumpOrder4()

    ! subtract off the contributions from the wrong values at the ghost points:
    do n=0,3
      f(n) = (aa4(n,0,1,nn)*q(0)+aa4(n,1,1,nn)*q(1)+aa4(n,2,1,nn)*q(2)+aa4(n,3,1,nn)*q(3)) - f(n)
    end do

    job=0
    call dgesl( aa4(0,0,0,nn), 4, 4, ipvt4(0,nn), f(0), job)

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

      write(*,'(" 34c:ghost: (i1,i2,i3)=",3i3," u1True= ",2(1pe10.2)," u1Err= ",2(1pe9.1))') i1,i2,i3,uv(0),uv(2), evv(0),evv(2)
      write(*,'(" 34c:ghost: (j1,j2,j3)=",3i3," u2True= ",2(1pe10.2)," u2Err= ",2(1pe9.1))') j1,j2,j3,uv(1),uv(3), evv(1),evv(3)
    end if

  endLoopsMask3d()
  ! =============== end loops =======================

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


! ================================================================================
!  Macro: initialize some variables and index bounds 
! ================================================================================
#beginMacro initializeInterfaceVariablesMacro(LABEL)
      do kd=0,nd-1
       dx112(kd) = 1./(2.*dx1(kd))
       dx122(kd) = 1./(dx1(kd)**2)
       dx212(kd) = 1./(2.*dx2(kd))
       dx222(kd) = 1./(dx2(kd)**2)

       dx141(kd) = 1./(12.*dx1(kd))
       dx142(kd) = 1./(12.*dx1(kd)**2)
       dx241(kd) = 1./(12.*dx2(kd))
       dx242(kd) = 1./(12.*dx2(kd)**2)

       dr114(kd) = 1./(12.*dr1(kd))
       dr214(kd) = 1./(12.*dr2(kd))
      end do

      numGhost=orderOfAccuracy/2
      giveDiv=0   ! set to 1 to give div(u) on both sides, rather than setting the jump in div(u)

      ! save n1a,n1b,... for 2-stage fourth-order scheme
      ns1a=n1a
      ns1b=n1b
      ns2a=n2a
      ns2b=n2b
      ns3a=n3a
      ns3b=n3b

      ms1a=m1a
      ms1b=m1b
      ms2a=m2a
      ms2b=m2b
      ms3a=m3a
      ms3b=m3b

      ! For 2nd-order Stage 1 of fourth-order scheme 
      if( nd.eq.2 )then
        numGhost2=1 ! we always do at least this many 
      else
        numGhost2=1 ! set to1 : Nov 26, 2026
      end if 
      if( numParallelGhost.eq.3 )then
        numGhost2=1  ! num ghost for 2nd-order update (Stage I of 4th order update)
      else if( numParallelGhost.gt.3 )then
        numGhost2=2  ! include an extra ghost -- is this needed ? 
      else
        if( orderOfAccuracy.eq.4 .and. numParallelGhost.gt.0 )then
          if( t.le. 1.5*dt .and. debug.gt.0 )then
            write(*,'(/,"---------------------------------------------------------------")')
            write(*,'("LABEL:WARNING: orderOfAccuracy=",i2," but numParallelGhost=",i3)') orderOfAccuracy,numParallelGhost
            write(*,'("LABEL: Choose numParallelGhost==3 to make answers match to np=1 results")') 
            write(*,'("---------------------------------------------------------------",/)')
          end if 
        end if
      end if 

      ne1a=n1a
      ne1b=n1b
      ne2a=n2a
      ne2b=n2b
      ne3a=n3a
      ne3b=n3b

      me1a=m1a
      me1b=m1b
      me2a=m2a
      me2b=m2b
      me3a=m3a
      me3b=m3b

      ! bounds for loops that include ghost points in the tangential directions:
      nn1a=n1a
      nn1b=n1b
      nn2a=n2a
      nn2b=n2b
      nn3a=n3a
      nn3b=n3b

      mm1a=m1a
      mm1b=m1b
      mm2a=m2a
      mm2b=m2b
      mm3a=m3a
      mm3b=m3b

      i3=n3a
      j3=m3a

      axis1p1=mod(axis1+1,nd)
      axis1p2=mod(axis1+2,nd)
      axis2p1=mod(axis2+1,nd)
      axis2p2=mod(axis2+2,nd)

      is1=0
      is2=0
      is3=0

      addTangentialGhost = .true. ! nd.eq.3 

      if( axis1.ne.0 )then
        ! include ghost lines in tangential periodic (and parallel) directions (for extrapolating)
        ! *wdh* Also include ghost on interpolation boundaries 2015/06/29 
        ! *wdh* Nov 26, 2026 : always include in 3D 
        if( boundaryCondition1(0,0).le.0 .or. addTangentialGhost )then ! parallel ghost may only have bc<0 on one side
          nn1a=nn1a-numGhost
          if( boundaryCondition1(0,0).le.0 .and. boundaryCondition2(0,0).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 178
          end if
        end if
        if( boundaryCondition1(1,0).le.0 .or. addTangentialGhost )then ! parallel ghost may only have bc<0 on one side
          nn1b=nn1b+numGhost
          if( boundaryCondition1(1,0).le.0 .and. boundaryCondition2(1,0).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 179
          end if
        end if

        ! -- bounds for order 2 stage I of fourth-order scheme 
        ! wdh Nov 2, 2026 if( .true. .or. boundaryCondition1(0,0).eq.internalGhostBC )then
        if( boundaryCondition1(0,0).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! parallel ghost: 
          ne1a=ne1a-numGhost2
        end if 
        ! wdh Nov 2, 2026 if( .true. .or. boundaryCondition1(1,0).eq.internalGhostBC )then
        if( boundaryCondition1(1,0).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! parallel ghost:  
          ne1b=ne1b+numGhost2
        end if 
        
      end if
      if( axis1.ne.1 )then
        ! include ghost lines in tangential periodic (and parallel) directions (for extrapolating)
        if( boundaryCondition1(0,1).le.0 .or. addTangentialGhost )then
          nn2a=nn2a-numGhost
          if( boundaryCondition1(0,1).le.0 .and. boundaryCondition2(0,1).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 180
          end if
        end if
        if( boundaryCondition1(1,1).le.0 .or. addTangentialGhost )then
          nn2b=nn2b+numGhost
          if( boundaryCondition1(1,1).le.0 .and. boundaryCondition2(1,1).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 181
          end if
        end if

        ! -- bounds for order 2 stage I of fourth-order scheme 
        ! wdh Nov 2, 2026if( .true. .or. boundaryCondition1(0,1).eq.internalGhostBC )then
        if( boundaryCondition1(0,1).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! adjust for parallel ghost 
          ne2a=ne2a-numGhost2
        end if 
        ! wdh Nov 2, 2026 if( .true. .or. boundaryCondition1(1,1).eq.internalGhostBC )then
        if( boundaryCondition1(1,1).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! adjust for parallel ghost 
          ne2b=ne2b+numGhost2
        end if
        
      end if

      if( nd.eq.3 .and. axis1.ne.2 )then
        ! include ghost lines in tangential periodic (and parallel) directions (for extrapolating)
        if( boundaryCondition1(0,2).le.0 .or. addTangentialGhost )then
          nn3a=nn3a-numGhost
          if( boundaryCondition1(0,2).le.0 .and. boundaryCondition2(0,2).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 182
          end if
        end if
        if( boundaryCondition1(1,2).le.0 .or. addTangentialGhost )then
          nn3b=nn3b+numGhost
          if( boundaryCondition1(1,2).le.0 .and. boundaryCondition2(1,2).gt.0 )then
            write(*,'("LABEL: bc is inconsistent")')
            stop 183
          end if
        end if

        ! -- bounds for order 2 stage I of fourth-order scheme 
        ! wdh Nov 2, 2026 if( .true. .or. boundaryCondition1(0,2).eq.internalGhostBC )then
        if( boundaryCondition1(0,2).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! adjust for parallel ghost 
          ne3a=ne3a-numGhost2
        end if
        ! wdh Nov 2, 2026 if( .true. .or. boundaryCondition1(1,2).eq.internalGhostBC )then
        if( boundaryCondition1(1,2).eq.internalGhostBC )then ! wdh Nov 26, 2026
          ! adjust for parallel ghost 
          ne3b=ne3b+numGhost2
        end if 

      end if

      if( axis1.eq.0 ) then
        is1=1-2*side1
        an1Cartesian=1. ! normal for a cartesian grid
        an2Cartesian=0.
        an3Cartesian=0.

      else if( axis1.eq.1 )then
        is2=1-2*side1
        an1Cartesian=0.
        an2Cartesian=1.
        an3Cartesian=0.

      else if( axis1.eq.2 )then
        is3=1-2*side1
        an1Cartesian=0.
        an2Cartesian=0.
        an3Cartesian=1.
      else
        stop 5528
      end if


      js1=0
      js2=0
      js3=0
      if( axis2.ne.0 )then

        if( boundaryCondition2(0,0).le.0 .or. addTangentialGhost )then
          mm1a=mm1a-numGhost
        end if
        if( boundaryCondition2(1,0).le.0 .or. addTangentialGhost )then
          mm1b=mm1b+numGhost
        end if

        if( boundaryCondition2(0,0).eq.internalGhostBC )then
          me1a=me1a-numGhost2
        end if
        if( boundaryCondition2(1,0).eq.internalGhostBC )then
          me1b=me1b+numGhost2
        end if

      end if

      if( axis2.ne.1 )then
        if( boundaryCondition2(0,1).le.0 .or. addTangentialGhost )then
          mm2a=mm2a-numGhost
        end if
        if( boundaryCondition2(1,1).le.0 .or. addTangentialGhost )then
          mm2b=mm2b+numGhost
        end if

        if( boundaryCondition2(0,1).eq.internalGhostBC )then 
          me2a=me2a-numGhost2
        end if
        if( boundaryCondition2(1,1).eq.internalGhostBC  )then  
          me2b=me2b+numGhost2
        end if
      end if

      if( nd.eq.3 .and. axis2.ne.2 )then
        if( boundaryCondition2(0,2).le.0 .or. addTangentialGhost )then
          mm3a=mm3a-numGhost
        end if
        if( boundaryCondition2(1,2).le.0 .or. addTangentialGhost )then
          mm3b=mm3b+numGhost
        end if

        if( boundaryCondition2(0,2).eq.internalGhostBC )then  
          me3a=me3a-numGhost2
        end if
        if( boundaryCondition2(1,2).eq.internalGhostBC  )then  
          me3b=me3b+numGhost2
        end if
      end if

      if( axis2.eq.0 ) then
        js1=1-2*side2
      else if( axis2.eq.1 ) then
        js2=1-2*side2
      else  if( axis2.eq.2 ) then
        js3=1-2*side2
      else
        stop 3384
      end if

      is=1-2*side1
      js=1-2*side2


      if( t.le. 2.5*dt .and. debug.gt.0 )then
        write(debugFile,'("myid=",i3," nd1a,nd1b,...  =",6i5)') myid,nd1a,nd1b,nd2a,nd2b,nd3a,nd3b
        write(debugFile,'("myid=",i3," n1a,n1b,...    =",6i5)') myid,n1a,n1b,n2a,n2b,n3a,n3b
        write(debugFile,'("myid=",i3," ne1a,ne1b,...  =",6i5)') myid,ne1a,ne1b,ne2a,ne2b,ne3a,ne3b

        write(debugFile,'("myid=",i3," md1a,md1b,...  =",6i5)') myid,md1a,md1b,md2a,md2b,md3a,md3b
        write(debugFile,'("myid=",i3," m1a,m1b,...    =",6i5)') myid,m1a,m1b,m2a,m2b,m3a,m3b
        write(debugFile,'("myid=",i3," me1a,me1b,...  =",6i5)') myid,me1a,me1b,me2a,me2b,me3a,me3b

        write(*,'("myid=",i3," nd1a,nd1b,...  =",6i5)') myid,nd1a,nd1b,nd2a,nd2b,nd3a,nd3b
        write(*,'("myid=",i3," n1a,n1b,...    =",6i5)') myid,n1a,n1b,n2a,n2b,n3a,n3b
        write(*,'("myid=",i3," ne1a,ne1b,...  =",6i5)') myid,ne1a,ne1b,ne2a,ne2b,ne3a,ne3b
        write(*,'("myid=",i3," md1a,md1b,...  =",6i5)') myid,md1a,md1b,md2a,md2b,md3a,md3b
        write(*,'("myid=",i3," m1a,m1b,...    =",6i5)') myid,m1a,m1b,m2a,m2b,m3a,m3b
        write(*,'("myid=",i3," me1a,me1b,...  =",6i5)') myid,me1a,me1b,me2a,me2b,me3a,me3b        
      end if

      if( debug.gt.1 )then
        write(debugFile,'("nn1a,nn1b,...=",6i5)') nn1a,nn1b,nn2a,nn2b,nn3a,nn3b
        write(debugFile,'("mm1a,mm1b,...=",6i5)') mm1a,mm1b,mm2a,mm2b,mm3a,mm3b

      end if

      if( orderOfAccuracy.eq.2 .and. orderOfExtrapolation.lt.3 )then
        write(debugFile,'(" ERROR: LABEL: orderOfExtrapolation<3 ")')
        stop 7716
      end if
      if( orderOfAccuracy.eq.4 .and. orderOfExtrapolation.lt.4 )then
        write(debugFile,'(" ERROR: LABEL: orderOfExtrapolation<4 ")')
        stop 7716
      end if


#endMacro 




! ==============================================================================
! Macro: Set index bounds to include extra ghost in tangential directions
!   We do this for stage I in the new 4th order scheme (for parallel) where we
!   assign the first ghost point to second-order
! ==============================================================================
#beginMacro setIndexBoundsExtraGhost()
  ! grid1: nn1a,nn1b, etc includes extra ghost in tangential directions
  n1a=ne1a
  n1b=ne1b
  n2a=ne2a
  n2b=ne2b
  n3a=ne3a
  n3b=ne3b

  ! grid2
  m1a=me1a
  m1b=me1b
  m2a=me2a
  m2b=me2b
  m3a=me3a
  m3b=me3b
#endMacro

! ==============================================================================
! Macro: reset index bounds 
! ==============================================================================
#beginMacro resetIndexBounds()
  ! grid1: ns1a,ns1b, ...  are saved values of n1a,n1b,...
  n1a=ns1a
  n1b=ns1b
  n2a=ns2a
  n2b=ns2b
  n3a=ns3a
  n3b=ns3b

  ! grid2
  m1a=ms1a
  m1b=ms1b
  m2a=ms2a
  m2b=ms2b
  m3a=ms3a
  m3b=ms3b
#endMacro
      
