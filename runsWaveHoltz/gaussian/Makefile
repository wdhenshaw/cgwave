# 
# ADD THESE TO grids/Makefile: 
# ogen -noplot multiKnivesGrid -prefix=sixteenKnivesGrid -nke=8 -xke=-.45 -0.35 -0.25 -0.15 0.15 0.25 0.35 .45 -nker=8 -xker=-0.4 -0.3 -0.2 -0.1 0.1 0.2 0.3 0.4 -interp=e -order=2 -factor=256
# ogen -noplot multiKnivesGrid -prefix=sixteenKnivesGrid -nke=8 -xke=-.45 -0.35 -0.25 -0.15 0.15 0.25 0.35 .45 -nker=8 -xker=-0.4 -0.3 -0.2 -0.1 0.1 0.2 0.3 0.4 -interp=e -order=2 -factor=16
# ogen -noplot multiKnivesGrid -prefix=sixteenKnivesGrid -nke=8 -xke=-.45 -0.35 -0.25 -0.15 0.15 0.25 0.35 .45 -nker=8 -xker=-0.4 -0.3 -0.2 -0.1 0.1 0.2 0.3 0.4 -interp=e -order=4 -factor=32
#
# ogen -noplot multiKnivesGrid -prefix=fourteenKnivesGrid -nke=6 -xke=-0.35 -0.25 -0.15 0.15 0.25 0.35 -nker=8 -xker=-0.4 -0.3 -0.2 -0.1 0.1 0.2 0.3 0.4 -interp=e -order=2 -factor=16

cgwh= $(HOME)/Dropbox/research/cgwave/bin/cgwh
WAHO= $(HOME)/Dropbox/AMP/waho
plotStuff= $(HOME)/Overture.g/bin/plotStuff

CWH = $(HOME)/Dropbox/complexWaveHoltz
complexWaveHoltz= $(HOME)/Dropbox/complexWaveHoltz



# ================= MULITI-DOMAIN WAVEHOLTZ EXAMPLES ===================

# material disk in a square, WaveHoltz solution, run and save a plot 
matDiskInSquareFreq31:
	$(cgwh) -noplot gaussian.cmd -g=innerOuterFixede4.order4 -ts=explicit -cfl=.95 -x0=0.55 -y0=0.6 -nf=1 -freq=31 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numDomains=2 -rho=0.5 1 -kappa=2 1 -numPeriods=1 -filterTimeDerivative=0 -damp=0 -bc=d -matlab=junk -show=matDiskInSquareFreq31.show -go=dks
	plotStuff plotSolution.cmd -show=matDiskInSquareFreq31 -solution=1 -comp=absv -machine=$(OSTYPE) -pause=0
	pspdf pspdf matDiskInSquareFreq31absv0.ps
	rm matDiskInSquareFreq31absv0.ps

matDiskInSquareFreq31Plot:
	$(plotStuff) plotSolution.cmd -show=matDiskInSquareFreq31 -solution=1 -comp=absv -machine=$(OSTYPE) -pause=0
	pspdf pspdf matDiskInSquareFreq31absv0.ps
	rm matDiskInSquareFreq31absv0.ps

# ============ COMPLEX WAVEHOLTZ PAPER - COUNT ITERATIONS VERUS OMEGA ========


# ------------- square Order 4 BC=rrdd WAVE GUIDE --------------------
squareO4rrdd: square128O4Omega30rrdd square128O4Omega50rrdd square256O4Omega80rrdd

square128O4Omega20rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=20 -amp=400 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrddFreq20 -go=dfk > square128O4BrrddFreq20.out
	cp square128O4BrrddFreq20FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrddFreq20FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results



square128O4Omega30rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=30 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrddFreq30 -go=dfk > square128O4BrrddFreq30.out
	cp square128O4BrrddFreq30FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrddFreq30FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results

square128O4Omega40rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrddFreq40 -go=dfk > square128O4BrrddFreq40.out
	cp square128O4BrrddFreq40FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrddFreq40FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results

square128O4Omega50rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=50 -amp=2500 -beta=50 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrddFreq50 -go=dfk > square128O4BrrddFreq50.out
	cp square128O4BrrddFreq50FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrddFreq50FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results

square256O4Omega60rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square256.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=60 -amp=3600 -beta=60 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O4BrrddFreq60 -go=dfk > square256O4BrrddFreq60.out
	cp square256O4BrrddFreq60FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O4BrrddFreq60FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results

square256O4Omega70rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square256.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=70 -amp=4900 -beta=70 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=10000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O4BrrddFreq70 -go=dfk > square256O4BrrddFreq70.out
	cp square256O4BrrddFreq70FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O4BrrddFreq70FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results


square256O4Omega80rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square256.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=80 -amp=6400 -beta=80 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=40000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O4BrrddFreq80 -go=fk > square256O4BrrddFreq80.out
	cp square256O4BrrddFreq80FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O4BrrddFreq80FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results

square256O4Omega100rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square256.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=100 -amp=6400 -beta=100 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=40000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O4BrrddFreq100 -go=fk > square256O4BrrddFreq100.out
	cp square256O4BrrddFreq100FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O4BrrddFreq100FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results


square512O4Omega150rrdd:
	$(cgwh) -noplot gaussian.cmd -g=square512.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=150 -amp=22500 -beta=150 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=80000 -numPeriods=4 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O4BrrddFreq150 -go=fk > square512O4BrrddFreq150.out
	cp square512O4BrrddFreq150FD24TSINp4gmres.m $(complexWaveHoltz)/matlab/results
	cp square512O4BrrddFreq150FD24TSINp4FP.m    $(complexWaveHoltz)/matlab/results


# square512O4Omega120rrdd:
# 	$(cgwh) -noplot gaussian.cmd -g=square512.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=120 -amp=14400 -beta=120 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O4BrrddFreq120 -go=fk > square512O4BrrddFreq120.out
# 	cp square512O4BrrddFreq120FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
# 	cp square512O4BrrddFreq120FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# square512O4Omega160rrdd:
# 	$(cgwh) -noplot gaussian.cmd -g=square512.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=160 -amp=25600 -beta=160 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc3=d -bc4=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O4BrrddFreq160 -go=fk > square512O4BrrddFreq160.out 
# 	cp square512O4BrrddFreq160FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
# 	cp square512O4BrrddFreq160FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results



# --------- Square Order 2 BC=drdr ------------
squareO2drdr: square256O2Omega20drdr square256O2Omega30drdr square512O2Omega40drdr square1024O2Omega50drdr square1024O2Omega60drdr

# G1024 omega=60  
square1024O2Omega60drdr:
	$(cgwh) -noplot gaussian.cmd -g=square1024.order2 -ts=implicit -cfl=1000 -x0=0.55 -y0=0.6 -nf=1 -freq=60 -amp=3600 -beta=60 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc1=d -bc3=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square1024O2BdrdrFreq60 -go=fk
	cp square1024O2BdrdrFreq60FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square1024O2BdrdrFreq60FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G1024 omega=50  
square1024O2Omega50drdr:
	$(cgwh) -noplot gaussian.cmd -g=square1024.order2 -ts=implicit -cfl=1000 -x0=0.55 -y0=0.6 -nf=1 -freq=50 -amp=2500 -beta=50 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc1=d -bc3=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square1024O2BdrdrFreq50 -go=fk
	cp square1024O2BdrdrFreq50FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square1024O2BdrdrFreq50FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G512 omega=40
square512O2Omega40drdr:
	$(cgwh) -noplot gaussian.cmd -g=square512.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc1=d -bc3=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O2BdrdrFreq40 -go=fk
	cp square512O2BdrdrFreq40FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square512O2BdrdrFreq40FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G256 omega=30
square256O2Omega30drdr:
	$(cgwh) -noplot gaussian.cmd -g=square256.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=30 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc1=d -bc3=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O2BdrdrFreq30 -go=dfk
	cp square256O2BdrdrFreq30FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O2BdrdrFreq30FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G256 omega=20
square256O2Omega20drdr:
	$(cgwh) -noplot gaussian.cmd -g=square256.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=20 -amp=400 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -bc1=d -bc3=d -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O2BdrdrFreq20 -go=dfk
	cp square256O2BdrdrFreq20FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O2BdrdrFreq20FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results



# --------- Square Order 2 BC=rrrr ------------
squareO2rrrr: square256O2Omega20 square512O2Omega40 square1024O2Omega50 square1024O2Omega60

# G1024 omega=60  
square1024O2Omega60:
	$(cgwh) -noplot gaussian.cmd -g=square1024.order2 -ts=implicit -cfl=1000 -x0=0.55 -y0=0.6 -nf=1 -freq=60 -amp=3600 -beta=60 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square1024O2BrrrrFreq60 -go=fk
	cp square1024O2BrrrrFreq60FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square1024O2BrrrrFreq60FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G1024 omega=50  
square1024O2Omega50:
	$(cgwh) -noplot gaussian.cmd -g=square1024.order2 -ts=implicit -cfl=1000 -x0=0.55 -y0=0.6 -nf=1 -freq=50 -amp=2500 -beta=50 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square1024O2BrrrrFreq50 -go=fk
	cp square1024O2BrrrrFreq50FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square1024O2BrrrrFreq50FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G512 omega=40
square512O2Omega40:
	$(cgwh) -noplot gaussian.cmd -g=square512.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O2BrrrrFreq40 -go=fk
	cp square512O2BrrrrFreq40FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square512O2BrrrrFreq40FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G256 omega=30
square256O2Omega30:
	$(cgwh) -noplot gaussian.cmd -g=square256.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=30 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O2BrrrrFreq30 -go=dfk
	cp square256O2BrrrrFreq30FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O2BrrrrFreq30FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results

# G256 omega=20
square256O2Omega20:
	$(cgwh) -noplot gaussian.cmd -g=square256.order2 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=20 -amp=400 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O2BrrrrFreq20 -go=dfk
	cp square256O2BrrrrFreq20FD22TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O2BrrrrFreq20FD22TSINp1FP.m    $(complexWaveHoltz)/matlab/results


# ------------- square Order 4 BC=rrrr --------------------
squareO4: square128O4Omega30 square128O4Omega50 square256O4Omega80 square512O4Omega120

square128O4Omega30:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=30 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrrrFreq30 -go=dfk > square128O4BrrrrFreq30.out
	cp square128O4BrrrrFreq30FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrrrFreq30FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results

square128O4Omega50:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=50 -amp=2500 -beta=50 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrrrFreq50 -go=dfk > quare128O4BrrrrFreq50.out
	cp square128O4BrrrrFreq50FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square128O4BrrrrFreq50FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results

square256O4Omega80:
	$(cgwh) -noplot gaussian.cmd -g=square256.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=80 -amp=6400 -beta=80 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square256O4BrrrrFreq80 -go=dfk > square256O4BrrrrFreq80.out
	cp square256O4BrrrrFreq80FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square256O4BrrrrFreq80FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results

square512O4Omega120:
	$(cgwh) -noplot gaussian.cmd -g=square512.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=120 -amp=14400 -beta=120 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O4BrrrrFreq120 -go=fk > square512O4BrrrrFreq120.out
	cp square512O4BrrrrFreq120FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square512O4BrrrrFreq120FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results

square512O4Omega160:
	$(cgwh) -noplot gaussian.cmd -g=square512.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=160 -amp=25600 -beta=160 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=1000 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square512O4BrrrrFreq160 -go=fk > square512O4BrrrrFreq160.out 
	cp square512O4BrrrrFreq160FD24TSINp1gmres.m $(complexWaveHoltz)/matlab/results
	cp square512O4BrrrrFreq160FD24TSINp1FP.m    $(complexWaveHoltz)/matlab/results


# ============ COMPLEX WAVEHOLTZ PAPER ========

cwh:
	$(cgwh) -noplot gaussian.cmd -g=square128.order4 -ts=implicit -cfl=10000 -x0=0.55 -y0=0.6 -nf=1 -freq=30 -amp=900 -beta=30 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-12 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=1 -filterTimeDerivative=1 -damp=0 -adjustHelmholtzForUpwinding=0 -useSuperGrid=0 -bc=a -implicitUpwind=0 -takeImplicitFirstStep=1 -filterD0t=1 -matlab=square128O4BrrrrFreq30 -go=dfk
	cp square128O4BrrrrFreq30FD24TSINp1*.m $(CWH)/results


# ============ MULTI-FREQ SQUARE WITH MULTIGRID ===============

# ---- FINISH ME ----

# run test square2048
squareMFMG2048:
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order2 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG2024 -go=k > squareMFMG2048.out
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order4 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG2024 -go=k > squareMFMO4G2048.out



squareMFMGO4:
	setsid $(cgwh) -noplot gaussian.cmd -g=square64.order4   -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG64   -go=k > squareMFMO4G64.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square128.order4  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG128  -go=k > squareMFMO4G128.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square256.order4  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG256  -go=k > squareMFMO4G256.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square512.order4  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG512  -go=k > squareMFMO4G512.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square1024.order4 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG1024 -go=k > squareMFMO4G1024.out
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order4 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG2024 -go=k > squareMFMO4G2048.out



squareMFMGO2:
	setsid $(cgwh) -noplot gaussian.cmd -g=square64.order2   -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG64   -go=k > squareMFMG64.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square128.order2  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG128  -go=k > squareMFMG128.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square256.order2  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG256  -go=k > squareMFMG256.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square512.order2  -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG512  -go=k > squareMFMG512.out 
	setsid $(cgwh) -noplot gaussian.cmd -g=square1024.order2 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG1024 -go=k > squareMFMG1024.out
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order2 -x0=0.6 0.4 .55 .5 -y0=0.45 0.55 .5 .5 -nf=3 -freq=5.1 10.1 15.1 -amp=25 100 225 -beta=15 15 15 -adjustOmega=1 -ts=implicit -cfl=1000 -orderInTime=2 -solver=none -tol=1e-12 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -matlab=squareMFMG2024 -go=k > squareMFMG2048.out


# === Rectangle 4x1 for PPW ===
# Order=2
rectangle4x1Freq25Order2SpacingRatio1:
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid4.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G4O2Freq25  -show=rectangle4By1G4O2Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G4O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid8.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G8O2Freq25  -show=rectangle4By1G8O2Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G8O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid16.order2 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G16O2Freq25 -show=rectangle4By1G16O2Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G16O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid32.order2 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G32O2Freq25 -show=rectangle4By1G32O2Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G32O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid64.order2 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G64O2Freq25 -show=rectangle4By1G64O2Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G64O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid128.order2 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G128O2Freq25 -show=rectangle4By1G128O2Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G128O2Freq25.out

# Order=2
rectangle4x1Freq25Order2SpacingRatio1p5:
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid4.order2   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G4O2SpacingRatio1p5Freq25   -show=rectangle4By1G4O2SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G4O2SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid8.order2   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G8O2SpacingRatio1p5Freq25   -show=rectangle4By1G8O2SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G8O2SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid16.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G16O2SpacingRatio1p5Freq25  -show=rectangle4By1G16O2SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G16O2SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid32.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G32O2SpacingRatio1p5Freq25  -show=rectangle4By1G32O2SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G32O2SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid64.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G64O2SpacingRatio1p5Freq25  -show=rectangle4By1G64O2SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G64O2SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid128.order2 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G128O2SpacingRatio1p5Freq25 -show=rectangle4By1G128O2SpacingRatio1p5Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G128O2SpacingRatio1p5Freq25.out


# Order=4
rectangle4x1Freq25Order4SpacingRatio1:
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid4.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G4O4Freq25   -show=rectangle4By1G4O4Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G4O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid8.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G8O4Freq25   -show=rectangle4By1G8O4Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G8O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid16.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G16O4Freq25  -show=rectangle4By1G16O4Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G16O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid32.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G32O4Freq25  -show=rectangle4By1G32O4Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G32O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid64.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G64O4Freq25  -show=rectangle4By1G64O4Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G64O4Freq25.out
#	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1Grid128.order4 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G128O4Freq25 -show=rectangle4By1G128O4Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G128O4Freq25.out

# Order=4, spacing-ratio=1.5
rectangle4x1Freq25Order4SpacingRatio1p5:
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid4.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G4O4SpacingRatio1p5Freq25   -show=rectangle4By1G4O4SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G4O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid8.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G8O4SpacingRatio1p5Freq25   -show=rectangle4By1G8O4SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle4By1G8O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid16.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G16O4SpacingRatio1p5Freq25  -show=rectangle4By1G16O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G16O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid32.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G32O4SpacingRatio1p5Freq25  -show=rectangle4By1G32O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G32O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid64.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G64O4SpacingRatio1p5Freq25  -show=rectangle4By1G64O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle4By1G64O4SpacingRatio1p5Freq25.out
#	$(cgwh) -noplot gaussian.cmd -g=rectangle4By1SpacingRatio1p5Grid128.order4 -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle4By1G128O4SpacingRatio1p5Freq25 -show=rectangle4By1G128O4SpacingRatio1p5Freq25.show  -krylovType=gmres -go=ds > rectangle4By1G128O4SpacingRatio1p5Freq25.out


# === Rectangle 8x1 for PPW ===
# 8x1 Order=2
rectangle8x1Freq25Order2SpacingRatio1:
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid4.order2   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G4O2Freq25   -show=rectangle8By1G4O2Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G4O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid8.order2   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G8O2Freq25   -show=rectangle8By1G8O2Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G8O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid16.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G16O2Freq25  -show=rectangle8By1G16O2Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G16O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid32.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G32O2Freq25  -show=rectangle8By1G32O2Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G32O2Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid64.order2  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G64O2Freq25  -show=rectangle8By1G64O2Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G64O2Freq25.out


# 8x1 Order=4
rectangle8x1Freq25Order4SpacingRatio1:
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid4.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G4O4Freq25   -show=rectangle8By1G4O4Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G4O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid8.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G8O4Freq25   -show=rectangle8By1G8O4Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G8O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid16.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G16O4Freq25  -show=rectangle8By1G16O4Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G16O4Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid32.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G32O4Freq25  -show=rectangle8By1G32O4Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G32O4Freq25.out
#	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1Grid64.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G64O4Freq25  -show=rectangle8By1G64O4Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G64O4Freq25.out

# 8x1 Order=4, spacing-ratio=1.5
rectangle4x1Freq25Order4SpacingRatio1p5:
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1p5Grid4.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G4O4SpacingRatio1p5Freq25   -show=rectangle8By1G4O4SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G4O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1p5Grid8.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G8O4SpacingRatio1p5Freq25   -show=rectangle8By1G8O4SpacingRatio1p5Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G8O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1p5Grid16.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G16O4SpacingRatio1p5Freq25  -show=rectangle8By1G16O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G16O4SpacingRatio1p5Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1p5Grid32.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G32O4SpacingRatio1p5Freq25  -show=rectangle8By1G32O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G32O4SpacingRatio1p5Freq25.out
#	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio1p5Grid64.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G64O4SpacingRatio1p5Freq25  -show=rectangle8By1G64O4SpacingRatio1p5Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G64O4SpacingRatio1p5Freq25.out
#

# 8x1 Order=4, spacing-ratio=2
rectangle4x1Freq25Order4SpacingRatio2p0:
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio2p0Grid4.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G4O4SpacingRatio2p0Freq25   -show=rectangle8By1G4O4SpacingRatio2p0Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G4O4SpacingRatio2p0Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio2p0Grid8.order4   -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G8O4SpacingRatio2p0Freq25   -show=rectangle8By1G8O4SpacingRatio2p0Freq25.show    -krylovType=gmres -go=ds > rectangle8By1G8O4SpacingRatio2p0Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio2p0Grid16.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G16O4SpacingRatio2p0Freq25  -show=rectangle8By1G16O4SpacingRatio2p0Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G16O4SpacingRatio2p0Freq25.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle8By1SpacingRatio2p0Grid32.order4  -ts=implicit -cfl=10000 -x0=1.0 -y0=0.55 -nf=1 -freq=25 -amp=-625 -beta=25 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle8By1G32O4SpacingRatio2p0Freq25  -show=rectangle8By1G32O4SpacingRatio2p0Freq25.show   -krylovType=gmres -go=ds > rectangle8By1G32O4SpacingRatio2p0Freq25.out
#


# === Thin Rectangle 16x1 for PPW ===
rectangleFreq29Order2:
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid4.order2  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G4O2Freq29  -show=rectangle16By1G4O2Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G4O2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid8.order2  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G8O2Freq29  -show=rectangle16By1G8O2Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G8O2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid16.order2 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G16O2Freq29 -show=rectangle16By1G16O2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G16O2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid32.order2 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G32O2Freq29 -show=rectangle16By1G32O2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G32O2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid64.order2 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G64O2Freq29 -show=rectangle16By1G64O2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G64O2Freq29.out

# Grid spacing ratio 1:
rectangleFreq29Order4:
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid4.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G4O4Freq29  -show=rectangle16By1G4O4Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G4O4Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid8.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G8O4Freq29  -show=rectangle16By1G8O4Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G8O4Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid16.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G16O4Freq29 -show=rectangle16By1G16O4Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G16O4Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid32.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G32O4Freq29 -show=rectangle16By1G32O4Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G32O4Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1Grid64.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G64O4Freq29 -show=rectangle16By1G64O4Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G64O4Freq29.out

# Grid spacing Ratio 2
rectangleFreq29Order4SpacingRatio2:
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio2Grid4.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G4O4SpacingRatio2Freq29  -show=rectangle16By1G4O4SpacingRatio2Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G4O4SpacingRatio2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio2Grid8.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G8O4SpacingRatio2Freq29  -show=rectangle16By1G8O4SpacingRatio2Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G8O4SpacingRatio2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio2Grid16.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G16O4SpacingRatio2Freq29 -show=rectangle16By1G16O4SpacingRatio2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G16O4SpacingRatio2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio2Grid32.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G32O4SpacingRatio2Freq29 -show=rectangle16By1G32O4SpacingRatio2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G32O4SpacingRatio2Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio2Grid64.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G64O4SpacingRatio2Freq29 -show=rectangle16By1G64O4SpacingRatio2Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G64O4SpacingRatio2Freq29.out

# Grid spacing Ratio 1.5
rectangleFreq29Order4SpacingRatio1p5:
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid4.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G4O4SpacingRatio1p5Freq29  -show=rectangle16By1G4O4SpacingRatio1p5Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G4O4SpacingRatio1p5Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid8.order4  -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G8O4SpacingRatio1p5Freq29  -show=rectangle16By1G8O4SpacingRatio1p5Freq29.show   -krylovType=gmres -go=ds > rectangle16By1G8O4SpacingRatio1p5Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid16.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G16O4SpacingRatio1p5Freq29 -show=rectangle16By1G16O4SpacingRatio1p5Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G16O4SpacingRatio1p5Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid32.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G32O4SpacingRatio1p5Freq29 -show=rectangle16By1G32O4SpacingRatio1p5Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G32O4SpacingRatio1p5Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid48.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G48O4SpacingRatio1p5Freq29 -show=rectangle16By1G48O4SpacingRatio1p5Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G48O4SpacingRatio1p5Freq29.out
	$(cgwh) -noplot gaussian.cmd -g=rectangle16By1SpacingRatio1p5Grid64.order4 -ts=implicit -cfl=10000 -x0=2.0 -y0=0.55 -nf=1 -freq=29 -amp=841 -beta=29 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=rectangle16By1G64O4SpacingRatio1p5Freq29 -show=rectangle16By1G64O4SpacingRatio1p5Freq29.show  -krylovType=gmres -go=ds > rectangle16By1G64O4SpacingRatio1p5Freq29.out



# ==== DISK for PPW ===
diskO2Freq30:
	$(cgwh) -noplot gaussian.cmd -g=sicFixede16.order2   -ts=implicit -cfl=10000 -x0=-0.5 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=15 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG16O2Freq30   -show=diskG16O2Freq30.show   -krylovType=gmres -go=ds > diskG16O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede32.order2   -ts=implicit -cfl=10000 -x0=-0.5 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=15 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG32O2Freq30   -show=diskG32O2Freq30.show   -krylovType=gmres -go=ds > diskG32O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede64.order2   -ts=implicit -cfl=10000 -x0=-0.5 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=15 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG64O2Freq30   -show=diskG64O2Freq30.show   -krylovType=gmres -go=ds > diskG64O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede96.order2   -ts=implicit -cfl=10000 -x0=-0.5 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=15 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG96O2Freq30   -show=diskG96O2Freq30.show   -krylovType=gmres -go=ds > diskG96O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede128.order2  -ts=implicit -cfl=10000 -x0=-0.5 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=15 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG128O2Freq30  -show=diskG128O2Freq30.show  -krylovType=gmres -go=ds > diskG128O2Freq30.out

# version 1: 
diskO2Freq30a:
	$(cgwh) -noplot gaussian.cmd -g=sicFixede16.order2   -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG16O2Freq30   -show=diskG16O2Freq30.show   -krylovType=gmres -go=ds > diskG16O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede32.order2   -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG32O2Freq30   -show=diskG32O2Freq30.show   -krylovType=gmres -go=ds > diskG32O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede64.order2   -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG64O2Freq30   -show=diskG64O2Freq30.show   -krylovType=gmres -go=ds > diskG64O2Freq30.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede128.order2  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=30 -amp=160 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG128O2Freq30  -show=diskG128O2Freq30.show  -krylovType=gmres -go=ds > diskG128O2Freq30.out


# nice looking mode in outer radius of the disk
diskO4Freq60:
	$(cgwh) -noplot gaussian.cmd -g=sicFixede8.order4   -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG8O4Freq60   -show=diskG8O4Freq60.show   -krylovType=gmres -go=ds > diskG8O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede16.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG16O4Freq60  -show=diskG16O4Freq60.show  -krylovType=gmres -go=ds > diskG16O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede32.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG32O4Freq60  -show=diskG32O4Freq60.show  -krylovType=gmres -go=ds > diskG32O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede48.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG48O4Freq60  -show=diskG48O4Freq60.show  -krylovType=gmres -go=ds > diskG48O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede64.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG64O4Freq60  -show=diskG64O4Freq60.show  -krylovType=gmres -go=ds > diskG64O4Freq60.out
#	$(cgwh) -noplot gaussian.cmd -g=sicFixede80.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG80O4Freq60  -show=diskG80O4Freq60.show  -krylovType=gmres -go=ds > diskG80O4Freq60.out
#	$(cgwh) -noplot gaussian.cmd -g=sicFixede96.order4  -ts=implicit -cfl=10000 -x0=-0.55 -y0=-0.5 -nf=1 -freq=60 -amp=700 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG96O4Freq60  -show=diskG96O4Freq60.show  -krylovType=gmres -go=ds > diskG96O4Freq60.out

diskO4Freq60a:
	$(cgwh) -noplot gaussian.cmd -g=sicFixede16.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=60 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG16O4Freq60  -show=diskG16O4Freq60.show  -krylovType=gmres -go=ds > diskG16O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede32.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=60 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG32O4Freq60  -show=diskG32O4Freq60.show  -krylovType=gmres -go=ds > diskG32O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede64.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=60 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG64O4Freq60  -show=diskG64O4Freq60.show  -krylovType=gmres -go=ds > diskG64O4Freq60.out


diskO4:
	$(cgwh) -noplot gaussian.cmd -g=sicFixede8.order4   -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=40 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG8O4Freq40   -show=diskG8O4Freq40.show   -krylovType=gmres -go=ds > diskG8O4Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede16.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=40 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG16O4Freq40  -show=diskG16O4Freq40.show  -krylovType=gmres -go=ds > diskG16O4Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede32.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=40 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG32O4Freq40  -show=diskG32O4Freq40.show  -krylovType=gmres -go=ds > diskG32O4Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sicFixede64.order4  -ts=implicit -cfl=10000 -x0=.35 -y0=0.35 -nf=1 -freq=40 -amp=1600 -beta=20 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=diskG64O4Freq40  -show=diskG64O4Freq40.show  -krylovType=gmres -go=ds > diskG64O4Freq40.out


# ========= EIGHT KNIVES ==========

eightKnivesO2:
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride64.order2.hdf  -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride64O2Freq40  -show=eightKnivesGrid64O2Freq40.show  -krylovType=gmres -go=ds > eightKnivesGrid64O2Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride128.order2.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride128O2Freq40 -show=eightKnivesGrid128O2Freq40.show -krylovType=gmres -go=ds > eightKnivesGrid128O2Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride256.order2.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride256O2Freq40 -show=eightKnivesGrid256O2Freq40.show -krylovType=gmres -go=ds > eightKnivesGrid256O2Freq40.out

eightKnivesO4:
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride32.order4.hdf  -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=60 -amp=3600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride32O4Freq60  -show=eightKnivesGrid32O4Freq60.show  -krylovType=gmres -go=ds > eightKnivesGrid32O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride64.order4.hdf  -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=60 -amp=3600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride64O4Freq60  -show=eightKnivesGrid64O4Freq60.show  -krylovType=gmres -go=ds > eightKnivesGrid64O4Freq60.out
	$(cgwh) -noplot gaussian.cmd -g=eightKnivesGride128.order4.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=60 -amp=3600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=eightKnivesGride128O4Freq60 -show=eightKnivesGrid128O4Freq60.show -krylovType=gmres -go=ds > eightKnivesGrid128O4Freq60.out


# ============= SIXTEEN KNIFES  =============

sixteenKnivesO2:
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride64.order2.hdf  -ts=implicit -cfl=10000 -x0=0 -y0=0.1 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride64O2Freq40  -show=sixteenKnivesGrid64O2Freq40.show  -krylovType=gmres -go=ds > sixteenKnivesGrid64O2Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride128.order2.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.1 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride128O2Freq40 -show=sixteenKnivesGrid128O2Freq40.show -krylovType=gmres -go=ds > sixteenKnivesGrid128O2Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride256.order2.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.1 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride256O2Freq40 -show=sixteenKnivesGrid256O2Freq40.show -krylovType=gmres -go=ds > sixteenKnivesGrid256O2Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride400.order2.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.1 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride400O2Freq40 -show=sixteenKnivesGrid400O2Freq40.show -krylovType=gmres -go=ds > sixteenKnivesGrid400O2Freq40.out

sixteenKnivesO4:
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride64.order4.hdf  -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride64O4Freq40  -show=sixteenKnivesGrid64O4Freq40.show  -krylovType=gmres -go=ds > sixteenKnivesGrid64O4Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride128.order4.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride128O4Freq40 -show=sixteenKnivesGrid128O4Freq40.show -krylovType=gmres -go=ds > sixteenKnivesGrid128O4Freq40.out
	$(cgwh) -noplot gaussian.cmd -g=sixteenKnivesGride256.order4.hdf -ts=implicit -cfl=10000 -x0=0 -y0=0.3 -nf=1 -freq=40 -amp=1600 -beta=40 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -rtoli=1e-10 -atoli=1e-10 -matlab=sixteenKnivesGride256O4Freq40 -show=sixteenKnivesGrid256O4Freq40.show -krylovType=gmres -go=ds > sixteenKnivesGrid256O4Freq40.out


# ============= DOUBLE ELLIPSE GRID CONVERGENCE  =============

doubleEllipseGridConvergence: doubleEllipseG2Freq10 doubleEllipseG4Freq10 doubleEllipseG8Freq10

doubleEllipseG2Freq10:	
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride2.order4.hdf -ts=implicit -cfl=1000 -x0=1.0 -y0=1.0 -nf=1 -amp=-50 -beta=3 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG2O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G2Order4X1Y1 -show=darkCornerRoomFreq10Np8G2Order4X1Y1.show -go=dfks > darkCornerRoomFreq10Np8G2O4X1Y1.out
doubleEllipseG4Freq10:	
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride4.order4.hdf -ts=implicit -cfl=1000 -x0=1.0 -y0=1.0 -nf=1 -amp=-50 -beta=3 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG4O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G4Order4X1Y1 -show=darkCornerRoomFreq10Np8G4Order4X1Y1.show -go=dfks > darkCornerRoomFreq10Np8G4O4X1Y1.out
doubleEllipseG8Freq10:	
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride8.order4.hdf -ts=implicit -cfl=1000 -x0=1.0 -y0=1.0 -nf=1 -amp=-50 -beta=3 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG8O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G8Order4X1Y1 -show=darkCornerRoomFreq10Np8G8Order4X1Y1.show -go=dfks > darkCornerRoomFreq10Np8G8O4X1Y1.out
doubleEllipseG16Freq10:	
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride16.order4.hdf -ts=implicit -cfl=1000 -x0=1.0 -y0=1.0 -nf=1 -amp=-50 -beta=3 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG16O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G8Order4X1Y1 -show=darkCornerRoomFreq10Np8G16Order4X1Y1.show -go=dfks > darkCornerRoomFreq10Np8G16O4X1Y1.out


# ============= DISK WITH MULTIGRID =============

diskmg: disk4O4mg disk8O4mg disk16O4mg disk32O4mg disk64O4mg

disk64O4mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=sice64.order4.ml5 -x0=-0.2 -y0=-0.3 -nf=1 -freq=20 -amp=-400 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -minStepsPerPeriod=10 -cfl=10000 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=150 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -eigenVectorFile=/home/henshw/runs/eig/sice64Order4ml5EigsEv256.show -deflateWaveHoltz=1 -numToDeflate=32 -eigTol=1.0e-6 -matlab=sice64Freq20Deflate32 -show=diskFreq20G64O4.show -go=fks > sice64Freq20Deflate32.out


disk32O4mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=sice32.order4.ml4 -x0=-0.2 -y0=-0.3 -nf=1 -freq=20 -amp=-400 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -minStepsPerPeriod=10 -cfl=10000 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=150 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -eigenVectorFile=/home/henshw/runs/eig/sice32Order4ml4EigsEv256.show -deflateWaveHoltz=1 -numToDeflate=32 -eigTol=1.0e-6 -matlab=sice32Freq20Deflate32 -show=diskFreq20G32O4.show -go=dfks > sice32Freq20Deflate32.out


disk16O4mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=sice16.order4.ml4 -x0=-0.2 -y0=-0.3 -nf=1 -freq=20 -amp=-400 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -minStepsPerPeriod=10 -cfl=10000 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=150 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -eigenVectorFile=/home/henshw/runs/eig/sice16Order4ml4EigsEv256.show -deflateWaveHoltz=1 -numToDeflate=32 -eigTol=1.0e-6 -matlab=sice16Freq20Deflate32 -show=diskFreq20G16O4.show -go=dfks > sice16Freq20Deflate32.out

disk8O4mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=sice8.order4.ml3  -x0=-0.2 -y0=-0.3 -nf=1 -freq=20 -amp=-400 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -minStepsPerPeriod=10 -cfl=10000 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=150 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -eigenVectorFile=/home/henshw/runs/eig/sice8Order4ml3EigsEv256.show  -deflateWaveHoltz=1 -numToDeflate=32 -eigTol=1.0e-6 -matlab=sice8Freq20Deflate32  -show=diskFreq20G8O4.show -go=dfks > sice8Freq20Deflate32.out

disk4O4mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=sice4.order4.ml2  -x0=-0.2 -y0=-0.3 -nf=1 -freq=20 -amp=-400 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=2 -minStepsPerPeriod=10 -cfl=10000 -solveri=multigrid -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=150 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -eigenVectorFile=/home/henshw/runs/eig/sice4Order4ml2EigsEv256.show  -deflateWaveHoltz=1 -numToDeflate=32 -eigTol=1.0e-6 -matlab=sice4Freq20Deflate32  -show=diskFreq20G4O4.show -go=dfks > sice4Freq20Deflate32.out

# ============ SQUARE WITH MULTIGRID ===============

# NITS=10 NP=2 CPU=71 

squaremg256: square256mg square256dhs
squaremg512: square512mg square512dhs
squaremg1024: square1024mg square1024dhs
squaremg2048: square2048mg square2048dhs

square256mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=square256.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=k > square256MultiGridKrylov.out

# Direct Helmholtz solve: 
square256dhs:
	setsid $(cgwh) -noplot gaussian.cmd -g=square256.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=d > square256DHS.out


square512mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=square512.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=k > square5124MultiGridKrylov.out

square512dhs:
	setsid $(cgwh) -noplot gaussian.cmd -g=square512.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=d > square5124DHS.out


square1024mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=square1024.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=k > square1024MultiGridKrylov.out

square1024dhs:
	setsid $(cgwh) -noplot gaussian.cmd -g=square1024.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=d > square1024DHS.out

square2048mg:
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=50000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=k > square2048MultiGridKrylov.out

square2048dhs:
	setsid $(cgwh) -noplot gaussian.cmd -g=square2048.order2 -x0=0.4 -y0=0.4 -nf=1 -freq=11 -amp=100 -beta=20 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-8 -upwind=0 -imode=1 -maxIterations=100 -numPeriods=2 -cfl=10000 -solverh=gmres -rtolh=1.0e-9 -atolh=1.0e-9 -maxith=5000000 -solveri=multigrid -rtoli=1e-8 -atoli=1e-8 -go=d > square2048DHS.out


# =========== double-ellipse =======

# G2 O2
doubleEllipseG2O2:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride2.order2.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG2O2EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G2Order2Deflate64 -show=darkCornerRoomFreq10Np8G2Order2Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G2Order2Deflate64.out
# G4 O2
doubleEllipseG4O2:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride4.order2.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG4O2EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G4Order2Deflate64 -show=darkCornerRoomFreq10Np8G4Order2Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G4Order2Deflate64.out

# G8 O2
doubleEllipseG8O2:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride8.order2.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG8O2EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G8Order2Deflate64 -show=darkCornerRoomFreq10Np8G8Order2Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G8Order2Deflate64.out

# G2 O4
doubleEllipseG2O4:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride2.order4.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG2O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G2Order4Deflate64 -show=darkCornerRoomFreq10Np8G2Order4Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G2Order4Deflate64.out
# G4 O4
doubleEllipseG4O4:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride4.order4.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG4O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G4Order4Deflate64 -show=darkCornerRoomFreq10Np8G4Order4Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G4Order4Deflate64.out

#G8 O4
doubleEllipseG8O4:
	setsid $(cgwh) -noplot gaussian.cmd -g=darkCornerRoomGride8.order4.hdf -ts=implicit -cfl=1000 -x0=-1.4 -y0=-5.6 -nf=1 -amp=-400 -beta=10 -adjustOmega=1 -orderInTime=2 -solver=none -tol=1e-10 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=8 -freq=10 -bc=d -implicitUpwind=0 -minStepsPerPeriod=10 -eigenVectorFile=/home/henshw/runs/eig/darkCornerRoomG8O4EigsEv1024.show -deflateWaveHoltz=1 -numToDeflate=64 -eigTol=1.0e-5 -matlab=darkCornerRoomFreq10Np8G8Order4Deflate64 -show=darkCornerRoomFreq10Np8G8Order4Deflate64.show -go=dfks > darkCornerRoomFreq10Np8G8Order4Deflate64.out

# ================= PIPE ==========

pipe: pipeG2O4e pipeG2O4i

pipeG2O4i:
	setsid $(cgwh) -noplot gaussian.cmd -g=pipeze2.order4p.ng3 -x0=0.1 -y0=0.1 -z0=0.5 -nf=1 -freq=8.5 -amp=150 -beta=10 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=4 -cfl=10000 -solveri=cgs -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=50 -maxith=10000 -rtolh=1.0e-12 -atolh=1.0e-12 -matlab=pipeFreq8p5Np4G2O4Imp -go=fk > pipeFreq8p5Np4G2O4Imp.out

pipeG2O4e:
	setsid $(cgwh) -noplot gaussian.cmd -g=pipeze2.order4p.ng3 -x0=0.1 -y0=0.1 -z0=0.5 -nf=1 -freq=8.5 -amp=150 -beta=10 -adjustOmega=1 -ts=explicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=0 -imode=1 -maxIterations=50 -numPeriods=4 -cfl=.95 -solveri=cgs -rtoli=1e-10 -atoli=1e-10 -solverh=yale -restart=100 -iluh=50 -maxith=10000 -rtolh=1.0e-12 -atolh=1.0e-12 -matlab=pipeFreq8p5Np4G2O4Exp -go=fk > pipeFreq8p5Np4G2O4Exp.out

# ================= disk ==================
# EXPLICIT NF=1, NP=1, O4, G8
diskOneFreqNp1Exp:
	$(cgwh) -noplot gaussian.cmd -g=sice8.order4.ng3 -x0=.25  -y0=.25 -nf=1 -freq=8.1 -amp=150 -beta=150 -adjustOmega=1 -ts=explicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=1 -cfl=0.95 -matlab=diskOneFreqNp1G8Order4Exp -go=dfk > diskOneFreqNp1G8Order4Exp.out

# EXPLICIT NF=1, NP=4
diskOneFreqNp4Exp:
	$(cgwh) -noplot gaussian.cmd -g=sice4.order2 -x0=.25  -y0=.25 -nf=1 -freq=8.1 -amp=150 -beta=150 -adjustOmega=1 -ts=explicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=4 -cfl=0.95 -matlab=diskOneFreqNp4G4Order2Exp -go=dfk > diskOneFreqNp4G8Order4Exp.out

diskOneFreqNp1Imp:
	$(cgwh) -noplot gaussian.cmd -g=sice4.order4.ng3 -x0=.25  -y0=.25 -nf=1 -freq=8.1 -amp=150 -beta=150 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=1 -cfl=10000 -matlab=diskOneFreqNp1G4Order4Imp -go=dfk > diskOneFreqNp1G4Order4Imp.out

diskOneFreqNp4Imp:
	$(cgwh) -noplot gaussian.cmd -g=sice4.order4.ng3 -x0=.25  -y0=.25 -nf=1 -freq=8.1 -amp=150 -beta=150 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=4 -cfl=10000 -matlab=diskOneFreqNp4G4Order4Imp -go=dfk > diskOneFreqNp4G4Order4Imp.out

# BOX IMP:
# cgwh -noplot gaussian.cmd -g=box2.order4.ng3 -x0=0.4 0.3 -0.2 0.25 -y0=0.6 0.25 -0.3 0.15 -nf=1 -freq=8.1 3 9 18 22 -amp=150 150 150 150 -beta=150 150 150 150 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=4 -cfl=10000 -matlab=boxOneFreqNp4G2Order4Imp -go=dfk > boxOneFreqNp4G2Order4Imp.out

# BOX EXP 
# cgwh gaussian.cmd -g=box2.order4.ng3 -x0=0.4 0.3 -0.2 0.25 -y0=0.6 0.25 -0.3 0.15 -nf=1 -freq=8.1 3 9 18 22 -amp=150 150 150 150 -beta=150 150 150 150 -adjustOmega=1 -ts=explicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=100 -numPeriods=4 -cfl=.95 -matlab=boxOneFreqNp4G2Order4Exp -go=dfk

# SPHERE2 Order 4 NP=4 - IMP  INCLUDE DIRECT SOLVE: 
# setsid $cgwh -noplot gaussian.cmd -g=spheree2.order4.ng3 -x0=0.1 0.3 -0.2 0.25 -y0=0.1 0.25 -0.3 0.15 -nf=1 -freq=8.5 3 9 18 22 -amp=150 150 150 150 -beta=150 150 150 150 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-12 -upwind=1 -imode=1 -maxIterations=50 -numPeriods=4 -cfl=10000 -solveri=cgs -rtoli=1e-8 -atoli=1e-8 -solverh=gmres -restart=100 -iluh=100 -maxith=10000 -rtolh=1.0e-10 -atolh=1.0e-10 -matlab=sphereOneFreqNp4G2Order4Imp -go=dfk > sphereOneFreqNp4G2Order4Imp.out

# SHAPES HIGH FREQ: 
# cgwh -noplot gaussian.cmd -g=shapese4.order4.ng3 -x0=0.25 -0.55 0.5 -y0=-0.6 0.5 0.5 -nf=1 -freq=45 -amp=100 50 50 -beta=400 400 400 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=1 -imode=1 -maxIterations=50 -numPeriods=80 -cfl=10000 -matlab=shapesG4O4freq45Np80 -show=shapesG4O4freq45Np80.show -go=dks > shapesG4O4freq45Np80.out

# cgwh -noplot gaussian.cmd -g=shapese4.order4.ng3 -x0=0.25 -0.55 0.5 -y0=-0.6 0.5 0.5 -nf=1 -freq=44 -amp=100 50 50 -beta=400 400 400 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=1 -imode=1 -maxIterations=50 -numPeriods=80 -cfl=10000 -matlab=shapesG4O4freq44Np80 -show=shapesG4O4freq44Np80.show -go=dks > shapesG4O4freq44Np80.out

# vmax=.2
# cgwh -noplot gaussian.cmd -g=shapese4.order4.ng3 -x0=0.25 -0.55 0.5 -y0=-0.6 0.5 0.5 -nf=1 -freq=43 -amp=100 50 50 -beta=400 400 400 -adjustOmega=1 -ts=implicit -orderInTime=2 -solver=none -tol=1e-10 -upwind=1 -imode=1 -maxIterations=50 -numPeriods=80 -cfl=10000 -matlab=shapesG4O4freq43Np80 -show=shapesG4O4freq43Np80.show -go=dks > shapesG4O4freq43Np80.out

COPY_DIR = $(WAHO)/codes
COPY_FILES = \
   diskOneFreqNp1G4Order4ImpFP.m diskOneFreqNp1G4Order4ImpKrylov.m \
   diskOneFreqNp4G4Order4ImpFP.m diskOneFreqNp4G4Order4ImpKrylov.m

copyFiles: $(COPY_FILES)
	for u in $(COPY_FILES); do echo $$u; cp -f $$u $(COPY_DIR); done	