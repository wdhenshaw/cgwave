#
#   Compute CONVergence rates for CgWave
#
#
common = $(CG)/common

wimp = ~/Dropbox/AMP/wimp

# The convergence rate script is called conv.p
# all:  
# 	ln -sf $(common)/src/conv.p .

cgWave:
	@cd ..;      $(MAKE) -$(MAKEFLAGS) cgWave


# ++++++++++++++++++++++++++++++++++++++++++++++++++++
# +++++++++++++++ RUNS FOR CGWAVE DOC ++++++++++++++++
# ++++++++++++++++++++++++++++++++++++++++++++++++++++

planeWave:
	conv.p tests.conv -option=planeWave -cg=square -order=4 -tf=.5 -tp=.5 -ng=4
	cp results/planeWave_std_oneSidedsquareOrder4maxNorm.m ../doc/results
	cp results/planeWave_square_Order4_std_oneSidedmaxNormConvTable.tex ../doc/tables
	conv.p tests.conv -option=planeWave -cg=square -order=2 -tf=.5 -tp=.5 -ng=4
	cp results/planeWave_std_oneSidedsquareOrder2maxNorm.m ../doc/results
	cp results/planeWave_square_Order2_std_oneSidedmaxNormConvTable.tex ../doc/tables

dispersivePlaneWave:
	conv.p tests.conv -option=planeWave -cg=square -order=2 -tf=.5 -tp=.5 -dm=gdm -setKnownOnBoundaries=1 -useKnownFirstStep=1 -npv=1 -a0=1 1.5 -a1=.1 .2 -b0=1 2 -b1=.1 .2 -rho=2 -kappa=3 -alphaP=0.1 -resStart=3 -ng=6
	cp results/planeWave_std_oneSidedsquareOrder2_GDM1maxNorm.m ../doc/results
	cp results/planeWave_square_Order2_std_oneSided_GDM1maxNormConvTable.tex ../doc/tables	
	conv.p tests.conv -option=planeWave -cg=square -order=4 -tf=.5 -tp=.5 -dm=gdm -setKnownOnBoundaries=1 -useKnownFirstStep=1 -npv=1 -a0=1 1.5 -a1=.1 .2 -b0=1 2 -b1=.1 .2 -rho=2 -kappa=3 -alphaP=0.1 -resStart=3 -ng=6
	cp results/planeWave_std_oneSidedsquareOrder4_GDM1maxNorm.m ../doc/results
	cp results/planeWave_square_Order4_std_oneSided_GDM1maxNormConvTable.tex ../doc/tables	

# --- GDM single-grid twilight-zone convergence (for the GDM section of cgWave.pdf) *new* Nov 28, 2026 ---
GDMTZ = -option=tz -tz=trig -fx=2 -tf=.5 -tp=.1 -upwind=0 -ts=explicit -dm=gdm -npv=1 -a0=1 -a1=.1 -b0=1 -b1=.1 -alphaP=1 -useKnownFirstStep=1
gdmTZ:
	conv.p tests.conv $(GDMTZ) -cg=nonSquare -order=2 -ng=4
	sed 's/label{table:tzOrder2max}/label{table:gdmTZnonSquareOrder2}/' results/tz_nonSquare_Order2_std_oneSided_GDM1maxNormConvTable.tex > ../doc/tables/tz_nonSquare_Order2_std_oneSided_GDM1maxNormConvTable.tex
	conv.p tests.conv $(GDMTZ) -cg=nonSquare -order=4 -ng=4
	sed 's/label{table:tzOrder4max}/label{table:gdmTZnonSquareOrder4}/' results/tz_nonSquare_Order4_std_oneSided_GDM1maxNormConvTable.tex > ../doc/tables/tz_nonSquare_Order4_std_oneSided_GDM1maxNormConvTable.tex
	conv.p tests.conv $(GDMTZ) -cg=nonBox -order=2 -ng=3
	sed 's/label{table:tzOrder2max}/label{table:gdmTZnonBoxOrder2}/' results/tz_nonBox_Order2_std_oneSided_GDM1maxNormConvTable.tex > ../doc/tables/tz_nonBox_Order2_std_oneSided_GDM1maxNormConvTable.tex
	conv.p tests.conv $(GDMTZ) -cg=nonBox -order=4 -ng=3
	sed 's/label{table:tzOrder4max}/label{table:gdmTZnonBoxOrder4}/' results/tz_nonBox_Order4_std_oneSided_GDM1maxNormConvTable.tex > ../doc/tables/tz_nonBox_Order4_std_oneSided_GDM1maxNormConvTable.tex

# --- Plane wave hitting a planar material interface (two domains) *new* Nov 29, 2026 ---
#   planeWaveInterface           : no dispersion
#   dispersivePlaneWaveInterface : GDM (npv=1 in both domains, and npv=2 / npv=1)
# Note: tests.conv finds cgWave through $CGWAVE, which is set here to this repo.
PWI = CGWAVE=$(abspath ..) ./conv.p tests.conv -option=planeWaveInterface -tf=.5 -tp=.1 -rho=1 2 -kappa=2 3 -useKnownFirstStep=0
PWI2D = -kx=1 -ky=1 -resStart=2 -ng=6
PWI3D = -kx=1 -ky=1 -kz=1 -ng=4
PWIGDMR = -npvd2=1 -a0d2=2 1.5 -a1d2=.2 .25 -b0d2=3 2 -b1d2=.3 .25
PWIGDM11 = -dm=gdm -npv=1 -a0=1 1.1 -a1=.1 .15 -b0=1 1.5 -b1=.1 .2 $(PWIGDMR)
PWIGDM21 = -dm=gdm -npv=2 -a0=1 1.1 -a1=.1 .15 -b0=1 1.5 -b1=.1 .2 $(PWIGDMR)
# copy a table to the doc with a new label: $(call pwiTable,<cg>,<order>,<dmName>,<label>)
pwiTable = sed 's/label{table:planeWaveInterfaceOrder$(2)max}/label{table:$(4)}/' results/planeWaveInterface_$(1)_Order$(2)_std_oneSided$(3)maxNormConvTable.tex > ../doc/tables/planeWaveInterface_$(1)_Order$(2)_std_oneSided$(3)maxNormConvTable.tex

planeWaveInterface:
	for o in 2 4; do \
	  $(PWI) $(PWI2D) -dm=none -cg=twoSquaresInterface    -order=$$o; \
	  $(PWI) $(PWI2D) -dm=none -cg=twoNonSquaresInterface -order=$$o; \
	  $(PWI) $(PWI3D) -dm=none -cg=twoNonBoxesInterface   -order=$$o; \
	done
	$(call pwiTable,twoSquaresInterface,2,,pwiTwoSquaresOrder2)
	$(call pwiTable,twoSquaresInterface,4,,pwiTwoSquaresOrder4)
	$(call pwiTable,twoNonSquaresInterface,2,,pwiTwoNonSquaresOrder2)
	$(call pwiTable,twoNonSquaresInterface,4,,pwiTwoNonSquaresOrder4)
	$(call pwiTable,twoNonBoxesInterface,2,,pwiTwoNonBoxesOrder2)
	$(call pwiTable,twoNonBoxesInterface,4,,pwiTwoNonBoxesOrder4)

dispersivePlaneWaveInterface:
	for o in 2 4; do \
	  $(PWI) $(PWI2D) $(PWIGDM11) -cg=twoSquaresInterface    -order=$$o; \
	  $(PWI) $(PWI2D) $(PWIGDM11) -cg=twoNonSquaresInterface -order=$$o; \
	  $(PWI) $(PWI2D) $(PWIGDM21) -cg=twoNonSquaresInterface -order=$$o; \
	  $(PWI) $(PWI3D) $(PWIGDM11) -cg=twoNonBoxesInterface   -order=$$o; \
	done
	$(call pwiTable,twoSquaresInterface,2,_GDM1-1,pwiTwoSquaresOrder2GDM11)
	$(call pwiTable,twoSquaresInterface,4,_GDM1-1,pwiTwoSquaresOrder4GDM11)
	$(call pwiTable,twoNonSquaresInterface,2,_GDM1-1,pwiTwoNonSquaresOrder2GDM11)
	$(call pwiTable,twoNonSquaresInterface,4,_GDM1-1,pwiTwoNonSquaresOrder4GDM11)
	$(call pwiTable,twoNonSquaresInterface,2,_GDM2-1,pwiTwoNonSquaresOrder2GDM21)
	$(call pwiTable,twoNonSquaresInterface,4,_GDM2-1,pwiTwoNonSquaresOrder4GDM21)
	$(call pwiTable,twoNonBoxesInterface,2,_GDM1-1,pwiTwoNonBoxesOrder2GDM11)
	$(call pwiTable,twoNonBoxesInterface,4,_GDM1-1,pwiTwoNonBoxesOrder4GDM11)

# ++++++++++++++++++++++++++++++++++++++++++++++++++++
# +++++++++++++++ RUNS FOR WIMP PAPER ++++++++++++++++
# ++++++++++++++++++++++++++++++++++++++++++++++++++++

# ======== Sphere eigenmodes ======
sphereEigen: sphereEigenIME sphereEigenSPIE

# these take a while to run
sphereEigenIME:
	conv.p tests.conv -option=sphereEig -cg=sphereFixed -order=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=100 -dtMax=2e-2 -amp=1 -mPhi=2 -mTheta=1 -mr=1 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -ng=3
	cp sphereEigstdoneSidedsphereFixedImplicitUWCOrder2maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=sphereEig -cg=sphereFixed -order=4 -tf=.4 -tp=.4 -upwind=1 -bc=d -bcApproach=cbc -cfl=100 -dtMax=2e-2 -amp=1 -mPhi=2 -mTheta=1 -mr=1 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -ng=3
	cp sphereEigstdcbcsphereFixedImplicitUWCcbcOrder4maxNorm.m $(wimp)/matlab/	

sphereEigenSPIE:
	conv.p tests.conv -option=sphereEig -cg=sphereFixed -order=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=.9 -amp=1 -mPhi=2 -mTheta=1 -mr=1 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -rectangular=explicit -ng=3
	cp sphereEigstdoneSidedsphereFixedSPIEUWCOrder2maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=sphereEig -cg=sphereFixed -order=4 -tf=.4 -tp=.4 -upwind=1 -bc=d -bcApproach=cbc -cfl=.9 -amp=1 -mPhi=2 -mTheta=1 -mr=1 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -rectangular=explicit -ng=3
	cp sphereEigstdcbcsphereFixedSPIEUWCcbcOrder4maxNorm.m $(wimp)/matlab/	

# ======== 3D cylinder eigenmodes ======
cylEigen: cylEigenIME cylEigenSPIE

cylEigenIME:
	conv.p tests.conv -option=diskEig -cg=pipezFixed -order=2 -tf=.6 -tp=.6 -upwind=1 -bc=d -cfl=10 -dtMax=.02 -nTheta=1 -mr=1 -mz=1 -rad=.5 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -ng=3
	cp diskEigstdoneSidedpipezFixedImplicitUWCOrder2maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=diskEig -cg=pipezFixed -order=4 -tf=.6 -tp=.6 -upwind=1 -bc=d -bcApproach=cbc -cfl=10 -dtMax=.02 -nTheta=1 -mr=1 -mz=1 -rad=.5 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -ng=3
	cp diskEigstdcbcpipezFixedImplicitUWCcbcOrder4maxNorm.m $(wimp)/matlab/	

cylEigenSPIE:
	conv.p tests.conv -option=diskEig -cg=pipezFixed -order=2 -tf=.6 -tp=.6 -upwind=1 -bc=d -cfl=10 -dtMax=.02 -nTheta=1 -mr=1 -mz=1 -rad=.5 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -rectangular=explicit -ng=3
	cp diskEigstdoneSidedpipezFixedSPIEUWCOrder2maxNorm.m $(wimp)/matlab/	
	conv.p tests.conv -option=diskEig -cg=pipezFixed -order=4 -tf=.6 -tp=.6 -upwind=1 -bc=d -bcApproach=cbc -cfl=10 -dtMax=.02 -nTheta=1 -mr=1 -mz=1 -rad=.5 -ts=implicit -solveri=cgs -takeImplicitFirstStep=1 -rectangular=explicit -ng=3
	cp diskEigstdcbcpipezFixedSPIEUWCcbcOrder4maxNorm.m $(wimp)/matlab/	

# ======= disk eigenmode =========
diskEigen: diskEigenIME diskEigenSPIE

# disk IME-UW-PC Dirichlet and Neumann
diskEigenIME:
	conv.p tests.conv -option=diskEig -cg=sicFixed -order=2 -tf=.7 -tp=.7 -upwind=1 -bc=d -cfl=10 -dtMax=.02 -nTheta=2 -mr=1  -ts=implicit -takeImplicitFirstStep=1 -ng=4
	cp diskEigstdoneSidedsicFixedImplicitUWCOrder2maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=diskEig -cg=sic -order=4 -tf=.7 -tp=.7 -upwind=1 -bc=d -bcApproach=cbc -cfl=10 -dtMax=.02 -nTheta=2 -mr=1 -ts=implicit -takeImplicitFirstStep=1 -ng=4
	cp diskEigstdcbcsicImplicitUWCcbcOrder4maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=diskEig -cg=sicFixed -order=2 -tf=.7 -tp=.7 -upwind=1 -bc=n -cfl=10 -dtMax=.02 -nTheta=2 -mr=1  -ts=implicit -takeImplicitFirstStep=1 -ng=4
	cp diskEigstdoneSidedsicFixedImplicitUWCNeumannOrder2maxNorm.m $(wimp)/matlab
	conv.p tests.conv -option=diskEig -cg=sic -order=4 -tf=.7 -tp=.7 -upwind=1 -bc=n -bcApproach=cbc -cfl=10 -dtMax=.02 -nTheta=2 -mr=1  -ts=implicit -takeImplicitFirstStep=1 -ng=4
	cp diskEigstdcbcsicImplicitUWCcbcNeumannOrder4maxNorm.m $(wimp)/matlab/

diskEigenSPIE:
	conv.p tests.conv -option=diskEig -cg=sicFixed -order=2 -tf=.7 -tp=.7 -upwind=1 -bc=d -cfl=.9 -nTheta=2 -mr=1  -ts=implicit -takeImplicitFirstStep=1 -rectangular=explicit -ng=4
	cp diskEigstdoneSidedsicFixedSPIEUWCOrder2maxNorm.m $(wimp)/matlab/
	conv.p tests.conv -option=diskEig -cg=sicFixed -order=4 -tf=.7 -tp=.7 -upwind=1 -bc=d -bcApproach=cbc -cfl=.9 -nTheta=2 -mr=1 -ts=implicit -takeImplicitFirstStep=1 -rectangular=explicit -ng=4
	cp diskEigstdcbcsicFixedSPIEUWCcbcOrder4maxNorm.m $(wimp)/matlab/	


# ======= scattering from a cylinder =========
cylScat: cylScatIME cylScatSPIE

cylScatIME:
	conv.p tests.conv -option=cylScat -cg=cicFixed -order=2 -kx=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=100 -dtMax=2e-2 -ts=implicit -ng=4
	cp cylScatstdoneSidedcicFixedImplicitUWCOrder2maxNorm.m $(wimp)/matlab
	conv.p tests.conv -option=cylScat -cg=cicFixed -order=4 -kx=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=100 -dtMax=2e-2 -ts=implicit -ng=4
	cp cylScatstdoneSidedcicFixedImplicitUWCOrder4maxNorm.m $(wimp)/matlab/	

cylScatSPIE:
	conv.p tests.conv -option=cylScat -cg=cicFixed -order=2 -kx=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=.9 -ts=implicit -rectangular=explicit -ng=4
	cp cylScatstdoneSidedcicFixedSPIEUWCOrder2maxNorm.m $(wimp)/matlab/	
	conv.p tests.conv -option=cylScat -cg=cicFixed -order=4 -kx=2 -tf=.4 -tp=.4 -upwind=1 -bc=d -cfl=.9 -ts=implicit -rectangular=explicit -ng=4
	cp cylScatstdoneSidedcicFixedSPIEUWCOrder4maxNorm.m $(wimp)/matlab/


clean:
	rm -f cgWave.cmd cgWave.out cgWave.cmd cgWave.check results/results* results/*.tex results/*.out results/*.check results/*.m



