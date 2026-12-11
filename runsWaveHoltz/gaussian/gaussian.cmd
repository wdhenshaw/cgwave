#
#  cgWaveHoltz command script: 
# 
#     cgwh gaussian.cmd -g=<grid-name> -x0=<f> -y0=<f> -omega=<f> -solver=[none|fixedPoint|krylov] -tol=<f> -tp=<f> ...
#                         -kx=<f> -ky=<f> -kz=<f> -forcing=[gaussian|sine] -adjustOmega=[0|1] -maxIterations=<>
#                          -upwind=[0|1] -imode=[0|1] -bcApproach=[cbc|lcbc|oneSided] -go=[go|og|halt]
#                         -krylovType=[gmres|bicgstab] -gmresRestartLength=<i> -icshow=<s> -takeImplicitFirstStep=[0|1]
#
#   -solver=[fixedPoint|krylov] : fixed-point or Krylov 
#   -imode=1 : do not wait in cgWave
#   -maxIterations=<>
#   -icshow : show file for the initial condition
#
$go="go"; $forcing="gaussian"; $debug=0; $debugOges=0;
$omega=30.1; 
# $beta=50.; # $x0=0.5; $y0=0.5; $z0=0.5; 
@beta= (); @amp = (); @x0 = (); @y0 = (); @z0 = (); # this must be null for GetOptions to work, defaults are given below
$t0=0.; 
# $amp=1.; 
$numPeriods=1; $omegaSOR=1; $tol=1.e-3; @damp=(); # damping, one value per domain (a single value is used for all domains)
$minStepsPerPeriod=10;   # min is 5
$numberOfFrequencies=1; 
@freq = ();  # this must be null for GetOptions to work, defaults are given below
# beta2=0 = TRAP, beta2=.5 = Full weighting 
$beta2=.0; $beta4=0.; $beta6=0.; $beta8=0.; # weights in implicit time-stepping 
$upwind=0; $implicitUpwind=0; 
$tp=.5; $imode=1; 
$filterTimeDerivative=0; # solve for complex solutions
$filterD0t=0;            # filter D0t directly instead of using IBPs
$useOptFilter=0;         # use optimized multi-frequency filter 
$solver="fixedPoint";  $kx=1; $ky=1; $kz=1; $maxIterations=100; $adjustOmega=0; 
$krylovType="gmres"; # [gmres|bicgstab]
$gmresRestartLength=500; # for WaveHoltz
$matlab="cgWaveHoltz"; $show="gaussian.show"; 
$icshow=""; # show file for initial condition
$cfl=.9; $bc="d"; 
$ts="explicit"; $dtMax=1; $takeImplicitFirstStep=1; $takePeriodicFirstStep=0;
$bcApproach="oneSided"; # bc Approach : cbc, lcbc, oneSided
# $bcApproach="cbc"; # bc Approach : cbc, lcbc, oneSided
$orderInTime=-1;  # -1 = use default
$deflateWaveHoltz=0; $deflateForcing=0; $numToDeflate=1; $eigenVectorFile="eigenVectors.hdf"; $augmentedVectorsAreEigenvectors=1;
$eigTol=1.e-4; # eigenvalue tol for multiplicity 
$adjustHelmholtzForUpwinding=1; # remove upwinding from Helmholtz solution
$useSuperGrid=0; $superGridWidth=.2; $adjustPlotsForSuperGrid=1; $adjustErrorsForSuperGrid=1; $useVariableTolerance=0; 
$solverh="yale"; $maxith=2000; $rtolh=1.e-12; $atolh=1.e-12; $restart=50;  $iluh=50; $fillInRatioh=-1; # parameters for direct Helmholtz solver
$solveri="yale"; $maxiti=2000; $rtoli=1.e-6; $atoli=1.e-5; $restarti=20; $ilui=3;# parameters for implicit time-stepping solver
$rtolmg=1.e-10; $atolmg=1.e-10; # for multigrid 
$mgCoarseGridSolver="yale"; $mgMaxIts=15; $rtolcg=1e-10; $atolcg=1e-10; # used in implicitOptions.h , bcgs = bi-cg-stab
$bc1=""; $bc2=""; $bc3=""; $bc4=""; $bc5=""; $bc6=""; $orderOfExtrapolation=-1;
$readCheckPointFile=0; $saveCheckPointFile=0; $flushFrequency=10;
$readCheckPointFileName="checkPointFile.show"; 
$saveCheckPointFileName="checkPointFile.show";  
$maxParallelSubFiles=8; 
#
$dm="none"; # dispersion model 
$numDomains=1;
@betaw=(); # linear term -betaw*u, one value per domain (a single value is used for all domains)  *new* Dec 10, 2026
$domain1=""; $domain2=""; # names of the two domains for GDM parameters (default: leftDomain, rightDomain; outerDomain, innerDomain for diskScat)
# GDM parameters
$npv=1; $alphaP=1.; $modeGDM=-1; 
@a0 = (); @a1=(); @b0=(); @b1=(); # these must be null for GetOptions to work, defaults are given below
$npvd2=1; $alphaPd2=1.; @a0d2 = (); @a1d2=(); @b0d2=(); @b1d2=(); # domain 2 values 
@rho = ();
@kappa = ();
@a0 = (); @a1=(); @b0=(); @b1=(); # these must be null for GetOptions to work, defaults are given below
#
$interfaceIterations=1; # iterations for discrete interface conditions, order 4, curvilinear  *new* Dec 11, 2026
$interfaceOption=0; # interface conditions, explicit time-stepping: 0=compatibility, 1=discrete  *new* Dec 11, 2026
GetOptions( "interfaceOption=i"=>\$interfaceOption,"interfaceIterations=i"=>\$interfaceIterations,"omega=f"=>\$omega,"x0=f{1,}"=>\@x0,"y0=f{1,}"=>\@y0,"z0=f{1,}"=>\@z0,"beta=f{1,}"=>\@beta,"numPeriods=i"=>\$numPeriods,\
            "omegaSOR=f"=>\$omegaSOR,"tol=f"=>\$tol,"cfl=f"=>\$cfl,"tp=f"=>\$tp,"iMode=i"=>\$imode,"debugOges=i"=>\$debugOges,\
            "solver=s"=>\$solver,"kx=f"=>\$kx,"ky=f"=>\$ky,"kz=f"=>\$kz,"maxIterations=i"=>\$maxIterations,"matlab=s"=>\$matlab,\
            "go=s"=>\$go,"forcing=s"=>\$forcing,"bc=s"=>\$bc,"ts=s"=>\$ts,"orderInTime=i"=>\$orderInTime,\
            "dtMax=f"=>\$dtMax,"adjustOmega=i"=>\$adjustOmega,"amp=f{1,}"=>\@amp,"show=s"=>\$show,"debug=i"=>\$debug,"icshow=s"=>\$icshow,\
            "bcApproach=s"=>\$bcApproach,"upwind=i"=>\$upwind,"beta2=f"=>\$beta2,"beta4=f"=>\$beta4,"beta6=f"=>\$beta6,"implicitUpwind=i"=>\$implicitUpwind,\
            "numberOfFrequencies=i"=>\$numberOfFrequencies,"nf=i"=>\$numberOfFrequencies,"freq=f{1,}"=>\@freq,"superGridWidth=f"=>\$superGridWidth,\
            "solverh=s"=>\$solverh,"rtolh=f"=>\$rtolh,"atolh=f"=>\$atolh,"maxith=i"=>\$maxith,"restart=i"=>\$restart,"iluh=i"=>\$iluh,"fillInRatioh=i"=>\$fillInRatioh,\
            "solveri=s"=>\$solveri,"rtoli=f"=>\$rtoli,"atoli=f"=>\$atoli,"maxiti=i"=>\$maxiti,"adjustHelmholtzForUpwinding=i"=>\$adjustHelmholtzForUpwinding,\
            "deflateWaveHoltz=i"=>\$deflateWaveHoltz,"numToDeflate=i"=>\$numToDeflate,"damp=f{1,}"=>\@damp,"useSuperGrid=i"=>\$useSuperGrid,\
            "eigenVectorFile=s"=>\$eigenVectorFile,"minStepsPerPeriod=i"=>\$minStepsPerPeriod,"filterTimeDerivative=i"=>\$filterTimeDerivative,\
            "bc1=s"=>\$bc1,"bc2=s"=>\$bc2,"bc3=s"=>\$bc3,"bc4=s"=>\$bc4,"bc5=s"=>\$bc5,"bc6=s"=>\$bc6,"orderOfExtrapolation=i"=>\$orderOfExtrapolation,\
            "adjustPlotsForSuperGrid=i"=>\$adjustPlotsForSuperGrid,"adjustErrorsForSuperGrid=i"=>\$adjustErrorsForSuperGrid,"eigTol=f"=>\$eigTol,\
            "takeImplicitFirstStep=i"=>\$takeImplicitFirstStep,"krylovType=s"=>\$krylovType, "gmresRestartLength=i"=>\$gmresRestartLength,\
            "restarti=i"=>\$restarti,"ilui=i"=>\$ilui,"useVariableTolerance=i"=>\$useVariableTolerance,"deflateForcing=i"=>\$deflateForcing,\
            "filterD0t=i"=>\$filterD0t,"useOptFilter=i"=>\$useOptFilter,"takePeriodicFirstStep=i"=>\$takePeriodicFirstStep,\
            "readCheckPointFile=i"=>\$readCheckPointFile,"saveCheckPointFile=i"=>\$saveCheckPointFile,"flushFrequency=i"=>\$flushFrequency,\
            "readCheckPointFileName=s"=>\$readCheckPointFileName,"saveCheckPointFileName=s"=>\$saveCheckPointFileName,\
            "maxParallelSubFiles=i"=>\$maxParallelSubFiles, "mgCoarseGridSolver=s"=>\$mgCoarseGridSolver,"mgMaxIts=i"=>\$mgMaxIts,\
            "rtolmg=f"=>\$rtolmg,"atolmg=f"=>\$atolmg, "rtolcg=f"=>\$rtolcg,"atolcg=f"=>\$atolcg,"augmentedVectorsAreEigenvectors=i"=>\$augmentedVectorsAreEigenvectors,\
            "dm=s"=>\$dm,"numDomains=i"=>\$numDomains,"alphaP=f"=>\$alphaP,"a0=f{1,}"=>\@a0,"a1=f{1,}"=>\@a1,"b0=f{1,}"=>\@b0,"b1=f{1,}"=>\@b1,"npv=i"=>\$npv,\
            "alphaPd2=f"=>\$alphaPd2,"a0d2=f{1,}"=>\@a0d2,"a1d2=f{1,}"=>\@a1d2,"b0d2=f{1,}"=>\@b0d2,"b1d2=f{1,}"=>\@b1d2,"npvd2=i"=>\$npvd2,\
            "rho=f{1,}"=>\@rho,"kappa=f{1,}"=>\@kappa,"betaw=f{1,}"=>\@betaw,"radScat=f"=>\$radScat,"domain1=s"=>\$domain1,"domain2=s"=>\$domain2       );
# 
if( $bc eq "d" ){ $bc="dirichlet"; }
if( $bc eq "n" ){ $bc="neumann"; }
if( $bc eq "e" ){ $bc="evenSymmetry"; }
if( $bc eq "r" ){ $bc="radiation"; }
if( $bc eq "a" ){ $bc="absorbing"; }
# Do not use takeImplcitiFirstStep with complex solutions
# if( $filterTimeDerivative ){ $takeImplicitFirstStep=0; }
#
if( $solveri eq "best" ){ $solveri="choose best iterative solver"; }
#
if( $amp[0] eq "" ){ @amp=(1,1,1,1,1,1,1,1,1); }
if( $beta[0] eq "" ){ @beta=(50,50,50,50,50,50,50,50); }
if( $x0[0] eq ""  ){ @x0=(0,0,0,0,0,0,0,0); }
if( $y0[0] eq ""  ){ @y0=(0,0,0,0,0,0,0,0); }
if( $z0[0] eq ""  ){ @z0=(0,0,0,0,0,0,0,0); }
if( $freq[0] eq "" ){ @freq=(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15); }
#
#
if( $dm eq "none" ){ $dm="no dispersion"; }
if( $dm eq "gdm"  ){ $dm="GDM"; }
#
# Give defaults here for array arguments: 
if( $rho[0] eq "" ){ @rho=(1,1,1,1,1); }
if( $kappa[0] eq "" ){ @kappa=(1,1,1,1,1); }
#
if( $a0[0] eq "" ){ @a0=(1,0,0,0); }
if( $a1[0] eq "" ){ @a1=(0,0,0,0); }
if( $b0[0] eq "" ){ @b0=(0,0,0,0); }
if( $b1[0] eq "" ){ @b1=(0,0,0,0); }
# 
$omega = $freq[0];
# 
# pause
## Gaussian params $beta $x0 $y0 0 (beta,x0,y0,z0)
omega $omega
maximum number of iterations $maxIterations 
use variable tolerance $useVariableTolerance
krylov type $krylovType
gmres restart length $gmresRestartLength
tol $tol 
filter time derivative $filterTimeDerivative
filter D0t $filterD0t
number of periods $numPeriods
adjust omega $adjustOmega
number of frequencies $numberOfFrequencies
frequencies $freq[0] $freq[1] $freq[2] $freq[3] $freq[4] $freq[5] $freq[6] $freq[7] $freq[8] $freq[9] $freq[10] $freq[11]] $freq[12]
matlab filename: $matlab 
# choose parameters for the direct Helmholtz solver
direct solver parameters
  if( $solverh eq "best" ){ $solverh="choose best iterative solver"; }
  if( $solverh eq "gmres" ){ $solverh = "choose best iterative solver\n generalized minimal residual"; }
  $solverh
  # pause
  $fillInCmd="#";
  if( $fillInRatioh ne -1 ){ $fillInCmd="fillin ratio\n $fillInRatioh"; }
  $fillInCmd 
  # fillin ratio
  #    80
  number of incomplete LU levels
    $iluh
  number of GMRES vectors
    $restart
  maximum number of iterations
    #
    $maxith
  relative tolerance
    $rtolh
  absolute tolerance
    $atolh 
  debug
    $debugOges   
  # gmres restart length
  #   30
  # pause
 #  PETSc
exit
 # pause
exit
# ------ Start cgWave setup ------
# time-stepping : explicit/implicit
$ts
if( $orderInTime > 0 ){ $cmd="orderInTime $orderInTime"; }else{ $cmd="#"; }
$cmd
take implicit first step $takeImplicitFirstStep
take periodic first step $takePeriodicFirstStep
dtMax $dtMax
implicit weights $beta2 $beta4 $beta6 $beta8
cfl $cfl
interactiveMode $imode 
tPlot $tp 
#
debug $debug
if( $damp[0] eq "" ){ $damp[0]=0.; }
damp $damp[0]
interface conditions option $interfaceOption
interface iterations $interfaceIterations
#
# For multi-domain problems: 
$cmd="#";
for( $d=0; $d<$numDomains; $d++ ){ $cmd .= "\n rho, kappa: $d $rho[$d] $kappa[$d] (domain, rho,kappa)"; }
$cmd
# damping and linear term -betaw*u (one value per domain)  *new* Dec 10, 2026
$cmd="#";
if( $#betaw>=0 || $#damp>0 ){ for( $d=0; $d<$numDomains; $d++ ){ $dd = $d<=$#damp ? $damp[$d] : $damp[0]; $bw = $d<=$#betaw ? $betaw[$d] : ($#betaw>=0 ? $betaw[0] : 0.); $cmd .= "\n damp, betaw: $d $dd $bw (domain, damp,betaw)"; } }
$cmd
# -- specify material type:
$dm
$gdmCoeffLeft="";
for( $iv=0; $iv<$npv;   $iv++ ){ $gdmCoeffLeft .= "GDM coeff: $iv $a0[$iv] $a1[$iv] $b0[$iv] $b1[$iv] (eqn, a0,a1,b0,b1)\n"; }
$gdmCoeffRight="";
for( $iv=0; $iv<$npvd2; $iv++ ){ $gdmCoeffRight .= "GDM coeff: $iv $a0d2[$iv] $a1d2[$iv] $b0d2[$iv] $b1d2[$iv] (eqn, a0,a1,b0,b1)\n"; }
printf("gdmCoeffLeft:\n$gdmCoeffLeft");
printf("gdmCoeffRight:\n$gdmCoeffRight");
#
if( $dm eq "GDM" ){ $cmd ="GDM alphaP: 1\nnumber of polarization vectors: $npv\n $gdmCoeffLeft"; }else{ $cmd="#"; }
# if( $dm eq "GDM" ){ $cmd ="GDM alphaP: 1\nnumber of polarization vectors: 1\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)"; }else{ $cmd="#"; }
#
# if( ($dm eq "GDM") && ($npv eq 2) ){ $cmd ="GDM alphaP: 1\nnumber of polarization vectors: 2\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)\n GDM coeff: 1 $a0[1] $a1[1] $b0[1] $b1[1] (eqn, a0,a1,b0,b1)"; }
# printf(" cmd=$cmd\n");
# Two domains named "leftDomain" and "rightDomain" (or "outerDomain" and "innerDomain" for diskScat)
if( $domain1 eq "" ){ $domain1 = ($known eq "diskScat") ? "outerDomain" : "leftDomain"; }
if( $domain2 eq "" ){ $domain2 = ($known eq "diskScat") ? "innerDomain" : "rightDomain"; }
if( $dm eq "GDM" && $numDomains eq "2" ){ $cmd="GDM domain name: $domain1\n GDM alphaP: 1\nnumber of polarization vectors: $npv\n $gdmCoeffLeft  GDM domain name: $domain2\n GDM alphaP: 1\nnumber of polarization vectors: $npvd2\n $gdmCoeffRight";  }
# if( $dm eq "GDM" && $numDomains eq "2" ){ $cmd="GDM domain name: leftDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npv\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)\n GDM domain name: rightDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npvd2\n GDM coeff: 0 $a0d2[0] $a1d2[0] $b0d2[0] $b1d2[0] (eqn, a0,a1,b0,b1)\n";  }
$cmd
#
use superGrid $useSuperGrid
superGrid width $superGridWidth
adjust plots for superGrid $adjustPlotsForSuperGrid
adjust errors for superGrid $adjustErrorsForSuperGrid
#
# -- Here is input for cgWave 
#
$cmd="#";
if( $bcApproach eq "oneSided" ){ $cmd="useOneSidedBCs"; }
if( $bcApproach eq "cbc"      ){ $cmd="useCompatibilityBCs"; }
if( $bcApproach eq "lcbc"     ){ $cmd="useLocalCompatibilityBCs"; }
$cmd
#
bc=$bc
$cmd="#"; 
if( $bc1 ne "" ){ $cmd .="\n bcNumber1=$bc1"; }
if( $bc2 ne "" ){ $cmd .="\n bcNumber2=$bc2"; }
if( $bc3 ne "" ){ $cmd .="\n bcNumber3=$bc3"; }
if( $bc4 ne "" ){ $cmd .="\n bcNumber4=$bc4"; }
if( $bc5 ne "" ){ $cmd .="\n bcNumber5=$bc5"; }
if( $bc6 ne "" ){ $cmd .="\n bcNumber6=$bc6"; }
$cmd
order of extrapolation $orderOfExtrapolation
# pause
# -- put his here for now:
omega $freq[0]
# if( $ad4>0. ){ $upwind=1; }# for backward compatibility
upwind dissipation $upwind
implicit upwind $implicitUpwind
adjust Helmholtz for upwinding $adjustHelmholtzForUpwinding
#
deflate WaveHoltz $deflateWaveHoltz
deflate forcing $deflateForcing
number to deflate $numToDeflate
eigenVectorFile $eigenVectorFile
eig multiplicity tol $eigTol
#
# printf("eigTol=$eigTol\n");
# pause
min steps per period $minStepsPerPeriod
#
use optimized filter $useOptFilter
#
read check point file $readCheckPointFile
save check point file $saveCheckPointFile
read check point file name $readCheckPointFileName
save check point file name $saveCheckPointFileName
flush frequency $flushFrequency
#
maximum number of parallel subfiles $maxParallelSubFiles
#
#
if( $ts eq "implicit" ){ $cmd="include $ENV{CGWAVE}/runs/include/implicitOptions.h"; }else{ $cmd="#"; }
$cmd
#
# artificial dissipation $ad4
# 
helmholtzForcing
solve Helmholtz 1
#
# ------ Gaussian sources ----
# amp, beta, omega, p, 
# $amp = 10.*$omega*$omega; 
#
$numTerms=1; # each source has 1 term 
$p=1;        # power in exponent
$cmd =  "user defined forcing...\n" \
      . " gaussian sources\n";
for( $i=0; $i<$numberOfFrequencies; $i++ ){\
   $cmd .= "$numTerms\n $amp[$i] $beta[$i] $freq[$i] $p $x0[$i] $y0[$i] $z0[$i] $t0\n";\
}
$cmd .= "exit";
# 
#   --- eigenmode-like exact solution : sin(kx*x)*sin(ky*y)*cos(omega*t)
if( $forcing eq "sine" ){ \
 $cmd = " user defined known solution...\n" \
      . " box helmholtz\n" \
      . "  $omega $kx $ky $kz\n" \
      . " done\n" \
      . " user defined forcing...\n" \
      . "   box Helmholtz\n" \
      . " exit\n"; }
$cmd
#
exit
# --- end cgWave setup  ---
show file $show
contour
exit
#
# --- CgWaveHoltz runtime Parameters ---
#
augmented are eigenvectors $augmentedVectorsAreEigenvectors
#
$initialCondition = "zero initial condition";
if( $icshow ne "" ){ $cmd = "initial condition show file $icshow"; $initialCondition="show file initial condition"; }else{ $cmd="#"; }
$cmd
#
if( $solver eq "fixedPoint" ){ $cmd="compute with fixed-point"; }elsif( $solver eq "krylov" ){ $cmd="compute with petsc"; }else{ $cmd="#" }; 
if( $go eq "go" && $cmd ne "#" ){ $cmd .= "\n exit"; }
if( $go eq "og" ){ $cmd = "open graphics"; }
if( $go eq "dk"  ){ $cmd="solve Helmholtz directly\n $initialCondition\n compute with krylov\n exit"; }
if( $go eq "df"  ){ $cmd="solve Helmholtz directly\n $initialCondition\n compute with fixed-point\n exit"; }
if( $go eq "fk" ){ $cmd="$initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n exit"; }
if( $go eq "dfk" ){ $cmd="solve Helmholtz directly\n $initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n exit"; }
if( $go eq "dfks" ){ $cmd="solve Helmholtz directly\n $initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n save to show\n exit"; }
if( $go eq "fks" ){ $cmd="$initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n save to show\n exit"; }
if( $go eq "f" ){ $cmd="$initialCondition\ncompute with fixed-point\n exit"; }
if( $go eq "fs" ){ $cmd="$initialCondition\ncompute with fixed-point\n save to show\n exit"; }
if( $go eq "ks"  ){ $cmd="$initialCondition\n compute with krylov\n save to show\n exit"; }
if( $go eq "as"  ){ $cmd="$initialCondition\n use augmented gmres 1\n compute with krylov\n save to show\n exit"; }
if( $go eq "dks"  ){ $cmd="solve Helmholtz directly\n $initialCondition\n compute with krylov\n save to show\n exit"; }
if( $go eq "k"  ){ $cmd="$initialCondition\n compute with krylov\n exit"; }
if( $go eq "d"  ){ $cmd="$initialCondition\n solve Helmholtz directly\n exit"; }
# also solve with AuGmres
if( $go eq "dfka" ){ $cmd="solve Helmholtz directly\n $initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n $initialCondition\n use augmented gmres 1\n $initialCondition\n compute with krylov\nexit"; }
if( $go eq "ka" ){ $cmd="$initialCondition\n compute with krylov\n $initialCondition\n use augmented gmres 1\n $initialCondition\n compute with krylov\nexit"; }
if( $go eq "dfkas" ){ $cmd="solve Helmholtz directly\n $initialCondition\ncompute with fixed-point\n $initialCondition\n compute with krylov\n $initialCondition\n use augmented gmres 1\n $initialCondition\n compute with krylov\n save to show\n exit"; }
if( $go eq "da" ){ $cmd="solve Helmholtz directly\n $initialCondition\n use augmented gmres 1\n compute with krylov\nexit"; }
if( $go eq "a" ){ $cmd="$initialCondition\n use augmented gmres 1\n compute with krylov\nexit"; }
if( $go eq "das" ){ $cmd="solve Helmholtz directly\n $initialCondition\n use augmented gmres 1\n compute with krylov\n save to show\nexit"; }
if( $go eq "ds" ){ $cmd="solve Helmholtz directly\n save to show\nexit"; }
if( $go eq "d" ){ $cmd="solve Helmholtz directly\nexit"; }
$cmd


# For disk--
plot forcing
DISPLAY AXES:0 0
plot boundaries (toggle)
set view:0 -0.0848943 0.253021 0 1.04747 1 0 0 0 0.5 -0.866025 0 0.866025 0.5
hardcopy file name:0 diskHelmholtzGaussianForcing0.ps
hardcopy save:0
plot:f1
hardcopy file name:0 diskHelmholtzGaussianForcing1.ps
hardcopy save:0
exit