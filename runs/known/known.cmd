#
#  cgWave: Compute to some "known" solutions
#
#   cgWave [-noplot] known.cmd -g=<grid-name> 
#           -known=[pw|pwi|gpw|boxHelmholtz|polyPeriodic|squareEig|diskEig|annulusEig|sphereEig|cylScat|diskScat] 
#           -upwind=[0|1] -computeErrors=[0|1]
#           -setKnownOnBoundaries=[0|1] -bcApproach=[cbc|lcbc|oneSided] -assignInterpNeighbours=[extrap|interp]
#           -meApproach=[std,ha|stencil]
#           -ts=[explicit|implicit] -rectangular=[implicit|explicit] -plotScatteredField=1
#
#   pw = plane wave 
#   gpw = Gaussian plane wave 
$known="planeWave";
$amp=1; $kx=1.0; $ky=0; $kz=0; $omega=3.; 
$beta=20; $x0=.5; $y0=.0; $z0=.0; $k0=0.; # for Gaussian plane wave 
$bcScat=5;  #  BC for cylinder
# $ad4=0;   # old
$upwind=0; $nuc=1; 
$debug=3; $debugOges=0; $go="halt"; $bc="d"; $dissFreq=1; 
$bcApproach="oneSided"; # bc Approach : cbc, lcbc, oneSided
$useKnownFirstStep=0; $checkKnown=0; 
$chooseTimeStepFromExplicitGrids=1; # 1=choose dt from explicit grids and cfl unless all grids are implicit
$computeErrors=1; $plotScatteredField=0; $computeEnergy=0; $saveMaxErrors=1; 
$setKnownOnBoundaries=-1; #-1 : use default
$tf=5.; $tp=.05; $cfl=.9; 
$ts="explicit"; $dtMax=1e10; $implicitUpwind=0;  $takeImplicitFirstStep=0; 
$rectangular="implicit"; # for ts=implicit, set rectangular=explicit to treat rectangular grids explicitly
$beta2=.5; $beta4=0.; $beta6=0.; $beta8=0.; # weights in implicit time-stepping 
$meApproach="std"; # or "ha"
$orderInTime=-1;  # -1 = use default
$degreeInSpace=2; $degreeInTime=2; 
$assignInterpNeighbours="extrap"; # by default extrap interp neighbours 
$nTheta=1; $mTheta=1; $mr=1; $mz=1.;  $rad=1;
$radScat=.4; # radius of the disk for -known=diskScat (scattering from a material disk)
$mPhi=1; $mr=1; 
$show=""; $flushFrequency=100; 
$solveri="yale"; $maxiti=2000; $rtoli=1.0e-10; $atoli=1.0e-10; # parameters for implicit time-stepping solver
$dm="none"; # dispersion model 
$numDomains=1;
@damp=(); @betaw=(); # damping and linear term, one value per domain  *new* Dec 10, 2026
$domain1=""; $domain2=""; # names of the two domains for GDM parameters (default: leftDomain, rightDomain; outerDomain, innerDomain for diskScat)
# GDM parameters
$npv=1; $alphaP=1.; $modeGDM=-1; 
@a0 = (); @a1=(); @b0=(); @b1=(); # these must be null for GetOptions to work, defaults are given below
$npvd2=1; $alphaPd2=1.; @a0d2 = (); @a1d2=(); @b0d2=(); @b1d2=(); # domain 2 values 
@rho = ();
@kappa = ();
@a0 = (); @a1=(); @b0=(); @b1=(); # these must be null for GetOptions to work, defaults are given below
$interfaceIterations=1; # iterations for discrete interface conditions, order 4, curvilinear  *new* Dec 11, 2026
$interfaceOption=0; # interface conditions, explicit time-stepping: 0=compatibility, 1=discrete  *new* Dec 11, 2026
GetOptions( "interfaceOption=i"=>\$interfaceOption,"interfaceIterations=i"=>\$interfaceIterations,"cfl=f"=>\$cfl,"amp=f"=>\$amp,"kx=f"=>\$kx,"ky=f"=>\$ky,"kz=f"=>\$kz,"debug=i"=>\$debug,"nuc=i"=>\$nuc,\
            "tf=f"=>\$tf,"tp=f"=>\$tp,"bc=s"=>\$bc,"dissFreq=i"=>\$dissFreq,"omega=f"=>\$omega,"beta2=f"=>\$beta2,"beta4=f"=>\$beta4,\
            "known=s"=>\$known,"orderInTime=i"=>\$orderInTime,"ts=s"=>\$ts,"dtMax=f"=>\$dtMax,"upwind=i"=>\$upwind,\
            "x0=f"=>\$x0,"y0=f"=>\$y0,"z0=f"=>\$z0,"k0=f"=>\$k0,"beta=f"=>\$beta,"computeErrors=i"=>\$computeErrors,"rad=f"=>\$rad,\
            "setKnownOnBoundaries=s"=>\$setKnownOnBoundaries,"show=s"=>\$show,"useKnownFirstStep=i"=>\$useKnownFirstStep,\
            "flushFrequency=i"=>\$flushFrequency,"bcApproach=s"=>\$bcApproach,"meApproach=s"=>\$meApproach,"takeImplicitFirstStep=i"=>\$takeImplicitFirstStep,\
            "nTheta=i"=>\$nTheta,"mTheta=i"=>\$mTheta,"mPhi=i"=>\$mPhi,"mr=i"=>\$mr,"mz=i"=>\$mz,"mr=i"=>\$mr,"rectangular=s"=>\$rectangular,\
            "solveri=s"=>\$solveri,"rtoli=f"=>\$rtoli,"atoli=f"=>\$atoli,"maxiti=i"=>\$maxiti,"plotScatteredField=i"=>\$plotScatteredField,\
            "assignInterpNeighbours=s"=>\$assignInterpNeighbours,"checkKnown=s"=>\$checkKnown,"implicitUpwind=i"=>\$implicitUpwind,\
            "debugOges=i"=>\$debugOges,"chooseTimeStepFromExplicitGrids=i"=>\$chooseTimeStepFromExplicitGrids,\
            "computeEnergy=i"=>\$computeEnergy,"ra=f"=>\$ra,"bcScat=i"=>\$bcScat,,"saveMaxErrors=i"=>\$saveMaxErrors,\
            "dm=s"=>\$dm,"numDomains=i"=>\$numDomains,"alphaP=f"=>\$alphaP,"a0=f{1,}"=>\@a0,"a1=f{1,}"=>\@a1,"b0=f{1,}"=>\@b0,"b1=f{1,}"=>\@b1,"npv=i"=>\$npv,\
            "alphaPd2=f"=>\$alphaPd2,"a0d2=f{1,}"=>\@a0d2,"a1d2=f{1,}"=>\@a1d2,"b0d2=f{1,}"=>\@b0d2,"b1d2=f{1,}"=>\@b1d2,"npvd2=i"=>\$npvd2,\
            "rho=f{1,}"=>\@rho,"kappa=f{1,}"=>\@kappa,"radScat=f"=>\$radScat,"domain1=s"=>\$domain1,"domain2=s"=>\$domain2,"damp=f{1,}"=>\@damp,"betaw=f{1,}"=>\@betaw,\
            "go=s"=>\$go );
# 
#
if( $bc eq "d" ){ $bc="dirichlet"; }
if( $bc eq "n" ){ $bc="neumann"; }
if( $bc eq "e" ){ $bc="exact"; }
# if( $bc eq "e" ){ $bc="evenSymmetry"; }
if( $bc eq "r" ){ $bc="radiation"; }
# by default we do NOT set known on boundaries for these solutions:
if( $setKnownOnBoundaries eq "-1" && ($known eq "diskEig" || $known eq "squareEig" || $known eq "annulusEig" || $known eq "sphereEig" || $known eq "cylScat" ) ){ $setKnownOnBoundaries=0; }
if( $setKnownOnBoundaries eq "-1" ){ $setKnownOnBoundaries=1; }
#
if( $solveri eq "best" ){ $solveri = "choose best iterative solver"; }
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
printf(" a0[0]=%f, a0[1]=%f\n",$a0[0],$a0[1]);
printf(" b1[0]=%f, b1[1]=%f\n",$b1[0],$b1[1]);
# if( $known eq "annulusEig" ){ $setKnownOnBoundaries=0; }
# if( $known eq "sphereEig" ){ $setKnownOnBoundaries=0; }
# time-stepping: (explicit or implicit)
$ts
#
choose time step from explicit grids $chooseTimeStepFromExplicitGrids
# For multi-domain problems: 
$cmd="#";
for( $d=0; $d<$numDomains; $d++ ){ $cmd .= "\n rho, kappa: $d $rho[$d] $kappa[$d] (domain, rho,kappa)"; }
$cmd
# damping and linear term (one value per domain, a single value is used for all domains)  *new* Dec 10, 2026
if( $damp[0] eq "" ){ $damp[0]=0.; }
damp $damp[0]
interface conditions option $interfaceOption
interface iterations $interfaceIterations
$cmd="#";
if( $#damp>0 || $#betaw>=0 ){ for( $d=0; $d<$numDomains; $d++ ){ $dd = $d<=$#damp ? $damp[$d] : $damp[0]; $bw = $d<=$#betaw ? $betaw[$d] : ($#betaw>=0 ? $betaw[0] : 0.); $cmd .= "\n damp, betaw: $d $dd $bw (domain, damp,betaw)"; } }
$cmd
# rho, kappa: 0 $rho[0] $kappa[0] (domain, rho,kappa)
# rho, kappa: 1 $rho[1] $kappa[1] (domain, rho,kappa)
# pause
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
# if( $dm eq "GDM" ){ $cmd ="GDM alphaP: $alphaP \nnumber of polarization vectors: 1\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)"; }else{ $cmd="#"; }
# if( ($dm eq "GDM") && ($npv eq 2) ){ $cmd ="GDM alphaP: $alphaP \nnumber of polarization vectors: 2\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)\n GDM coeff: 1 $a0[1] $a1[1] $b0[1] $b1[1] (eqn, a0,a1,b0,b1)"; }
# # printf(" cmd=$cmd\n");
# $cmd 
#
tFinal $tf
tPlot $tp
cfl $cfl 
dtMax $dtMax
numUpwindCorrections $nuc
debug $debug
omega $omega
set known on boundaries $setKnownOnBoundaries
use known for first step $useKnownFirstStep
compute errors $computeErrors
compute energy $computeEnergy
save max errors $saveMaxErrors
# pause
plot scattered field $plotScatteredField
if( $orderInTime > 0 ){ $cmd="orderInTime $orderInTime"; }else{ $cmd="#"; }
$cmd
if( $show ne "" ){ $cmd="show file name $show\n save show file 1\n flush frequency $flushFrequency"; }else{ $cmd="#"; }
$cmd
# 
$cmd="#";
if( $bcApproach eq "oneSided" ){ $cmd="useOneSidedBCs"; }
if( $bcApproach eq "cbc"      ){ $cmd="useCompatibilityBCs"; }
if( $bcApproach eq "lcbc"     ){ $cmd="useLocalCompatibilityBCs"; }
$cmd
#
bc=$bc
# for cylScat
if( $known eq "cylScat" || $known eq "cylScatOld" ){ $cmd ="bc=exact\n bcNumber$bcScat=$bc"; }else{ $cmd="#"; }
$cmd
# bc=exact
# bcNumber5=dirichlet
#
$cmd="#";
if( $meApproach eq "std" ){ $cmd="standard modified equation"; }
if( $meApproach eq "ha" ){ $cmd="hierarchical modified equation"; }
if( $meApproach eq "stencil" ){ $cmd="stencil modified equation"; }
$cmd
#
if( $ts eq "implicit" ){ $cmd="choose grids for implicit\n  rectangular=$rectangular\n done"; }else{ $cmd="#"; }
$cmd
take implicit first step $takeImplicitFirstStep
#
# implicitUpwind = 1 : include upwinding in implicit matrix
implicit upwind $implicitUpwind
# beta2=0 : trap, beta2=.5 = FW
implicit weights $beta2 $beta4
#
if( $assignInterpNeighbours eq "interp" ){ $cmd="interpolateInterpNeighbours"; }else{ $cmd="#"; }
$cmd
#
if( $known eq "boxHelmholtz" ){ $cmd="helmholtzForcing\n user defined forcing...\n box Helmholtz\n exit"; }else{ $cmd="#"; }
if( $known eq "polyPeriodic" ){ $cmd="helmholtzForcing\n user defined forcing...\n poly periodic\n exit"; }
$cmd
#
user defined known solution...
  if( $known eq "gpw" ){ $cmd="gaussian plane wave\n wave numbers: $kx $ky $kz\n beta: $beta\n k0: $k0\n offset: $x0 $y0 $z0"; }
  if( $known eq "planeWave" || $known eq "pw" ){ $cmd="plane wave\n $amp $kx $ky $kz"; }
  if( $known eq "planeWaveInterface" || $known eq "pwi" ){ $cmd="plane wave interface\n $amp $kx $ky $kz"; }
  # time-periodic solution for two domains with a plane interface x=xI (linear term betaw)  *new* Dec 10, 2026
  if( $known eq "helmholtzInterface" || $known eq "hi" ){ $cmd="helmholtz interface\n $omega"; }
  # scattering of a plane wave from a material disk (two domains: 0=outer, 1=inner)
  if( $known eq "diskScat" ){ $cmd="scattering from a material disk\n $amp $kx $radScat"; }
  if( $known eq "boxHelmholtz"){ $cmd="box helmholtz\n $omega $kx $ky $kz"; }
  $degreeInSpaceForPolyPeriodic=1; 
  if( $known eq "polyPeriodic"){ $cmd="poly periodic\n $omega $degreeInSpaceForPolyPeriodic"; }
  # -- disk eigenfunction: 
  # n,m,a,amp,bcOpt 
# 
  if( $bc eq "dirichlet" ){ $bcOpt=0; }else{ $bcOpt=1; } 
  if( $bc eq "exact" ){ $bcOpt=0; }
  $za=0.; $zb=1; # for cylinder eigs
  if( $known eq "diskEig" ){ $cmd="disk eigenfunction\n $nTheta $mr $rad $amp $bcOpt $mz $za $zb"; }  
  if( $known eq "annulusEig" ){ $cmd="annulus eigenfunction\n $nTheta $mr $amp $bcOpt"; }  
  if( $known eq "sphereEig" ){ $cmd="sphere eigenfunction\n $mPhi $mTheta $mr $rad $amp $bcOpt"; }  
  if( $known eq "squareEig" ){ $cmd="square eigenfunction\n $kx $ky $kz $bcOpt"; }  
  # cylindrical scattering
  #
  if( $bc eq "dirichlet" ){ $bcOption=0; }else{ $bcOption=1; }  # 1=Neumann, 0=Dirichlet
  if( $known eq "cylScat" ){ $cmd="scattering from a cylinder\n $rad $kx $amp $bcOption"; }
  # OLD WAY:   
  $maxTerms=200;  
  if( $known eq "cylScatOld" ){ $cmd="cylindrical scattering\n $ra $kx $amp $maxTerms $bcOption"; }  
  $cmd
done
#
# if( $ad4>0. ){ $upwind=1; }# for backward compatibility
upwind dissipation $upwind
#
if( $ts eq "implicit" ){ $cmd="include $ENV{CGWAVE}/runs/include/implicitOptions.h"; }else{ $cmd="#"; }
$cmd
#
# artificial dissipation $ad4
dissipation frequency $dissFreq
exit
if( $checkKnown eq "1" ){ $cmd="check known solution\n "; }else{ $cmd="#"; }
$cmd
#
solve
#
contour
  plot contour lines (toggle)
exit
#
if( $go eq "go" ){ $cmd="exit"; }else{ $cmd="#"; }
$cmd
