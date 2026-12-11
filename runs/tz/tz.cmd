#
#  cgWave: test twilightZone
#     cgWave [-noplot] tz.cmd -g=<grid-name> -bc=[d|n|e] -cfl=<f> -tz=[polyl|trig] -degreeInSpace=<i> -degreeInTime=<i> ...
#                              -upwind=[0|1] -fx= -fy= -fz= -ft= -ts=[explicit|implicit] -rectangular=[implicit|explicit] -debug=<i>
#                              -bcApproach=[cbc|lcbc|oneSided] -meApproach=[std|ha|stencil] -implicitUpwind=[0|1] -dm=[none|gdm]
#                              -npv=<i> 
#
# $aa=1./15.;
# printf("aa=%24.20e\n",$aa);
$omega=30.1; $x0=0; $y0=0; $z0=0; $beta=400; $numPeriods=1; $omegaSOR=1; $tol=1.e-3; 
$upwind=0; $nuc=1; # new
$debug=3; $debugmg=1; $debugOges=0; 
$ts="explicit"; $implicitUpwind=0;
$chooseTimeStepFromExplicitGrids=1; # 1=choose dt from explicit grids and cfl unless all grids are implicit 
$rectangular="implicit"; # for ts=implicit, set rectangular=explicit to treat rectangular grids explicitly
$beta2=.5; $beta4=0.; $beta6=0.; $beta8=0.; # weights in implicit time-stepping 
$dtMax=1e10; @damp=(); @betaw=(); 
$bc="d"; $bc1=""; $bc2=""; $bc3=""; $bc4=""; $bc5=""; $bc6=""; $orderOfExtrapolation=-1; 
$bcApproach="oneSided"; # bc Approach : cbc, lcbc, oneSided
$meApproach="std"; # or "ha"
$useKnownFirstStep=0; $takeImplicitFirstStep=0; 
$orderInTime=-1;  # -1 = use default
$tz="polynomial"; 
$tf=1.; $tp=.1; $cfl=.9; $go="halt; "
$degreeInSpace=2; $degreeInTime=2; 
$fx=2.; $fy=-1; $fz=-1; $ft=-1; # -1 : set equal to $fx
$solveri="yale"; $maxiti=2000; $rtoli=1.0e-10; $atoli=1.0e-10; # parameters for implicit time-stepping solver
$dm="none"; # dispersion model 
$numDomains=1;
# GDM parameters
$npv=1; $alphaP=1.; $modeGDM=-1; 
@a0 = (); @a1=(); @b0=(); @b1=(); # these must be null for GetOptions to work, defaults are given below
$npvd2=1; $alphaPd2=1.; @a0d2 = (); @a1d2=(); @b0d2=(); @b1d2=(); # domain 2 values 
@rho = ();
@kappa = ();
#
$interfaceIterations=1; # iterations for discrete interface conditions, order 4, curvilinear  *new* Dec 11, 2026
$interfaceOption=0; # interface conditions, explicit time-stepping: 0=compatibility, 1=discrete  *new* Dec 11, 2026
GetOptions( "interfaceOption=i"=>\$interfaceOption,"interfaceIterations=i"=>\$interfaceIterations,"tz=s"=>\$tz,"degreeInSpace=i"=>\$degreeInSpace, "degreeInTime=i"=>\$degreeInTime,"cfl=f"=>\$cfl,\
            "x0=f"=>\$x0,"y0=f"=>\$y0,"z0=f"=>\$z0,"beta=f"=>\$beta,"debug=i"=>\$debug,"orderInTime=i"=>\$orderInTime,\
            "omegaSOR=f"=>\$omegaSOR,"tol=f"=>\$tol,"bc=s"=>\$bc,"tf=f"=>\$tf,"tp=f"=>\$tp,"ts=s"=>\$ts,"dtMax=f"=>\$dtMax,\
            "fx=f"=>\$fx,"fy=f"=>\$fy,"fz=f"=>\$fz,"ft=f"=>\$ft,"rectangular=s"=>\$rectangular,"nuc=i"=>\$nuc,"dm=s"=>\$dm,"numDomains=i"=>\$numDomains,\
            "beta2=f"=>\$beta2,"beta4=f"=>\$beta4,"beta6=f"=>\$beta6,"upwind=i"=>\$upwind,"bcApproach=s"=>\$bcApproach,\
            "useKnownFirstStep=i"=>\$useKnownFirstStep,"meApproach=s"=>\$meApproach,"implicitUpwind=i"=>\$implicitUpwind,\
            "bc1=s"=>\$bc1,"bc2=s"=>\$bc2,"bc3=s"=>\$bc3,"bc4=s"=>\$bc4,"bc5=s"=>\$bc5,"bc6=s"=>\$bc6,"orderOfExtrapolation=i"=>\$orderOfExtrapolation,\
            "solveri=s"=>\$solveri,"rtoli=f"=>\$rtoli,"atoli=f"=>\$atoli,"maxiti=i"=>\$maxiti,"debugmg=i"=>\$debugmg,"debugOges=i"=>\$debugOges,\
            "takeImplicitFirstStep=i"=>\$takeImplicitFirstStep,"damp=f{1,}"=>\@damp,"betaw=f{1,}"=>\@betaw,"chooseTimeStepFromExplicitGrids=i"=>\$chooseTimeStepFromExplicitGrids,\
            "alphaP=f"=>\$alphaP,"a0=f{1,}"=>\@a0,"a1=f{1,}"=>\@a1,"b0=f{1,}"=>\@b0,"b1=f{1,}"=>\@b1,"npv=i"=>\$npv,\
            "alphaPd2=f"=>\$alphaPd2,"a0d2=f{1,}"=>\@a0d2,"a1d2=f{1,}"=>\@a1d2,"b0d2=f{1,}"=>\@b0d2,"b1d2=f{1,}"=>\@b1d2,"npvd2=i"=>\$npvd2,\
            "rho=f{1,}"=>\@rho,"kappa=f{1,}"=>\@kappa,\
            "go=s"=>\$go );
if( $dm eq "none" ){ $dm="no dispersion"; }
if( $dm eq "gdm"  ){ $dm="GDM"; }
#
if( $tz eq "trig" ){ $tz="trigonometric"; }
if( $tz eq "poly" ){ $tz="polynomial"; }
if( $fy eq -1 ){ $fy=$fx; }
if( $fz eq -1 ){ $fz=$fx; }
if( $ft eq -1 ){ $ft=$fx; }
# Give defaults here for array arguments: 
if( $a0[0] eq "" ){ @a0=(1,0,0,0); }
if( $a1[0] eq "" ){ @a1=(0,0,0,0); }
if( $b0[0] eq "" ){ @b0=(0,0,0,0); }
if( $b1[0] eq "" ){ @b1=(0,0,0,0); }
#
if( $a0d2[0] eq "" ){ @a0d2=(1,0,0,0); }
if( $a1d2[0] eq "" ){ @a1d2=(0,0,0,0); }
if( $b0d2[0] eq "" ){ @b0d2=(0,0,0,0); }
if( $b1d2[0] eq "" ){ @b1d2=(0,0,0,0); }
# printf(" a0[0]=%f, a0[1]=%f\n",$a0[0],$a0[1]);
# printf(" b1[0]=%f, b1[1]=%f\n",$b1[0],$b1[1]);
# 
# time-stepping: (explicit or implicit)
$ts
#
choose time step from explicit grids $chooseTimeStepFromExplicitGrids
#
# For multi-domain problems: 
# For multi-domain problems: 
$cmd="#";
for( $d=0; $d<$numDomains; $d++ ){ $cmd .= "\n rho, kappa: $d $rho[$d] $kappa[$d] (domain, rho,kappa)"; }
$cmd
# rho, kappa: 0 $rho[0] $kappa[0] (domain, rho,kappa)
# rho, kappa: 1 $rho[1] $kappa[1] (domain, rho,kappa) 
# 
$dm
#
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
# Two domains named "leftDomain" and "rightDomain"
if( $dm eq "GDM" && $numDomains eq "2" ){ $cmd="GDM domain name: leftDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npv\n $gdmCoeffLeft  GDM domain name: rightDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npvd2\n $gdmCoeffRight";  }
# if( $dm eq "GDM" && $numDomains eq "2" ){ $cmd="GDM domain name: leftDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npv\n GDM coeff: 0 $a0[0] $a1[0] $b0[0] $b1[0] (eqn, a0,a1,b0,b1)\n GDM domain name: rightDomain\n GDM alphaP: 1\nnumber of polarization vectors: $npvd2\n GDM coeff: 0 $a0d2[0] $a1d2[0] $b0d2[0] $b1d2[0] (eqn, a0,a1,b0,b1)\n";  }
$cmd 
#
#
# Dispersion Options...
# GDM domain name: leftDomain
#
cfl $cfl 
tPlot $tp 
tFinal $tf
dtMax $dtMax
# damping and linear term (one value per domain, a single value is used for all domains)  *new* Dec 9, 2026
if( $damp[0] eq "" ){ $damp[0]=0.; }
damp $damp[0]
interface conditions option $interfaceOption
interface iterations $interfaceIterations
$cmd="#";
if( $#damp>0 || $#betaw>=0 ){ for( $d=0; $d<$numDomains; $d++ ){ $dd = $d<=$#damp ? $damp[$d] : $damp[0]; $bw = $d<=$#betaw ? $betaw[$d] : ($#betaw>=0 ? $betaw[0] : 0.); $cmd .= "\n damp, betaw: $d $dd $bw (domain, damp,betaw)"; } }
$cmd
numUpwindCorrections $nuc
#
$cmd="#";
if( $bcApproach eq "oneSided" ){ $cmd="useOneSidedBCs"; }
if( $bcApproach eq "cbc"      ){ $cmd="useCompatibilityBCs"; }
if( $bcApproach eq "lcbc"     ){ $cmd="useLocalCompatibilityBCs"; }
$cmd
#
$cmd="#";
if( $meApproach eq "std" ){ $cmd="standard modified equation"; }
if( $meApproach eq "ha" ){ $cmd="hierarchical modified equation"; }
if( $meApproach eq "stencil" ){ $cmd="stencil modified equation"; }
# printf("meApproach=$meApproach\n");
# printf("cmd=$cmd\n");
# pause
$cmd
#
#  Set options for implicit time-stepping: 
if( $ts eq "implicit" ){ $cmd="include $ENV{CGWAVE}/runs/include/implicitOptions.h"; }else{ $cmd="#"; }
$cmd
take implicit first step $takeImplicitFirstStep
#
debug $debug 
if( $orderInTime > 0 ){ $cmd="orderInTime $orderInTime"; }else{ $cmd="#"; }
$cmd
#
if( $bc eq "d" ){ $cmd="bc=dirichlet"; }elsif( $bc eq "n" ){ $cmd="bc=neumann"; }elsif( $bc eq "e" ){ $cmd="bc=exact"; }elsif( $bc eq "a" ){ $cmd="bc=absorbing"; }else{ $cmd="bc=dirichlet"; }
$cmd
$cmd="#"; 
if( $bc1 ne "" ){ $cmd .="\n bcNumber1=$bc1"; }
if( $bc2 ne "" ){ $cmd .="\n bcNumber2=$bc2"; }
if( $bc3 ne "" ){ $cmd .="\n bcNumber3=$bc3"; }
if( $bc4 ne "" ){ $cmd .="\n bcNumber4=$bc4"; }
if( $bc5 ne "" ){ $cmd .="\n bcNumber5=$bc5"; }
if( $bc6 ne "" ){ $cmd .="\n bcNumber6=$bc6"; }
$cmd
order of extrapolation $orderOfExtrapolation
#
turn on forcing 1
twilightZoneForcing
$tz 
#
use known for first step $useKnownFirstStep
#
degreeInSpace $degreeInSpace
degreeInTime $degreeInTime
#
trig frequencies $fx $fy $fz $ft 
#
#Gaussian params $beta $x0 $y0 0 (beta,x0,y0,z0)
# omega $omega
# omegaSOR $omegaSOR
# if( $ad4>0. ){ $upwind=1; }# for backward compatibility
upwind dissipation $upwind
implicit upwind $implicitUpwind
# artificial dissipation $ad4
# tol $tol 
# number of periods $numPeriods
exit
#
solve
contour
exit
if( $go eq "go" ){ $cmd="exit"; }else{ $cmd="#"; }
$cmd




