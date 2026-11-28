##### a little script for the scattering problem #####
#
#
#
## setting some variables ##
$ts=implicit;
$implicitUpwind=0;
$rectangular=explicit;
$upwind=1;
$bc="n"; # d for dirichlet or n for Neumann (only on inlcusion boundary)
$k=.5;
$tf=1;
$tp=$tf;
$ra=.005; # radius of inclusion
$amp=1;
$maxTerms=75; # max number of terms in scattering solution
$cfl=.9;
$plotScatteredField=1;
$dtMax=1;
$bcCyl=2; $debug=0; #wdh bc for cylinder 
$go=go;
#
#
#
$solver="yale"; $solveri=$solver; $tol=1.0e-12; $maxiti=2000; $rtoli=$tol; $atoli=$tol; 
#
#
# getting stuff from command line
GetOptions( "cfl=f"=>\$cfl,"amp=f"=>\$amp,"tf=f"=>\$tf,"tp=f"=>\$tp,"bc=s"=>\$bc,"k=f"=>\$k,"ra=f"=>\$ra,\
            "ts=s"=>\$ts,"upwind=i"=>\$upwind,"show=s"=>\$show,"rectangular=s"=>\$rectangular,"maxTerms=i"=>\$maxTerms,\
            "plotScatteredField=i"=>\$plotScatteredField,"implicitUpwind=i"=>\$implicitUpwind,"dtMax=f"=>\$dtMax,\
            "bcCyl=i"=>\$bcCyl,"debug=i"=>\$debug,"go=s"=>\$go );
#
#
## now the cgwave code ##
#implicit
$ts
known solution initial condition
if( $bc eq "d" ){ $bc="dirichlet"; $bcNum=2; }elsif( $bc eq "n" ){ $bc="neumann"; $bcNum=1; }
Boundary Condition Options...
# useCompatibilityBCs
bc=exact
bcNumber$bcCyl=$bc
close Boundary Condition Options
user defined known solution...
cylindrical scattering
$ra $k $amp $maxTerms $bcNum
exit
plot scattered field $plotScatteredField
use known for first step 1
choose implicit dt from cfl 0
upwind dissipation $upwind
#choose grids for implicit
#rectangular=explicit
if( $ts eq "implicit" ){ $cmd="choose grids for implicit\n  rectangular=$rectangular\n done"; }else{ $cmd="#"; }
$cmd
done
if( $ts eq "implicit" ){ $cmd="include $ENV{CGWAVE}/runs/include/implicitOptions.h"; }else{ $cmd="#"; }
$cmd
cfl $cfl
tFinal $tf
tPlot $tp
dtMax $dtMax
debug $debug
implicit upwind $implicitUpwind
exit
#solve
#contour
#  colour line contours (toggle)
#exit
solve
#
contour
  #   plot contour lines (toggle)
exit
#
if( $go eq "go" ){ $cmd="exit"; }else{ $cmd="#"; }
$cmd
