# 
# plotStuff plotMultiFreqSolution.cmd -show=tipGridSmallG32O4F80F90.show -name=tipGridSmallG32O4F80F90 -solution=1 -comp=absv -nf=2 
#
$show="gaussianSquare.show"; $solution="-1"; $name="plot"; $field="Ey"; $emin=0; $emax=-1; $clines=0; $comp="v"; $nf=1; 
$res=1024; # hardcopy resolution
$tSave=1; $numPerTime=2; $numToSave=5; # save solution at these time intervals
# get command line arguments
GetOptions( "show=s"=>\$show, "name=s"=>\$name, "solution=i"=>\$solution,"tSave=f"=>\$tSave, "comp=s"=>\$comp,\
      "numPerTime=i"=>\$numPerTime, "numToSave=i"=>\$numToSave,"numFreq=i"=>\$numFreq,"clines=i"=>\$clines,"nf=i"=>\$nf,\
      "field=s"=>\$field,"emin=f"=>\$emin,"emax=f"=>\$emax,"numFreq=i"=>\$numFreq,"res=i"=>\$res );
#
$show
if( $name eq "plot" ){ $name=$show; }
#
if( $comp eq "absv" ){ $cmd="derived types\n absoluteValue\n all\n exit"; }else{ $cmd="#" }
$cmd
#
contour
  #plot:v0
  $compi = $comp . "0"; 
  plot:$compi
  if( $clines ==0 ){ $cmd="plot contour lines (toggle)"; }else{ $cmd="#"; }
  $cmd 
  # set view:0 0.0694864 -0.0362538 0 2.34381 1 0 0 0 1 0 0 0 1
  coarsening factor 1 (<0 : adaptive)
  vertical scale factor 0.
  if( $emax > $emin ){ $cmd="min max $emin $emax"; }else{ $cmd="#"; }
  $cmd
exit
solution: $solution
pause
#
DISPLAY AXES:0 0
if( $res ne 1024 ){ $cmd="hardcopy vertical resolution:0 $res\n hardcopy horizontal resolution:0 $res\n line width scale factor:0 3"; }else{ $cmd="#"; }
$cmd 
# DISPLAY LABELS:0 0
# DISPLAY COLOUR BAR:0 0
# 
$cmd="#"; 
for( $i=0; $i<$nf; $i++ ){ $cmd .= "\n plot:$comp$i\n \$plotName = $name . \"$comp$i.ps\"; \n hardcopy file name:0 \$plotName\n hardcopy save:0"; }
$cmd
exit
