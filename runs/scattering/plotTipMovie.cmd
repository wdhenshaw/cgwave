# 
#
# plotStuff plotTipMovie.cmd -show=tipGridG64O5SPIEk20.show -vmin=0 -vmax=1
#
$show="gaussianSquare.show"; $solution="-1"; $name="plot"; $field="absu"; $vmin=0; $vmax=-1; $clines=0; $movie=0; $movieName="movie";
$start=1; $stride=5; $last=5; # save solution at these time intervals
$view=0; $plotBoundary=1; 
# get command line arguments
GetOptions( "show=s"=>\$show, "name=s"=>\$name, "solution=i"=>\$solution,"tSave=f"=>\$tSave, "clines=i"=>\$clines,\
      "start=i"=>\$start,"last=i"=>\$last,"stride=i"=>\$stride,"vmin=f"=>\$vmin,"vmax=f"=>\$vmax,"movie=i"=>\$movie,\
       "movieName=s"=>\$movieName,"view=i"=>\$view,"plotBoundary=i"=>\$plotBoundary, "field=s"=>\$field );
#
$show
#
#
derived types
absoluteValue
u  (off)
done
exit
plot:$field
contour
  if( $clines eq "0" ){ $cmd="plot contour lines (toggle)"; }else{ $cmd="#"; }
  $cmd
  # set view:0 0.0694864 -0.0362538 0 2.34381 1 0 0 0 1 0 0 0 1
  coarsening factor 1 (<0 : adaptive)
  vertical scale factor 0.
  if( $vmax > $vmin ){ $cmd="min max $vmin $vmax"; }else{ $cmd="#"; }
  $cmd
  if( $plotBoundary eq "0" ){ $cmd="plot boundaries (toggle)"; }else{ $cmd="#"; }
  $cmd 
exit
#
DISPLAY AXES:0 0
DISPLAY COLOUR BAR:0 0
DISPLAY LABELS:0 0
set view:0 -0.0684189 0.00779002 0 2.29294 1 0 0 0 1 0 0 0 1
#
movie file name: knifeEdge
solution: 100
movie frames: 350
save movie files 1
pause
show movie

# Movie: 
$cmd="#"; 
if( $movie eq "1"){ \
  $cmd =   "bigger:0\n" \
         . "movie file name: $movieName\n" \
         . "solution: 101\n" \
         . "movie frames: 800\n" \
         . "DISPLAY COLOUR BAR:0 0\n" \
         . "save movie files 1\n" \
         . "pause\n" \
         . "show movie\n" \
         . "  "; \
}
$cmd
#
$cmd="#";
if( $view eq "1" ){ $cmd="set view:0 -0.113215 -0.0129243 0 2.39824 1 0 0 0 1 0 0 0 1"; }
$cmd
solution: $solution
#
#
pause
$cmd="#"; 
for( $i=$start; $i<=$last; $i=$i+$stride ){ $cmd .= "\n solution: $i\n \$plotName = \"$name$field$i.ps\"; \n hardcopy file name:0 \$plotName\n hardcopy save:0"; }
$cmd

