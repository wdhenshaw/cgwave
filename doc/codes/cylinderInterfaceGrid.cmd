* two cylindrical shells, interface at r=.7
$factor=1; $name="cyl.hdf";
GetOptions( "factor=i"=>\$factor,"name=s"=>\$name );
$nt=40*$factor+1; $nz=5*$factor+1; $nr=5*$factor+1;
create mappings
  Cylinder
    mappingName
      innerCyl
    bounds on the radial variable
      .4 .7
    bounds on the axial variable
      0. .5
    boundary conditions
      -1 -1 1 2 3 100
    share
      0 0 0 0 0 100
    lines
      $nt $nz $nr
  exit
  Cylinder
    mappingName
      outerCyl
    bounds on the radial variable
      .7 1.
    bounds on the axial variable
      0. .5
    boundary conditions
      -1 -1 4 5 100 6
    share
      0 0 0 0 100 0
    lines
      $nt $nz $nr
  exit
exit
generate an overlapping grid
  innerCyl
  outerCyl
  done
  change parameters
    specify a domain
      innerDomain
      innerCyl
      done
    specify a domain
      outerDomain
      outerCyl
      done
    ghost points
      all
      3 3 3 3 3 3
    order of accuracy
      fourth order
  exit
  compute overlap
exit
save an overlapping grid
  $name
  cyl
exit
