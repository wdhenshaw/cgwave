* sheared two-domain grid, interface x=0
$shear=.5; $factor=1; $name="shear.hdf"; $order=4;
GetOptions( "shear=f"=>\$shear,"factor=i"=>\$factor,"name=s"=>\$name );
$n=10*$factor+1; $m=-$shear; $p=$shear; $m1=1-$shear; $p1=1+$shear;
create mappings
  line (2D)
    set end points
      -1. -1. $m $m1
    mappingName
      c0
  exit
  line (2D)
    set end points
      0. 0. 0. 1.
    mappingName
      c1
  exit
  line (2D)
    set end points
      1. 1. $p $p1
    mappingName
      c2
  exit
  tfi
    choose left curve   (r_1=0)
      c0
    choose right curve  (r_1=1)
      c1
    lines
      $n $n
    boundary conditions
      1 100 3 4
    share
      0 100 0 0
    mappingName
      leftSquare
  exit
  tfi
    choose left curve   (r_1=0)
      c1
    choose right curve  (r_1=1)
      c2
    lines
      $n $n
    boundary conditions
      100 6 7 8
    share
      100 0 0 0
    mappingName
      rightSquare
  exit
exit
generate an overlapping grid
  leftSquare
  rightSquare
  done
  change parameters
    specify a domain
      leftDomain
      leftSquare
      done
    specify a domain
      rightDomain
      rightSquare
      done
    ghost points
      all
      3 3 3 3
    order of accuracy
      fourth order
  exit
  compute overlap
exit
save an overlapping grid
  $name
  shear
exit
