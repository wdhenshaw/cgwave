  ! define BC parameters for fortran routines
  ! Boundary conditions: These must mauch the values in CgWave.h
  ! periodic       =-1,
  ! interpolation  = 0,
  ! dirichlet      = 1,
  ! neumann        = 2,
  ! evenSymmetry   = 3,
  ! radiation      = 4   
  ! exactBC        = 5 
  ! abcEM2         = 6,  // absorbing BC, Engquist-Majda order 2  
  ! characteristic = 7,  // characteristic BC
  ! absorbing      = 8,   // for SuperGrid  
  ! interfaceBC    = 9
  integer dirichlet,neumann,evenSymmetry,radiation,exactBC,abcEM2,characteristic,absorbing,interfaceBC
  parameter( dirichlet=1, neumann=2, evenSymmetry=3, radiation=4, exactBC=5, abcEM2=6, characteristic=7, absorbing=8, interfaceBC=9  )
