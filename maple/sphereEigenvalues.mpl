#  
# Compute eigenvalues for the wave equation on a sphere
#
# restart: currentdir("/Users/henshaw/Dropbox/research/cgwave/maple"): currentdir("/Users/henshaw/Dropbox/research/cgwave/maple"): read "sphereEigenvalues.mpl";
#
# This version started from from Dropbox/AMP/lslcbc/maple  Sept 1, 2024
#
with(LinearAlgebra):
# with(VectorCalculus):
with(ArrayTools):
with(CodeGeneration):
with(StringTools):

Digits := 30:

# Solution options: solnOpt = 1 -> Sphere with a Dirichlet BC
#                   solnOpt = 2 -> Sphere with a Neumann BC
#
solnOpt := 1:
computeEigenvalues:=1;  # compute and save the eigenvalues to an include file.
saveMacros := 0;        # save the formulae to an include file .

a:=1:  #  radius of the sphere 

n1a:=0: n1b:=4: # check these n's
nm:= n1b-n1a+1: # number of n's to check


nr:=4: # number of roots to find (m)
firstRoot := Vector(nm):

omegaMin:=1: omegaMax:=20: # Look for roots here 


c:=1: 


dirichlet:=1: neumann:=2:
bcName[1]:='D':
# bcName[2]:='N': 
yMin:=-1; yMax:=1: 

# numTemp:=200; # number of temporary variables in the optimized code.
if solnOpt=1 then
  bc1 := dirichlet: firstRoot[1..nm]:=3:  # first root, approx.
  fileName := "sphereEigenvaluesDirichlet"; bcLabel:='D':
  macroName := "sphereEigenvaluesMacro"; myTitle2:="Sphere, Dirichlet BC":
elif solnOpt=2 then
  bc1 := traction:  firstRoot[1..nm]:=3:   # first root, approx.
  fileName := "sphereEigenvaluesNeumann";  bcLabel:='N':
  macroName := "sphereEigenvaluesMacro"; myTitle2:="Sphere, Neumann BC":
else
  exit;
end if;

myTitle := sprintf("Sphere a=%g, bc1=%s",a,bcName[bc1]):


#  ----- Find roots to this equation: -------
q:= BesselJ(n+1/2,omega*a): 

pl := [ Re(subs(n=mm,q)) $mm=n1a..n1b]:
myPlot := plot( pl,omega=omegaMin..omegaMax,y=yMin..yMax , title=myTitle, legend = ["n=0","n=1","n=2","n=3"]);
# plot( [Re(q),Im(q)], omega = kMin..kMax,y=-10..10, legend = ["Re(q)","Im(q)"]);
w:=array(1..nm,1..nr):

numOmega := 101:
dOmega := ( omegaMax-omegaMin )/( numOmega -1 ): 
qi := array(1..numOmega):
# n = Bessel order : Jn, Yn 
for nn from n1a by 1 to n1b do
  m:=1:
  for i from 1 to numOmega do
    omegai := omegaMin + (i-1)*dOmega;
    qi[i] := evalf(subs({n=nn,omega=omegai},q));
    # printf("nn=%d: i=%d, omegai=%7.3f qi=%s\n",nn,i,omegai,convert(qi[i],string));

    # --- check for a change in sign --- 
    if i>1 and Re(qi[i])*Re(qi[i-1]) <= 0 then
      w[nn+1-n1a,m] := fsolve( subs(n=nn,q)=0,omega, (omegai-dOmega)..omegai);
      printf(" Bessel order n=%d, root m=%d is omega_{n,m}=%22.16e\n",nn,m,w[nn+1-n1a,m]);
      m:=m+1;
      if m > nr then
        break;  # we have found nr roots 
      end if;
    end if:
  end do; 
  if m<=nr then
    printf("ERROR: nr=%d roots not found -- you should increase omegaMax\n",nr); 
    error "error";
  end if;
end do:


#if 1=1 then
#
#  myFileName := sprintf("%sRoots.tex", fileName); 
#  file := open(myFileName, WRITE);
#  fprintf(file,"%% --- roots of the frequency equation -----\n");
#  fprintf(file,"%%   File written by diskAnnulusSolution.mw on %s\n",FormatTime());
#  fprintf(file,"%%   Solution is of the form Jn(omega*r) with roots omega_{n,m} \n");
#
#  fprintf(file,"\\begin{table}[h]\\tableFont\n");
#  fprintf(file,"  \\begin{center}\n");
#  fprintf(file,"  \\begin{tabular}{|c|c|c|}\n");
#  fprintf(file,"    \\hline\n");
#  fprintf(file,"    \\multicolumn{3}{|c|}{%s} \\\\ \\hline\n",myTitle2);
#  fprintf(file,"   mode  & $(\\nn,\\mm)$  &  $\\omega_{\\nn,\\mm}$  \\\\    \\hline\n");
#
#  for nn from n1a by 1 to n1b do
#    for m from 1 by 1 to nr do
#      fprintf(file,"  $\\mode%s_{%d,%d}$ & $(%d,%d)$  &  %18.16f \\\\  \\hline\n",bcLabel,nn,m,nn,m,w[nn+1-n1a,m]);
#    end do;
#  end do:
#  # fprintf(file,"    \\hline\n");
#  fprintf(file,"  \\end{tabular}\n");
#  fprintf(file,"  \\end{center}\n");
#  fprintf(file,"  \\caption{Selected eigenvalues for eigenmodes of %s}\n",myTitle);
#  fprintf(file,"  \\label{tab:%s}\n",fileName);
#  fprintf(file,"\\end{table}\n");
#  fclose(file);
#  printf("Wrote file=%s\n", myFileName);
#
#end if;


if 1=1 then

  myFileName := sprintf("%sRoots.h", fileName); 
  file := open(myFileName, WRITE);
  fprintf(file,"// --- roots of the frequency equation -----\n");
  fprintf(file,"//   File written by cgwave/maple/sphereEigenvalues.mw on %s\n",FormatTime());
  fprintf(file,"Real omegaArray[]={\n");
  for nn from n1a by 1 to n1b do
    fprintf(file,"    // n=%d, m=1,2,..,%d\n   ",nn,nr);
    for m from 1 by 1 to nr do
      fprintf(file," %22.16e",w[nn+1-n1a,m]);
      if (nn <> nm ) or ( m <> nr ) then
       fprintf(file,",");
      end if;
    end do;
    fprintf(file,"\n");
  end do:
  fprintf(file,"};\n");
  fprintf(file,"#define omegaRoot(n,m) omegaArray[(m-1)+%d*(n-%d)]\n",nr,n1a);
  fclose(file);
  printf("Wrote file=%s\n", myFileName);

end if:

# # ------------------- OUTPUT SOLUTION TO AN INCLUDE FILE FOR C++ ---------------------
# if saveMacros=1 then
#   if isDisk=1 then
#     # Solve for c1, c2
#     S := solve({f[1]}, {c1}):
#   else
#     # Solve for c1, c2 and c3 in terms of c4
#     S := solve({f[1], f[2], f[3]}, {c1,c2,c3}):
#   end if;
#   assign(S):
# 
#   # ---- To get the real part we expand in powers of I ----
#   expFactor := ( cos(omega*t) - I*sin(omega*t) )*( cos(n*theta) + I*sin(n*theta) ):
#   u1r := u1*expFactor:
#   # u1r := u1*(exp(-I*omega*t)*exp(I*n*theta):
#   u1r := convert(expand(u1r),trig):
#   u1r := coeff(u1r,I, 0):
#   u1r := subs({BesselJ = jn, BesselY = yn}, u1r):
# 
#   u2r := u2*expFactor:
#   u2r := convert(expand(u2r),trig):
#   u2r := coeff(u2r,I, 0):
#   u2r := subs({BesselJ = jn, BesselY = yn}, u2r):
# 
#   pr := p*expFactor:
#   pr := convert(expand(pr),trig):
#   pr := coeff(pr,I, 0):
#   pr := subs({BesselJ = jn, BesselY = yn}, pr):
# 
#   # --- velocities ---
#   v1r := simplify( diff(u1r,t) ):
#   v2r := simplify( diff(u2r,t) ):
# 
#   # --- accelerations ---
#   a1r := simplify( diff(u1r,t$2) ):
#   a2r := simplify( diff(u2r,t$2) ):
# 
# 
#   # u1r := simplify(evalf(Re( u1*exp(-I*omega*t)*exp(I*n*theta)))) assuming t>0, r>0, theta>0, n>0:
# 
#   myCode := C([u1e=u1r,u2e=u2r,pe=pr],optimize,output=string,declare=[r::float,theta::float,omega::float,t::float,n::float,jn::float,yn::float]):
#   myCodeVelocity := C([v1e=v1r,v2e=v2r],optimize,output=string,declare=[r::float,theta::float,omega::float,t::float,n::float,jn::float,yn::float]):
#   myCodeAcceleration := C([a1e=a1r,a2e=a2r],optimize,output=string,declare=[r::float,theta::float,omega::float,t::float,n::float,jn::float,yn::float]):
#   # myCode := C([u1e=u1r,u2e=u2,pe=pr],optimize,output=string,declare=[r::float,theta::float,omega::float,t::float,n::float]):
#   # myCode := C([u1e=u1,u2e=u2,pe=pr,
#   #              v1e=v1r,v2e=v2r,v3e=v3r,
#   #              a1e=a1r,a2e=a2r,a3e=a3r],optimize,output=string,declare=[x::float,y::float,z::float,t::float]):
# 
# 
# 
#   for mfile from 1 to 1 do
#       if mfile = 0 then myFileName := sprintf("%s.m", fileName); cs := "%"; else myFileName := sprintf("%s.h", fileName); cs := "//"; end if;
#       file := open(myFileName, WRITE);
#       fprintf(file, "%s ------------------------------------------------------------------------------------------------ \n", cs);
#       fprintf(file, "%s    %s: Exact solution for incompressible linear elasticity \n", cs, caseName);
#       if solnOpt = 1 then
#           fprintf(file, "%s Solid disk of radius R=%g; r=0 bounded solution; r=R Displacement BC. \n", cs,diskRadius);
#       elif solnOpt = 2 then
#           fprintf(file, "%s Solid disk of radius R=%g; r=0 bounded solution; r=R Traction BC. \n", cs,diskRadius);
#       elif solnOpt = 3 then
#           fprintf(file, "%s Annulus of outer radius rb=%g, inner radius ra = %g; r=ra Displacement BC; r=rb Displacement BC. \n", cs,ra,rb);
#       elif solnOpt = 4 then
#           fprintf(file, "%s Annulus of outer radius rb=%g, inner radius ra = %g; r=ra Traction BC; r=2 Displacement BC. \n", cs,ra,rb);
#       elif solnOpt = 5 then
#           fprintf(file, "%s Annulus of outer radius rb=%g, inner radius ra = %g; r=ra Traction BC; r=2 Traction BC. \n", cs,ra,rb);
#       end if;
#       fprintf(file, "%s File Written by diskAnnulusSolution.mw (maple) on %s \n", cs,FormatTime());
#       fprintf(file, "%s Set c3 to scale disk solution and c4 to scale the annulus solution \n", cs);
#       fprintf(file, "%s Set n and m to choose the solution, Jn(omega*r), omega=omega(n,m) \n", cs);
#       fprintf(file, "%s The eigenvalues are save in a separate include file. \n", cs);
#       fprintf(file, "%s ------------------------------------------------------------------------------------------------ \n", cs);
#       if mfile = 1 then
#           fprintf(file, "Real rho,c,mu,omega; \n");
#       end if;
#       fprintf(file, "rho=%s;\n", convert(rho*1., string));
#       fprintf(file, "mu=%s;\n", convert(mu*1., string));
# 
#       fprintf(file, "omega=omegaRoot(n,m);\n");
# 
#       # Pival := evalf(Pi*1.0);
#       if mfile = 0 then
#         # finish me 
#         #  urText := SubstituteAll(SubstituteAll(convert(ur, string), "BesselJ", "besselj"), "BesselY", "bessely");
#         #  vrText := SubstituteAll(SubstituteAll(convert(vr, string), "BesselJ", "besselj"), "BesselY", "bessely");
#         #  prText := SubstituteAll(SubstituteAll(convert(pr, string), "BesselJ", "besselj"), "BesselY", "bessely");
#       elif mfile = 1 then
#         fprintf(file,"Real t0"):
#         for i from 1 to numTemp do
#           fprintf(file,",t%d",i);
#           if modp(i,50)=49 then
#             fprintf(file,"\n    ");
#           fi
#         end do:
#         fprintf(file,";\n");
# 
#         fprintf(file, "#beginMacro %s(r,theta,t,u1e,u2e,pe)\n", macroName);
#         fprintf(file, "%s",myCode);
#         fprintf(file, "#endMacro\n\n");
# 
#         fprintf(file, "#beginMacro %sVelocity(r,theta,t,v1e,v2e)\n", macroName);
#         fprintf(file, "%s",myCodeVelocity);
#         fprintf(file, "#endMacro\n\n");
# 
#         fprintf(file, "#beginMacro %sAcceleration(r,theta,t,a1e,a2e)\n", macroName);
#         fprintf(file, "%s",myCodeAcceleration);
#         fprintf(file, "#endMacro\n");
# 
#       end if;
#       fclose(file);
#       printf(">> Wrote file=%s\n", myFileName);
#   end do;
# 
# end if: # end if computeEigenvalues=0 # 