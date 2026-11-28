%
% \caption{CgWave, planeWave, max norm, order=$4$, ts=explicit, orderInTime=-1, $t=.5$, cfl=$0.9$, upwind=0, nuc=1, bcScat=5, bc=d, bcApproach=oneSided, meApproach=std, -known=planeWave,   rho=2, kappa=3 , dm=gdm, alphaP=0.1, npv=1, a0=1, a1=.1, b0=1, b1=.1, Sat Nov 21 18:21:36 2026}\label{table:planeWaveOrder4max}
%
hh = [0.25 0.125 0.0625 0.03125 ];
u0 = [2.13e-01 9.12e-03 7.50e-04 5.09e-05 ];
u1 = [2.75e-02 6.35e-04 5.51e-05 3.74e-06 ];
% loglog(hh,u0,'r-+',hh,u1,'g-+');
% legend('u0','u1','Location','NorthWest');
%title('planeWave_std_oneSidedsquareOrder4_GDM1maxNorm');
%ylabel('Errors');
%xlabel('h');
%set(gca,'XLim',[0.03125,0.25]);
