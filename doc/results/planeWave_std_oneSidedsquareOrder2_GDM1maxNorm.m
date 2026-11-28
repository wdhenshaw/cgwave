%
% \caption{CgWave, planeWave, max norm, order=$2$, ts=explicit, orderInTime=-1, $t=.5$, cfl=$0.9$, upwind=0, nuc=1, bcScat=5, bc=d, bcApproach=oneSided, meApproach=std, -known=planeWave,   rho=2, kappa=3 , dm=gdm, alphaP=0.1, npv=1, a0=1, a1=.1, b0=1, b1=.1, Sat Nov 21 18:21:33 2026}\label{table:planeWaveOrder2max}
%
hh = [0.25 0.125 0.0625 0.03125 ];
u0 = [9.05e-01 2.62e-01 7.30e-02 1.85e-02 ];
u1 = [6.12e-02 1.47e-02 3.57e-03 8.84e-04 ];
% loglog(hh,u0,'r-+',hh,u1,'g-+');
% legend('u0','u1','Location','NorthWest');
%title('planeWave_std_oneSidedsquareOrder2_GDM1maxNorm');
%ylabel('Errors');
%xlabel('h');
%set(gca,'XLim',[0.03125,0.25]);
