% File created by CgWaveHoltz Fri Jul 23 06:09:39 2021
% Residuals versus iteration.
% User defined forcing:
 userDefinedForcingOption='gaussianSources';
solverName='gmres';
gridName='/home/henshw/grids/square128.order4.ng3.hdf';
omega=1.50000000000000e+01;
c=1.00000000000000e+00;
convergenceRate=  4.9221e-01;
convergenceRatePerPeriod=  4.9221e-01;
adjustOmega=1; % (1= adjust omega to account for discrete symbol of D+t D-t).
numPeriods=1; % (integrate over this many periods per Wave-Holtz iteration.
orderOfAccuracy=4;
tol=  1.0000e-10;
% itv = iteration number
itv=[0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 ];
res=[ ...
 8.8850104633e-02  2.0906158247e-02  1.0725890251e-02  7.9831329489e-03  5.4614499449e-03  3.6535416860e-03  2.9412104078e-03  2.6805353715e-03  1.9126564839e-03  1.2135684478e-03 ...
 6.3760039305e-04  4.7526985452e-04  3.1599460774e-04  2.6373812654e-04  2.2447982419e-04  1.8715829574e-04  1.6918101102e-04  1.4045197482e-04  1.0369880039e-04  6.9193853075e-05 ...
 5.8543059980e-05  5.2841126119e-05  3.8373967569e-05  3.2166291281e-05  2.8684044019e-05  9.0681959779e-06  7.5483459316e-07  7.5765559784e-08  4.1256203322e-09  3.4839137030e-10 ...
 2.5421921692e-11 ];
