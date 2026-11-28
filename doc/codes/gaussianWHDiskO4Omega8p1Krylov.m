% File created by CgWaveHoltz Fri Jul 23 14:19:53 2021
% Residuals versus iteration.
% User defined forcing:
 userDefinedForcingOption='gaussianSources';
solverName='gmres';
gridName='/home/henshw/grids/sice8.order4.ng3.hdf';
omega=8.10000000000000e+00;
c=1.00000000000000e+00;
convergenceRate=  4.8627e-01;
convergenceRatePerPeriod=  4.8627e-01;
adjustOmega=0; % (1= adjust omega to account for discrete symbol of D+t D-t).
numPeriods=1; % (integrate over this many periods per Wave-Holtz iteration.
orderOfAccuracy=4;
tol=  1.0000e-10;
% itv = iteration number
itv=[0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 ];
res=[ ...
 5.6804935406e-02  1.8985121246e-02  1.2207461472e-02  8.2378106475e-03  5.1781159817e-03  4.2957266555e-03  3.2602945635e-03  2.8197762447e-03  2.7055204378e-03  2.4249116080e-03 ...
 1.6994221947e-03  1.3536170044e-03  1.2683297020e-03  1.1265407102e-03  7.5237496809e-04  4.9185492814e-04  3.0642795880e-04  2.3854206400e-04  2.0846173282e-04  9.3613761877e-05 ...
 6.4376874269e-05  3.4962410602e-05  3.3366315878e-05  1.7600627125e-05  2.2626539191e-06  4.9210993868e-07  6.5386233770e-08  3.4578833443e-09  2.6750791100e-10  2.2948547038e-11 ...
];
