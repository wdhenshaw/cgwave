
%
% Plot convergence results from the CG WavHoltz code cgwh
% cd ~/Dropbox/AMP/waho/codes
%
% plotConvergence -caseName=square64TwoFreqFixedPoint -plotName=square64TwoFreqFixedPoint -savePlots=0
% plotConvergence -caseName=square64TwoFreqKrylov -plotName=square64TwoFreqKrylov -savePlots=0
% 
% plotConvergence -caseName=square64TwoFreqFixedPointNp4 -plotName=square64TwoFreqFixedPointNp4 -savePlots=1
% plotConvergence -caseName=square64TwoFreqKrylovNp4 -plotName=square64TwoFreqKrylovNp4 -savePlots=1
%
% Three frequencies:
% plotConvergence -caseName=square64Freq3Np4FP -domain=square -savePlots=0
% plotConvergence -caseName=square64Freq3Np4Krylov -domain=square -savePlots=0
%
function plotConvergence(varargin)

  clearvars -except varargin;
  clear global;

  % --- Clear all open figures ----
  clearOpenFigures(1:2);
  % delete annotations: do this once figure is open: 
  % delete(findall(gcf,'type','annotation'));


  caseName            ='square128';
  savePlots           = 0;            % 1 = save plots
  plotName            ='default';     % default is caseName
  figDir              ='fig';       % save figs in this sub folder of waho
  numberOfFrequencies =1; 
  par.domain          = 'square'; 
  plotBoth            = 0 ;  % set to 1 : FP and Krylov on one graph
  par.plotRealBeta    = 0;
  par.useDiscreteBetaFunction =0; % 1=use discrete beta function to compute mult-frequency array "A"
  par.useAdjusted     = -1;  % use adjusted frequencies to compute CR, -1 = use default
  par.lambdaMax       =30;  % for plots of beta, mu

  purple   =[.6 .4 1];
  green   =[.0 1 .5];

  medBlue  =[.3 .3 1];
  lightBlue=[.8 .8 1];

  medRed   =[1 .3 .3 ];
  lightRed =[1 .8 .8 ];


  yMax = 1; 
  yMin = 1e-12; 

  % Set defaults for plotting 
  fontSize=16; lineWidth=2; markerSize=8; 
  set(0,'DefaultLineMarkerSize',markerSize);
  set(0,'DefaultLineLineWidth',lineWidth);
  set(0,'DefaultAxesFontSize',fontSize);
  set(0,'DefaultLegendFontSize',fontSize);
  par.fontSize=fontSize;

  par.markerSize = 6; % marker size for beta plots 


  % --- read command line args ---
  for i = 1 : nargin
    line = varargin{i};
 
    savePlots    = getInt( line,'-savePlots',savePlots );
    plotBoth     = getInt( line,'-plotBoth',plotBoth );

    caseName     = getString( line,'-caseName',caseName );
    plotName     = getString( line,'-plotName',plotName );
    figDir       = getString( line,'-figDir',figDir );
    par.domain   = getString( line,'-domain',par.domain );

    par.useDiscreteBetaFunction= getInt( line,'-useDiscreteBetaFunction',par.useDiscreteBetaFunction );
    par.useAdjusted= getInt( line,'-useAdjusted',par.useAdjusted );

    par.lambdaMax   = getReal( line,'-lambdaMax',par.lambdaMax );
    yMax            = getReal( line,'-yMax',yMax );
    yMin            = getReal( line,'-yMin',yMin );

  end 
  if( strcmp(plotName,'default') )
    plotName=caseName;
  end

  % ---- case files are in the results folder -----

  caseName=sprintf('../results/%s',caseName);
  fprintf('caseName=[%s]\n',caseName);

  fixedPoint=1; krylov=2; 
  method=fixedPoint;
  if( strcmp(caseName,'square128') )
    % results are here
    square128FixedPoint
  elseif( strcmp(caseName,'square64') )
    % results are here
    square64FixedPoint
  elseif( strcmp(caseName,'square256') )
    % results are here
    square256FixedPoint 
  elseif( strcmp(caseName,'square64TwoFreqFixedPoint') )    
    square64TwoFreqFixedPoint 
    % frequencyArray(1)=5.0987;   
    % frequencyArray(2)=11.485; 
  elseif( strcmp(caseName,'square64TwoFreqKrylov') )    
    square64TwoFreqKrylov
    method=krylov; 

  elseif( strcmp(caseName,'square64TwoFreqFixedPointNp4') )    
    square64TwoFreqFixedPointNp4

  elseif( strcmp(caseName,'square64TwoFreqKrylovNp4') )    
    square64TwoFreqKrylovNp4
    method=krylov; 

  elseif( plotBoth )
    % plot FP and Krylov on one graph

    if( plotBoth==2 )
      % Augmented Gmres
      run(sprintf("%sAGmres",caseName));
      itv3 = itv;
      res3 = res; 
    end      

    run(sprintf("%sKrylov",caseName));
    % eval(sprintf("%sKrylov",caseName));
    itv2 = itv;
    res2 = res; 

    run(sprintf("%sFP",caseName));
    % eval(sprintf("%sFP",caseName));

  elseif( 1==1 )
    % Generic case -- caseName = matlab file
    run(caseName)  
    % eval(caseName)  
    if( contains(caseName,'Krylov') )  
      method=krylov;
    end
  else
    fprintf('ERROR: unknown caseName=[%s]\n',caseName);
    exit; 
  end
  par.Np=numPeriods;
  par.dt=dt; 

  par.frequencyArray = frequencyArray; % unadjusted

  if par.useAdjusted<0 
    if( strcmp(timeSteppingMethod,'implicit') )
      fprintf('timeStepping is implicit: set useAdjusted=1\n');
      par.useAdjusted=1;
    else
      par.useAdjusted=0; 
    end
  end

  numLambda=-1; 
  if( exist('deflateWaveHoltz','var') )
    par.deflateWaveHoltz = deflateWaveHoltz;
    par.numToDeflate = numToDeflate;
    if deflateWaveHoltz==1 
      numLambda = size(lambdav,2);
      fprintf('deflateWaveHoltz=%d, numToDeflate=%d, numLambda=%d\n',deflateWaveHoltz,numToDeflate,numLambda);

      par.eigsToDeflate = eigsToDeflate;
    end 

    % pause
  end

  
  if( exist('computeEigenmodes','var') )
    par.computeEigenmodes=computeEigenmodes;
  else
    par.computeEigenmodes=0;
  end 
  if par.computeEigenmodes 
    % we are computing eigenvalues/eigenvectors 
    % par.deflateWaveHoltz=0;
    % par.numToDeflate=1;
    numLambda = size(lambdav,2);
    lambda = eigenValues(1); 
    [minVal,eigIndex] = min( abs(lambdav-lambda) ); % find closest eigenvalue
    fprintf('lambda=%12.4e, eigIndex=%d, lambdav(eigIndex)=%12.4e (multiplicity=%d)\n',lambda,eigIndex,lambdav(eigIndex),eigMultiplicity(eigIndex));
    par.numEigsToIgnore = eigMultiplicity(eigIndex);
    if( eigMultiplicity(eigIndex)>2 )
      fprintf("ERROR:  eigMultiplicity(eigIndex)>2");
      error("stop here");
    end
    if( eigMultiplicity(eigIndex)==1)
      par.eigsToIgnore = [eigIndex];
    elseif( eigMultiplicity(eigIndex)==2 )
      if( abs(lambdav(eigIndex+1)-lambda) < abs(lambdav(eigIndex-1)-lambda) )
         par.eigsToIgnore = [eigIndex,eigIndex+1]; 
      else
         par.eigsToIgnore = [eigIndex-1,eigIndex];
      end
    end
 
    % par.eigsToDeflate = [eigIndex-1];  % base zero
    % rtol = 1.e-3; 
    % if( abs(lambdav(eigIndex+1)-lambda) < lambda*rtol )
    %   fprintf('lambda=%12.4e, eigIndex=%d, lambdav(eigIndex)=%12.4e\n',lambda,eigIndex+1,lambdav(eigIndex+1));
    %   par.numToDeflate=2;
    %   par.eigsToDeflate = [eigIndex-1,eigIndex];
    % elseif( eigIndex>1 && abs(lambdav(eigIndex-1)-lambda) < lambda*rtol )
    %   par.numToDeflate=2;
    %   par.eigsToDeflate = [eigIndex,eigIndex+1]; 
    % end
  end

 % General form of 
  %       beta(lambda; omega,T) = (2/T) int0^T (cos(omega*t)-.25)*cos(lambda*t) dt 
  % No assumptions on omega or T (i.e. we do NOT assume that T=2*pi/omega))
  betaGeneral = @(lambda,omega,T) ( mySinc((omega-lambda)*T)  + mySinc((omega+lambda)*T)- .5*mySinc(lambda*T) );
% sigma
% pause;
% sigma(:,1)'
% pause

 
  if( numberOfFrequencies>=1 )
 
    frequencyArraySave = frequencyArray;
    periodArraySave    = periodArray;

    for( freq=1:numberOfFrequencies )
      truePeriod = (2*pi)/frequencyArray(freq);
      numPerEst = periodArray(freq)/truePeriod; % estimated number of periods
      fprintf('freq=%d: omega=%9.3f (adjusted=%9.3f), Tbar=%9.3f, Np=%4.2f\n',...
              freq,frequencyArray(freq),frequencyArrayAdjusted(freq),periodArray(freq),numPerEst);
 
      % --- Use adjusted frequencies when computing mu below: --- DOES THIS WORK ??
      if par.useAdjusted 
        frequencyArray(freq) = frequencyArrayAdjusted(freq);
        periodArray(freq)    = periodArrayAdjusted(freq);      % *new* Feb 3, 2023
        % periodArray(freq)    = numPerEst * (2*pi)/frequencyArray(freq);
      end

    end

    % compute the number of time steps 
    % Nt = (size(sigma,1)-1)/Np; 
    Nt = (size(sigma,1)-1); 
    
    Tmax = periodArray(1); 
    tv = linspace(0,Tmax,Nt+1)'; % times 
    dt2 = Tmax/Nt; 
    fprintf('>>>> Nt=%d, dt=%12.5e, Tmax/Nt=%12.5e, erri-in-dt=%9.3e\n',Nt,dt,dt2,abs(dt-dt2));


    if par.useDiscreteBetaFunction 
      Ainv = getMultiFrequencyWaveHoltzMatrixDiscreteBeta( numberOfFrequencies,frequencyArray,periodArray, sigma,tv  );
    else
      Ainv = getMultiFrequencyWaveHoltzMatrix( numberOfFrequencies,frequencyArray,periodArray );
    end 
    % Spatial EigenValues are lam^2 = c^2*(n*pi)^2 in 1D *check me*
    Nx = 64;     % fix me 
    Ny = Nx; 
    dx = 1/Nx;  
    dy = 1/Ny;


  if( numLambda>0 )
    % ---- Eigenvalues are provided in the input file ----
    lamv = lambdav;

  elseif( strcmp(par.domain,'square') || strcmp(par.domain,'box') )
    % get eigenvalues for a square or box domain
    % if( nd==3 ) domain='box'; end 
    if( strcmp(par.domain,'box') ) nd=3; else nd=2; end 

    boxDims(1)=1.; boxDims(2)=1; boxDims(3)=1; 
    % nd=2; % FIX ME 

    % Eigenvalues for a square domain: *check me*
    % Dirichlet: 
    %  lambda^2 = c^2*( (mx*pi)^2 + (my*pi)^2 )  
    nx=32; ny=32; nz=32; 
    nfx=nx/2; nfy=ny/2;  % num frequencies
    mza=1; mzb=nz/2;  
    if( nd==2 ) nfz=1; mza=0; mzb=0; else nfz=nz/2; end 

    numLambda = nfx*nfy; 
    lambdav = zeros( numLambda,1 );
 
    k=1; 
    for mx=1:nfx
      for my=1:nfy
        for mz=mza:mzb

          lambdav(k) = c*sqrt( ((mx)*pi/boxDims(1) )^2 + ((my)*pi/boxDims(2))^2 + ((mz)*pi/boxDims(3))^2 ); k=k+1; 
        end
      end
    end
    
    lamv = sort(lambdav);

    elseif( strcmp(par.domain,'annulus') )
      % ----- Annulus ----
      annulusEigenvaluesDirichlet;
      lamv = sort(lambdav);

    elseif( strcmp(par.domain,'disk') )
      % ----- disk ----
      diskEigenvaluesDirichlet;
      lamv = sort(lambdav);

    elseif( strcmp(par.domain,'sphere') )
      % ----- sphere ----
      % file from AMP/waho/maple/sphereEigenvalues.mw
      sphereEigenvaluesDirichlet;
      sphereRad=1; 
      lamv = sphereEigs/sphereRad;  % already sorted

    elseif( strcmp(par.domain,'pipe') )
      % ----- PIPE ----
      % file from AMP/waho/maple/cylinderEigenvalues.mw
      cylinderEigenvaluesDirichletPeriodic;   % periodic in z
      lamv = cylEigs; % already sorted

    elseif( strcmp(par.domain,'shapes') )
      % ----- THREE SHAPES ----
      % file created by research/eigs/genEigs
      shapesG4O4eigs; % already sorted
      lamv = lambdav;
      lamv = lamv.^(1/2); % take sqrt root 

    elseif( strcmp(par.domain,'multiObjects') )
      % ----- 12 objects ----
      % file created by research/eigs/genEigs
      multiObjectsG2O2eigs; % already sorted
      lamv = lambdav;
      lamv = lamv.^(1/2); % take sqrt root 

    elseif( strcmp(par.domain,'none') )
      % ----- no domain : do not plot eigenvalues ----
      lamv = [-1];


    else
      fprintf('ERROR: unknown domain=[%s]\n',par.domain);
      error('error');
    end


    par.savePlots=savePlots; 
    par.plotName = sprintf('../%s/%s',figDir,plotName);

    if par.useDiscreteBetaFunction 
      rate = getMultiFrequencyConvergenceRateDiscreteBeta( numberOfFrequencies,frequencyArray,periodArray, lamv,Ainv,par, sigma,tv  );
    else
      rate = getMultiFrequencyConvergenceRate( numberOfFrequencies,frequencyArray,periodArray, lamv,Ainv,par );
    end
    fprintf('Theoretical convergence rate = %6.3f\n',rate);

    %  pause;
  end

 if par.useDiscreteBetaFunction==1 
    % ISSUE: when Np>1 sigma holds quad weights for Np periods 

    freq=1;
    % freq= min(3,numberOfFrequencies);
    % % Nt = (size(sigma,1)-1)/Np; 
    % Nt = (size(sigma,1)-1); 
    
    % Tmax = periodArray(freq); 
    % tv = linspace(0,Tmax,Nt+1)'; % times 

    fprintf('TESTING : useDiscreteBetaFunction: freq=%d, dt=%9.3e, Nt=%d, Tmax=%6.3f\n',freq,dt,Nt,Tmax);

    % for testing plot the discrete beta function

    % f = betaDiscrete( lambda,omega,T, tv,sigma )
    numLam=1001; lamMax=20; 
    lambdav = linspace(0,lamMax,numLam)';
    betad = zeros(numLam,1);
    betac = zeros(numLam,1);
    for i=1:numLam
      betad(i)= betaDiscrete( lambdav(i),frequencyArray(freq),periodArray(freq), tv,sigma );
      betac(i)= betaGeneral( lambdav(i),frequencyArray(freq),periodArray(freq) );
    end
    figure(7)
    plot(lambdav,betad,'b-', lambdav,betac,'r-') ;
    title(sprintf('Discrete beta, freq=%d',freq));
    legend('\beta_d','\beta');
    xlabel('\lambda'); grid on;


    % f = betaDiscrete( lambda,frequencyArray,periodArray, tv,sigma )

    pause;
  end
 

  % remove the path from the grid name:
  %   gridName='/Users/henshaw/grids/square128.order2.hdf';
  gridNameAndPath = regexp(gridName,filesep,'split');
  myGridName = gridNameAndPath(length(gridNameAndPath)); 
  fprintf('grid=%s\n',string(myGridName));

  num = length(itv);
  figure(1);

  if( plotBoth==2 )
    semilogy( itv,res,'b-o', itv2,res2,'r-s'); hold on;
    semilogy( itv3,res3,'-d', 'color', purple );
  elseif( plotBoth )
    semilogy( itv,res,'b-o', itv2,res2,'r-s' );
  else
    semilogy( itv,res,'b-o');
  end

  if strcmp(timeSteppingMethod,'implicit')
    tsLabel = sprintf('implicit[%d]',minStepsPerPeriod);
  else
    tsLabel = timeSteppingMethod;
  end
  grid on; xlabel('iteration');  ylabel('$\| \mathbf{r}_h \|_{2h}$','Interpreter','latex','fontsize',22); 
  if( par.computeEigenmodes )
    if strcmp(timeSteppingMethod,'implicit')
      tsLabel = sprintf('I[%d]',minStepsPerPeriod);
    else
      tsLabel = 'E';
    end
    title(sprintf('EigenWave: \\lambda=%.3g (\\omega=%.3g), N_p=%d, O%d, TS=%s',eigenValues(1),frequencyArray(1),numPeriods,orderOfAccuracy,tsLabel));
  elseif( numberOfFrequencies==1 )
    title(sprintf('WaveHoltz: \\omega=%g, N_p=%d, order=%d, TS=%s',omega,numPeriods,orderOfAccuracy,tsLabel));
  elseif( 1==0 && numberOfFrequencies==2 )
     title(sprintf('SS-WaveHoltz: SSHMS: \\omega_1=%.5g \\omega_2=%.5g, N_p=%d, order=%d, TS=%s',frequencyArray(1),frequencyArray(2),numPeriods),orderOfAccuracy,timeSteppingMethod);
  
  elseif( 1==0 && numberOfFrequencies==3 )
     title(sprintf('CgWH: SSHMS: N_f=%d \\omega_1=%.5g \\omega_2=%.5g \\omega_3=%.5g, N_p=%d',...
          numberOfFrequencies,frequencyArray(1),frequencyArray(2),frequencyArray(3),numPeriods));
  else
    title(sprintf('SS-WaveHoltz: N_f=%d, N_p=%d, order=%d, TS=%s',...
      numberOfFrequencies,numPeriods,orderOfAccuracy,tsLabel));
  end

  legendCount=1; 
  cr = (res(num)/res(1))^(1/itv(num));
  ECR = cr^(1/numPeriods); 
  if( method==fixedPoint )
    legendNames{legendCount}=sprintf('FixPnt : CR=%4.2f',cr);
  else
    legendNames{legendCount}=sprintf('Krylov : CR=%4.2f',cr);
  end
  if( 1==1 || numPeriods>1 )
    legendNames{legendCount}=sprintf('%s, ECR=%4.2f',legendNames{legendCount},ECR);
  end
  legendCount=legendCount+1; 
  fprintf('Average convergence rate CR=%5.3f, ECR=%5.3f (theory=%5.3f)\n',cr,ECR,rate);
  if( plotBoth )
    num2 = length(itv2);

    cr = (res2(num2)/res2(1))^(1/itv2(num2));
    ECR = cr^(1/numPeriods); 
    legendNames{legendCount}=sprintf('Krylov : CR=%4.2f',cr);
    if( 1==1 || numPeriods>1 )
      legendNames{legendCount}=sprintf('%s, ECR=%4.2f',legendNames{legendCount},ECR);
    end
    legendCount=legendCount+1; 
    fprintf('Krylov: Average convergence rate CR=%5.3f, ECR=%5.3f\n',cr,ECR);

    if( plotBoth==2 )
      num3 = length(itv3);

      cr = (res3(num3)/res3(1))^(1/itv3(num3));
      ECR = cr^(1/numPeriods); 
      legendNames{legendCount}=sprintf('AGmres : CR=%4.2f',cr);
      if( 1==1 || numPeriods>1 )
        legendNames{legendCount}=sprintf('%s, ECR=%4.2f',legendNames{legendCount},ECR);
      end
      legendCount=legendCount+1; 
      fprintf('AGmres: Average convergence rate CR=%5.3f, ECR=%5.3f\n',cr,ECR);      

    end
  end


  if par.computeEigenmodes
    hold on;
    % plot errors in Rayleigh-Ritz and Rayleigh-Quotient iteration values

    if exist('errEigenvalue','var' )
      numRQ = length(errEigenvalue);
      x = 1:numRQ;
      % relErr = abs( (eigsRayleighQuotient-eigenValues(1))/eigenValues(1) );
      yMax=max(yMax,max(errEigenvalue));
      yMin=min(yMin,min(errEigenvalue));
      semilogy( x,errEigenvalue,'-x' ); 
      legendNames{legendCount} = 'rel-err \lambda (RQ)'; legendCount=legendCount+1;
    end

    numRR = length(eigsRayleighRitz);
    if exist('errEigenvalueRR','var' )
      % numRR = length(errEigenvectorRR);
      x = iterationStartRR + (1:numRR);
      % relErr = abs( (eigsRayleighQuotient-eigenValues(1))/eigenValues(1) );
      yMax=max(yMax,max(errEigenvalueRR(1:numRR)));
      yMin=min(yMin,min(errEigenvalueRR(1:numRR)));
      semilogy( x,errEigenvalueRR(1:numRR),'-p' ); 
      legendNames{legendCount} = 'rel-err \lambda (Ritz)'; legendCount=legendCount+1;
    end    
    % relErr = abs( (eigsRayleighRitz-eigenValues(1))/eigenValues(1) );
    % yMax=max(yMax,max(relErr)); 
    % yMin=min(yMin,min(relErr));
    % numRR = length(eigsRayleighRitz);
    % % iterationStartRR=5; % ************************ FIX ME **********
    % x = iterationStartRR + (1:numRR);
    % semilogy( x,relErr,'-s' );
    % legendNames{legendCount} = 'rel-err \lambda (Ritz)'; legendCount=legendCount+1; 

    if exist('errEigenvector','var' )
      numRQ = length(errEigenvector);
      x = 1:numRQ;
      % relErr = abs( (eigsRayleighQuotient-eigenValues(1))/eigenValues(1) );
      yMax=max(yMax,max(errEigenvector));
      yMin=min(yMin,min(errEigenvector));
      semilogy( x,errEigenvector,'-d' ); 
      legendNames{legendCount} = 'rel-err \phi'; legendCount=legendCount+1;
    end 

    if exist('errEigenvectorRR','var' )
      % numRR = length(errEigenvectorRR);
      x = iterationStartRR + (1:numRR);
      % relErr = abs( (eigsRayleighQuotient-eigenValues(1))/eigenValues(1) );
      yMax=max(yMax,max(errEigenvectorRR(1:numRR)));
      yMin=min(yMin,min(errEigenvectorRR(1:numRR)));
      semilogy( x,errEigenvectorRR(1:numRR),'-p' ); 
      legendNames{legendCount} = 'rel-err \phi (Ritz)'; legendCount=legendCount+1;
    end     

  end
  if( numberOfFrequencies >= 1 && rate>0 )
    hold on
    scale = 1.1 * sum(res(2:num))/num; 
    % scale = res(2); 
    x = [1; num];
    y = [1; rate^(num-1)]*scale;
    semilogy( x,y,'k--'); 
    % legendNames{legendCount} = sprintf('Theory: \\rho(M)=%.3g',rate); 
    legendNames{legendCount} = sprintf('Theory: ACR=%.3g',rate); 
    yMax=max(yMax,max(y));
    if( yMax<1 )
      ylim([yMin,1]);
    else
      ylim([yMin,10*yMax]);
    end
  end   

  if( yMax<1 )
    legend( legendNames );
  else
    legend( legendNames, 'Location','best' );
  end
  % legend(sprintf('FP : cr=%4.2f',cr));
  hold off;


  if( savePlots )
    plotFileName=sprintf('../%s/%s',figDir,plotName);
    savePlotFile( plotFileName,'pdf' );
  end

end