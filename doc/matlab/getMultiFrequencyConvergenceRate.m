%
% Return the asymptotic convergence rate for the multi-frequency Wave-Holtz iteration
%
% lamv(i) : eigenvalues of c^2\Delta
% Ainv : inverse of "A" matrix  

function rate = getMultiFrequencyConvergenceRate( numFreq,omegav,Tv, lambdav,Ainv,par )

  fprintf('\n --- getMultiFrequencyConvergenceRate ---\n\n');

  lambdaMax=30;
  if( isfield(par,'lambdaMax') )
     lambdaMax=par.lambdaMax;
  end
  if( ~isfield(par,'domain') )
     par.domain='unknown';
  end 
  if( ~isfield(par,'Np') )
    % number of periods for smallest freq
    par.Np=1;
  end     

  explicitProjection=0; implicitProjection=1; 
  projection = implicitProjection;
  if( isfield(par,'projection') )
    projection=par.projection;
  end
  if( projection==explicitProjection )
    error('finish me for explicit projection');
  end

  % -- check if we deflate
  deflateWaveHoltz=0;
  if( isfield(par,'deflateWaveHoltz') )
    deflateWaveHoltz=par.deflateWaveHoltz;
    if deflateWaveHoltz==1 
      Ideflate = zeros(par.numToDeflate,1);
      for j=1:par.numToDeflate
        i = par.eigsToDeflate(j)+1; 
        Ideflate(j)=i;  
      end
    end  
  end

  % if( par.computeEigenmodes )
  %   deflateWaveHoltz=par.deflateWaveHoltz;
  % end  

  fprintf('>>> deflateWaveHoltz=%d\n',deflateWaveHoltz);

  % we can adjust for a finite dt 
  dt=-1; 
  if( isfield(par,'dt') )
     dt=par.dt;
  end

  % General form of 
  %       beta(lambda; omega,T) = (2/T) int0^T (cos(omega*t)-.25)*cos(lambda*t) dt 
  % No assumptions on omega or T (i.e. we do NOT assume that T=2*pi/omega))
  betaGeneral = @(lambda,omega,T) ( mySinc((omega-lambda)*T)  + mySinc((omega+lambda)*T)- .5*mySinc(lambda*T) );  

  % Here lambda adjusted for a finite dt 
  lambdaAdjusted = @(lam,dt) acos( 1/(1+.5*(lam*dt)^2) )/dt;

  numLambda = length(lambdav);
  if strcmp(par.domain,'none') 
    numLambda=0;
  end
  % lambdav
  
  mud = zeros(numLambda,numFreq); % discrete mu's 
  
  for n=1:numLambda
    lam = lambdav(n);
    if( dt>0 ) lam = lambdaAdjusted(lam,dt); end

    % form B matrix
    for( j=1:numFreq )
      for( i=1:numFreq )
        B(i,j) = betaGeneral(lam,omegav(i),Tv(i));
      end
    end
    M = Ainv*B; 
    mu = eig(M); 
    % fprintf('i=%d, lam=%9.2e, mu1=[%9.2e,%9.2e] mu2=[%9.2e,%9.2e] |mu1|=%8.2e, |mu2|=%8.2e\n',...
    %         i,x, real(mu(1)),imag(mu(1)), real(mu(2)), imag(mu(2)), abs(mu(1)),abs(mu(2)) );
    % % mu = sort(abs(mu));
    % mu = abs(mu);
    if 1==1 
      mud(n,1)= max(abs(mu));  % Jan 22, 2023
    else
      for( i=1:numFreq )
        mud(n,i)= mu(i);
      end
    end
  
  end
  
  % convergence rate: 
  rate=0; lamMax=0; 
  if deflateWaveHoltz
    % Ideflate
    % size(mud)
    % numLambda
    for i=Ideflate
      mud(i,:) = mud(i,:)/10000; % this one is deflated, do this fudge to remove from rate calculation
    end
  end 
  if par.computeEigenmodes
    for i=par.eigsToIgnore
      fprintf('Ignore eig %d, lambdav=%12.4e, mu= %12.4e\n',i,lambdav(i),mud(i,1));
      mud(i,:) = mud(i,:)/10000; % Ignore this -- it is the eigenvalue we are looking for
    end    
  end

  for n=1:numLambda
    muMax = max(abs(mud(n,:)));
    if( muMax>rate )
      rate=muMax; lamMax=lambdav(n); 
    end
  end
  % --- RESET ---
  if deflateWaveHoltz
    for i=Ideflate
      mud(i,:) = mud(i,:)*10000;
    end
  end 
  if par.computeEigenmodes
    for i=par.eigsToIgnore
      mud(i,:) = mud(i,:)*10000; % Ignore this -- it is the eigenvalue we are looking for
    end    
  end    
  %% rate = max( max(abs(mud)) );



  if( 1==1 )

    % ---- plot mu curve and discrete mu corresponding to discrete lambda ----
    N=500*par.Np;
    lambdaMin=0; 
    % lambdaMax=max(lambdav); 
    % lambdaMax=30; % fix me 
    % plot a range of lambda
    numd=numLambda; 
    for( i=1:numLambda )
      if( lambdav(i)>lambdaMax )
        numd = i; break;
      end
    end
    L=1:numd; % plot these lambdav

    lamv = linspace(lambdaMin,lambdaMax,N); 
    muv = zeros(N,numFreq); % discrete mu's 
  
    for n=1:N
      lam = lamv(n);
      if( dt>0 ) lam = lambdaAdjusted(lam,dt); end
      % form B matrix
      for( j=1:numFreq )
        for( i=1:numFreq )
          B(i,j) = betaGeneral(lam,omegav(i),Tv(i));
        end
      end
      M = Ainv*B; 
      mu = eig(M); 
      for( i=1:numFreq )
        muv(n,i)=mu(i);
      end
    
    end    

    figure(5)

    
    if( projection==implicitProjection )

      % implicit projection: There is only  non-zero real mu
      if( par.plotRealBeta==1 )

        tol = 1.e-10; 
        mu1 = zeros(N,1);
        for( i=1:N )
          for( j=1:numFreq )
            % find the non-zero mu 
            if( abs(muv(i,j))>tol )
              mu1(i) = muv(i,j);
            end
          end
        end
        if numLambda>0 
          plot(lamv,real(mu1),'b-', lambdav(L),mud(L,1),'rx', 'MarkerSize', par.markerSize ); hold on;
        else
          plot(lamv,real(mu1),'b-' ); hold on;
        end 

 

      else
        % old way -- plot absolute value of max mu 

        mum = zeros(N,1);
        for( i=1:N )
          mum(i) = max(abs(muv(i,:))); 
        end
        plot(lamv,mum,'b-', lambdav(L),abs(mud(L,1)),'rx', 'MarkerSize', par.markerSize  ); hold on;


      end

       % --- plot component beta functions ----
      if par.plotRealBeta==1 
        fprintf('PLOT component filter functions.\n')
        for( i=1:numFreq )
          for n=1:N
            lam = lamv(n);
            betac(n) = betaGeneral(lam,omegav(i),Tv(i));
          end
          plot( lamv,betac,'-');
        end
      end      

      % plot(lamv,mum,'b-', lambdav(L),abs(mud(L,1:numFreq)),'rx' ); hold on;

      % for( i=2:numFreq )
      %   plot(lambdav(L),abs(mud(L,i)),'x' );
      % end      
    else
      % explicit projection 
      plot(lamv,abs(muv(:,1)),'-', lambdav(L),abs(mud(L,1)),'x', 'MarkerSize', par.markerSize  ); hold on;
      for( i=2:numFreq )
        plot(lamv,abs(muv(:,i)),'-', lambdav(L),abs(mud(L,i)),'x', 'MarkerSize', par.markerSize  );
      end
    end

   % plot green circle at worst eig
    if 1==1 
      plot( lamMax, rate,'go','MarkerSize',12 );
    end

    % Plot deflated eigenvalues 
    if par.deflateWaveHoltz 
      % FINISH ME 
      % Id = zeros(par.numToDeflate,1)
      % for j=1:par.numToDeflate
      %   i = par.eigsToDeflate(j)+1; 
      %   Id(j)=i;
      %   fprintf('Deflate eigenvalue %d : %12.4e\n',i,lambdav(i));
      % end
      plot(lambdav(Ideflate),mud(Ideflate,1),'ko', 'MarkerSize', par.markerSize+2 ); hold on;
    end

    if par.computeEigenmodes
      E = par.eigsToIgnore;
      plot(lambdav(E),mud(E,1),'co','MarkerSize',12 ); hold on;
    end
  

    % plot vertical lines at each omega
    for( i=1:numFreq )
      plot( [omegav(i);omegav(i)], [0,1.25], 'k-','LineWidth',2);
    end
    if( par.plotRealBeta==1 && numFreq==1 && par.Np==1 )
      title(sprintf('WaveHoltz \\beta, \\omega=%.2g',omegav(1)));
      legend('\beta(\lambda)','\beta(\lambda_h)');      
      grid on; xlabel('\lambda'); ylabel('\beta'); 
    else
      if( numFreq==1 )
        title(sprintf('WaveHoltz \\beta, \\omega=%.3g, N_p=%d',par.frequencyArray(1),par.Np));
        if numLambda>0 
          if deflateWaveHoltz 
            lgd=legend('$|\beta(\tilde\lambda,\tilde\omega,\tilde T)|$','$|\beta(\tilde\lambda_h,\tilde\omega,\tilde T)|$','ACR',sprintf('deflated (%d)',par.numToDeflate),'Interpreter','latex','Location','best'); 
          else
            lgd=legend('$|\beta(\tilde\lambda,\tilde\omega,\tilde T)|$','$|\beta(\tilde\lambda_h,\tilde\omega,\tilde T)|$','ACR','Interpreter','latex','Location','best'); 
          end 
          fontsize(lgd,18,'points')
          ylabel('|\beta|'); 
        elseif par.plotRealBeta==0
          legend('|\beta|');  ylabel('|\beta|'); 
        else
          legend('\beta','\beta_1','\beta_2');  ylabel('\beta'); 
        end        
      else
        title(sprintf('SS-WaveHoltz \\mu, N_f=%d, N_p=%d',numFreq,par.Np));
        if numLambda>0 
          % legend('|\mu|','|\mu(\lambda_j)|'); 
          if deflateWaveHoltz 
            legend('|\mu|','|\mu(\lambda_j)|','ACR',sprintf('deflated (%d)',par.numToDeflate)); 
          else
            legend('|\mu|','|\mu(\lambda_j)|','ACR'); 
          end 
          ylabel('|\mu|'); 
        elseif par.plotRealBeta==0
          legend('|\mu|');  ylabel('|\mu|'); 
        else
          legend('\mu','\beta_1','\beta_2');  ylabel('\mu'); 
        end
      end
      grid on; xlabel('\lambda');
    end
    xlim([0,lambdaMax]); 
    yMax=1.1; 
    ylim([0,yMax]);
 

    delete(findall(gcf,'type','annotation'));
    if( numFreq>1 && numLambda>0 )
      maxMu=max(max(abs(muv))); 
      x=.25; y=.6; w=.4; h=.3; 
      myText = sprintf('\\rho=%.2g, \\rho(\\lambda_j)=%.2g, %s',maxMu,rate,par.domain);
      annotation('textbox',[x y w h],'String',myText,'FitBoxToText','on','FontSize',par.fontSize);
    end

    hold off; 

    % Hardcopy 
    if( par.savePlots )
      savePlotFile( sprintf('%sFixPointMuFunction',par.plotName),'pdf' );
    end   

    if( 1==0 && projection==implicitProjection )
      % There is one mu and it is real -- plot it
      figure(6)
      tol = 1.e-10; 
      mu1 = zeros(N,1);
      for( i=1:N )
        for( j=1:numFreq )
          % find the non-zero mu 
          if( abs(muv(i,j))>tol )
            mu1(i) = muv(i,j);
          end
        end
      end

      plot(lamv,real(mu1),'-', lamv,imag(mu1),'-' ); hold on;   

      hold off
      title('SSHMS: real and imag parts of non-zero \mu');  
      legend('Re(\mu)','Imag(\mu)');
      grid on; xlabel('\lambda'); ylabel('\mu'); 
      xlim([0,lambdaMax]); 
    end

  end
  
  return
