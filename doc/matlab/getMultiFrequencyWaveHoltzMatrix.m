%
% Return the INVERSE of multi-frequency Wave-Holtz matrix "A"
%
function A = getMultiFrequencyWaveHoltzMatrix( numFreq,omegav,Tv )

  % General form of 
  %       beta(lambda; omega,T) = (2/T) int0^T (cos(omega*t)-.25)*cos(lambda*t) dt 
  % No assumptions on omega or T (i.e. we do NOT assume that T=2*pi/omega))
  betaGeneral = @(lambda,omega,T) ( mySinc((omega-lambda)*T)  + mySinc((omega+lambda)*T)- .5*mySinc(lambda*T) );

  % form matrix A
  A = zeros(numFreq,numFreq);

  for( j=1:numFreq )
    for( i=1:numFreq )
      if( i==j )
        A(i,j) = 1;
      else
        A(i,j) = betaGeneral(omegav(j),omegav(i),Tv(i));
      end
    end
  end

  if( 0==1 )
    fprintf("---- getMultiFrequencyWaveHoltzMatrix -----\n")
    A
    % pause
  end
  A = inv(A);

  return