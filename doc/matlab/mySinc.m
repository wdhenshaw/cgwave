%
% Evaluate sinc(x) = sin(x)/x 
%

function y = mySinc(x)


  n = length(x);
  y = zeros(n,1);

  epsilon=sqrt(eps); % what should this be ?
  for i=1:n
    if( abs(x(i))>epsilon )
      y(i)=sin(x(i))/x(i);
    else
      y(i) =1. - x(i)^2/6; % first two terms in Taylor series
    end
  end

  return