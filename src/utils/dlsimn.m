function [y,x] = dlsimn(Ad,Bd,Cd,Dd,x0,f,q,r)
% DLSIMN Simulate discrete state-space system with process and measurement noise. 
%
%   [y,x] = dlsimn(Ad,Bd,Cd,Dd,x0,f,q,r)
%
%   simulates a discrete-time ss model 
%   with process and measurement noise.
%
%
%   See also lsim.
%
%   Reference page in Help browser:
%   <a href="matlab: web([docroot '/toolbox/smech/funref/dlsimn.html'],'-helpbrowser')">doc dlsimn</a>
%
         
%
% Author: V. Dertimanis
% 1st Ed: 08.12.2016
% Last Update: 09.12.2016
% ETH Zurich 
% Institute of Structural Engineering 
% Chair of Structural Mechanics
%


if size(x0,1) == 1
    x0 = x0.';
end
x = zeros(size(Ad,1),length(f));
y = zeros(size(Cd,1),length(f));

for IND = 1:length(f)
    % state
    x(:,IND) = x0;
    x0 = Ad*x0 + Bd*f(IND,:).' + q(IND,:).';
    % output
    y(:,IND) = Cd*x(:,IND) + Dd*f(IND,:).' + r(IND,:).';
end
x = x.';
y = y.';

