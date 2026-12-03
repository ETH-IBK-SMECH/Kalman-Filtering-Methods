function dxdt = cubicSpringHarmonic(t,x,m,c,k,knl,A,f,Spp)

%
% cubicSpringHarmonic
%
% contains the continuous-time state equation of
% a linear SDOF oscillator with cubic stiffness
% subject to harmonic excitation and process noise
% of covariance matrix Spp.
%

% force
F = A*sin(2*pi*f*t);

% process noise
R = chol(Spp);
w = randn(1,2)*R;

% state
dxdt(1,1) = x(2) + w(1);
dxdt(2,1) = 1/m*(-c*x(2) - k*x(1) - knl*x(1)^3 + F) + w(2);
