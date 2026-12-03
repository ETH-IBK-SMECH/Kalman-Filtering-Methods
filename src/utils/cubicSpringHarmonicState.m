function dx = cubicSpringHarmonicState(x,u,m,c,k,knl,Ts)

dx = zeros(2,1);

dx(1) = x(1) + Ts*x(2);
dx(2) = x(2) + Ts/m*(-c*x(2) - k*x(1) - knl*x(1)^3) + Ts/m*u;