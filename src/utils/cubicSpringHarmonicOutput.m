function y = cubicSpringHarmonicOutput(x,u,m,c,k,knl)

y = 1/m*(-c*x(2) - k*x(1) - knl*x(1)^3 + u);
