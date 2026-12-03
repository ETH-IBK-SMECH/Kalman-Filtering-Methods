function F = cubicSpringHarmonicStateJacobian(x,m,c,k,knl,Ts)

F = [           1                   Ts;...
     Ts/m*(-k-2*knl*x(1)^2)       1-Ts/m*c];