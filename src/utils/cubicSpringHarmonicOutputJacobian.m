function H = cubicSpringHarmonicOutputJacobian(x,m,c,k,knl)

H = zeros(1,2);
H(1) = -k/m - 2*knl*x(1)^2/m;
H(2) = -c/m;