function y = uncertainSDOFOutput(x,u,m)

y = (-x(3)*x(1) -x(4)*x(2) + u)/m;