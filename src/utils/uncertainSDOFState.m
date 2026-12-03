function dx = uncertainSDOFState(x,u,m,Ts)

Ac = [0 1;-x(3)/m -x(4)/m];
Bc = [0;1/m];
Ad = eye(2) + Ts*Ac + 0.5*Ts*Ts*Ac*Ac + 1/6*Ts*Ts*Ts*Ac*Ac*Ac;
Bd = (Ad-eye(size(Ad)))*(Ac\Bc);
dx(1:2,1) = Ad*[x(1);x(2)] + Bd*u;
dx(3:4,1) = [x(3);x(4)];

% check observability