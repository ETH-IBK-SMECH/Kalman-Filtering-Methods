function [stateVectorMean,stateVectorVar,inputVectorMean,inputVectorVar] = augmentedKalmanFilter(y,A,B,C,D,Spp,Srr,Sff,x0,Px0,f0,Pf0)

%
% implements the augmented Kalman filter for the input-state estimation problem of linear systems.
% 
% [stateMean,stateVar,inputMean,inputVariance] = augmentedKalmanFilter(y,A,B,C,D,Spp,Srr,x0,Px0,f0,Pf0)
% 
% returns the expected value and the variance of the states and the inputs of a linear system
% that is expressed in discrete-time state-space via the matrices A ([n x n]), B [(n x p)], C 
% ([s x n]) and D ([s x p]). y ([N x s]) is the given output data. Matrices Spp ([n x n]) and 
% Srr ([s x s]) are the process and measurement noise covariances, respectively, while matrix 
% Sff ([p x p]) is the covariance of the force's random walk model. x0 and Px0 are the [n x 1] 
% and [n x n] initial state mean and covariance matrix, respectively. f0 and Pf0 are the [p x 1] 
% and [p x p] initial input mean and covariance matrix, respectively.
%
% See also dualKalmanFilter.
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/dualKalmanFilter.html'],'-helpbrowser')">doc augmentedKalmanFilter</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 21-02-2024
% Last Update: 21-02-2024
% IBK, DBAUG, ETH Zurich
% Chair of Structural Mechanics
% No copyright
%

% SETUP
N = size(y,1);
n = length(x0);
p = length(f0);
predictedState = [x0;f0];
predictedStateCovariance = blkdiag(Px0,Pf0);

% augmented ss matrices
aSpp = blkdiag(Spp,Sff);
aA   = [A B;zeros(p,n) eye(p)];
aC   = [C D];

% INITIALIZE
stateVectorMean = zeros(N,n);
stateVectorVar  = zeros(N,n);
inputVectorMean = zeros(N,p);
inputVectorVar  = zeros(N,p);

for IND = 1:N
       
    % MEASUREMENT UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. innovations
    sE = y(IND,:).' - outputEquation(predictedState,aC);
    % 2. kalman gain
    sS = aC*predictedStateCovariance*aC' + Srr;
    sB = aC*predictedStateCovariance;
    sK = (sS\sB)';
    % 3. update input mean and covariance
    currentState = predictedState + sK*sE;
    currentStateCovariance = predictedStateCovariance - sK*aC*predictedStateCovariance;
       
    % TIME UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. predict state mean and covariance
    predictedState = stateEquation(currentState,aA);
    predictedStateCovariance = aA*currentStateCovariance*aA' + aSpp;

    % OUTPUT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    inputVectorMean(IND,:)  = currentState(n+1:end,1);     inputVectorVar(IND,:) = diag(currentStateCovariance(n+1:end,n+1:end));
    stateVectorMean(IND,:)  = currentState(1:n,1);     stateVectorVar(IND,:) = diag(currentStateCovariance(1:n,1:n));

end

% SUBFUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function newState = stateEquation(oldState,aA)

newState = aA*oldState;

function outY = outputEquation(stateVector,aC)

outY = aC*stateVector;


