function [stateVectorMean,stateVectorVar] = linearKalmanFilter(y,u,A,B,C,D,Spp,Srr,x0,Px0)

%
% implements the dual Kalman filter for the input-state estimation problem of linear systems.
% 
% [stateMean,stateVar,inputMean,inputVariance] = dualKalmanFilter(y,u,A,B,C,D,Spp,Srr,x0,Px0,fo)
% 
% returns the expected value and the variance of the states and the inputs of a linear system
% that is expressed in discrete-time state-space via the matrices A ([n x n]), B [(n x p)], C 
% ([s x n]) and D ([s x p]). y ([N x s]) is the given output data. Matrices Spp ([n x n]) and 
% Srr ([s x s]) are the process and measurement noise covariances, respectively, while matrix 
% Sff ([p x p]) is the covariance of the force's random walk model. x0 and Px0 are the [n x 1] 
% and [n x n] initial state mean and covariance matrix, respectively. f0 and Pf0 are the [p x 1] 
% and [p x p] initial input mean and covariance matrix, respectively.
%
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/dualKalmanFilter.html'],'-helpbrowser')">doc dualKalmanFilter</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 11-03-2015
% Last Update: 07-07-2019
% IBK, DBAUG, ETH Zurich
% Chair of Structural Mechanics
% No copyright rights
%

% SETUP
N = size(y,1);
n = length(x0);
predictedState = x0;
predictedStateCovariance = Px0;

% INITIALIZE
stateVectorMean = zeros(N,n);
stateVectorVar  = zeros(N,n);

for IND = 1:N
       
    % MEASUREMENT UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % state
    % 1. innovations
    currentInput = u(IND,:)';
    sE = y(IND,:).' - outputEquation(predictedState,currentInput,C,D);  
    % 2. kalman gain
    sS = C*predictedStateCovariance*C' + Srr;
    sB = C*predictedStateCovariance;
    sK = (sS\sB)';
    % 3. update input mean and covariance
    currentState = predictedState + sK*sE;
    currentStateCovariance = predictedStateCovariance - sK*C*predictedStateCovariance;
       
    % TIME UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % state
    % 1. predict state mean and covariance
    predictedState = stateEquation(currentState,currentInput,A,B);
    predictedStateCovariance = A*currentStateCovariance*A' + Spp;

    % OUTPUT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    stateVectorMean(IND,:)  = currentState;     stateVectorVar(IND,:) = diag(currentStateCovariance);

end

% SUBFUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function newState = stateEquation(oldState,currentInput,A,B)

newState = A*oldState + B*currentInput;

function outY = outputEquation(stateVector,currentInput,C,D)

outY = C*stateVector + D*currentInput;


