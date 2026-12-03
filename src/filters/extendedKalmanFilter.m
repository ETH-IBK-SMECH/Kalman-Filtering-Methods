function [stateVectorMean,stateVectorVar,innovations,currentStateCovariance,kalmanGain] = extendedKalmanFilter(stateFunction,outputFunction,...
                                    stateJacobian,outputJacobian,y,u,Spp,Srr,x0,Px0)

%
% implements the EKF for the state estimation problem of nonlinear systems.
% 
% [stateVectorMean,stateVectorVar] = extendedKalmanFilter(stateFunction,outputFunction,stateJacobian,outputJacobian,y,u,Spp,Srr,x0,Px0)
% 
% returns the expected value and the variance of the states of a nonlinear system for a given measured input-
% output data set, u ([N x m]) and y ([N x s]). Spp ([n x n]) and Srr ([s x s]) are the process and measurement 
% noise covariance matrices, respectively, while x0 and Px0 are the [n x 1] and [n x n] initial state mean and 
% covariance matrix, respectively.
%
% stateFunction and outputFunction are function handles that return the state of the next time instant and the 
% output, respectively. Refer to the documentation for details about the required structure of these functions. 
%
% Similarly, stateJacobian and outputJacobian are function handles that return the state transition and observation 
% matrices.
%
% See also kalmanFilter, unscentedKalmanFilter.
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/unscentedKalmanFilter.html'],'-helpbrowser')">doc extendedKalmanFilter</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 11-03-2015
% Last Update: 10-01-2022
% IBK, DBAUG, ETH Zurich
% Chair of Structural Mechanics
% No copyright rights
%

% SETUP
N = size(y,1);
n = length(x0);
currentState = x0;
currentStateCovariance = Px0;

% INITIALIZE
stateVectorMean = zeros(N,n);
stateVectorVar  = zeros(N,n);
stateVectorMean(1,1:n) = x0.';
stateVectorVar(1,1:n)  = diag(Px0);
innovations = zeros(N,size(y,2));

for IND = 2:N
       
    % TIME UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. predict state mean and covariance
    predictedState = stateFunction(currentState,u(IND,:));
    stateTransition = stateJacobian(currentState);
    predictedStateCovariance = stateTransition*currentStateCovariance*stateTransition' + Spp;
       
    % MEASUREMENT UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. innovations
    sE = y(IND,:).' - outputFunction(predictedState,u(IND,:));  
    outputTransition = outputJacobian(predictedState);
    % 2. kalman gain
    K = (predictedStateCovariance*outputTransition.')/(outputTransition*predictedStateCovariance*outputTransition.' + Srr);
    % 3. update input mean and covariance
    currentState = predictedState + K*sE;
    currentStateCovariance = (eye(size(predictedStateCovariance))-K*outputTransition)*predictedStateCovariance*(eye(size(predictedStateCovariance))-K*outputTransition).' + K*Srr*K.';
    % OUTPUT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    stateVectorMean(IND,:)  = currentState;     stateVectorVar(IND,:) = diag(currentStateCovariance); innovations(IND,:) = sE;
    kalmanGain = K;

end
