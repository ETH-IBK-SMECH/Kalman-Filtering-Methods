function [stateVectorMean,stateVectorVar] = unscentedKalmanFilter(stateFunction,outputFunction,y,u,Spp,Srr,x0,Px0,varargin)

%
% implements the UKF for the state estimation problem of nonlinear systems.
% 
% [stateVectorMean,stateVectorVar] = unscentedKalmanFilter(stateFunction,outputFunction,y,u,Spp,Srr,x0,Px0)
% 
% returns the expected value and the variance of the states of a nonlinear system for a given measured input-
% output data set, u ([N x m]) and y ([N x s]). Spp ([n x n]) and Srr ([s x s]) are the process and measurement 
% noise covariance matrices, respectively, while x0 and Px0 are the [n x 1] and [n x n] initial state mean and 
% covariance matrix, respectively.
%
% stateFunction and outputFunction are function handles that return the state of the next time instant and the 
% output, respectively. Refer to the documentation for details about the required structure of these functions. 
%
% See also kalmanFilter, dualKalmanFilter.
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/unscentedKalmanFilter.html'],'-helpbrowser')">doc unscentedKalmanFilter</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 11-03-2015
% Last Update: 23-06-2019
% IBK, DBAUG, ETH Zurich
% Chair of Structural Mechanics
% No copyright rights
%

defaultopt=struct('alphaW',1,'betaW',2,'kappaW',0);

if nargin > 8
    % check how many varagins are present
    nvarargin = nargin-2;
    if any(nvarargin == [2 4 6]) == 0
        error('mdac:unscentedKalmanFilter','Algorithm parameters must entered as a PROPERTY/VALUE pair.')
    end
    for i = 1:2:nvarargin
        if ischar(varargin{i}) == 0
            error('mdac:unscentedKalmanFilter','Algorithm parameters must entered as a PROPERTY/VALUE pair.')
        end
        switch varargin{i}            
            case 'alphaW'
                defaultopt.alphaW = varargin{i+1};
            case 'betaW'
                defaultopt.betaW = varargin{i+1};
            case 'kappaW'
                defaultopt.kappaW = varargin{i+1};
            otherwise
                error('mdac:unscentedKalmanFilter','Unknown PROPERTY/VALUE assignment.')                
        end                
    end 
end

% SETUP
[N,s] = size(y);
n = length(x0);
predictedState = x0;
predictedStateCovariance = Px0;
alphaW = defaultopt.alphaW; betaW = defaultopt.betaW;  kappaW = defaultopt.kappaW;
[stateMeanWeights,stateCovarianceWeights] = getWeights(length(x0),alphaW,betaW,kappaW);
cFactor = sqrt(alphaW^2*(length(x0)+kappaW));

% INITIALIZE
stateVectorMean = zeros(N,n);
stateVectorVar  = zeros(N,n);

for IND = 1:N
    
    % MEASUREMENT UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
    % 1. get sigma points
    sigmaX = getSigmaPoints(predictedState,predictedStateCovariance,cFactor);
    % 2. propagate sigma points through the output equation
    outY = getOutputPopulation(outputFunction,sigmaX,u(IND,:).',s);
    % 3. calculate output mean and covariance
    predictedOutput = outY*stateMeanWeights;
    predictedOutputCovariance = outY*stateCovarianceWeights*outY' + Srr;
    % 4. calculate cross covariance between state and output
    predictedCrossCovariance = sigmaX*stateCovarianceWeights*outY';
    % 5. compute gain
    K = predictedCrossCovariance / predictedOutputCovariance;
    % 6. update state mean and covariance
    e = y(IND,:).' - predictedOutput;
    currentState = predictedState + K*e; 
    currentStateCovariance = predictedStateCovariance - K*predictedOutputCovariance*K';
   
    % TIME UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. get sigma points
    sigmaX = getSigmaPoints(currentState,currentStateCovariance,cFactor);
    % 2. propagate sigma points through the state equation
    stateX = getStatePopulation(stateFunction,sigmaX,u(IND,:).');
    % 3. predict state mean and covariance
    predictedState = stateX*stateMeanWeights;
    predictedStateCovariance = stateX*stateCovarianceWeights*stateX' + Spp;

    % OUTPUT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    stateVectorMean(IND,:) = currentState;              
    stateVectorVar(IND,:)  = diag(currentStateCovariance);    

end

% SUBFUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [stateMeanWeights,stateCovarianceWeights] = getWeights(n,alphaW,betaW,kappaW)

%
% calculates vector wm (mean) and matrix W (covariance)
%

lambdaW = alphaW^2*(n+kappaW)-n;
stateMeanWeights = [lambdaW/(n+lambdaW) 1/(2*(n+lambdaW))*ones(1,2*n)]';
wc = stateMeanWeights;  wc(1) = wc(1) + (1-alphaW^2+betaW);
tempMat = eye(2*n+1) - stateMeanWeights(:,ones(1,2*n+1));
stateCovarianceWeights = tempMat*diag(wc)*tempMat';

function sigmaX = getSigmaPoints(m,P,c)

sP = chol(P)';
sigmaX = m(:,ones(1,2*length(P)+1)) + c*[zeros(size(m)) sP -sP]; 

function stateX = getStatePopulation(stateFunction,sigmaX,u)

%
% propagates sigma points through
% the nonlinear state equation
%

stateX = zeros(size(sigmaX));
for IND = 1:size(sigmaX,2)
    stateX(:,IND) = stateFunction(sigmaX(:,IND),u);
end

function outY = getOutputPopulation(outputFunction,sigmaX,u,s)

%
% propagates sigma points through
% the nonlinear output equation
%

outY = zeros(s,size(sigmaX,2));
for IND = 1:size(sigmaX,2)
    outY(:,IND) = outputFunction(sigmaX(:,IND),u);
end
