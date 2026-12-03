function [inputMean,stateMean,parameterMean,varargout] = dualUnscentedKalmanFilter(stateEquation,outputEquation,...
                                                                                   forceStateMatrix,feedforwardMatrix,...
                                                                                   ns,y,Sff,Spp,Srr,f0,Pf0,x0,Px0,varargin)

% 
% dualUnscentedKalmanFilter implements the dual unscented Kalman filter for the input-state-parameter estimation problem.
% 
% [inputMean,stateMean,parameterMean] = dualUnscentedKalmanFilter(stateEquation,outputEquation,forceStateMatrix,feedforwardMatrix,...
%                                                                 ns,y,Sff,Spp,Srr,x0,Px0,f0,Pf0)
% 
% returns the expected value of the inputs, the states and the parameters of a dynamical system expressed in discrete-time state 
% space. Input arguments stateEquation, outputEquation, forceStateMatrix and feedforwardMatrix are function handles, which return 
% the augmented state of the next time instant, the output, the state matrix of the force fictitious equation and the feedforward
% matrix, respectively. The internal structure of these function handles depends on the problem, but they should be called using 
% the following syntax:
% 
% stateEquation    : dualUnscentedKalmanFilter(@(x,u) stateEquation(x,u,p1,p2,..,pn,Ts),...
% outputEquation   : dualUnscentedKalmanFilter(...,@(x,u) outputEquation(x,u,p1,p2,..,pm),...
% forceStateMatrix : dualUnscentedKalmanFilter(...,@(x) forceStateMatrix(x,p1,p2,..,pr),...
% feedforwardMatrix: dualUnscentedKalmanFilter(...,@(x) feedforwardMatrix(x,u,p1,p2,..,pv),...
% 
% In the above notation x corresponds to the augmented state, u to the input, Ts to the sampling period and p1, p2, p3,... to fixed 
% parameters that each function might require.
% 
% The notation of the rest of the input arguments is as follows:
% 
% ns : the number of states that correspond to the non-augmented form of the state-space model (usually twice the degrees-of-freedom)
% y  : the [N x s] matrix of available output data, with N being the data length ans s the number of channels
% Sff: the [nf x nf] covariance matrix of the noise term in the fictitious input equation
% Spp: the [na x na] covariance matrix of the process noise corresponding to the augmented state equation, with na being the number of 
%      augmented states: na = ns + np, where np the number of unknown parameters, including the ones that might correspond to the force
%      state matrix
% Srr: the [s x s] covariance matrix of the measurement noise
% f0 : the [nf x 1] initial input vector
% Pf0: the [nf x nf] initial covariance matrix of the input vector
% x0 : the [na x 1] initial augmented state vector
% Px0: the [na x na] initial covariance matrix of the augmented state vector
% 
% [inputMean,stateMean,parameterMean] = dualUnscentedKalmanFilter(...,'scaling',scalingVector)
% 
% applies scaling to each entry of the augmented state vector. 
% 
% [inputMean,stateMean,parameterMean,inputVar,stateVar,parameteVar] = dualUnscentedKalmanFilter(stateFunction,outputFunction,...
% 
% returns further the variances of the inputs, the states and the parameters.
% 
% See also kalmanFilter, dualKalmanFilter, unscentedKalmanFilter.
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/dualUnscentedKalmanFilter.html'],'-helpbrowser')">doc dualUnscentedKalmanFilter</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 11-03-2015
% Last Update: 01-12-2019
% IBK, DBAUG, ETH Zurich
% Chair of Structural Mechanics
% No copyrights
%

defaultopt = struct('alphaW',1,'betaW',2,'kappaW',0,'scaling',ones(size(x0)));

if nargin > 13
    % check how many varagins are present
    nvarargin = nargin-13;
    if any(nvarargin == [2 4 6 8]) == 0
        error('mdac:dualUnscentedKalmanFilter','Algorithm parameters must entered as a PROPERTY/VALUE pair.')
    end
    for i = 1:2:nvarargin
        if ischar(varargin{i}) == 0
            error('mdac:dualUnscentedKalmanFilter','Algorithm parameters must entered as a PROPERTY/VALUE pair.')
        end
        switch varargin{i}            
            case 'alphaW'
                defaultopt.alphaW = varargin{i+1};
            case 'betaW'
                defaultopt.betaW = varargin{i+1};
            case 'kappaW'
                defaultopt.kappaW = varargin{i+1};        
            case 'scaling'
                if length(varargin{i+1}) ~= length(x0)
                    error('mdac:dualUnscentedKalmanFilter','Inconsistent length of scaling.')
                else
                    defaultopt.scaling = varargin{i+1};
                end
            otherwise
                error('mdac:dualUnscentedKalmanFilter','Unknown PROPERTY/VALUE assignment.')
        end                
    end 
end

% SETUP
[N,s] = size(y);
np = length(x0)-ns; % number of unknown parameters
nf = length(f0);
predictedState = x0;
predictedStateCovariance = Px0;
predictedInput = f0;
predictedInputCovariance = Pf0;
alphaW = defaultopt.alphaW; betaW = defaultopt.betaW;  kappaW = defaultopt.kappaW;
[stateMeanWeights,stateCovarianceWeights] = getWeights(length(x0),alphaW,betaW,kappaW);
cFactor = sqrt(alphaW^2*(length(x0)+kappaW));

% INITIALIZE
inputMean = zeros(N,nf);
inputVar  = zeros(N,nf);
stateMean = zeros(N,ns);
stateVar  = zeros(N,ns);
parameterMean = zeros(N,np);
parameterVar  = zeros(N,np);

for IND = 1:N
       
    % MEASUREMENT UPDATE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % input
    % 1. innovations
    iE = y(IND,:).' - outputEquation(defaultopt.scaling.*predictedState,predictedInput);
    % 2. kalman gain
    D = feedforwardMatrix(defaultopt.scaling.*predictedState);
    iS = D*predictedInputCovariance*D' + Srr;
    iB = D*predictedInputCovariance;
    iK = (iS\iB)';
    % 3. update input mean and covariance
    currentInput = predictedInput + iK*iE;
    currentInputCovariance = predictedInputCovariance - iK*D*predictedInputCovariance;
    
    % state and parameters
    % 1. get sigma points
    sigmaX = getSigmaPoints(predictedState,predictedStateCovariance,cFactor);
    % 2. propagate sigma points through the output equation
    outY = getOutputPopulation(outputEquation,sigmaX,currentInput,s,defaultopt.scaling);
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
    % input
    % 1. predict input mean and covariance
    T = forceStateMatrix(currentState);
    predictedInput = T*currentInput;
    predictedInputCovariance = T*currentInputCovariance*T.' + Sff;
    
    % state and parameters
    % 1. get sigma points
    sigmaX = getSigmaPoints(currentState,currentStateCovariance,cFactor);
    % 2. propagate sigma points through the state equation
    stateX = getStatePopulation(stateEquation,sigmaX,predictedInput,defaultopt.scaling);
    % 3. predict state mean and covariance
    predictedState = (stateX./defaultopt.scaling)*stateMeanWeights; % rescaling takes place
    predictedStateCovariance = (stateX./defaultopt.scaling)*stateCovarianceWeights*(stateX./defaultopt.scaling)' + Spp;

    % OUTPUT
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    inputMean(IND,:)     = currentInput;            
    inputVar(IND,:)      = diag(currentInputCovariance);
    stateMean(IND,:)     = defaultopt.scaling(1:ns).*currentState(1:ns);      
    stateVar(IND,:)      = diag(currentStateCovariance(1:ns,1:ns));
    parameterMean(IND,:) = defaultopt.scaling(ns+1:end).*currentState(ns+1:end);  
    parameterVar(IND,:)  = diag(currentStateCovariance(ns+1:end,ns+1:end));
    
end

varargout(1) = {inputVar};
varargout(2) = {stateVar};
varargout(3) = {parameterVar};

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

function stateX = getStatePopulation(stateEquation,sigmaX,u,scaling)

%
% propagates sigma points through
% the nonlinear state equation
%

stateX = zeros(size(sigmaX));
for IND = 1:size(sigmaX,2)
    stateX(:,IND) = stateEquation(scaling.*sigmaX(:,IND),u);
end

function outY = getOutputPopulation(outputEquation,sigmaX,u,s,scaling)

%
% propagates sigma points through
% the nonlinear output equation
%

outY = zeros(s,size(sigmaX,2));
for IND = 1:size(sigmaX,2)
    outY(:,IND) = outputEquation(scaling.*sigmaX(:,IND),u);
end


