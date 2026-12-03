function setup()
% Add the tutorial code to the MATLAB path.
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src')));
addpath(fullfile(root,'examples'));
end
