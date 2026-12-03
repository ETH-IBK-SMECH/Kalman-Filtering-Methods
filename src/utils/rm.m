function [newvec,a]=rm(vec)

%
% RM 
%
% removes the mean value from a vector.
%
% [newvec,a]=rm(vec);
%
% Output argument a is the new mean value.
%
% When argument vec is a matrix, RM removes
% the mean value out of each column of vec.
% Argument a is a row vector that contains
% the corresponding new mean values.
%
% See also MEAN.
%
% Reference page in Help browser:
% <a href="matlab: web([docroot '/toolbox/mdac/funref/rm.html'],'-helpbrowser')">doc rm</a>
%

%
% Author: V. Ntertimanis
% 1st Ed: 26-07-2003
% Last Update: 11-10-2009
% National Technical University of Athens
% School of Mechanical Engineering
% Department of Mechanical Design & Automatic Control
% Copyright 1995-2009 V.K. Ntertimanis
%

newvec=vec-transpose(mean(vec)'*ones(1,size(vec,1)));a=mean(newvec);
