% MEX_FNFT_NSEV_INVERSE_XI Provides the range in the nonlinear frequency
% domain that has to be used with MEX_FNFT_NSEV_INVERSE.
%
%   [XI xi] = MEX_FNFT_NSEV_INVERSE_XI(D, T, M);
%
% DESCRIPTION
%   Provides an interface to the function fnft_nsev_inverse_XI
%   in the C routine fnft_nsev_inverse.
%
% INPUTS
%   D               Real scalar, must be an integer >= 2
%   T               Real 1x2 vector
%   M               Real scalar, must be a positive integer
%                   (>= 2 for the output xi)
%
% OUTPUTS
%   XI              Real 1x2 vector
%   xi              Real 1xM vector, a grid from XI(1) to XI(2)

% This file is part of FNFT.  
%                                                                  
% FNFT is free software; you can redistribute it and/or
% modify it under the terms of the version 2 of the GNU General
% Public License as published by the Free Software Foundation.
%
% FNFT is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%                                                                      
% You should have received a copy of the GNU General Public License
% along with this program. If not, see <http://www.gnu.org/licenses/>.
%
% Contributors:
% Sander Wahls (TU Delft) 2017-2018; (KIT) 2027.
