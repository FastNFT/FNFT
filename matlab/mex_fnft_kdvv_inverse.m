% MEX_FNFT_KDVV_INVERSE Fast inverse nonlinear Fourier transform for the
% Korteweg-de Vries equation with vanishing boundaries.
%
%   q = MEX_FNFT_KDVV_INVERSE(contspec, XI, bound_states, ...
%                             norming_constants, D, T);
%
% DESCRIPTION
%   Provides an interface to the C routine fnft_kdvv_inverse.
%
% INPUTS
%   contspec        Must currently be [] since continuous spectrum related
%                   functionality has not been implemented yet. The
%                   continuous spectrum is assumed to be zero.
%   XI              Pass [] since continuous spectrum has not been implemented.
%   bound_states    Complex row vector. Bound states have to be imaginary
%                   numbers with positive imaginary parts. The bound states
%                   have to be in descending order. To add a soliton with
%                   amplitude A>0, the bound state has to be 1i*sqrt(A/2).
%   norming_constants Complex row vector, same length as bound_states.
%                   Contains the corresponding norming constants, which
%                   themselves have to be real (the imaginary parts must thus
%                   be zero). The signs of the norming constants have to
%                   alternate. The sign of the norming constant for the
%                   largest eigenvalue has to be positive.
%   D               Real scalar, number of time domain samples (i.e. number of
%                   samples of the resulting vector q).
%   T               Real 1x2 vector, contains the location of the first and
%                   the last time-domain sample in the returned vector q.
%
% OUTPUTS
%   q               Complex row vector of length D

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
% Fabian Fischer (Hiwi KIT) 2026.
% Sander Wahls (KIT) 2026-2027.
