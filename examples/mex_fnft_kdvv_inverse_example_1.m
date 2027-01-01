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
% Fabian Fischer (Hiwi KIT) 2026
% Sander Wahls (KIT) 2026-2027

% This example demonstrates how the inverse nonlinear Fourier transform
% with respect to the Korteweg-de Vries equation with vanishing
% boundary conditions can be computed using mex_fnft_kdvv_inverse.

% Note that a non-zero continuous spectrum is currently not supported.

clear all;
close all;

%%% Setup parameters %%%

% Discrete spectrum

soliton_amplitudes = [4, 3, 2, 1];                % Soliton amplitudes
bound_states = 1i*sqrt(soliton_amplitudes ./2);   % Bound states
norming_constants = complex([1, -1, 1, -1] ...    % Norming constants
  .*[0.00001, 0.1, 1, 10]);

% Continuous Spectrum (currently not supported)

contspec = [];
XI = [];

% Time-domain output
D = 1001;     % Number of samples in the time domain
T = [-10 10]; % Location of the first and last sample in the time domain

% Please note:
% - bound states have to be positive, purely imaginary numbers
% - the bound states have to be in descending order
% - the signs of the norming constants have to alternate
% - the sign of the normconst for the biggest eigenvalue has to be positive

%%% Compute the corresponding time domain signal numerically %%%

q = mex_fnft_kdvv_inverse(contspec, XI, bound_states, norming_constants, D, T);

%%% Plot the result

t = linspace(T(1), T(2), D);
q = double(real(q(:)'));

figure;
plot(t, q);
title('Generated time-domain signal');
xlabel('t');
ylabel('q(t)');

figure;
stem(imag(bound_states),real(norming_constants), 'x');
title('Given bound states and norming constants');
xlabel('Imaginary part of the bound states (real part is zero)');
ylabel('Norming constants');
