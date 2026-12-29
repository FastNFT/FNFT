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
% Sander Wahls (KIT) 2026
% Fabian Fischer (Hiwi KIT) 2026

% This example combines the inverse nonlinear Fourier transform of the vanishing
% KdV equation with the corresponding forward NFT routine. First, a given
% discrete spectrum is inverted numerically to obtain a time-domain signal.
% Second, the continuous and discrete spectrum are computed numerically from
% this signal. The resulting discrete spectrum matches the initially used
% discrete spectrum. The resulting continuous spectrum is close to zero.

clear all;
close all;

%%% Setup parameters %%%

% Given discrete spectrum
bound_states_initial = 1i*sqrt([4, 3, 2, 1] ./2);
norming_constants_initial = complex([1, -1, 1, -1].*[10000, 0.1, 1, 0.001]);

% Time-domain output
D = 1001;         % Number of samples in the time domain
T = [-15 10];     % Location of the 1st and last sample in the time domain

% Nonlinear frequency range of the continuous spectrum computed from the time-
% domain signal with the forward nonlinear Fourier transform routine
XI = [0.5 10];

%%% Step 2: Call the inverse nonlinear Fourier transform %%%

q = mex_fnft_kdvv_inverse([], [], bound_states_initial, norming_constants_initial, D, T);

%%% Step 3: Compute the forward nonlinear Fourier transform %%%
q = double(real(q(:)'));
[contspec_computed, bound_states_computed, norming_constants_computed] = mex_fnft_kdvv(q, T, XI);

%%% Step 4: Plot the results %%%

t = linspace(T(1), T(2), D);

% Time-domain
figure;
plot(t, q);
title('Generated time-domain signal');
xlabel('t');
ylabel('q(t)');

% Discrete spectrum
figure;
stem(imag(bound_states_initial), real(norming_constants_initial), 'o');
hold on;
stem(imag(bound_states_computed), real(norming_constants_computed), 'x');
hold off;
title('Initial and computed bound states and norming constants');
xlabel('Bound states (imaginary part, real part is zero)');
ylabel('Norming constants');
legend('initial', 'computed');

% Continuous spectrum
ep_xi = (XI(2) - XI(1)) / (D - 1);
xi = XI(1):ep_xi:XI(2);

figure;
hmag = subplot(2,1,1);
semilogy(xi, abs(contspec_computed));
title('Computed continuous spectrum (exact solution is zero)');
xlabel('\xi');
ylabel('|r(\xi)|');
hang = subplot(2,1,2);
plot(xi, angle(contspec_computed));
xlabel('\xi');
ylabel('\angle r(\xi)');
linkaxes([hmag,hang],'x');

