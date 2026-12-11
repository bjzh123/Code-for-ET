%PARAMS_REINIT  Recompute the initial state vectors from the parameters.
%
%   P = params_reinit(P) rebuilds plant.x0, dob.x0 and ac.x0 from the current
%   reference, seed and initial-weight flags.  Call it after changing any of
%   them (for instance the zero-initialisation of Theta).

function P = params_reinit(P)
% Recompute the three initial-state vectors from the current parameters
% (call this after changing the weights, the reference or the plant).
y0  = P.plant.y_d + P.plant.ref_amp * sin(0);
dy0 = P.plant.ref_amp * P.plant.ref_omega * cos(0);
P.plant.x0 = [-y0; -dy0];          % [e1(0); e2(0)]
P.dob.x0   = [P.plant.x0; 0];      % [z1; z2; omega_hat]

rng(P.seed, 'twister');
w  = 20 * rand(1, 6);
if P.ac.zero_weights, w = zeros(1, 6); end
G0 = 100 * eye(3);
P.ac.x0 = [w(1:3)'; w(4:6)'; G0(:); zeros(4, 1)];
end