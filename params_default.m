function P = params_default()
%PARAMS_DEFAULT  All parameters of one closed-loop simulation, in one struct.
%
%   P = params_default() returns the nominal configuration of the paper:
%   design model a1 = 1.5, a2 = 1, b = 1; ESO with L = [3 3 1], nu = 0.03;
%   event-triggered actor-critic with the constants of Section IV; the
%   periodic disturbance 0.2 cos(t) + 0.1 sin(3t); the set point 166.3
%   (5 um wet thickness); T_s = 0.01 s, 30 s horizon.
%
%   Fields
%     P.plant  the true plant (may differ from the nominal model: mismatch)
%     P.nom    the nominal model the observer and the learning module know
%     P.dob    observer parameters, measurement noise, compensation enable
%     P.ac     learning parameters and controller mode
%     P.sim    horizon, sample time, seed
%
%   P.ac.mode selects what the actor-critic block does:
%     'et'    event-triggered learning (the paper's controller)
%     'cont'  learning at every sample (trigger removed)
%     'lqr'   fixed linear-quadratic gain on the observer state, no learning
%     'dob'   no learned input at all (observer alone)
%     'pi'    discrete PI on the observer state, no learning, no anti-windup
%     'piaw'  the same PI with the integrator clamped (|ki*xi| <= y_d)
%
%   There are no globals anywhere in the model, so cases can be run with
%   Simulink.SimulationInput, in a loop or with parfor.

% ------------------------------------------------------------------ true plant
P.plant.a1 = 1.5;          % coefficient of e2
P.plant.a2 = 1.0;          % coefficient of e1
P.plant.b  = 1.0;          % input gain
P.plant.y_d = 166.3;       % set point (mean grey counts, = 5 um wet thickness)
P.plant.ref_amp = 0;       % reference amplitude (0 = constant set point)
P.plant.ref_omega = 0.5;   % reference frequency, rad/s
P.plant.d_cos = [0.2 1.0]; % disturbance: amp*cos(freq*t)
P.plant.d_sin = [0.1 3.0]; % disturbance: amp*sin(freq*t)

% ------------------------------------------------------- nominal model (design)
P.nom = struct('a1', P.plant.a1, 'a2', P.plant.a2, 'b', P.plant.b);

% ------------------------------------------------------------------ observer
P.dob.L  = [3; 3; 1];      % error-feedback gains of the third-order ESO
P.dob.nu = 0.03;           % bandwidth parameter (poles at -1/nu)
P.dob.Mf = 200;            % saturation of f0 inside the observer
P.dob.Mg = 3;              % saturation of g0 inside the observer
P.dob.M1 = 200;            % saturation of z1 fed to the learning module
P.dob.M3 = 50;             % saturation of omega_hat in the compensation
P.dob.enable = 1;          % 0: no compensation (isolates the DOB)
P.dob.noise_sigma = 0;     % camera noise on the thickness measurement, counts
P.dob.noise_seed = 7;
P.dob.noise = [];          % filled below from the seed

% ------------------------------------------------------------------ actor-critic
P.ac.mode = 'et';
P.ac.b       = P.nom.b;    % nominal input gain used by the learning module
P.ac.R       = 1;          % control weight (the study runs at R = 1)
P.ac.Q       = [2 1; 1 1]; % state weight
P.ac.lambda_v1 = 1;
P.ac.lambda_v2 = 4;
P.ac.lambda_c1 = 80;
P.ac.lambda_c2 = 0.2;
P.ac.gamma     = 0.5;      % relaxation factor of rho
P.ac.beta      = 120;      % adaptation-gain forcing
P.ac.Gamma_max = 2000;     % projection bound on Gamma
P.ac.M1        = 200;      % saturation of z1 at the learning input
P.ac.M2        = 50;       % saturation of z2 at the learning input
P.ac.beta_val  = 0.15;     % triggering margin (the reported run; (C1) holds here)
P.ac.gM        = 3;        % margin constant
P.ac.La        = 1;        % margin normalisation
P.ac.sigma_cap = inf;      % cap on sigma (set to sigmabar for Theta(0)=0)
P.ac.t_switch  = inf;      % time of the cost change (inf = never)
P.ac.Q2        = [];       % cost after the switch
P.ac.R2        = [];
P.ac.report_mineig = false;% min-eig diagnostic (costly; not needed for tables)
P.ac.Ts        = 0.01;     % discrete sample time of the trigger logic
P.ac.zero_weights = false; % start from Theta(0) = 0

% Gains of the two baselines (ARE solutions of the design model, verified in
% the offline twin (twin.py, are_gain): K = [Theta2/2, Theta3] for Q, R above.
P.ac.K   = lqr_gain(P.ac.Q, P.ac.R, P.nom);
P.ac.Kpi = pi_gain(P.nom);   % [kp, ki] of the PI baseline
% Anti-windup variant of the PI baseline: the integrator state is clamped so
% that the integral contribution ki*xi cannot exceed the feedforward command
% it complements, i.e. |ki*xi| <= y_d.
P.ac.Ximax = P.plant.y_d / P.ac.Kpi(2);

% ------------------------------------------------------------------ offline set
g = -2:0.5:2;
[XX, YY] = meshgrid(g, g);
P.ac.Data = [XX(:)'; YY(:)'];   % 2 x 81, same grid and order as main.m
P.ac.N    = size(P.ac.Data, 2);

% ------------------------------------------------------------------ simulation
P.sim.T  = 30;             % horizon, s
P.sim.Ts = 0.01;           % fixed step, s
P.seed   = 25;             % random seed of the initial weights
P.dob.Ts = P.sim.Ts;       % noise hold time

% --------------------------------------------------- measurement noise sequence
n = round(P.sim.T / P.sim.Ts) + 2;
P.dob.noise = noise_sequence(P.dob.noise_seed, n, P.dob.noise_sigma);

% ------------------------------------------------------------------ initial state
P = params_reinit(P);
end

% ======================================================================

function v = noise_sequence(seed, n, sigma)
if sigma <= 0
    v = zeros(n, 1);
    return;
end
rs = RandStream('mt19937ar', 'Seed', seed);
v = sigma * randn(rs, n, 1);
end

function K = lqr_gain(Q, R, nom)
% K = R \ B' P with P solving the CARE of the design model.
An = [0 1; -nom.a2 -nom.a1];
B  = [0; 1];
try
    P = care(An, B, Q, R);
    K = (B' * P) / R;
catch
    % fallback: the values of the study (Q = [2 1; 1 1], R = 1)
    K = [0.732050807568877, 0.6711981980320801];
end
K = K(:)';
end

function kpki = pi_gain(nom)
% Gains of the PI baseline: the linear-quadratic solution of the design model
% augmented with an integrator on e1 (Q_a = diag(2, 1, 20), R_a = 1).
Aa = [0 1 0; -nom.a2 -nom.a1 0; 1 0 0];
Ba = [0; 1; 0];
Qa = diag([2 1 20]);
try
    Pa = care(Aa, Ba, Qa, 1);
    K  = (Ba' * Pa) / 1;
    kpki = [K(1), K(3)];
catch
    kpki = [4.9533960762175395, 4.472135954999587];
end
end
