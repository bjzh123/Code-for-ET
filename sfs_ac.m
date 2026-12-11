function [sys, x0, str, ts] = sfs_ac(t, x, u, flag, P)
%SFS_AC  Event-triggered actor-critic block, with the paper's baselines.
%
%   Inputs   4 : z1, z2, omega_hat (observer state), u_comp
%   Outputs 18 : Theta_v(3), Theta_c(3), Gamma(9)      [continuous states]
%                u_total
%                min eig of the data information matrix (diagnostic)
%                trigger flag of the sample (1 = updated, 0 = held)
%   States     : 15 continuous (the weights) + 4 discrete
%                discrete = [e1_latch; e2_latch; u_rl_hold; trigger_flag]
%
%   P.ac.mode selects the controller:
%     'et'    event-triggered learning (paper's controller)
%     'cont'  learning at every sample (trigger removed)
%     'lqr'   u_rl = -K [z1; z2], no learning
%     'dob'   u_rl = 0, no learning (observer alone)
%     'pi'    u_rl = -(kp z1 + ki xi), xi accumulated on the 10 ms grid
%
%   Zero-delay trigger.  The decision is taken by mdlUpdate on the 10 ms
%   grid and its result must act on the integration step that starts at the
%   same instant, but the applied control must lag by one sample - that is
%   what the original model did with its two globals (the weight jump read
%   the global, the output read the discrete state).  The jump therefore uses
%   block-local (persistent) values, the output uses the discrete state.
%   The persistents are reset in mdlInitializeSizes, so successive runs in
%   one process do not share state and parfor workers are independent.
%
%   The weights are frozen between triggers: mdlDerivatives returns zero
%   unless the trigger flag is set; when it is set it returns the right-hand
%   side of the concurrent-learning law, which the fixed-step RK4 solver
%   integrates over one sample - the "jump = one integration step"
%   convention of the paper (Lemma 2(iii)).
%
%   The arithmetic is that of sfun_RL_2.m except for the 1/R factor of the
%   actor and of G (R = 1 in every reported run, where the two are the same),
%   so closed_loop_p.slx reproduces closed_loop.slx bit for bit at R = 1.

persistent u_hold trig_hold e_last u_last xi

switch flag
    case 0
        u_hold = 0; trig_hold = 0; e_last = [0; 0]; u_last = 0; xi = 0;
        [sys, x0, str, ts] = mdlInitializeSizes(P);
    case 1
        sys = mdlDerivatives(t, x, u, P, u_hold, trig_hold);
    case 2
        [sys, u_hold, trig_hold, e_last, u_last, xi] = ...
            mdlUpdate(t, x, u, P, u_hold, e_last, u_last, xi);
    case 3
        sys = mdlOutputs(t, x, u, P, u_hold, trig_hold);
    case {4, 9}
        sys = [];
    otherwise
        error('sfs_ac:flag', 'Unhandled flag %d', flag);
end
end

% ======================================================================
function [sys, x0, str, ts] = mdlInitializeSizes(P)
s = simsizes;
s.NumContStates  = 15;
s.NumDiscStates  = 4;
s.NumOutputs     = 18;
s.NumInputs      = 4;
s.DirFeedthrough = 1;
s.NumSampleTimes = 2;
sys = simsizes(s);
x0  = P.ac.x0;
str = '';
ts  = [0       0;        % continuous: drives mdlDerivatives
       P.ac.Ts 0];       % discrete:   drives mdlUpdate (trigger grid)
end

% ======================================================================
function sys = mdlDerivatives(t, x, u, P, u_hold, trig_hold)
% Learning law, active only on a triggered sample of a learning mode.
if ~trig_hold
    sys = zeros(15, 1);
    return;
end

A = P.ac;
m = P.nom;
b = m.b;
[Qmat, R] = cost_at(t, A);
B = [0; 1];
An = [0 1; -m.a2 -m.a1];

e1_meas = min(max(u(1), -A.M1), A.M1);
e2_meas = min(max(u(2), -A.M2), A.M2);
etrack  = [e1_meas; e2_meas];

Theta_v = x(1:3);
Theta_c = x(4:6);
Gamma   = [x(7)  x(8)  x(9);
           x(10) x(11) x(12);
           x(13) x(14) x(15)];

psi_x = [2*e1_meas, e2_meas, 0; 0, e1_meas, 2*e2_meas]';
Qx    = [e1_meas e2_meas] * Qmat * etrack;
g0    = b;

xdot_nom = An * etrack + B * (g0 * u_hold);
mu  = psi_x * xdot_nom;
rho = 1 + A.gamma * mu' * Gamma * mu;
dt  = Theta_v' * psi_x * xdot_nom + Qx + u_hold * R * u_hold;
Gt  = psi_x * B * g0 / R * g0' * B' * psi_x';

N = A.N;
mui   = zeros(3, 1, N);
rhoi  = zeros(1, N);
di    = zeros(1, N);
Gi    = zeros(3, 3, N);
for i = 1:N
    zi1 = A.Data(1, i);
    zi2 = A.Data(2, i);
    psi_xi  = [2*zi1 zi2 0; 0, zi1, 2*zi2]';
    u_hati  = -0.5 / R * g0 * B' * psi_xi' * Theta_c;
    Vx_hati = Theta_v' * psi_xi;
    xdot_i  = An * [zi1; zi2] + B * (g0 * u_hati);
    mui(:, 1, i) = psi_xi * xdot_i;
    rhoi(1, i)   = 1 + A.gamma * mui(:, 1, i)' * Gamma * mui(:, 1, i);
    di(1, i)     = Vx_hati * xdot_i + [zi1 zi2] * Qmat * [zi1; zi2] ...
                   + u_hati * R * u_hati;
    Gi(:, :, i)  = psi_xi * g0 / R * g0' * psi_xi';
end

temp1 = 0;
for i = 1:N
    temp1 = temp1 + mui(:, 1, i) / rhoi(1, i) * di(1, i);
end
temp2 = 0;
for i = 1:N
    temp2 = temp2 + A.lambda_v2 * (Gi(:, :, i))' * Theta_c ...
            * mui(:, 1, i)' * Theta_v / (4 * N * rhoi(1, i));
end

temp3 = -A.lambda_v1 * Gamma * mu / rho * dt ...
        - A.lambda_v2 / N * Gamma * temp1;
temp4 = -A.lambda_c1 * (Theta_c - Theta_v) - A.lambda_c2 * Theta_c ...
        + A.lambda_v1 * Gt' * Theta_c * mu' / (4 * rho) * Theta_v + temp2;
temp5 = A.beta * Gamma - A.lambda_v1 * Gamma * (mu * mu') * Gamma / (rho^2);
if norm(Gamma) <= A.Gamma_max
    dGamma = reshape(temp5, [], 1);
else
    dGamma = zeros(9, 1);
end
sys = [temp3; temp4; dGamma];
end

% ======================================================================
function [sys, u_hold, trig_hold, e_last, u_last, xi] = mdlUpdate(t, x, u, P, ...
                                                    ~, e_last, u_last, xi)
A = P.ac;

e1_meas = min(max(u(1), -A.M1), A.M1);
e2_meas = min(max(u(2), -A.M2), A.M2);
etrack  = [e1_meas; e2_meas];

Theta_c = [x(4); x(5); x(6)];
psi_x = [2*e1_meas, e2_meas, 0; 0, e1_meas, 2*e2_meas]';
B = [0; 1];
g0 = A.b;
[~, Rcst] = cost_at(t, A);  u_rl_candidate = -0.5 / Rcst * g0 * B' * psi_x' * Theta_c;

switch A.mode
    case 'et'
        wa_norm       = norm(Theta_c) + 1e-6;
        lambda_min_Q  = min(eig(A.Q));
        threshold_val = sqrt(lambda_min_Q * A.beta_val ...
                             / (A.gM^2 * A.La^2 * wa_norm^2)) * norm(etrack);
        if isfinite(A.sigma_cap)
            threshold_val = min(threshold_val, A.sigma_cap * norm(etrack));
        end
        e_trig = e_last - etrack;
        if norm(e_trig)^2 > threshold_val^2
            e_last    = etrack;
            u_last    = u_rl_candidate;
            u_hold    = u_rl_candidate;
            trig_hold = 1;
        else
            u_hold    = u_last;
            trig_hold = 0;
        end
    case 'cont'
        e_last    = etrack;
        u_last    = u_rl_candidate;
        u_hold    = u_rl_candidate;
        trig_hold = 1;
    case 'lqr'
        u_hold    = -(A.K(1) * e1_meas + A.K(2) * e2_meas);
        trig_hold = 0;
    case 'dob'
        u_hold    = 0;
        trig_hold = 0;
    case 'pi'
        xi        = xi + e1_meas * A.Ts;
        u_hold    = -(A.Kpi(1) * e1_meas + A.Kpi(2) * xi);
        trig_hold = 0;
    case 'piaw'
        % Conditional clamping of the integrator: xi is held inside the range
        % in which the integral contribution ki*xi stays below the feedforward
        % command y_d that it complements, so the integrator cannot wind up
        % over the start-up transient.
        xi        = min(max(xi + e1_meas * A.Ts, -A.Ximax), A.Ximax);
        u_hold    = -(A.Kpi(1) * e1_meas + A.Kpi(2) * xi);
        trig_hold = 0;
    otherwise
        error('sfs_ac:mode', 'Unknown mode "%s"', A.mode);
end
sys = [e_last; u_hold; trig_hold];
end

% ======================================================================
function sys = mdlOutputs(t, x, u, P, u_hold, trig_hold)
A = P.ac;
B = [0; 1];
g0 = A.b;
An = [0 1; -P.nom.a2 -P.nom.a1];

u_comp = u(4);
u_eq   = feedforward(t, P.plant);
% 'et' keeps the original implementation's one-sample lag between the trigger
% and the applied control (the held value is latched at the trigger and acts
% from the next instant).  The baselines are digital controllers applied at
% the sample in which they are computed.
if strcmp(A.mode, 'et')
    u_applied = x(18);
else
    u_applied = u_hold;
end
sys = [x(1:15); u_applied + u_comp + u_eq];

if A.report_mineig
    Theta_c = [x(4); x(5); x(6)];
    Gamma   = [x(7) x(8) x(9); x(10) x(11) x(12); x(13) x(14) x(15)];
    [~, Rcst] = cost_at(t, A);
    N = A.N;
    acc = 0;
    for i = 1:N
        zi1 = A.Data(1, i);
        zi2 = A.Data(2, i);
        psi_xi = [2*zi1 zi2 0; 0, zi1, 2*zi2]';
        u_hati = -0.5 / Rcst * g0 * B' * psi_xi' * Theta_c;
        xdot_i = An * [zi1; zi2] + B * (g0 * u_hati);
        mui    = psi_xi * xdot_i;
        rhoi   = 1 + A.gamma * mui' * Gamma * mui;
        acc = acc + 1/N * (mui * mui') / rhoi;
    end
    sys(17) = min(eig(acc));
else
    sys(17) = 0;
end
sys(18) = trig_hold;
end

% ======================================================================
function [Q, R] = cost_at(t, A)
if isfinite(A.t_switch) && t >= A.t_switch
    Q = A.Q2; R = A.R2;
else
    Q = A.Q;  R = A.R;
end
end

function u_eq = feedforward(t, q)
y  = q.y_d + q.ref_amp * sin(q.ref_omega * t);
dy = q.ref_amp * q.ref_omega * cos(q.ref_omega * t);
dd = -q.ref_amp * q.ref_omega^2 * sin(q.ref_omega * t);
u_eq = (dd + q.a1 * dy + q.a2 * y) / q.b;
end
