function [sys, x0, str, ts] = sfs_dob(t, x, u, flag, P)
%SFS_DOB  Third-order extended state observer, output-feedback form.
%
%   z1_dot = z2 + (L1/nu) (e1m - z1)
%   z2_dot = omega_hat + (L2/nu^2)(e1m - z1) + f0 + g0 (u - u_eq)
%   omega_hat_dot = (L3/nu^3)(e1m - z1)
%
%   Inputs   2 : e1 (measured thickness error), u_total
%   Outputs  4 : z1, z2, omega_hat, u_comp = -enable*sat(omega_hat)/b
%   States   3 : z1, z2, omega_hat
%
%   The measured error e1 receives the camera noise of P.dob.noise, held
%   constant over each 10 ms sample (the twin's convention).  The nominal
%   model used in f0, g0 is P.nom, so a plant/nominal mismatch is possible.

switch flag
    case 0
        [sys, x0, str, ts] = mdlInitializeSizes(P);
    case 1
        sys = mdlDerivatives(t, x, u, P);
    case 3
        sys = mdlOutputs(t, x, u, P);
    case {2, 4, 9}
        sys = [];
    otherwise
        error('sfs_dob:flag', 'Unhandled flag %d', flag);
end
end

% ----------------------------------------------------------------------
function [sys, x0, str, ts] = mdlInitializeSizes(P)
s = simsizes;
s.NumContStates  = 3;
s.NumDiscStates  = 0;
s.NumOutputs     = 4;
s.NumInputs      = 2;
s.DirFeedthrough = 1;
s.NumSampleTimes = 1;
sys = simsizes(s);
x0  = P.dob.x0;
str = '';
ts  = [0 0];
end

% ----------------------------------------------------------------------
function sys = mdlDerivatives(t, x, u, P)
d = P.dob;
m = P.nom;
u_eq = feedforward(t, P.plant);

e1 = u(1) + noise_at(t, d);
u_total = u(2);
z1 = x(1);
z2 = x(2);

f0 = -m.a1 * z2 - m.a2 * z1;
g0 = m.b;
f0 = min(max(f0, -d.Mf), d.Mf);
g0 = min(max(g0, -d.Mg), d.Mg);

e = e1 - z1;
sys = [z2 + d.L(1) / d.nu * e;
       x(3) + d.L(2) / d.nu^2 * e + f0 + g0 * (u_total - u_eq);
       d.L(3) / d.nu^3 * e];
end

% ----------------------------------------------------------------------
function sys = mdlOutputs(~, x, ~, P)
d = P.dob;
z1 = x(1);
z2 = x(2);
w  = x(3);
wc = min(max(w, -d.M3), d.M3);
sys = [z1; z2; w; -d.enable * wc / P.nom.b];
end

% ----------------------------------------------------------------------
function v = noise_at(t, d)
if isempty(d.noise) || d.noise_sigma <= 0
    v = 0;
    return;
end
k = round(t / d.Ts) + 1;                 % 10 ms piecewise-constant noise
k = min(max(k, 1), numel(d.noise));
v = d.noise(k);
end

function u_eq = feedforward(t, q)
y  = q.y_d + q.ref_amp * sin(q.ref_omega * t);
dy = q.ref_amp * q.ref_omega * cos(q.ref_omega * t);
dd = -q.ref_amp * q.ref_omega^2 * sin(q.ref_omega * t);
u_eq = (dd + q.a1 * dy + q.a2 * y) / q.b;
end
