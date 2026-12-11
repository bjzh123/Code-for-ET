function [sys, x0, str, ts] = sfs_plant(t, x, u, flag, P)
%SFS_PLANT  Design model of the thickness dynamics in error coordinates.
%
%   e1_dot = e2
%   e2_dot = -a1 e2 - a2 e1 + b (u - u_eq(t)) + d(t)
%
%   Input    1  : u_total          composite command
%   Outputs  3  : e1, e2, d        (d only for logging)
%   States   2  : e1, e2
%
%   All parameters arrive as one struct (block parameter "P"), so the block
%   keeps no state outside its continuous state vector and no global.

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
        error('sfs_plant:flag', 'Unhandled flag %d', flag);
end
end

% ----------------------------------------------------------------------
function [sys, x0, str, ts] = mdlInitializeSizes(P)
s = simsizes;
s.NumContStates  = 2;
s.NumDiscStates  = 0;
s.NumOutputs     = 3;
s.NumInputs      = 1;
s.DirFeedthrough = 1;
s.NumSampleTimes = 1;
sys = simsizes(s);
x0  = P.plant.x0;
str = '';
ts  = [0 0];
end

% ----------------------------------------------------------------------
function sys = mdlDerivatives(t, x, u, P)
q = P.plant;
u_eq = feedforward(t, q);
d    = disturbance(t, q);
sys  = [x(2);
        -q.a1 * x(2) - q.a2 * x(1) + q.b * (u - u_eq) + d];
end

% ----------------------------------------------------------------------
function sys = mdlOutputs(t, x, ~, P)
sys = [x(1); x(2); disturbance(t, P.plant)];
end

% ----------------------------------------------------------------------
function y = disturbance(t, q)
y = q.d_cos(1) * cos(q.d_cos(2) * t) + q.d_sin(1) * sin(q.d_sin(2) * t);
end

function u_eq = feedforward(t, q)
y  = q.y_d + q.ref_amp * sin(q.ref_omega * t);
dy = q.ref_amp * q.ref_omega * cos(q.ref_omega * t);
dd = -q.ref_amp * q.ref_omega^2 * sin(q.ref_omega * t);
u_eq = (dd + q.a1 * dy + q.a2 * y) / q.b;
end
