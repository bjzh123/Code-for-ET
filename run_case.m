function R = run_case(P, mdl, cost, win)
%RUN_CASE  Run one closed-loop configuration and return the paper's metrics.
%
%   R = run_case(P)              nominal metric window [25,30] s, cost P.ac
%   R = run_case(P, mdl)         run another model name
%   R = run_case(P, mdl, cost)   cost struct with fields Q, R used for J
%   R = run_case(P, mdl, cost, win)  metric window [win(1), win(2)]
%
%   Returns sigma_e (std of e1), max |e1|, both in counts and as % of the set
%   point, RMS(u-u_eq), J, the number of weight updates, the peak |u|, and the
%   raw logs t, x, xj, u, RL, trig.

if nargin < 2 || isempty(mdl),  mdl = 'closed_loop_p'; end
if nargin < 3 || isempty(cost), cost = struct('Q', P.ac.Q, 'R', P.ac.R); end
if nargin < 4 || isempty(win),  win = [25 30]; end
here = fileparts(mfilename('fullpath'));
addpath(here);

in = Simulink.SimulationInput(mdl);
in = in.setVariable('Psim', P);
in = in.setModelParameter('FixedStep', num2str(P.sim.Ts));
in = in.setModelParameter('ReturnWorkspaceOutputs', 'on');
out = sim(in);

t  = out.get('t');  t = t(:);  n = numel(t);
x  = reshape(out.get('x'),  n, []);
xj = reshape(out.get('xj'), n, []);
RL = reshape(out.get('RL'), n, []);
u  = out.get('u');  u = u(:);
tr = out.get('trig'); tr = tr(:);

e1 = x(:, 1);
w3 = min(max(xj(:, 3), -P.dob.M3), P.dob.M3);
u_comp = -P.dob.enable * w3 / P.nom.b;
u_rl = u - u_comp - feedforward(t, P.plant);

late = t >= win(1) & t <= win(2);
ev = [e1, x(:, 2)];
stage = sum((ev * cost.Q) .* ev, 2) + cost.R * u_rl.^2;

R.sigma_e   = std(e1(late));
R.sigma_pct = 100 * R.sigma_e / P.plant.y_d;
R.max_e     = max(abs(e1(late)));
R.max_pct   = 100 * R.max_e / P.plant.y_d;
R.rms_du    = sqrt(mean((u(late) - feedforward(t(late), P.plant)).^2));
R.J         = trapz(t(late), stage(late));
R.n_trig    = sum(tr > 0.5);
R.peak_u    = max(abs(u));
R.e_end     = e1(end);
R.e_mean    = mean(e1(late));                     % steady-state offset on the window
R.iae       = trapz(t(late), abs(e1(late)));      % integral absolute error
R.u2        = trapz(t(late), (u(late) - feedforward(t(late), P.plant)).^2); % control effort
R.t = t; R.x = x; R.xj = xj; R.u = u; R.RL = RL; R.trig = tr;
end

function u_eq = feedforward(t, q)
y  = q.y_d + q.ref_amp * sin(q.ref_omega * t);
dy = q.ref_amp * q.ref_omega * cos(q.ref_omega * t);
dd = -q.ref_amp * q.ref_omega.^2 * sin(q.ref_omega * t);
u_eq = (dd + q.a1 * dy + q.a2 * y) / q.b;
end
