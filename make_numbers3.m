%% make_numbers3.m -- start-up and disturbance-channel numbers.
root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);
fid = fopen(fullfile(root, 'numbers3.txt'), 'w');
lg = @(varargin) fprintf(fid, varargin{:});
base = params_default();
R1 = run_case(base);
t = R1.t; wh = R1.xj(:,3); z1 = R1.xj(:,1); z2 = R1.xj(:,2);

[mw, iw] = max(abs(wh));
lg('max |omega_hat| over the run = %.3f at t = %.3f s\n', mw, t(iw));
lg('max |omega_hat| for t >= 5 s = %.4f ; for t >= 25 s = %.4f\n', ...
   max(abs(wh(t>=5))), max(abs(wh(t>=25))));
lg('max |u| = %.2f at t = %.3f s (%.1f%% of the feedforward 166.3)\n', ...
   R1.peak_u, t(abs(R1.u)==R1.peak_u), 100*R1.peak_u/166.3);
[~, ip] = max(abs(R1.u));
u_eq = 166.3;
u_rl = R1.u - (-wh/base.nom.b) - u_eq;
lg('at the peak: u = %.2f, u_rl = %.2f, u_comp = %.2f, u_eq = %.2f\n', ...
   R1.u(ip), u_rl(ip), -wh(ip)/base.nom.b, u_eq);
lg('max u_comp over the run = %.2f (at t = %.3f s) ; for t >= 5 s = %.3f\n', ...
   max(abs(wh/base.nom.b)), t(abs(wh)==mw), max(abs(wh(t>=5))/base.nom.b));
lg('max |z2| = %.2f ; max |z1| = %.3f\n', max(abs(z2)), max(abs(z1)));

% zero-initialised variant
sb = 2*sqrt(min(eig(base.ac.Q))*base.ac.beta_val)/(base.ac.gM*base.ac.La* ...
     norm([1.2606255922935565;1.464101615137754;0.6711981980320801]));
Pz = base; Pz.ac.sigma_cap = sb; Pz.ac.zero_weights = true; Pz = params_reinit(Pz);
Rz = run_case(Pz);
lg('\nzero-initialised, capped: peak |u| = %.2f (%.1f%% of feedforward), sigma_e = %.4e, updates = %d\n', ...
   Rz.peak_u, 100*Rz.peak_u/166.3, Rz.sigma_e, Rz.n_trig);

% S2
Ps = base; Ps.plant.ref_amp = 10; Ps = params_reinit(Ps);
R2 = run_case(Ps);
lg('S2: peak |u| = %.2f, sigma_e = %.6e, updates = %d, e2(0) = -5\n', ...
   R2.peak_u, R2.sigma_e, R2.n_trig);

% LQR + DOB peak, for the comparison
Rl = run_case(setmode_(base, 'lqr'));
lg('LQR + DOB: peak |u| = %.2f, sigma_e = %.6e, J = %.4e\n', Rl.peak_u, Rl.sigma_e, Rl.J);
fclose(fid);
disp('NUMBERS3 DONE');
function P = setmode_(P, m), P.ac.mode = m; end
