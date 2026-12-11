%% check_gM.m -- reproduce three numbers of the paper that run_tables.m only
%  prints or that are not stored in tables_simulink.mat:
%    (1) beta_val = 0.15, g_M = 5 / 7  ->  skips 36% / 24%, sigma_e to 0.1%
%    (2) beta_val = 0.80, g_M = 7      ->  (C1) holds, skips 58.1%, sigma_e 5.760e-3
%    (3) Assumption 6: |f0| = |-a1 z2 - a2 z1| <= 177.9
%    (4) Assumption 8: |delta(t)| <= 2.2e-6 for t >= 19 s
%  Writes aiwork/numbers_gM.txt

root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);
base = params_default();
b = base.nom.b;

fid = fopen(fullfile(root, 'aiwork', 'numbers_gM.txt'), 'w');
lg = @(varargin) fprintf(fid, varargin{:});

lg('=== (1),(2) g_M scan, as run_tables/run_gM prints it ===\n');
for bv = [0.80 0.15]
    for gM = [3 5 7]
        P = base; P.ac.gM = gM; P.ac.beta_val = bv;
        R = run_case(P);
        lg('beta_val %.2f, g_M %g : skip %.2f%%, sigma_e %.4e, updates %d, peak %.1f\n', ...
           bv, gM, 100*(1 - R.n_trig/3001), R.sigma_e, R.n_trig, R.peak_u);
    end
end

lg('\n=== (3),(4) nominal run ===\n');
R  = run_case(base);
z1 = R.xj(:,1); z2 = R.xj(:,2); w  = R.xj(:,3);
f0 = -base.nom.a1*z2 - base.nom.a2*z1;
[fm, im] = max(abs(f0));
lg('max |f0| = %.2f at t = %.3f s (paper 177.9 < M_f = 200)\n', fm, R.t(im));
lg('max |z1| = %.2f, max |z2| = %.2f\n', max(abs(z1)), max(abs(z2)));

% residual of the Bellman equation along the reported run:
%   delta = Theta_v(t)' psi_x(e_hat) e_hat_dot_nom + e_hat' Q e_hat + R u_rl^2
u_eq = base.plant.y_d / b;                 % constant set point of scenario S1
u_rl = R.u - u_eq + w / b;                 % u = u_rl + u_comp + u_eq, u_comp = -w/b
n = numel(R.t);
dl = zeros(n, 1);
for k = 1:n
    e = [min(max(z1(k), -base.ac.M1), base.ac.M1);
         min(max(z2(k), -base.ac.M2), base.ac.M2)];
    psi_x = [2*e(1), e(2), 0; 0, e(1), 2*e(2)]';
    edot  = [0 1; -base.nom.a2 -base.nom.a1]*e + [0; 1]*b*u_rl(k);
    dl(k) = R.RL(k,1:3)*psi_x*edot + e'*base.ac.Q*e + base.ac.R*u_rl(k)^2;
end
for tt = [10 15 19 20 25]
    lg('max |delta| over t >= %2d s : %.3e\n', tt, max(abs(dl(R.t >= tt))));
end
lg('max |delta| over the whole run : %.3e\n', max(abs(dl)));
fclose(fid);
type(fullfile(root, 'aiwork', 'numbers_gM.txt'));
disp('CHECK DONE');
