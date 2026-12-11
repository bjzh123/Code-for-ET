%% make_numbers2.m -- the remaining numbers (observer/weight dynamics, M_e, tables).
%  Writes numbers2.txt.  Run after run_tables.m (it reprints those tables).
root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);
fid = fopen(fullfile(root, 'numbers2.txt'), 'w');
lg = @(varargin) fprintf(fid, varargin{:});
base = params_default();
An = [0 1; -base.nom.a2 -base.nom.a1]; B = [0; 1];
Pm = care(An, B, base.ac.Q, base.ac.R); th = [Pm(1,1); 2*Pm(1,2); Pm(2,2)];
ns = norm(th);
R1 = run_case(base);
t = R1.t;

% ---- convergence time course ------------------------------------------
ev = sqrt(sum((R1.RL(:,1:3) - th').^2, 2))/ns;
ec = sqrt(sum((R1.RL(:,4:6) - th').^2, 2))/ns;
lg('==== convergence ====\n');
for tk = [5 10 15 20 25 30]
    [~, i] = min(abs(t - tk));
    lg('  t = %4.0f s   ||Tv-T*||/||T*|| = %.3e   ||Tc-T*||/||T*|| = %.3e\n', ...
       tk, ev(i), ec(i));
end
i1 = find(ec <= 1e-2, 1);
lg('  ||Tc-T*|| (absolute) first <= 1e-2 at t = %.2f s\n', t(i1));
i2 = find(ec <= 5e-3, 1);
lg('  ||Tc-T*|| (absolute) first <= 5e-3 at t = %.2f s\n', t(i2));
lg('  max ||Tc-T*||/||T*|| = %.3f at t = %.2f s\n', max(ec), t(find(ec==max(ec),1)));
gain = [R1.RL(end,5)/2, R1.RL(end,6)];
lg('  learned gain = [%.6f %.6f]  optimal = [%.6f %.6f]  rel err %.3e %.3e\n', ...
   gain, (B'*Pm)/base.ac.R, abs(gain - (B'*Pm)/base.ac.R)./((B'*Pm)/base.ac.R));
lg('  lambda_c2/(lambda_c1+lambda_c2) = %.4e\n', base.ac.lambda_c2/(base.ac.lambda_c1+base.ac.lambda_c2));

% ---- ||Theta_c|| over the ultimate window ------------------------------
nT = sqrt(sum(R1.RL(:,4:6).^2, 2));
lg('  max ||Theta_c|| for t >= 20 s = %.4f ; for t >= 15 s = %.4f\n', ...
   max(nT(t>=20)), max(nT(t>=15)));

% ---- M_e: sup of the rate of the saturated observer state -------------
s1 = min(max(R1.xj(:,1), -base.ac.M1), base.ac.M1);
s2 = min(max(R1.xj(:,2), -base.ac.M2), base.ac.M2);
d1 = gradient(s1, t); d2 = gradient(s2, t);
me = sqrt(d1.^2 + d2.^2);
[mx, im] = max(me);
lg('\n==== M_e ====\n');
lg('  sup ||d(sat z)/dt|| = %.4e at t = %.3f s | settled (t>=5) sup = %.4e\n', ...
   mx, t(im), max(me(t>=5)));

% ---- start-up peak decomposition --------------------------------------
tt = t(R1.trig>0.5);
u_eq = 166.3;
lg('\n==== start-up ====\n');
[~, ip] = max(abs(R1.u));
lg('  peak |u| = %.3f at t = %.3f s\n', R1.peak_u, t(ip));
for k = 1:3
    [~, j] = min(abs(t - tt(k)));
    thc = R1.RL(j,4:6);
    url = -0.5*(R1.xj(j,1)*thc(2) + 2*R1.xj(j,2)*thc(3));
    lg('  trigger %d at t = %.3f s : z1 = %8.3f z2 = %7.3f  Tc2 = %6.3f  u_rl = %8.3f  u = %8.3f\n', ...
       k, t(j), R1.xj(j,1), R1.xj(j,2), thc(2), url, R1.u(j));
end
lg('  triggers in the first second: %d\n', sum(tt<1));

% ---- observer error at the second boundary ---------------------------
late = t>=25 & t<=30;
d = 0.2*cos(t) + 0.1*sin(3*t);
lg('\n==== observer ====\n');
lg('  |zt1| %.3e |zt2| %.3e |omt| %.3e MAE %.3e ; max|d| = %.4f\n', ...
   max(abs(R1.x(:,1)-R1.xj(:,1))), max(abs(R1.x(:,2)-R1.xj(:,2))), ...
   max(abs(d(late)-R1.xj(late,3))), mean(abs(d(late)-R1.xj(late,3))), max(abs(d)));

% ---- the tables, reprinted --------------------------------------------
S = load(fullfile(root, 'tables_simulink.mat'));
lg('\n==== TABLE IV ====\n');
for i = 1:numel(S.T4)
    s = S.T4(i);
    lg('%-30s %8.2f (%8.5f) %8.2f (%8.5f) %9.1f %8.3f %11.4e %5d\n', s.name, ...
       1e3*s.sigma, s.sigma_pct, 1e3*s.max, s.max_pct, s.peak, s.rms_du, s.J, s.n_trig);
end
lg('\n==== TABLE V ====\n');
for i = 1:numel(S.T5)
    lg('%-22s %7.2f %7.2f %7.3f %5d   [range %.2f - %.2f over %d draws]\n', ...
       S.T5(i).case, 1e3*S.T5(i).sigma_et, 1e3*S.T5(i).sigma_lqr, ...
       S.T5(i).rms_du, round(S.T5(i).n_trig), 1e3*S.T5(i).sigma_et_min, ...
       1e3*S.T5(i).sigma_et_max, S.T5(i).n_seeds);
end
lg('\n==== re-weighting (Q -> 3Q) ====\n');
lg('  J_et %.4e  J_old %.4e  J_sched %.4e  recovered %.1f%%  old worse %.1f%%\n', ...
   S.RW.J_et, S.RW.J_lqr_old, S.RW.J_lqr_sched, S.RW.recovered, S.RW.old_worse);
lg('  sigma_et %.4e (%.4f%%)  updates %d  dist to new optimum %.3e\n', ...
   S.RW.sigma_et, S.RW.sigma_pct_et, S.RW.n_trig, S.RW.dist_new);
lg('  Theta*_new = [%.6f %.6f %.6f]\n', S.RW.theta_new);
lg('\n==== TABLE VI ====\n');
for i = 1:numel(S.RS)
    lg('  R %.1f  sigma %.3f  max %.3f  peak %.1f  upd %d  dist %.3e\n', ...
       S.RS(i).R, 1e3*S.RS(i).sigma, 1e3*S.RS(i).max, S.RS(i).peak, ...
       S.RS(i).n_trig, S.RS(i).dist);
end
lg('  mid-run switch:\n');
for i = 1:numel(S.RSW)
    lg('    1 -> %g : J_et %.4e old %.4e sched %.4e recovered %.1f%% old worse %.1f%% dist %.3e sigma %.3e\n', ...
       S.RSW(i).R2, S.RSW(i).J_et, S.RSW(i).J_old, S.RSW(i).J_sched, ...
       S.RSW(i).recovered, S.RSW(i).old_worse, S.RSW(i).dist, S.RSW(i).sigma);
end
lg('\n==== sweeps ====\n');
sb = S.SW.beta;
for i = 1:numel(sb)
    lg('  beta %.2f skip %.2f%% sigma %.4e rmse %.4e upd %d\n', sb(i).beta, ...
       sb(i).skip_pct, sb(i).sigma, sb(i).rmse, sb(i).n_trig);
end
fclose(fid);
disp('NUMBERS2 DONE');
