%% make_numbers.m -- every number the revised manuscript quotes, in one place.
%  Writes numbers.txt next to this file.  All simulations go through run_case.m
%  and closed_loop_p.slx, i.e. the delivered code.
root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);
fid = fopen(fullfile(root, 'numbers.txt'), 'w');
lg = @(varargin) fprintf(fid, varargin{:});

base = params_default();
Q = base.ac.Q; R0 = base.ac.R; b = base.nom.b; a1 = base.nom.a1; a2 = base.nom.a2;
An = [0 1; -a2 -a1]; B = [0; 1];
P  = care(An, B, Q, R0);
th = [P(1,1); 2*P(1,2); P(2,2)];
lamQ = min(eig(Q)); kap = norm(P*B); ns = norm(th);
Lpsi = 4.2; Mth = 1e-2;

lg('==== parameters ====\n');
lg('beta_val = %.3f  g_M = %g  L_a = %g  nu = %.3f  Ts = %.3f\n', ...
   base.ac.beta_val, base.ac.gM, base.ac.La, base.dob.nu, base.ac.Ts);
lg('P = [%.6f %.6f; %.6f %.6f]  eig(P) = {%.6f, %.6f}\n', P(1,1),P(1,2),P(2,1),P(2,2), ...
   min(eig(P)), max(eig(P)));
lg('Theta* = [%.6f %.6f %.6f]  ||Theta*|| = %.6f  K* = [%.6f %.6f]\n', th, ns, ...
   (B'*P)/R0);
lg('lam_min(Q) = %.6f  kappa_e = ||PB|| = %.6f  c_e = %.6f\n', lamQ, kap, ...
   sqrt(max(eig(P))/min(eig(P))));
lg('closed-loop eig = %.6f +- j%.6f\n', real(eig(An-B*(B'*P))), abs(imag(eig(An-B*(B'*P)))));

% ---- (C1) and the residual set -----------------------------------------
Phi = @(bv, gM) sqrt(lamQ*bv)/(gM*base.ac.La);
ae  = @(bv, gM) (0.5*b*b/R0*Lpsi)^2 * (Mth + Phi(bv,gM))^2;
c1v = @(bv, gM) 2*kap*sqrt(ae(bv,gM));
lg('\n==== (C1) table (lambda_min(Q) = %.6f) ====\n', lamQ);
for bv = [0.05 0.10 0.15 0.30 0.50 0.80]
    if c1v(bv, base.ac.gM) < lamQ, verdict = 'holds'; else, verdict = 'violated'; end
    lg('  beta %.2f  Phi %.4f  a_e %.4e  2k sqrt(a_e) %.4f  slack %.5f  %s\n', ...
       bv, Phi(bv,base.ac.gM), ae(bv,base.ac.gM), c1v(bv,base.ac.gM), ...
       lamQ-c1v(bv,base.ac.gM), verdict);
end
betamax = @(gM) gM^2*(lamQ/(2*kap*0.5*b*b/R0*Lpsi) - Mth)^2/lamQ;
lg('  beta_val^max as a function of g_M: ');
for gM = [2 2.5 3 5 7], lg('g_M=%.1f -> %.4f   ', gM, betamax(gM)); end
lg('\n');

% residual set at the reported margin
av = ae(base.ac.beta_val, base.ac.gM); g1 = kap*sqrt(av);
g2 = 0.25*(lamQ - c1v(base.ac.beta_val, base.ac.gM));
az = (0.5*b*b/R0*Lpsi*2.1)^2 * (1.7e-2)^2;
om = 0.575;
dE = (kap^2/g1)*az + (kap^2/g2)*om^2;
dO = 2*Ps_bo(base)^2*base.dob.nu^5*0.5^2;
al = lamQ - c1v(base.ac.beta_val, base.ac.gM) - g2;
lg('gamma_1 = %.6f  gamma_2 = %.6f  a_z = %.4e  a_s = 0\n', g1, g2, az);
lg('Delta_e = %.4e  Delta_o = %.3e  Delta = %.4e  alpha_e = %.4e\n', dE, dO, dE+dO, al);
R1 = run_case(base);
ce = sqrt(max(eig(P))/min(eig(P)));
lg('c_e*sqrt(Delta/alpha) = %.1f  vs observed max|e1| = %.3e  -> ratio %.2e\n', ...
   ce*sqrt((dE+dO)/al), R1.max_e, ce*sqrt((dE+dO)/al)/R1.max_e);

% ---- nominal run -------------------------------------------------------
t = R1.t; late = t>=25 & t<=30; e1 = R1.x(:,1); e2 = R1.x(:,2);
z1 = R1.xj(:,1); z2 = R1.xj(:,2); wh = R1.xj(:,3);
d  = 0.2*cos(t) + 0.1*sin(3*t);
lg('\n==== nominal run (S1) ====\n');
lg('sigma_e = %.6e (%.6f%%)  max|e1| = %.6e (%.6f%%)  e1(30) = %.6e\n', ...
   R1.sigma_e, R1.sigma_pct, R1.max_e, R1.max_pct, e1(end));
lg('mean(e1) = %.4e   peak|u| = %.4f   RMS(u-u_eq) = %.4f   J = %.6e   updates = %d\n', ...
   mean(e1(late)), R1.peak_u, R1.rms_du, R1.J, R1.n_trig);
lg('|zt1| = %.3e  |zt2| = %.3e  |omt| = %.3e  MAE(om) = %.3e  max|om| = %.4f\n', ...
   max(abs(e1(late)-z1(late))), max(abs(e2(late)-z2(late))), ...
   max(abs(d(late)-wh(late))), mean(abs(d(late)-wh(late))), max(abs(d(late))));
lg('Theta_c(30) = [%.6f %.6f %.6f]   Theta_v(30) = [%.6f %.6f %.6f]\n', ...
   R1.RL(end,4:6), R1.RL(end,1:3));
lg('actor rel err = %.4e   critic rel err = %.4e\n', ...
   sqrt(sum((R1.RL(end,4:6)'-th).^2))/ns, sqrt(sum((R1.RL(end,1:3)'-th).^2))/ns);
nT = sqrt(sum(R1.RL(:,4:6).^2,2));
lg('||Theta_c||: t=0 %.3f  late max %.4f  global max %.3f at t=%.3f\n', ...
   nT(1), max(nT(late)), max(nT), t(find(nT==max(nT),1)));
sg = sqrt(lamQ*base.ac.beta_val)./(base.ac.gM*base.ac.La*max(nT,1e-9));
lg('sigma(t) max = %.4f   sigma_bar = %.4f\n', max(sg), ...
   2*sqrt(lamQ*base.ac.beta_val)/(base.ac.gM*base.ac.La*ns));
% residual delta
u_rl = R1.u - (-wh/b) - 166.3*ones(size(t));
dlt = zeros(size(t));
for k = 1:numel(t)
    ps = [2*z1(k), z2(k), 0; 0, z1(k), 2*z2(k)]';
    xd = An*[z1(k);z2(k)] + B*(b*u_rl(k));
    dlt(k) = R1.RL(k,1:3)*ps*xd + [z1(k) z2(k)]*Q*[z1(k);z2(k)] + R0*u_rl(k)^2;
end
lg('|delta| max: t>=19 %.3e   t>=25 %.3e\n', max(abs(dlt(t>=19))), max(abs(dlt(t>=25))));
tt = t(R1.trig>0.5); dt = diff(tt);
lg('intervals: mean %.4f s  median %.4f  min %.4f  max %.4f  |  frac 1Ts %.3f  frac<=2Ts %.3f\n', ...
   mean(dt), median(dt), min(dt), max(dt), mean(dt<=0.0101), mean(dt<=0.0201));
lg('counts [0,1]=%d [1,5]=%d [5,30]=%d | rate [0,1]=%d Hz  [10,30]=%.1f Hz  [20,30]=%.1f Hz\n', ...
   sum(tt<1), sum(tt>=1&tt<=5), sum(tt>5), sum(tt<1), sum(tt>10&tt<=30)/20, sum(tt>=20)/10);
lg('skip = %.2f%%  mean cost per instant = %.3e of %.3e -> factor %.2f\n', ...
   100*(1-R1.n_trig/3001), 8e3*(R1.n_trig/3001)+2e1*(1-R1.n_trig/3001), 8e3, ...
   8e3/(8e3*(R1.n_trig/3001)+2e1*(1-R1.n_trig/3001)));
% start-up: |z2|>M2 and the first-trigger actor value
lg('|z2|>M2 samples = %d, last at t = %.3f s, |z2|max = %.2f\n', ...
   sum(abs(z2)>base.ac.M2), t(find(abs(z2)>base.ac.M2,1,'last')), max(abs(z2)));
tt1 = tt(1); [~,j] = min(abs(t-tt1));
lg('first trigger t = %.3f s, z1 = %.3f, z2 = %.3f, u_rl = %.3f, u = %.3f\n', ...
   tt1, z1(j), z2(j), u_rl(j), R1.u(j));

% ---- S2 ---------------------------------------------------------------
Ps2 = base; Ps2.plant.ref_amp = 10; Ps2 = params_reinit(Ps2);
R2 = run_case(Ps2);
lg('\n==== S2 ====\n');
lg('sigma_e = %.6e  max|e1| = %.6e  peak|u| = %.4f  updates = %d  u_eq range [%.1f, %.1f]\n', ...
   R2.sigma_e, R2.max_e, R2.peak_u, R2.n_trig, 155.7, 176.9);

% ---- open-loop thickness response to d (for the rejection figure) -----
w = 1.0; H1 = 1/(-w^2 + a2 + 1i*a1*w); H3 = 1/(-9 + a2 + 1i*a1*3);
tt2 = linspace(0, 30, 300001);
ds = 0.2*cos(tt2) + 0.1*sin(3*tt2);
e1o = real(0.2*H1*exp(1i*w*tt2)) + real(0.1*H3*exp(1i*3*tt2));
lg('\n==== open loop ====\n');
lg('d: std %.4e peak %.4e (%.4f%% of 166.3)\n', std(ds), max(abs(ds)), 100*max(abs(ds))/166.3);
lg('e1 induced by d: std %.4e (%.4f%%) peak %.4e (%.4f%%)\n', std(e1o), ...
   100*std(e1o)/166.3, max(abs(e1o)), 100*max(abs(e1o))/166.3);
lg('rejection: std/std %.2f (%.1f dB)   peak/peak %.2f (%.1f dB)\n', ...
   std(e1o)/R1.sigma_e, 20*log10(std(e1o)/R1.sigma_e), ...
   max(abs(e1o))/R1.max_e, 20*log10(max(abs(e1o))/R1.max_e));

% ---- beta sweep (for Fig. 4(d) and Section VI-B) ----------------------
lg('\n==== beta sweep ====\n');
for bv = [0.05 0.10 0.15 0.30 0.50 0.80 1.20]
    Pb = base; Pb.ac.beta_val = bv; Rb = run_case(Pb);
    lb = Rb.t>=25 & Rb.t<=30;
    lg('  beta %.2f  skip %.2f%%  sigma_e %.4e  rmse %.4e  updates %d  peak %.1f\n', ...
       bv, 100*(1-Rb.n_trig/3001), Rb.sigma_e, sqrt(mean(Rb.x(lb,1).^2)), ...
       Rb.n_trig, Rb.peak_u);
end

% ---- nu, Ts, N sweeps -------------------------------------------------
lg('\n==== nu sweep ====\n');
for nv = [0.02 0.03 0.05]
    Pn = base; Pn.dob.nu = nv; Rn = run_case(Pn);
    lg('  nu %.2f sigma_e %.4e  updates %d\n', nv, Rn.sigma_e, Rn.n_trig);
end
lg('==== Ts sweep ====\n');
for tv = [0.005 0.01 0.02]
    Pt = base; Pt.sim.Ts = tv; Pt.ac.Ts = tv; Pt.dob.Ts = tv; Rt = run_case(Pt);
    lg('  Ts %.3f sigma_e %.4e  updates %d\n', tv, Rt.sigma_e, Rt.n_trig);
end
lg('==== N sweep ====\n');
for nax = [5 9]
    Pn = base; g = linspace(-2,2,nax); [XX,YY] = meshgrid(g,g);
    Pn.ac.Data = [XX(:)'; YY(:)']; Pn.ac.N = size(Pn.ac.Data,2);
    Rn = run_case(Pn);
    lg('  N %d sigma_e %.4e  updates %d  weight err %.3e\n', Pn.ac.N, Rn.sigma_e, ...
       Rn.n_trig, norm(Rn.RL(end,4:6)'-th)/ns);
end
fclose(fid);
disp('NUMBERS DONE');

function v = Ps_bo(base)
% ||P_s B_o|| for the scaled observer error, solved here rather than imported
a1 = base.nom.a1; a2 = base.nom.a2; nu = base.dob.nu;
As = [-3 1 0; -(3+nu^2*a2) -nu*a1 1; -1 0 0];
I3 = eye(3);
Ps = reshape((kron(I3,As') + kron(As',I3)) \ (-I3(:)), 3, 3);
v = norm(Ps*[0;0;1]);
end
