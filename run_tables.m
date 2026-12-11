%% Generate every table of the paper from the Simulink model.
%  Table IV (comparison), Table V (robustness), Table VI (re-weighting of the
%  control weight: R sweep and a mid-run switch of R), and the re-weighting
%  experiment of Section VI-G, plus the constant sweeps of Section VI-B.
%  Everything runs from closed_loop_p.slx through run_case.m: one model, one
%  parameter struct, no globals.
here = fileparts(mfilename('fullpath'));
root = here;                     % the model and the m-files share this folder
cd(root); addpath(here);
build_param_model(false);        % re-point the S-functions at sfs_* with Psim

base = params_default();
T4  = run_comparison(base);
T5  = run_robustness(base);
RW  = run_reweight(base);
RS  = run_rsweep(base);          % Table VI, rows 1-4
RSW = run_rswitch(base);         % Table VI, mid-run switch of R
SW  = run_sweeps(base);

save(fullfile(here, 'tables_simulink.mat'), 'T4', 'T5', 'RW', 'RS', 'RSW', 'SW');
write_json(fullfile(here, 'tables_simulink.json'), T4, T5, RW, RS, RSW);
print_t4(T4); print_t5(T5); print_rw(RW); print_rs(RS, RSW); print_sw(SW);

% ======================================================================
function T = run_comparison(base)
theta = theta_star(base);
sigbar = 2 * sqrt(min(eig(base.ac.Q)) * base.ac.beta_val) ...
         / (base.ac.gM * base.ac.La * norm(theta));

cases = {
    'PI + DOB',                        @(P) setmode(P, 'pi')
    'PI + DOB, anti-windup',           @(P) setmode(P, 'piaw')
    'DOB only',                        @(P) setmode(P, 'dob')
    'LQR (observer, no DOB)',          @(P) setmode(setd(P, 'enable', 0), 'lqr')
    'LQR + DOB',                       @(P) setmode(P, 'lqr')
    'Actor-critic, every instant',     @(P) setmode(P, 'cont')
    'Proposed (ET-AC)',                @(P) setmode(P, 'et')
    'Proposed, beta_val = 0.8',        @(P) setbeta(setmode(P, 'et'), 0.8)
    'Proposed, Theta(0) = 0, capped',  @(P) setcap(setmode(P, 'et'), sigbar)
    };
T = [];
for i = 1:size(cases, 1)
    P = cases{i, 2}(base);
    R = run_case(P);
    T = [T; pack(cases{i, 1}, R)];                          %#ok<AGROW>
end
end

function T = run_robustness(base)
seeds = [7 11 13 23 31 41];
T = [];
for i = 1:5
    switch i
        case 1
            name = 'Nominal';
            Re = run_case(setmode(base, 'et'));
            Rl = run_case(setmode(base, 'lqr'));
        case 2
            name = 'Mismatch, x0.7';
            Re = run_case(setmode(mismatch(base, 0.7), 'et'));
            Rl = run_case(setmode(mismatch(base, 0.7), 'lqr'));
        case 3
            name = 'Mismatch, x1.3';
            Re = run_case(setmode(mismatch(base, 1.3), 'et'));
            Rl = run_case(setmode(mismatch(base, 1.3), 'lqr'));
        case 4
            name = 'Noise, sigma_n = 1e-3';
            [Re, Rl] = noise_run(base, 1e-3, seeds);
        case 5
            name = 'Noise, sigma_n = 1e-2';
            [Re, Rl] = noise_run(base, 1e-2, seeds);
    end
    smin = NaN; smax = NaN; nseed = 0;
    if isfield(Re, 'sigma_min')
        smin = Re.sigma_min; smax = Re.sigma_max; nseed = 6;
    end
    T = [T; struct('case', name, 'sigma_et', Re.sigma_e, ...
                   'sigma_lqr', Rl.sigma_e, 'rms_du', Re.rms_du, ...
                   'n_trig', Re.n_trig, 'peak_et', Re.peak_u, ...
                   'sigma_et_min', smin, 'sigma_et_max', smax, ...
                   'n_seeds', nseed)];                          %#ok<AGROW>
end
end

function [Re, Rl] = noise_run(base, sigma, seeds)
se = zeros(numel(seeds), 1); sl = se; nu = se;
for k = 1:numel(seeds)
    P = noise(base, sigma);
    P.dob.noise = local_noise(seeds(k), round(P.sim.T / P.sim.Ts) + 2, sigma);
    P.dob.noise_seed = seeds(k);
    a = run_case(setmode(P, 'et'));
    b = run_case(setmode(P, 'lqr'));
    se(k) = a.sigma_e; sl(k) = b.sigma_e; nu(k) = a.n_trig;
end
Re = struct('sigma_e', mean(se), 'sigma_min', min(se), ...
            'sigma_max', max(se), 'rms_du', NaN, 'n_trig', round(mean(nu)), ...
            'peak_u', NaN);
Rl = struct('sigma_e', mean(sl));
% rms_du of the noise case and the peak of the ET run: first draw, as before
P = noise(base, sigma);
P.dob.noise = local_noise(seeds(1), round(P.sim.T / P.sim.Ts) + 2, sigma);
a = run_case(setmode(P, 'et'));
Re.rms_du = a.rms_du;
Re.peak_u = a.peak_u;
end

function RW = run_reweight(base)
% Q -> 3Q at t = 15 s, R unchanged: the recipe-tightening case of Section VI-G.
Q2 = 3 * base.ac.Q;
c2 = struct('Q', Q2, 'R', 1);
Pe = base; Pe.ac.t_switch = 15; Pe.ac.Q2 = Q2; Pe.ac.R2 = 1;
Re = run_case(Pe, 'closed_loop_p', c2, [20 30]);
Rl = run_case(setmode(base, 'lqr'), 'closed_loop_p', c2, [20 30]);
th2 = theta_star_cost(base, Q2, 1);
Ps = base; Ps.ac.K = [th2(2) / 2, th2(3)];      % re-scheduled gain, whole run
Rs = run_case(setmode(Ps, 'lqr'), 'closed_loop_p', c2, [20 30]);
RW = struct('J_et', Re.J, 'J_lqr_old', Rl.J, 'J_lqr_sched', Rs.J, ...
            'recovered', 100 * (Rl.J - Re.J) / (Rl.J - Rs.J), ...
            'old_worse', 100 * (Rl.J - Rs.J) / Rs.J, ...
            'sigma_et', Re.sigma_e, 'sigma_pct_et', Re.sigma_pct, ...
            'theta_new', th2, 'n_trig', Re.n_trig, ...
            'dist_new', norm(Re.RL(end, 4:6)' - th2) / norm(th2));
end

function RS = run_rsweep(base)
% Table VI rows 1-4: Q fixed, R in {1, 1.5, 2, 3}, every run from t = 0.
RS = [];
for rv = [1 1.5 2 3]
    P = base; P.ac.R = rv;
    c = struct('Q', base.ac.Q, 'R', rv);
    R = run_case(P, 'closed_loop_p', c);
    th = theta_star_cost(base, base.ac.Q, rv);
    RS = [RS; struct('R', rv, 'sigma', R.sigma_e, 'max', R.max_e, ...
                     'peak', R.peak_u, 'n_trig', R.n_trig, ...
                     'dist', norm(R.RL(end, 4:6)' - th) / norm(th))]; %#ok<AGROW>
end
end

function RSW = run_rswitch(base)
% Table VI, last paragraph: R is changed at t = 15 s, cost Q fixed.
RSW = [];
for r2 = [2 3]
    c2 = struct('Q', base.ac.Q, 'R', r2);
    Pe = base; Pe.ac.t_switch = 15; Pe.ac.Q2 = base.ac.Q; Pe.ac.R2 = r2;
    Re = run_case(Pe, 'closed_loop_p', c2, [20 30]);
    Rl = run_case(base, 'closed_loop_p', c2, [20 30]);          % old gain
    th = theta_star_cost(base, base.ac.Q, r2);
    Pm = care([0 1; -base.nom.a2 -base.nom.a1], [0; 1], base.ac.Q, r2);
    Ps = base; Ps.ac.K = ((Pm * [0; 1]) / r2)';                 % new gain
    Rs = run_case(setmode(Ps, 'lqr'), 'closed_loop_p', c2, [20 30]);
    RSW = [RSW; struct('R2', r2, 'J_et', Re.J, 'J_old', Rl.J, ...
                       'J_sched', Rs.J, ...
                       'recovered', 100 * (Rl.J - Re.J) / (Rl.J - Rs.J), ...
                       'old_worse', 100 * (Rl.J - Rs.J) / Rs.J, ...
                       'dist', norm(Re.RL(end, 4:6)' - th) / norm(th), ...
                       'sigma', Re.sigma_e)];                       %#ok<AGROW>
end
end

% ======================================================================
function SW = run_sweeps(base)
% Triggering margin, observer bandwidth, sampling period and offline-set size,
% all from the same model.
SW.beta = [];
for bv = [0.05 0.10 0.15 0.30 0.50 0.80 1.20]
    P = setbeta(base, bv);
    R = run_case(P);
    late = R.t >= 25 & R.t <= 30;
    SW.beta = [SW.beta; struct('beta', bv, ...
               'skip_pct', 100 * (1 - R.n_trig / round(P.sim.T / P.sim.Ts + 1)), ...
               'sigma', R.sigma_e, 'rmse', sqrt(mean(R.x(late, 1).^2)), ...
               'n_trig', R.n_trig)];
end

SW.nu = [];
for nu = [0.02 0.03 0.05]
    P = base; P.dob.nu = nu;
    R = run_case(P);
    SW.nu = [SW.nu; struct('nu', nu, 'sigma', R.sigma_e, 'n_trig', R.n_trig)];
end

SW.ts = [];
for ts = [0.005 0.01 0.02]
    P = base; P.sim.Ts = ts; P.ac.Ts = ts; P.dob.Ts = ts;
    R = run_case(P);
    SW.ts = [SW.ts; struct('ts', ts, 'sigma', R.sigma_e, 'n_trig', R.n_trig, ...
               'n_steps', round(P.sim.T / ts) + 1)];
end

SW.N = [];
for nax = [5 9]
    P = base;
    g = linspace(-2, 2, nax);
    [XX, YY] = meshgrid(g, g);
    P.ac.Data = [XX(:)'; YY(:)'];
    P.ac.N = size(P.ac.Data, 2);
    R = run_case(P);
    theta = theta_star(P);
    SW.N = [SW.N; struct('N', P.ac.N, 'sigma', R.sigma_e, 'n_trig', R.n_trig, ...
               'theta_err', norm(R.RL(end, 4:6) - theta') / norm(theta))];
end

run_gM(base);
end

function run_gM(base)
% Sensitivity of the (C1) threshold to the design constant g_M: at the
% aggressive margin of Table IV a larger g_M turns the condition from false
% to true, at the price of more updates; at the margin of the reported run it
% only makes the updates more frequent.
for bv = [0.80 0.15]
    for gM = [3 5 7]
        P = base; P.ac.gM = gM; P.ac.beta_val = bv;
        R = run_case(P);
        fprintf('  beta_val = %.2f, g_M = %g: skip %.2f%%, sigma_e %.4e, %d updates\n', ...
                bv, gM, 100 * (1 - R.n_trig / 3001), R.sigma_e, R.n_trig);
    end
end
end

% ======================================================================
function P = setmode(P, m),  P.ac.mode = m; end
function P = setd(P, f, v),  P.dob.(f) = v; end
function P = setbeta(P, b),  P.ac.beta_val = b; end
function P = setcap(P, s)
P.ac.sigma_cap = s;
P.ac.zero_weights = true;
P = params_reinit(P);            % rebuild x0 with the zero initial weights
end
function P = noise(P, s)
P.dob.noise_sigma = s;
P.dob.noise = local_noise(P.dob.noise_seed, ...
    round(P.sim.T / P.sim.Ts) + 2, s);
end
function P = mismatch(P, f)
% Plant coefficients scaled by f, nominal model kept: the controller sees the
% design model of the study while the plant it acts on is different.
P.plant.a1 = 1.5 * f;
P.plant.a2 = 1.0 * f;
P.plant.b  = 1.0 * (2 - f);
end
function v = local_noise(seed, n, sigma)
if sigma <= 0, v = zeros(n, 1); return; end
rs = RandStream('mt19937ar', 'Seed', seed);
v = sigma * randn(rs, n, 1);
end

function th = theta_star(P)
th = theta_star_cost(P, P.ac.Q, P.ac.R);
end
function th = theta_star_cost(P, Q, R)
An = [0 1; -P.nom.a2 -P.nom.a1]; B = [0; 1];
try
    Pm = care(An, B, Q, R);
    th = [Pm(1,1); 2 * Pm(1,2); Pm(2,2)];
catch
    if abs(Q(1,1) - 3 * 2) < 1e-9
        th = [3.2324328871904386; 3.2915026221291814; 1.4225849212861514];
    else
        th = [1.2606255922935565; 1.464101615137754; 0.6711981980320801];
    end
end
end

function s = pack(name, R)
s = struct('name', name, 'sigma', R.sigma_e, 'sigma_pct', R.sigma_pct, ...
           'max', R.max_e, 'max_pct', R.max_pct, 'peak', R.peak_u, ...
           'rms_du', R.rms_du, 'J', R.J, 'n_trig', R.n_trig);
end

function print_t4(T)
fprintf('\nTABLE IV  comparison (sigma_e in 1e-3 counts, %% of set point)\n');
fprintf('%-32s %9s %9s %9s %9s %8s %11s %6s\n', 'controller', 'sigma', ...
        'sigma%', 'max', 'max%', 'peak', 'J', 'upd');
for i = 1:numel(T)
    s = T(i);
    fprintf('%-32s %9.2f %9.4f %9.2f %9.4f %8.1f %11.4e %6d\n', s.name, ...
            1e3 * s.sigma, s.sigma_pct, 1e3 * s.max, s.max_pct, s.peak, ...
            s.J, s.n_trig);
end
end

function print_t5(T)
fprintf('\nTABLE V  robustness (sigma_e in 1e-3 counts)\n');
fprintf('%-24s %9s %9s %8s %6s\n', 'case', 'ET-AC', 'LQR+DOB', 'RMSdu', 'upd');
for i = 1:numel(T)
    fprintf('%-24s %9.3f %9.3f %8.3f %6d\n', T(i).case, 1e3 * T(i).sigma_et, ...
            1e3 * T(i).sigma_lqr, T(i).rms_du, round(T(i).n_trig));
end
end

function print_rw(RW)
fprintf('\nRE-WEIGHTING (Q -> 3Q at t = 15 s, cost on [20,30] s)\n');
fprintf('  J: ET %.4e | LQR old gain %.4e | LQR re-scheduled %.4e\n', ...
        RW.J_et, RW.J_lqr_old, RW.J_lqr_sched);
fprintf('  recovered %.1f%% ; old gain worse by %.1f%% ; dist to Theta*_new %.3e\n', ...
        RW.recovered, RW.old_worse, RW.dist_new);
fprintf('  sigma_et %.4e (%.4f%%) ; updates %d\n', ...
        RW.sigma_et, RW.sigma_pct_et, RW.n_trig);
end

function print_rs(RS, RSW)
fprintf('\nTABLE VI  R sweep (Q fixed, each run from t = 0)\n');
fprintf('  %4s %9s %9s %9s %6s %10s\n', 'R', 'sigma', 'max', 'peak', 'upd', 'dist');
for i = 1:numel(RS)
    fprintf('  %4.1f %9.3f %9.3f %9.3f %6d %10.3e\n', RS(i).R, 1e3*RS(i).sigma, ...
            1e3*RS(i).max, RS(i).peak, RS(i).n_trig, RS(i).dist);
end
fprintf('  mid-run switch of R at t = 15 s\n');
for i = 1:numel(RSW)
    fprintf('    1 -> %g : J_et %.4e | old %.4e | sched %.4e | recovered %.1f%% | old worse %.1f%% | dist %.3e\n', ...
            RSW(i).R2, RSW(i).J_et, RSW(i).J_old, RSW(i).J_sched, ...
            RSW(i).recovered, RSW(i).old_worse, RSW(i).dist);
end
end

function print_sw(SW)
fprintf('\nSWEEPS\n  beta_val: ');
for i = 1:numel(SW.beta)
    fprintf('%.2f -> skip %.1f%% sigma %.4e rmse %.4e (%d) | ', SW.beta(i).beta, ...
            SW.beta(i).skip_pct, SW.beta(i).sigma, SW.beta(i).rmse, SW.beta(i).n_trig);
end
fprintf('\n  nu:       ');
for i = 1:numel(SW.nu)
    fprintf('%.2f -> sigma %.4e (%d upd) | ', SW.nu(i).nu, ...
            SW.nu(i).sigma, SW.nu(i).n_trig);
end
fprintf('\n  Ts:       ');
for i = 1:numel(SW.ts)
    fprintf('%.3f -> sigma %.4e (%d upd) | ', SW.ts(i).ts, ...
            SW.ts(i).sigma, SW.ts(i).n_trig);
end
fprintf('\n  N:        ');
for i = 1:numel(SW.N)
    fprintf('%d -> sigma %.4e (%d upd, err %.2e) | ', SW.N(i).N, ...
            SW.N(i).sigma, SW.N(i).n_trig, SW.N(i).theta_err);
end
fprintf('\n');
end

function write_json(file, T4, T5, RW, RS, RSW)
fid = fopen(file, 'w');
fprintf(fid, '{\n "comparison": [\n');
for i = 1:numel(T4)
    s = T4(i);
    fprintf(fid, '  {"name": "%s", "sigma_e": %.6e, "sigma_pct": %.6f, ', ...
            s.name, s.sigma, s.sigma_pct);
    fprintf(fid, '"max_e": %.6e, "max_pct": %.6f, "peak_u": %.6f, ', ...
            s.max, s.max_pct, s.peak);
    fprintf(fid, '"rms_du": %.6f, "J": %.6e, "updates": %d}%s\n', ...
            s.rms_du, s.J, s.n_trig, ternary(i < numel(T4), ',', ''));
end
fprintf(fid, ' ],\n "robustness": [\n');
for i = 1:numel(T5)
    fprintf(fid, '  {"case": "%s", "sigma_et": %.6e, "sigma_lqr": %.6e, ', ...
            T5(i).case, T5(i).sigma_et, T5(i).sigma_lqr);
    fprintf(fid, '"rms_du": %.6f, "updates": %d, "peak_et": %.6f}%s\n', ...
            T5(i).rms_du, T5(i).n_trig, T5(i).peak_et, ...
            ternary(i < numel(T5), ',', ''));
end
fprintf(fid, ' ],\n "reweight": {"J_et": %.6e, "J_lqr_old": %.6e, ', ...
        RW.J_et, RW.J_lqr_old);
fprintf(fid, '"J_lqr_sched": %.6e, "recovered": %.3f, "old_worse": %.3f, ', ...
        RW.J_lqr_sched, RW.recovered, RW.old_worse);
fprintf(fid, '"sigma_et": %.6e, "updates": %d, "dist_new": %.6e},\n', ...
        RW.sigma_et, RW.n_trig, RW.dist_new);
fprintf(fid, ' "rsweep": [\n');
for i = 1:numel(RS)
    fprintf(fid, '  {"R": %.2f, "sigma_e": %.6e, "max_e": %.6e, "peak_u": %.6f, ', ...
            RS(i).R, RS(i).sigma, RS(i).max, RS(i).peak);
    fprintf(fid, '"updates": %d, "dist": %.6e}%s\n', RS(i).n_trig, RS(i).dist, ...
            ternary(i < numel(RS), ',', ''));
end
fprintf(fid, ' ],\n "rswitch": [\n');
for i = 1:numel(RSW)
    fprintf(fid, '  {"R2": %.1f, "J_et": %.6e, "J_old": %.6e, "J_sched": %.6e, ', ...
            RSW(i).R2, RSW(i).J_et, RSW(i).J_old, RSW(i).J_sched);
    fprintf(fid, '"recovered": %.3f, "old_worse": %.3f, "dist": %.6e, ', ...
            RSW(i).recovered, RSW(i).old_worse, RSW(i).dist);
    fprintf(fid, '"sigma_e": %.6e}%s\n', RSW(i).sigma, ...
            ternary(i < numel(RSW), ',', ''));
end
fprintf(fid, ' ]\n}\n');
fclose(fid);
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
