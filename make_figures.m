%% make_figures.m -- regenerate Figs. 2-6 of the paper from the delivered model.
%  Fig. 1 (process.png) is the line drawing and is not produced here.
%  Sizes are chosen so that each figure is included at \columnwidth with a
%  printed type size of about 9 pt: every figure is 9 cm wide, the axes use
%  9 pt and the panel titles 10 pt.
root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);
figdir = fullfile(root, 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end

FS  = 9;                    % tick / label size in the exported figure
FST = 10;                   % panel-title size
base = params_default();
S = load(fullfile(root, 'tables_simulink.mat'));   % sweeps for Fig. 4(d)

set(groot, 'defaultAxesFontSize', FS, 'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
           'defaultAxesLabelFontSizeMultiplier', 1.0, 'defaultAxesTitleFontSizeMultiplier', 1.0, ...
           'defaultAxesLineWidth', 0.8, 'defaultLineLineWidth', 1.0, ...
           'defaultAxesBox', 'on', 'defaultAxesXGrid', 'on', 'defaultAxesYGrid', 'on', ...
           'defaultAxesGridAlpha', 0.25);

% ======================================================================
% runs
R1  = run_case(base);                                        % S1
Ps  = base; Ps.plant.ref_amp = 10; Ps = params_reinit(Ps);
R2  = run_case(Ps);                                          % S2
Lq  = run_case(setmode(base, 'lqr'));                        % LQ + DOB
Q2  = 3 * base.ac.Q;
Pe  = base; Pe.ac.t_switch = 15; Pe.ac.Q2 = Q2; Pe.ac.R2 = 1;
c2  = struct('Q', Q2, 'R', 1);
Re  = run_case(Pe, 'closed_loop_p', c2, [20 30]);            % re-weighting
Rl  = run_case(setmode(base, 'lqr'), 'closed_loop_p', c2, [20 30]);
An  = [0 1; -base.nom.a2 -base.nom.a1]; B = [0; 1];
Pm  = care(An, B, Q2, 1); th2 = [Pm(1,1); 2*Pm(1,2); Pm(2,2)];
Psr = base; Psr.ac.K = [th2(2)/2, th2(3)];
Rs  = run_case(setmode(Psr, 'lqr'), 'closed_loop_p', c2, [20 30]);
P1  = care(An, B, base.ac.Q, base.ac.R);
th  = [P1(1,1); 2*P1(1,2); P1(2,2)];

% ======================================================================
% Fig. 2  thickness and reference
f = figure('units', 'centimeters', 'position', [2 2 9 13.5]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
yref1 = 166.3 * ones(size(R1.t));
yref2 = 166.3 + 10*sin(0.5*R2.t);

nexttile; hold on
plot(R1.t, R1.x(:,1) + yref1, '-',  'color', [0 0.447 0.741]);
plot(R1.t, yref1, '--', 'color', [0.85 0.325 0.098]);
plot(R2.t, R2.x(:,1) + yref2, '-',  'color', [0.466 0.674 0.188]);
ylabel('$y$ (counts)'); ylim([0 215]);
legend({'S1', '$y_{ref}$', 'S2'}, 'location', 'southeast', 'numcolumns', 3);
title('(a) thickness and reference', 'FontSize', FST);

nexttile
plot(R1.t, R1.x(:,1), 'color', [0 0.447 0.741]);
ylabel('$e_1$ (counts)'); title('(b) tracking error, scenario S1', 'FontSize', FST);

nexttile
plot(R1.t, R1.x(:,1), 'color', [0 0.447 0.741]); hold on
plot(R2.t, R2.x(:,1), '--', 'color', [0.466 0.674 0.188]);
xlim([25 30]); xlabel('$t$ (s)'); ylabel('$e_1$ (counts)');
legend({'S1', 'S2'}, 'location', 'northeast');
title('(c) last 5 s: the two scenarios coincide', 'FontSize', FST);
exportgraphics(f, fullfile(figdir, 'tracking.png'), 'Resolution', 300); close(f);

% ======================================================================
% Fig. 3  observer
f = figure('units', 'centimeters', 'position', [2 2 9 9]);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on
plot(R1.t, R1.x(:,2), 'color', [0 0.447 0.741]);
plot(R1.t, R1.xj(:,2), '--', 'color', [0.85 0.325 0.098]);
ylabel('$e_2$ (counts)'); legend({'$e_2$', '$z_2$'}, 'location', 'northeast');
title('(a) second state and its estimate', 'FontSize', FST);
nexttile; hold on
d = 0.2*cos(R1.t) + 0.1*sin(3*R1.t);
plot(R1.t, d, 'color', [0 0.447 0.741]);
plot(R1.t, R1.xj(:,3), '--', 'color', [0.85 0.325 0.098]);
ylim([-0.55 0.5]);
xlabel('$t$ (s)'); ylabel('$\omega$ (counts)');
legend({'$\omega$ (true)', '$\hat\omega$ (DOB)'}, 'location', 'south', 'numcolumns', 2);
title('(b) lumped disturbance and its estimate', 'FontSize', FST);
exportgraphics(f, fullfile(figdir, 'observer.png'), 'Resolution', 300); close(f);

% ======================================================================
% Fig. 4  triggering
f = figure('units', 'centimeters', 'position', [2 2 9 17]);
tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on
k = R1.t <= 2;
plot(R1.t(k), R1.u(k), 'color', [0 0.447 0.741]);
plot(Lq.t(k), Lq.u(k), 'color', [0.85 0.325 0.098]);
yline(166.3, 'k:', 'linewidth', 0.8);
xlabel('$t$ (s)'); ylabel('$u$');
legend({'proposed ET-AC', 'LQR + DOB'}, 'location', 'northeast');
title('(a) control during start-up', 'FontSize', FST);
nexttile
tt = R1.t(R1.trig > 0.5); dt = diff(tt);
semilogy(tt(2:end), 1e3*dt, '.', 'markersize', 6);
ylim([8 130]);
xlabel('$t$ (s)'); ylabel('$\tau_k$ (ms)');
title('(b) inter-event intervals', 'FontSize', FST);
nexttile
histogram(1e3*dt, 'BinWidth', 5);
xlabel('inter-event interval (ms)'); ylabel('count');
title(sprintf('(c) distribution: median %d ms, max %d ms', ...
      round(1e3*median(dt)), round(1e3*max(dt))), 'FontSize', FST);
nexttile
sb = [S.SW.beta]; x = [sb.skip_pct]; yv = 1e3*[sb.sigma];
plot(x, yv, 'o-', 'markersize', 4);
xlabel('updates skipped (\%)'); ylabel('$\sigma_e$ ($10^{-3}$ counts)');
xlim([30 max(x)+4]);
ylim([min(yv)-0.003, max(yv)+0.003]);
title('(d) accuracy against the skipped fraction', 'FontSize', FST);
bvs = [sb.beta];
lab = [1, 6, 7];                 % label the two ends and the peak only
for i = lab
    if bvs(i) == 0.80
        ha = 'center'; va = 'bottom'; dx = 0; dy = 0.0012;
    elseif bvs(i) > 1
        ha = 'right';  va = 'top';    dx = -0.4; dy = -0.0012;
    else
        ha = 'left';   va = 'bottom'; dx = 1.2; dy = 0;
    end
    text(x(i) + dx, yv(i) + dy, sprintf('$\\beta_{val}=%.2f$', bvs(i)), ...
         'fontsize', FS-1, 'verticalalignment', va, 'horizontalalignment', ha);
end
exportgraphics(f, fullfile(figdir, 'triggering.png'), 'Resolution', 300); close(f);

% ======================================================================
% Fig. 5  convergence
f = figure('units', 'centimeters', 'position', [2 2 9 9.5]);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on
h = plot(R1.t, R1.RL(:,4:6)); set(h, {'color'}, {[0 0.447 0.741],[0.85 0.325 0.098],[0.466 0.674 0.188]}');
for i = 1:3
    yline(th(i), ':', 'color', get(h(i), 'color'), 'linewidth', 0.8);
end
set(gca, 'YScale', 'log'); ylim([1e-1 3e1]);
ylabel('$\Theta_c$'); legend(h, {'$\Theta_{c,1}$','$\Theta_{c,2}$','$\Theta_{c,3}$'}, ...
       'location', 'northeast', 'numcolumns', 3);
title('(a) actor weights (solid) and $\Theta^{*}$ (dotted)', 'FontSize', FST);
nexttile
ev = sqrt(sum((R1.RL(:,1:3) - th').^2, 2))/norm(th);
ec = sqrt(sum((R1.RL(:,4:6) - th').^2, 2))/norm(th);
semilogy(R1.t, ev, R1.t, ec);
xlabel('$t$ (s)'); ylabel('$\|\Theta-\Theta^{*}\|/\|\Theta^{*}\|$');
legend({'$\Theta_v$','$\Theta_c$'}, 'location', 'northeast');
title('(b) distance to the Riccati solution', 'FontSize', FST);
exportgraphics(f, fullfile(figdir, 'weight_convergence.png'), 'Resolution', 300); close(f);

% ======================================================================
% Fig. 7 (re-weighting) is NOT drawn here: it compares the triggered law with
% the same law updated at every sampling instant, which this script does not
% run.  It is produced by make_figure6.m, which caches its four runs in
% fig6_data.mat, which itself is written by make_figure6(true).  Run that script after this one, or run only this one
% and leave figures/reweighting.png as it is.
% ======================================================================
% The runs above are still available for consistency checks.
fprintf('figures written to %s\n', figdir);
fprintf('  re-weighting bars (Fig. 7, drawn by make_figure6): ET %.4e, re-scheduled %.4e, old gain %.4e\n', ...
        Re.J, Rs.J, Rl.J);
fprintf('  recovery %.1f%%, old gain worse by %.1f%%\n', ...
        100*(Rl.J - Re.J)/(Rl.J - Rs.J), 100*(Rl.J - Rs.J)/Rs.J);
disp('FIGURES DONE');

function P = setmode(P, m), P.ac.mode = m; end
