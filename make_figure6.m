%% make_figure6.m -- Fig. 7 of the paper: re-weighting of the cost, event-triggered
%  actor-critic against the same law updated at every sampling instant.
%
%  four closed loops:
%    ET   : event-triggered, Q -> 3Q at t = 15 s             (the paper's law)
%    CONT : same law, trigger removed, one update per 10 ms  (3000 updates)
%    RS   : LQ on the observer state with the gain of the NEW cost (re-scheduled)
%    OLD  : LQ with the gain of the OLD cost
%
%  Usage
%    make_figure6            redraw from fig6_data.mat if it exists
%    make_figure6(true)      recompute the four runs first (about 10 min)
%
%  Outputs
%    paper/figures/reweighting.png   the figure
%    aiwork/numbers_fig6.txt         every number the text quotes
%    fig6_data.mat                   the four runs, so the figure can be redrawn
%                                    (kept in the root, next to tables_simulink.mat)

function make_figure6(recompute)
if nargin < 1, recompute = false; end

root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);

outdir = fullfile(root, 'aiwork');
if ~exist(outdir, 'dir'), mkdir(outdir); end
figdir = fullfile(root, 'paper', 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
datafile = fullfile(root, 'fig6_data.mat');

% ------------------------------------------------------------------ runs
if recompute || ~exist(datafile, 'file')
    build_param_model(false);
    base = params_default();
    An = [0 1; -base.nom.a2 -base.nom.a1];  B = [0; 1];
    Q2 = 3 * base.ac.Q;
    P1 = care(An, B, base.ac.Q, 1);  th1 = [P1(1,1); 2*P1(1,2); P1(2,2)];
    P2 = care(An, B, Q2,        1);  th2 = [P2(1,1); 2*P2(1,2); P2(2,2)];
    K1 = [th1(2)/2, th1(3)];  K2 = [th2(2)/2, th2(3)];

    Pe = base;  Pe.ac.t_switch = 15;  Pe.ac.Q2 = Q2;  Pe.ac.R2 = 1;
    c2 = struct('Q', Q2, 'R', 1);

    Re = run_case(Pe, 'closed_loop_p', c2, [20 30]);              % ET
    Pc = Pe;  Pc.ac.mode = 'cont';  Pc = params_reinit(Pc);
    Rc = run_case(Pc, 'closed_loop_p', c2, [20 30]);              % every instant
    Pl = base;  Pl.ac.K = K1;  Rl = run_case(setmode(Pl,'lqr'), 'closed_loop_p', c2, [20 30]);
    Ps = base;  Ps.ac.K = K2;  Rs = run_case(setmode(Ps,'lqr'), 'closed_loop_p', c2, [20 30]);
    save(datafile, 'Re', 'Rc', 'Rs', 'Rl', 'th1', 'th2', 'K1', 'K2');
else
    S = load(datafile);
    Re = S.Re; Rc = S.Rc; Rs = S.Rs; Rl = S.Rl;
    th1 = S.th1; th2 = S.th2; K1 = S.K1; K2 = S.K2;
end

% ------------------------------------------------------------------ metrics
dE = sqrt(sum((Re.RL(:,4:6) - th2').^2, 2)) / norm(th2);
dC = sqrt(sum((Rc.RL(:,4:6) - th2').^2, 2)) / norm(th2);
after = Re.t >= 15;

nE  = sum(Re.trig > 0.5);   nC  = sum(Rc.trig > 0.5);
nEa = sum(Re.trig(after) > 0.5);  nCa = sum(Rc.trig(after) > 0.5);

tol  = 1e-2;
tE   = settle(dE, Re.t, tol);      % s after the change
tC   = settle(dC, Rc.t, tol);
tE5  = settle(dE, Re.t, 5e-3);
tC5  = settle(dC, Rc.t, 5e-3);

% ------------------------------------------------------------------ figure
FS = 8.5; FST = 9;
C1 = [0 0.447 0.741];        % blue   : proposed (ET)
C2 = [0.85 0.325 0.098];     % orange : every instant (CONT)
C3 = [0.494 0.184 0.556];    % purple : third actor weight / old gain bar
CG = [0.35 0.35 0.35];

set(groot, 'defaultAxesFontSize', FS, 'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
           'defaultAxesLabelFontSizeMultiplier', 1.0, 'defaultAxesTitleFontSizeMultiplier', 1.0, ...
           'defaultAxesLineWidth', 0.8, 'defaultLineLineWidth', 1.0, ...
           'defaultAxesBox', 'on', 'defaultAxesXGrid', 'on', 'defaultAxesYGrid', 'on', ...
           'defaultAxesGridAlpha', 0.22);

f = figure('units', 'centimeters', 'position', [2 2 9 12.5]);

% (a) distance of the actor from the new optimum ------------------------
ax1 = axes('position', [0.160 0.750 0.815 0.205]); hold(ax1, 'on')
h1 = semilogy(ax1, Re.t, dE, '-',  'color', C1);
h2 = semilogy(ax1, Rc.t, dC, '--', 'color', C2);
set(ax1, 'YScale', 'log', 'YMinorGrid', 'off');
ylim(ax1, [1.6e-3 2.4]);
xlim(ax1, [0 30]);
xline(ax1, 15, 'k--', 'linewidth', 0.8, 'alpha', 0.6);
yline(ax1, tol, ':', 'color', CG, 'linewidth', 0.8);
xlabel(ax1, '$t$ (s)');
ylabel(ax1, 'relative distance');
legend(ax1, [h1 h2], ...
    {sprintf('ET (%d upd., $+%.1f$ s)', nE, tE), ...
     sprintf('every instant (%d upd., $+%.1f$ s)', nC, tC)}, ...
    'location', 'southwest', 'fontsize', FS-1.5);
title(ax1, '(a) distance of the actor from the new optimum', 'FontSize', FST);

% (b) the two dominant actor weights -----------------------------------
ax2 = axes('position', [0.160 0.450 0.815 0.205]); hold(ax2, 'on')
w1 = plot(ax2, Re.t, Re.RL(:,5), '-',  'color', C1);
w2 = plot(ax2, Re.t, Re.RL(:,6), '-',  'color', C3);
w3 = plot(ax2, Rc.t, Rc.RL(:,5), '--', 'color', C1);
w4 = plot(ax2, Rc.t, Rc.RL(:,6), '--', 'color', C3);
yline(ax2, th2(2), ':', 'color', C1, 'linewidth', 0.8);
yline(ax2, th2(3), ':', 'color', C3, 'linewidth', 0.8);
xline(ax2, 15, 'k--', 'linewidth', 0.8, 'alpha', 0.6);
ylim(ax2, [0 12]); xlim(ax2, [0 30]);
xlabel(ax2, '$t$ (s)'); ylabel(ax2, 'actor weights');
legend(ax2, [w1 w2 w3 w4], {'$\Theta_{c,2}$, ET', '$\Theta_{c,3}$, ET', ...
    '$\Theta_{c,2}$, every instant', '$\Theta_{c,3}$, every instant'}, ...
    'location', 'northeast', 'fontsize', FS-1, 'numcolumns', 2);
title(ax2, '(b) the two dominant actor weights', 'FontSize', FST);

% (c) cost after the change --------------------------------------------
ax3 = axes('position', [0.275 0.105 0.700 0.205]); hold(ax3, 'on')
J = 1e3 * [Re.J, Rc.J, Rs.J, Rl.J];
hb = barh(ax3, J, 'FaceColor', 'flat');
hb.CData = [C1; C2; CG; [0.466 0.674 0.188]];
set(ax3, 'YTick', 1:4, 'YTickLabel', ...
    {'proposed (ET)', 'every instant', 're-scheduled', 'old gain'}, ...
    'YDir', 'reverse', 'FontSize', FS);
for i = 1:4
    text(ax3, J(i), i, sprintf('%.2f', J(i)), 'verticalalignment', 'middle', ...
         'horizontalalignment', 'left', 'fontsize', FS-1);
end
xlim(ax3, [0 1.22*max(J)]); xlabel(ax3, '$J$ on $[20,30]$ s ($10^{-3}$)');
title(ax3, '(c) cost under the new cost', 'FontSize', FST);

exportgraphics(f, fullfile(figdir, 'reweighting.png'), 'Resolution', 300); close(f);

% ------------------------------------------------------------------ numbers
fid = fopen(fullfile(outdir, 'numbers_fig6.txt'), 'w');
lg = @(varargin) fprintf(fid, varargin{:});
lg('Theta*_old  = [%.5f %.5f %.5f]\n', th1);
lg('Theta*_new  = [%.5f %.5f %.5f]\n', th2);
lg('K*_old = [%.5f %.5f], K*_new = [%.5f %.5f]\n', K1, K2);
lg('\n- updates (of the 3001 instants)\n');
lg('ET   : total %d, after t=15 %d\n', nE, nEa);
lg('CONT : total %d, after t=15 %d\n', nC, nCa);
lg('ET saving: total %.1f%%, after the change %.1f%%\n', ...
   100*(1-nE/nC), 100*(1-nEa/nCa));
lg('\n- actor distance to Theta*_new\n');
lg('d(15 s) = %.3e (ET), %.3e (CONT)\n', dE(find(after,1)), dC(find(after,1)));
lg('d(30 s) = %.3e (ET), %.3e (CONT)\n', dE(end), dC(end));
lg('re-converged to 1.0e-02: ET +%.2f s, CONT +%.2f s  (ratio %.2f)\n', tE, tC, tE/tC);
lg('re-converged to 5.0e-03: ET +%.2f s, CONT +%.2f s  (ratio %.2f)\n', tE5, tC5, tE5/tC5);
lg('\n- cost J on [20,30] under the new cost (1e-3)\n');
lg('proposed ET  %.4f\n', 1e3*Re.J);
lg('every instant %.4f\n', 1e3*Rc.J);
lg('re-scheduled %.4f\n', 1e3*Rs.J);
lg('old gain     %.4f\n', 1e3*Rl.J);
lg('ET recovers %.1f%% of the benefit of re-scheduling, CONT %.1f%%\n', ...
   100*(Rl.J - Re.J) / (Rl.J - Rs.J), 100*(Rl.J - Rc.J) / (Rl.J - Rs.J));
lg('old gain worse than re-scheduled by %.1f%%\n', 100*(Rl.J - Rs.J)/Rs.J);
lg('ET above re-scheduled by %.2f%%, CONT above by %.2f%%\n', ...
   100*(Re.J - Rs.J)/Rs.J, 100*(Rc.J - Rs.J)/Rs.J);
lg('\n- thickness error over [20,30] (sigma_e, 1e-3 counts)\n');
lg('ET %.3f, CONT %.3f, re-scheduled %.3f, old gain %.3f\n', ...
   1e3*Re.sigma_e, 1e3*Rc.sigma_e, 1e3*Rs.sigma_e, 1e3*Rl.sigma_e);
lg('ET max|e1| %.3f, CONT %.3f\n', 1e3*Re.max_e, 1e3*Rc.max_e);
fclose(fid);
type(fullfile(outdir, 'numbers_fig6.txt'));
fprintf('FIGURE DONE, %s\n', fullfile(figdir, 'reweighting.png'));
end

% ======================================================================
function tconv = settle(d, t, tol)
% first instant after the change at which the distance stays below tol
k = find(t >= 15 & d > tol, 1, 'last');
if isempty(k)
    tconv = 0;
elseif k == numel(t)
    tconv = NaN;
else
    tconv = t(k+1) - 15;
end
end

function P = setmode(P, m), P.ac.mode = m; end
