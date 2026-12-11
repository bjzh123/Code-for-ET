% main_p.m  --  parameterised entry point of the closed loop (no globals).
%
%   Same job as main.m, but the model is closed_loop_p.slx and everything is
%   driven by one parameter structure:
%
%       P = params_default();   % design model, observer, actor-critic, seed
%       P.plant.ref_amp = ...;  % reference of the experiment
%       R = run_case(P);        % one 30 s run
%
%   Sets the same workspace variables as main.m (t, x, xj, u, RL, y_ref,
%   update_count, skip_count, trigger_rate, saving_rate, save_dir), saves the
%   same .mat files into TT_sim_result_<saving>_<timestamp>/, and draws the
%   same six figures, so save_experiment_results / run_two_experiments can
%   consume it unchanged.
%
%   Usage (mirrors main.m):
%       reference_amplitude = 0;  reference_omega = 0.5;  main_p
%       reference_amplitude = 10; reference_omega = 0.5;  main_p

clearvars -except reference_amplitude reference_omega
close all
clc

root = pwd;
addpath(root);

% ---- reference of the experiment (same defaults as main.m) ------------
if exist('reference_amplitude', 'var')
    ref_amp = reference_amplitude;
else
    ref_amp = 0;
end
if exist('reference_omega', 'var')
    ref_omega = reference_omega;
else
    ref_omega = 0.5;
end

% ---- parameters and initial state ------------------------------------
P = params_default();
P.plant.ref_amp   = ref_amp;
P.plant.ref_omega = ref_omega;
P = params_reinit(P);            % the reference sets e(0) and z(0)

% ---- one run ----------------------------------------------------------
tic; R = run_case(P); wall = toc;

t  = R.t;
x  = R.x;
xj = R.xj;
u  = R.u;
RL = R.RL;
y_ref = P.plant.y_d + ref_amp * sin(ref_omega * t);

update_count = R.n_trig;
skip_count   = numel(t) - update_count;
trigger_rate = update_count / (update_count + skip_count);
saving_rate  = skip_count   / (update_count + skip_count);
TriggerTimes = t(R.trig > 0.5);

fprintf('update count : %d\n', update_count);
fprintf('skip   count : %d\n', skip_count);
fprintf('trigger rate : %.4f\n', trigger_rate);
fprintf('saving  rate : %.4f\n', saving_rate);
fprintf('wall clock   : %.1f s\n', wall);
fprintf('observer L = [%g %g %g], nu = %g\n', P.dob.L, P.dob.nu);

% ---- save the raw data (same layout as main.m) ------------------------
timestamp = char(datetime("now", "Format", "yyyy-MM-dd_HH-mm-ss"));
save_dir = fullfile(pwd, ['TT_sim_result_', sprintf('%.2f', saving_rate), ...
                          '_', timestamp]);
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end
save(fullfile(save_dir, 'x_tt.mat'), 't', 'x', 'y_ref');
save(fullfile(save_dir, 'xj_tt.mat'), 't', 'xj');
save(fullfile(save_dir, 'u_tt.mat'), 't', 'u');
save(fullfile(save_dir, 'trigger_info_tt.mat'), 'update_count', ...
     'skip_count', 'trigger_rate', 'saving_rate');
fprintf('saved to     : %s\n', save_dir);

%% ---- the same six figures as main.m ----------------------------------
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

% 1: error coordinates
figure(1)
set(gcf, 'unit', 'centimeters', 'position', [30 10 12 10])
subplot(2,1,1), plot(t,x(:,1),'Linewidth',1.5)
ylabel('$e_1 = y-y_{ref}$','FontName','Times New Roman','FontSize',12);
legend('$e_1$','orientation','horizontal')
axis([0,t(end),-180,20])

subplot(2,1,2), plot(t,x(:,2),'Linewidth',1.5)
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('$e_2$','FontName','Times New Roman','FontSize',12);
legend('$e_2$','orientation','horizontal')
axis([0,t(end),-20,20])

% 2: thickness against the reference
figure(2)
set(gcf, 'unit', 'centimeters', 'position', [30 10 14 10])
plot(t, x(:,1)+y_ref, 'b', 'LineWidth', 1.5); hold on;
plot(t, y_ref, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('$y$ (thickness)','FontName','Times New Roman','FontSize',12);
legend({'$y$','$y_{ref}$'},'orientation','horizontal')
axis([0,t(end),0 200])

% 3: disturbance estimate against the truth
figure(3)
set(gcf, 'unit', 'centimeters', 'position', [30 10 14 8])
plot(t, xj(:,3), 'b', 'LineWidth', 1.5); hold on;
plot(t, P.plant.d_cos(1)*cos(P.plant.d_cos(2)*t) + ...
       P.plant.d_sin(1)*sin(P.plant.d_sin(2)*t), 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('$\hat\omega,\ \omega$','FontName','Times New Roman','FontSize',12);
legend({'$\hat\omega$ (DOB)','$\omega$ (true)'},'orientation','horizontal')
axis([0,t(end),-1 1])

% 4: control
figure(4)
plot(t,u,'Linewidth',1.5,'color','b')
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('$u$','FontName','Times New Roman','FontSize',12);
xlim([0,t(end)])
grid on

% 5: actor weights
figure(5)
hold on
h = plot(t,RL(:,4),t,RL(:,5),t,RL(:,6),'Linewidth',1.5);
hold off
legend(h,'$\widehat{\Theta}_{c,1}$','$\widehat{\Theta}_{c,2}$', ...
       '$\widehat{\Theta}_{c,3}$','orientation','horizontal')
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('$\widehat{\Theta}_c$','FontName','Times New Roman','FontSize',12);
box on

% 6: trigger instants
figure(6); clf
plot(TriggerTimes, ones(size(TriggerTimes)), 'x', 'LineStyle','none', ...
     'LineWidth',1.2, 'MarkerSize',6);
xlabel('Time (s)','FontName','Times New Roman','FontSize',12);
ylabel('Trigger','FontName','Times New Roman','FontSize',12);
ylim([0 1.5]);
if ~isempty(TriggerTimes), xlim([0 max(TriggerTimes)]); end
grid on; box on;
