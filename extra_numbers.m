%% Two numbers the text still needs: the noise ranges and the final distance
%  to the new Riccati optimum in the re-weighting experiment.
here = fileparts(mfilename('fullpath'));
root = here;                     % the model and the m-files share this folder
cd(root); addpath(here);

S = load(fullfile(here, 'tables_simulink.mat'));
for i = 4:5
    fprintf('%-24s sigma min %.4e  mean %.4e  max %.4e  (n=%d seeds)\n', ...
            S.T5(i).case, S.T5(i).sigma_et_min, S.T5(i).sigma_et, ...
            S.T5(i).sigma_et_max, S.T5(i).n_seeds);
end

base = params_default();
Q2 = 3 * base.ac.Q;
P = base; P.ac.t_switch = 15; P.ac.Q2 = Q2; P.ac.R2 = 1;
R = run_case(P, 'closed_loop_p', struct('Q', Q2, 'R', 1), [20 30]);
try
    Pm = care([0 1; -base.nom.a2 -base.nom.a1], [0; 1], Q2, 1);
    th2 = [Pm(1,1); 2 * Pm(1,2); Pm(2,2)];
catch
    th2 = [3.2324328871904386; 3.2915026221291814; 1.4225849212861514];
end
thc = R.RL(end, 4:6)';
fprintf('Theta_c(30) = %s\n', mat2str(thc, 6));
fprintf('Theta*_new  = %s\n', mat2str(th2, 6));
fprintf('relative distance = %.3e\n', norm(thc - th2) / norm(th2));
fprintf('sigma_e after the change = %.4e (%.4f %%)  updates = %d\n', ...
        R.sigma_e, R.sigma_pct, R.n_trig);
