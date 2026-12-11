%% check_exc.m -- for Assumption 8 of the paper: the rank condition is stated on
%  sum_i psi_x(z_i) psi_x(z_i)^T, but the concurrent-learning term (and hence the
%  contraction of the critic) uses the *data information matrix*
%      M = (1/N) sum_i mu_i mu_i^T / rho_i ,   mu_i = psi_x(z_i) zdot_i ,
%  which is what actually has to be positive definite.  This script recomputes M
%  along the reported run from the logged weights (Theta_c and Gamma are both in
%  the 15 logged states) and reports its spectrum.
%  Writes aiwork/numbers_exc.txt

root = fileparts(mfilename('fullpath'));
cd(root); addpath(root);
build_param_model(false);

base = params_default();
R    = run_case(base);
n    = numel(R.t);
N    = base.ac.N;
g0   = base.nom.b;
A    = [0 1; -base.nom.a2 -base.nom.a1];
B    = [0; 1];
gam  = base.ac.gamma;
Rcst = base.ac.R;

Tm = zeros(1, n);          % min eig of M
Tc = zeros(1, n);          % min eig of sum psi psi^T / N (the closed-form matrix)
for k = 1:n
    Tc_k = R.RL(k, 4:6)';
    G    = [R.RL(k,7)  R.RL(k,8)  R.RL(k,9);
            R.RL(k,10) R.RL(k,11) R.RL(k,12);
            R.RL(k,13) R.RL(k,14) R.RL(k,15)];
    M  = zeros(3, 3);  S = zeros(3, 3);
    for i = 1:N
        z   = base.ac.Data(:, i);
        psi = [2*z(1), z(2), 0; 0, z(1), 2*z(2)]';
        u_i = -0.5 / Rcst * g0 * B' * psi' * Tc_k;
        zd  = A*z + B*(g0*u_i);
        mu  = psi*zd;
        rho = 1 + gam*mu'*G*mu;
        M   = M + (mu*mu')/rho / N;
        S   = S + psi*psi' / N;
    end
    Tm(k) = min(eig(M));
    Tc(k) = min(eig(S));
end

fid = fopen(fullfile(root, 'aiwork', 'numbers_exc.txt'), 'w');
lg  = @(varargin) fprintf(fid, varargin{:});
lg('sum_i psi_x psi_x^T / N : min eig = %.4f (closed form diag(540,270,540)/81 -> %.4f)\n', ...
   Tc(1), min(diag([540 270 540])/81));
lg('\ndata information matrix M = mean_i mu_i mu_i^T / rho_i (min eigenvalue):\n');
for tt = [0 5 13 20 25]
    lg('  over t >= %2d s : %.4e\n', tt, min(Tm(R.t >= tt)));
end
lg('  last 5 s        : %.4e\n', min(Tm(R.t >= 25)));
lg('  whole run       : %.4e\n', min(Tm));
lg('  at t = 30 s     : %.4e\n', Tm(end));
lg('  max over run    : %.4e\n', max(Tm));
lg('\ncondition number of M at t = 30 s : computed below\n');
fclose(fid);
type(fullfile(root, 'aiwork', 'numbers_exc.txt'));
disp('EXC CHECK DONE');
