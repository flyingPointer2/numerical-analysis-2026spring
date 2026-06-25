% Problem 1: Iterative methods for Hilbert linear systems

clear; clc; close all;

% Define variables 
n_list = [6, 8, 10];
omega_list = 1.00:0.01:1.99;
iter_sor_list = zeros(length(omega_list), 3);   % n=6,8,10
err_sor_list = zeros(length(omega_list), 3);   % n=6,8,10

tol = 1e-6;
maxit = 50000;

results = struct();

% Set output directory
outdir = 'output_problem_01';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

%% Solve Hx=b
for idx_n = 1:length(n_list)
    n = n_list(idx_n);

    H = hilb(n);
    x_star = ones(n,1);
    b = H * x_star;

    fprintf('n = %d\n', n);

    % ---------- Jacobi iteration ----------
    [x_jac, iter_jac, flag_jac, hist_jac] = ...
        jacobi_solver_explicit(H, b, tol, maxit, zeros(n,1), x_star);
    
    % If it converged
    if flag_jac == 1
        err_jac = norm(x_jac - x_star, inf);
        res_jac = norm(b - H*x_jac, inf);
        fprintf('Jacobi: converged, iter = %d, error = %.6e, residual = %.6e\n', ...
            iter_jac, err_jac, res_jac);
    else
        err_jac = NaN;
        res_jac = NaN;
        fprintf('Jacobi: not converged, iter = %d\n', iter_jac);
    end

    results(idx_n).n = n;
    results(idx_n).jacobi.flag = flag_jac;
    results(idx_n).jacobi.iter = iter_jac;
    results(idx_n).jacobi.err = err_jac;
    results(idx_n).jacobi.res = res_jac;
    results(idx_n).jacobi.hist = hist_jac;

    % ---------- SOR iteration ----------
    for idx_w = 1:length(omega_list)
        omega = omega_list(idx_w);

        [x_sor, iter_sor, flag_sor, ~] = ...
            sor_solver_explicit(H, b, omega, tol, maxit, zeros(n,1), x_star);

        if flag_sor == 1
            err_sor = norm(x_sor - x_star, inf);
            res_sor = norm(b - H*x_sor, inf);
            fprintf(['SOR (omega = %.2f): flag = %d, iter = %d, error = %.6e, ' ...
                'residual = %.6e\n'], omega, flag_sor, iter_sor, err_sor, res_sor);
        else
            err_sor = NaN;
            res_sor = NaN;
            fprintf('SOR (omega = %.2f): not converged, iter = %d\n', ...
                omega, iter_sor);
        end

        iter_sor_list(idx_w, idx_n) = iter_sor;
        err_sor_list(idx_w, idx_n) = err_sor;

        results(idx_n).sor(idx_w).omega = omega;
        results(idx_n).sor(idx_w).flag = flag_sor;
        results(idx_n).sor(idx_w).iter = iter_sor;
        results(idx_n).sor(idx_w).err = err_sor;
        results(idx_n).sor(idx_w).res = res_sor;
    end
end

%% Calculate rho(B_J)
rho_B_J = zeros(size(n_list));

for idx_N=1:length(n_list)
    n = n_list(idx_N);
    A = hilb(n);
    D = diag(diag(A));
    D_inv = diag(1 ./ diag(D));
    
    B = eye(n) - D_inv * A;

    rho_B_J(idx_N) = max(abs(eig(B)));

    fprintf("n = %d, rho = %.3f\n", n, rho_B_J(idx_N));
end

%% Save data
save data_problem_01.mat;

%% Visualization 01 -------------------------------------------
% Jacobi error history for n = 6, 8, 10
% -------------------------------------------------------------
fig1 = create_academic_figure(8, 5.8);
ax1 = axes(fig1);

for k = 1:length(results)
    if ~isempty(results(k).jacobi.hist.err)
        semilogy(results(k).jacobi.hist.err, '-', ...
            'LineWidth', 1.2, ...
            'DisplayName', sprintf('$n = %d$', results(k).n));
        if (k == 1)
            hold(ax1, 'on');
        end
    end
end

xlabel('Iteration number');
ylabel('$\|x^{(k)}-x^*\|_{\infty}$', 'Interpreter', 'latex');
legend('Location', 'southeast', 'Interpreter', 'latex');
format_academic_axes(ax1);

export_academic_figure(fig1, fullfile(outdir, 'jacobi_error_history_n6_n8_n10'));


%% Visualization 02 ------------------------------------------------
% SOR iteration count and error versus relaxation factor for n = 6
% ------------------------------------------------------------------

idx_n = 1;  % for n=6

iter_scan = iter_sor_list(:, idx_n);
err_inf_scan = err_sor_list(:, idx_n);

%%  Plot 2(a)
fig2a = create_academic_figure(8, 5.8);
ax2a = axes(fig2a);

plot(ax2a, omega_list, iter_scan, '-', 'LineWidth', 1.2);

% Get the best omega
[iter_min, idx_min] = min(iter_scan, [], 'omitnan');
if ~isnan(iter_min)
    omega_best_min_iter = omega_list(idx_min);
    fprintf("n = %d, Best omega = %.2f\n", n_list(idx_n), omega_best_min_iter);
end

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('Iteration count');

format_academic_axes(ax2a);

output_filename = sprintf('sor_iteration_count_vs_omega_n%d', n_list(idx_n));
export_academic_figure(fig2a, fullfile(outdir, output_filename));

%%  Plot 2(b)
fig2b = create_academic_figure(8, 5.8);
ax2b = axes(fig2b);

plot(ax2b, omega_list, err_inf_scan, '-', 'LineWidth', 1.2);

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('$\|x^{(k)}-x^{*}\|_{\infty}$', 'Interpreter', 'latex');

format_academic_axes(ax2b);

output_filename = sprintf('sor_error_vs_omega_n%d', n_list(idx_n));
export_academic_figure(fig2b, fullfile(outdir, output_filename));

%% Visualization 03 ---------------------------------------------------
% SOR iteration count and error versus relaxation factor for n = 6,8,10
% ---------------------------------------------------------------------

%%  Plot 3(a)
fig3a = create_academic_figure(8, 5.8);
ax3a = axes(fig3a);

for idx_n = 1:length(n_list)
    n = n_list(idx_n);
    iter_scan = iter_sor_list(:, idx_n);

    plot(ax3a, omega_list, iter_scan, '-', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('$n = %d$', n));
    if (idx_n == 1)
        hold(ax3a, 'on');
    end

    % Get the best omega
    [iter_min, idx_min] = min(iter_scan, [], 'omitnan');
    if ~isnan(iter_min)
        omega_best_min_iter = omega_list(idx_min);
        fprintf("n = %d, Best omega = %.2f\n", n_list(idx_n), omega_best_min_iter);
    end
end

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('Iteration count');
legend('Location', 'northwest', 'Interpreter', 'latex');

format_academic_axes(ax3a);

output_filename = 'sor_iteration_count_vs_omega_n6_n8_n10';
export_academic_figure(fig3a, fullfile(outdir, output_filename));

%%  Plot 3(b)
fig3b = create_academic_figure(8, 5.8);
ax3b = axes(fig3b);

for idx_n = 1:length(n_list)
    n = n_list(idx_n);
    err_inf_scan = err_sor_list(:, idx_n);

    plot(ax3b, omega_list, err_inf_scan, '-', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('$n = %d$', n));
    if (idx_n == 1)
        hold(ax3b, 'on');
    end

    % Get the best omega
    [iter_min, idx_min] = min(err_inf_scan, [], 'omitnan');
    if ~isnan(iter_min)
        omega_best_min_err = omega_list(idx_min);
        fprintf("n = %d, Best omega = %.2f\n", n_list(idx_n), omega_best_min_err);
    end
end

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('$\|x^{(k)}-x^{*}\|_{\infty}$', 'Interpreter', 'latex');
legend('Location', 'northwest', 'Interpreter', 'latex');

format_academic_axes(ax3b);

output_filename = 'sor_error_vs_omega_n6_n8_n10';
export_academic_figure(fig3b, fullfile(outdir, output_filename));

