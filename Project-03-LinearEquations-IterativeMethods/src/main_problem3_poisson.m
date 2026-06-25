% Problem 3: % Five-point finite difference discretization for Poisson equation

clear; clc; close all;

% Define Variables
N_list = [5, 10, 20];
omega_list = [1.00, 1.25, 1.50];
tol = 1e-6;
maxit = 50000;

results = struct();

% Set output directory
outdir = 'output_problem_03';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

%% Find the best relaxation factor for SOR
legnth_N = length(N_list);

omega_best_list = zeros(legnth_N, 1);

omega_scan = 1.00:0.01:1.95;
iter_scan = NaN(length(omega_scan), legnth_N);
flag_scan = zeros(length(omega_scan), legnth_N);
err_inf_scan = NaN(length(omega_scan), legnth_N);

for idx_N = 1:length(N_list)
    N = N_list(idx_N);
    [A, b, u_star, ~, ~] = poisson_system_2d(N);
    
    for idx = 1:length(omega_scan)
        omega = omega_scan(idx);
    
        [u_tmp, iter_tmp, flag_tmp, ~] = ...
            sor_solver_explicit(A, b, omega, tol, maxit, ones(N^2,1), u_star);
    
        flag_scan(idx, idx_N) = flag_tmp;
    
        if flag_tmp == 1
            iter_scan(idx, idx_N) = iter_tmp;
            err_inf_scan(idx, idx_N) = norm(u_tmp - u_star, inf);
        else
            iter_scan(idx, idx_N) = NaN;
            err_inf_scan(idx, idx_N) = NaN;
        end
    end

    % The numerically best omega
    [iter_min, idx_min] = min(iter_scan(:,idx_N), [], 'omitnan');
    if ~isnan(iter_min)
        omega_best_list(idx_N) = omega_scan(idx_min);
        fprintf("N = %d, Best omega = %.2f\n", ...
            N, omega_best_list(idx_N));
    end
end

%% Compare three iterative methods: % SOR with best omega, CG, and PCG

for idx_N = 1:length(N_list)
    N = N_list(idx_N);

    [A, b, u_star, X, Y] = poisson_system_2d(N);

    fprintf('N = %d\n', N);

    % ---------- SOR with best omega ----------
    omega = omega_best_list(idx_N);

    [u_sor, iter_sor, flag_sor, hist_sor] = ...
        sor_solver_explicit(A, b, omega, tol, maxit, ones(N^2,1), u_star);
    err_sor = norm(u_sor - u_star, inf);
    
    if flag_sor == 1
        fprintf('SOR (omega = %.2f): converged, iter = %d, error = %.6e\n', ...
        omega, iter_sor, err_sor);
    end

    results(idx_N).N = N;
    results(idx_N).best_sor.omega = omega;
    results(idx_N).best_sor.u = u_sor;
    results(idx_N).best_sor.iter = iter_sor;
    results(idx_N).best_sor.flag = flag_sor;
    results(idx_N).best_sor.err = err_sor;
    results(idx_N).best_sor.hist = hist_sor;


    % ---------- CG ----------
    [u_cg, iter_cg, flag_cg, hist_cg] = cg_solver(A, b, tol, maxit, ones(N^2,1));
    err_cg = norm(u_cg - u_star, inf);
    fprintf('CG:  flag = %d, iter = %d, error = %.6e\n', ...
        flag_cg, iter_cg, err_cg);

    results(idx_N).cg.u = u_cg;
    results(idx_N).cg.iter = iter_cg;
    results(idx_N).cg.flag = flag_cg;
    results(idx_N).cg.err = err_cg;
    results(idx_N).cg.hist = hist_cg;

    % ---------- PCG ----------
    % Get the preconditioner M = L  * L^\top, where L = ichol(A)
    setup.type = 'ict';
    setup.droptol = 1e-3;
    L = ichol(A, setup);

    % Since Mz  = r, L * L^\top * z = r, L^\top * z = L\r, z = L^\top\(L\r)
    Msolve = @(r) L' \ (L \ r);

    [u_pcg, iter_pcg, flag_pcg, hist_pcg] = ...
        pcg_solver_custom(A, b, tol, maxit, ones(N^2,1), Msolve);
    err_pcg = norm(u_pcg - u_star, inf);
    fprintf('PCG: flag = %d, iter = %d, error = %.6e\n', ...
        flag_pcg, iter_pcg, err_pcg);

    results(idx_N).pcg.u = u_pcg;
    results(idx_N).pcg.iter = iter_pcg;
    results(idx_N).pcg.flag = flag_pcg;
    results(idx_N).pcg.err = err_pcg;
    results(idx_N).pcg.hist = hist_pcg;

    results(idx_N).X = X;
    results(idx_N).Y = Y;
    results(idx_N).u_star = u_star;
end

%% Save data
save data_problem_03.mat;

%% Visualization

%% 01 --------------------------------------------------------
% Visualization 1: Iteration counts
% ------------------------------------------------------------
fig1 = create_academic_figure(8, 5.8);
ax1 = axes(fig1);

N_plot = [results.N];

iter_sor = zeros(size(N_plot));
for i = 1:length(N_plot)
    iter_sor(i) = results(i).best_sor.iter;
end
plot(N_plot, iter_sor, '-o', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'SOR ($\omega_{\mathrm{opt}}$)');
hold(ax1, 'on');

iter_cg = zeros(size(N_plot));
iter_pcg = zeros(size(N_plot));
for i = 1:length(N_plot)
    iter_cg(i) = results(i).cg.iter;
    iter_pcg(i) = results(i).pcg.iter;
end

plot(N_plot, iter_cg, '-s', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'CG');

plot(N_plot, iter_pcg, '-d', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'PCG');

xlabel('$N$', 'Interpreter', 'latex');
ylabel('Iteration count');
legend('Location', 'northwest', 'Interpreter', 'latex');
format_academic_axes(ax1);

export_academic_figure(fig1, fullfile(outdir, 'poisson_iteration_count'));

%% 02 ------------------------------------------------------------
% Visualization 2: Solution errors
% ------------------------------------------------------------
fig2 = create_academic_figure(8, 5.8);
ax2 = axes(fig2);
N_plot = [results.N];

err_sor = zeros(size(N_plot));
for i = 1:length(N_plot)
    err_sor(i) = results(i).best_sor.err;
end
semilogy(N_plot, err_sor, '-o', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'SOR ($\omega_{\mathrm{opt}}$)');

hold(ax2, 'on');

err_cg = zeros(size(N_plot));
err_pcg = zeros(size(N_plot));
for i = 1:length(N_plot)
    err_cg(i) = results(i).cg.err;
    err_pcg(i) = results(i).pcg.err;
end

semilogy(N_plot, err_cg, '-s', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'CG');

semilogy(N_plot, err_pcg, '-d', 'LineWidth', 1.2, 'MarkerSize', 5, ...
    'DisplayName', 'PCG');

xlabel('$N$', 'Interpreter', 'latex');
ylabel('$\|u^{(k)} - u^*\|_{\infty}$', 'Interpreter', 'latex');
legend('Location', 'southwest', 'Interpreter', 'latex');
format_academic_axes(ax2);

export_academic_figure(fig2, fullfile(outdir, 'poisson_error'));


%% 03 --------------------------------------------------------
% Visualization 3: Iteration counts and errors for SOR
% ------------------------------------------------------------
% 3(a): iteration counts
fig3 = create_academic_figure(8, 5.8);
ax3 = axes(fig3);
hold(ax3, 'on');

N_plot = [results.N];

for idx_N = 1:length(N_plot)
    plot(omega_scan, iter_scan(:, idx_N), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('$N = %d$', N_plot(idx_N)));
end

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('Iteration conut');
legend('Location', 'northeast', 'Interpreter', 'latex');
format_academic_axes(ax3);

export_academic_figure(fig3, fullfile(outdir, ...
    'poisson_iteration_count_with_changing_omega'));

% 3(b): errors
fig3b = create_academic_figure(8, 5.8);
ax3b = axes(fig3b);
hold(ax3b, 'on');

N_plot = [results.N];

for idx_N = 1:length(N_plot)
    plot(omega_scan, err_inf_scan(:, idx_N), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('$N = %d$', N_plot(idx_N)));
end

xlabel('$\omega$', 'Interpreter', 'latex');
ylabel('$\|u^{(k)} - u^*\|_{\infty}$', 'Interpreter', 'latex');
legend('Location', 'best', 'Interpreter', 'latex');
format_academic_axes(ax3b);

export_academic_figure(fig3b, fullfile(outdir, ...
    'poisson_error_with_changing_omega'));
