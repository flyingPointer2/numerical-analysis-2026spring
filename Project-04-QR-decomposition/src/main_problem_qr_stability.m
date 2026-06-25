% Problem: Stability of QR factorization methods for a nearly rank-one matrix
%
% Matrix:
%   A = [1 1 1 1;
%        eps 0 0 0;
%        0 eps 0 0;
%        0 0 eps 0;
%        0 0 0 eps]
%
% Methods:
%   1. Classical Gram-Schmidt (CGS)
%   2. Modified Gram-Schmidt (MGS)
%   3. Householder transformation
%   4. Givens transformation
%
% Note:
%   Put create_academic_figure.m, format_academic_axes.m and
%   export_academic_figure.m in the same folder. These plotting utilities
%   can be directly taken from the provided attachment.

clear; clc; close all;

%% Define variables
eps_list = [1e-4, 1e-8, 1e-12, 1e-16];
method_names = {'CGS', 'MGS', 'Householder', 'Givens'};

num_eps = length(eps_list);
num_methods = length(method_names);

orth_err = zeros(num_eps, num_methods);      % ||Q^T Q - I||_F
fact_err = zeros(num_eps, num_methods);      % ||A - QR||_F / ||A||_F
lower_err = zeros(num_eps, num_methods);     % ||tril(R,-1)||_F
cond_A = zeros(num_eps, 1);                  % cond_2(A)

results = struct();

% Set output directory
outdir = 'output_problem_qr_stability';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

%% QR factorization and error evaluation
for idx_eps = 1:num_eps
    eps_val = eps_list(idx_eps);
    A = build_test_matrix(eps_val);
    cond_A(idx_eps) = cond(A, 2);

    fprintf('\n==============================\n');
    fprintf('epsilon = %.1e, cond_2(A) = %.6e\n', eps_val, cond_A(idx_eps));
    fprintf('==============================\n');

    for idx_method = 1:num_methods
        method = method_names{idx_method};

        switch method
            case 'CGS'
                [Q, R] = qr_cgs(A);
            case 'MGS'
                [Q, R] = qr_mgs(A);
            case 'Householder'
                [Q, R] = qr_householder(A);
            case 'Givens'
                [Q, R] = qr_givens(A);
            otherwise
                error('Unknown method.');
        end

        [orth_i, fact_i, lower_i] = qr_error_metrics(A, Q, R);

        orth_err(idx_eps, idx_method) = orth_i;
        fact_err(idx_eps, idx_method) = fact_i;
        lower_err(idx_eps, idx_method) = lower_i;

        fprintf('%-12s: orth = %.6e, fact = %.6e, lower = %.6e\n', ...
            method, orth_i, fact_i, lower_i);

        results(idx_eps).eps = eps_val;
        results(idx_eps).cond_A = cond_A(idx_eps);
        results(idx_eps).method(idx_method).name = method;
        results(idx_eps).method(idx_method).Q = Q;
        results(idx_eps).method(idx_method).R = R;
        results(idx_eps).method(idx_method).orth_err = orth_i;
        results(idx_eps).method(idx_method).fact_err = fact_i;
        results(idx_eps).method(idx_method).lower_err = lower_i;
    end
end

%% Save data
save(fullfile(outdir, 'data_qr_stability.mat'));

%% Visualization 01 ------------------------------------------------------
% Orthogonality error versus epsilon
% -----------------------------------------------------------------------
fig1 = create_academic_figure(8, 5.8);
ax1 = axes(fig1);

line_styles = {'-o', '-s', '-^', '-d'};
for idx_method = 1:num_methods
    loglog(ax1, eps_list, orth_err(:, idx_method), line_styles{idx_method}, ...
        'LineWidth', 1.2, 'MarkerSize', 4.5, ...
        'DisplayName', method_names{idx_method});
    if idx_method == 1
        hold(ax1, 'on');
    end
end

xlabel('$\varepsilon$', 'Interpreter', 'latex');
ylabel('$\|Q^{\top}Q-I\|_{F}$', 'Interpreter', 'latex');
legend('Location', 'northeast', 'Interpreter', 'latex');
grid(ax1, 'on');
set(ax1, 'XDir', 'reverse');
format_academic_axes(ax1);
export_academic_figure(fig1, fullfile(outdir, 'orthogonality_error_vs_epsilon'));

%% Visualization 02 ------------------------------------------------------
% Condition number versus epsilon
% -----------------------------------------------------------------------
fig3 = create_academic_figure(8, 5.8);
ax3 = axes(fig3);

loglog(ax3, eps_list, cond_A, '-o', 'LineWidth', 1.2, ...
    'MarkerSize', 4.5, 'DisplayName', 'Numerical results');
hold on;

% theoretically predicted condition number
cond_A_theory = 2 ./ eps_list;
loglog(ax3, eps_list, cond_A_theory, '--', 'LineWidth', 1.2, ...
    'DisplayName', '$f(\varepsilon) = 2/\varepsilon$');

xlabel('$\varepsilon$', 'Interpreter', 'latex');
ylabel('$\kappa_2(A)$', 'Interpreter', 'latex');
grid(ax3, 'on');
set(ax3, 'XDir', 'reverse');
legend(ax3, 'Location', 'northwest', 'Interpreter', 'latex');

format_academic_axes(ax3);
export_academic_figure(fig3, fullfile(outdir, 'condition_number_vs_epsilon'));
