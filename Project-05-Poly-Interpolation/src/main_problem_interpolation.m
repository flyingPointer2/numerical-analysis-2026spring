% Interpolation experiments for the Runge function and a piecewise function
%
% Methods:
%   1. Newton interpolation with equidistant nodes
%   2. Lagrange interpolation with Chebyshev-type nodes
%   3. Piecewise linear interpolation with equidistant nodes
%   4. Cubic spline interpolation with natural and clamped boundary conditions

clear; clc; close all;

%% Define variables
N_list = [10, 20, 40];
x_plot = linspace(-1, 1, 2001).';

problem_names = {'runge', 'piecewise'};
problem_labels = {'Runge function', 'Piecewise function'};
func_handles = {@runge_fun, @piecewise_fun};
dfunc_handles = {@runge_derivative, @piecewise_derivative};

method_names = {'Newton', 'Lagrange-Chebyshev', 'Piecewise-linear', ...
                'Cubic-spline-natural', 'Cubic-spline-clamped'};

line_styles = {'-', '--', '-.'};
line_colors = [0.8500 0.3250 0.0980;
               0.0000 0.4470 0.7410;
               0.4660 0.6740 0.1880];

error_line_colors = [0.8500 0.3250 0.0980;   % Newton
                     0.0000 0.4470 0.7410;   % Lagrange-Chebyshev
                     0.4660 0.6740 0.1880;   % Piecewise-linear
                     0.4940 0.1840 0.5560;   % Cubic-spline-natural
                     0.3010 0.7450 0.9330];  % Cubic-spline-clamped

error_markers = {'o', 's', '^', 'd', 'v'};

num_problems = length(problem_names);
num_N = length(N_list);
num_methods = length(method_names);

err_inf = zeros(num_problems, num_methods, num_N);
results = struct();

% Set output directory
outdir = 'output_problem_interpolation';
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

%% Interpolation experiments
for idx_problem = 1:num_problems
    f = func_handles{idx_problem};
    df = dfunc_handles{idx_problem};
    f_true = f(x_plot);

    fprintf('\n==============================\n');
    fprintf('Problem: %s\n', problem_labels{idx_problem});
    fprintf('==============================\n');

    approx = cell(num_methods, num_N);

    for idx_N = 1:num_N
        N = N_list(idx_N);

        % Equidistant nodes
        x_eq = equidistant_nodes(N);
        y_eq = f(x_eq);

        % Chebyshev-type nodes
        x_ch = chebyshev_nodes(N);
        y_ch = f(x_ch);

        % 1. Newton interpolation with equidistant nodes
        a = newton_coef(x_eq, y_eq);
        p_newton = newton_eval(a, x_eq, x_plot);
        approx{1, idx_N} = p_newton;

        % 2. Lagrange interpolation with Chebyshev-type nodes
        p_lagrange = lagrange_eval(x_ch, y_ch, x_plot);
        approx{2, idx_N} = p_lagrange;

        % 3. Piecewise linear interpolation with equidistant nodes
        p_linear = piecewise_linear_eval(x_eq, y_eq, x_plot);
        approx{3, idx_N} = p_linear;

        % 4. Natural cubic spline with equidistant nodes
        M_natural = spline_M_natural(x_eq, y_eq);
        p_spline_natural = spline_eval(x_eq, y_eq, M_natural, x_plot);
        approx{4, idx_N} = p_spline_natural;

        % 5. Clamped cubic spline with equidistant nodes
        fp_left = df(-1);
        fp_right = df(1);
        M_clamped = spline_M_clamped(x_eq, y_eq, fp_left, fp_right);
        p_spline_clamped = spline_eval(x_eq, y_eq, M_clamped, x_plot);
        approx{5, idx_N} = p_spline_clamped;

        fprintf('\nN = %d\n', N);
        for idx_method = 1:num_methods
            err_i = interpolation_error_metrics(f_true, ...
                approx{idx_method, idx_N});
            err_inf(idx_problem, idx_method, idx_N) = err_i;
            fprintf('%-22s: E_inf = %.6e\n', method_names{idx_method}, ...
                err_i);
        end

        results(idx_problem).name = problem_names{idx_problem};
        results(idx_problem).N(idx_N).value = N;
        results(idx_problem).N(idx_N).x_eq = x_eq;
        results(idx_problem).N(idx_N).y_eq = y_eq;
        results(idx_problem).N(idx_N).x_ch = x_ch;
        results(idx_problem).N(idx_N).y_ch = y_ch;
        results(idx_problem).N(idx_N).newton_coef = a;
        results(idx_problem).N(idx_N).M_natural = M_natural;
        results(idx_problem).N(idx_N).M_clamped = M_clamped;
    end

    % Visualization for each method
    for idx_method = 1:num_methods
        fig = create_academic_figure(8, 5.8);
        ax = axes(fig);

        plot(ax, x_plot, f_true, 'k-', 'LineWidth', 1.4, ...
            'DisplayName', 'Exact');
        hold(ax, 'on');

        for idx_N = 1:num_N
            plot(ax, x_plot, approx{idx_method, idx_N}, ...
                'LineStyle', line_styles{idx_N}, ...
                'Color', line_colors(idx_N, :), ...
                'LineWidth', 1.2, ...
                'DisplayName', sprintf('$N=%d$', N_list(idx_N)));
        end

        xlabel('$x$', 'Interpreter', 'latex');
        ylabel('$y$', 'Interpreter', 'latex');
        
        if (idx_method == 1)
            legend('Location', 'south' ...
                , 'Interpreter', 'latex', 'Box', 'off');
        else
            legend('Location', 'northwest', ...
                'Interpreter', 'latex', 'Box', 'off');
        end

        grid(ax, 'on');
        xlim(ax, [-1, 1]);

        if (idx_method == 1)
            if (idx_problem == 1)
                ylim(ax, [-0.5,1])
            elseif (idx_problem == 2)
                ylim(ax, [-2.5,1.5])
            end
        else
            if (idx_problem == 1)
                ylim(ax, [-0.2,1])
            elseif (idx_problem == 2)
                ylim(ax, [-1.5,1.5])
            end
        end

        format_academic_axes(ax);

        filename = fullfile(outdir, sprintf('%s_%s', ...
            problem_names{idx_problem}, ...
            lower(strrep(method_names{idx_method}, '-', '_'))));
        export_academic_figure(fig, filename);
    end
end


%% Save data
save(fullfile(outdir, 'data_interpolation.mat'));


%% Export error table
problem_col = {};
method_col = {};
N_col = [];
err_col = [];

for idx_problem = 1:num_problems
    for idx_method = 1:num_methods
        for idx_N = 1:num_N
            problem_col{end+1, 1} = problem_names{idx_problem}; 
            method_col{end+1, 1} = method_names{idx_method}; 
            N_col(end+1, 1) = N_list(idx_N); 
            err_col(end+1, 1) = err_inf(idx_problem, idx_method, idx_N); 
        end
    end
end

T = table(problem_col, method_col, N_col, err_col, ...
    'VariableNames', {'Problem', 'Method', 'N', 'E_inf'});
writetable(T, fullfile(outdir, 'error_table.csv'));

fprintf('\nResults have been saved to: %s\n', outdir);


%% Plot interpolation error versus N
for idx_problem = 1:num_problems
    fig = create_academic_figure(8, 5.8);
    ax = axes(fig);

    for idx_method = 2:num_methods  % Newton method is NOT included here
        err_values = squeeze(err_inf(idx_problem, idx_method, :));

        semilogy(ax, N_list, err_values, ...
            'LineStyle', '-', ...
            'Marker', error_markers{idx_method}, ...
            'Color', error_line_colors(idx_method, :), ...
            'LineWidth', 1.2, ...
            'MarkerSize', 5.5, ...
            'MarkerFaceColor', 'w', ...
            'DisplayName', method_names{idx_method});
        if (idx_method == 2)
            hold(ax, 'on');
        end
    end

    xlabel('$N$', 'Interpreter', 'latex');
    ylabel('$E_\infty$', 'Interpreter', 'latex');

    xlim(ax, [min(N_list), max(N_list)]);
    xticks(ax, N_list);

    grid(ax, 'on');
    legend(ax, 'Location', 'southwest', ...
        'Interpreter', 'latex', 'Box', 'off');

    if (idx_problem == 2)
        ylim([0.975,1])
    end

    format_academic_axes(ax);

    filename = fullfile(outdir, sprintf('%s_error_vs_N', ...
        problem_names{idx_problem}));
    export_academic_figure(fig, filename);
end
