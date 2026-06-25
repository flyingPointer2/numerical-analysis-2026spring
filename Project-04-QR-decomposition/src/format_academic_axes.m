function format_academic_axes(ax)
%FORMAT_ACADEMIC_AXES Apply academic plotting style to the current axes.
%
% Style preferences:
%   - inward ticks
%   - Times New Roman for English/numbers
%   - no legend box
%   - moderate line width
%   - compact margins

    % Axis position:
    % left = 1.0 cm, bottom = 1.0 cm,
    % right margin = 0.2 cm, top margin = 0.2 cm
    fig = ancestor(ax, 'figure');
    old_units_fig = fig.Units;
    old_units_ax = ax.Units;

    fig.Units = 'centimeters';
    ax.Units = 'centimeters';
    fig_pos = fig.Position;

    left_margin   = 1.25;
    bottom_margin = 1.25;
    right_margin  = 0.35;
    top_margin    = 0.35;

    ax_width  = fig_pos(3) - left_margin - right_margin;
    ax_height = fig_pos(4) - bottom_margin - top_margin;

    ax.Position = [left_margin, bottom_margin, ax_width, ax_height];

    % Font and line settings
    set(ax, ...
        'FontName', 'Times New Roman', ...
        'FontSize', 8.5, ...
        'LineWidth', 1.0, ...
        'TickDir', 'in', ...
        'TickLength', [0.015, 0.015], ...
        'Box', 'on', ...
        'Layer', 'top');

    % Label formatting
    ax.XLabel.FontName = 'Times New Roman';
    ax.YLabel.FontName = 'Times New Roman';
    ax.XLabel.FontSize = 10.5;
    ax.YLabel.FontSize = 10.5;

    % Title formatting
    ax.Title.FontName = 'Times New Roman';
    ax.Title.FontSize = 10.5;

    % % Remove legend box if legend exists
    % lgd = legend(ax);
    % if ~isempty(lgd) && isvalid(lgd)
    %     set(lgd, ...
    %         'Box', 'off', ...
    %         'FontName', 'Times New Roman', ...
    %         'FontSize', 9);
    % end

    fig.Units = old_units_fig;
    ax.Units = old_units_ax;
end