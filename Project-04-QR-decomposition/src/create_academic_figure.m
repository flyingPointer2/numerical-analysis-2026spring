function fig = create_academic_figure(fig_width_cm, fig_height_cm)
%CREATE_ACADEMIC_FIGURE Create a figure with academic-style size settings.
%
% Typical single-panel figure:
%   width  ~ 7.5--8 cm
%   aspect ~ 4:3

    fig = figure( ...
        'Color', 'w', ...
        'Units', 'centimeters', ...
        'Position', [2, 2, fig_width_cm, fig_height_cm]);
end