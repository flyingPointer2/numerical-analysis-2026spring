function export_academic_figure(fig, filename)
%EXPORT_ACADEMIC_FIGURE Export figure to PNG and PDF.

    exportgraphics(fig, [filename, '.png'], 'Resolution', 300);
    exportgraphics(fig, [filename, '.pdf'], 'ContentType', 'vector');
end