function plot_gust_step(sys)
% PLOT_GUST_STEP  Root bending moment after a step vertical gust.
% Time history of Mx(0,t), computed with the Direct Recovery method, with its
% steady-state and peak values.
%
% Input:   sys, a StrutBracedWing after solve_gust_step.
% Output:  one figure.
% Units:   time in s, moment in Nm, for a 1 m/s gust.
% Toolbox: none (base MATLAB).

    % Safety check
    if ~isfield(sys.results, 'pt1d')
        warning('No gust response data found to plot.');
        return;
    end
    
    res = sys.results.pt1d;
    
    %colors
    color_line   = [0.35, 0.20, 0.65]; 
    color_fill   = [0.92, 0.88, 0.95]; 
    color_steady = [0.40, 0.40, 0.40]; 
    color_peak   = [0.95, 0.75, 0.00]; 
    
    % Create main figure
    figure('Name', 'Gust Response', 'Position', [300, 200, 950, 500], 'Color', 'w');
    
    %title
    t = tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'normal');
    ax = nexttile; hold on; grid on; box on;
    
    % --- VISUAL REFINEMENT ---
    set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 16, 'LineWidth', 1.2);
    ax.GridLineStyle = ':'; ax.GridAlpha = 0.25;
    
    % Main Time History Curve
    plot(res.t, res.Mx, 'LineWidth', 2.5, 'Color', color_line, ...
        'DisplayName', 'Transient Response $M_x(0,t)$');
    
    % Reference Lines
    yline(res.Mx_steady, '--', 'Color', color_steady, 'LineWidth', 2, ...
        'DisplayName', sprintf('Steady-State (%.0f Nm)', res.Mx_steady));
    
    [~, max_idx] = max(abs(res.Mx));

    % Max point
    plot(res.t(max_idx), res.Mx(max_idx), 'x', 'MarkerSize', 17, ...
        'Color', color_peak, 'LineWidth', 3.5, ...
        'DisplayName', sprintf('Peak Value (%.0f Nm)', res.Mx(max_idx)));
    
    % --- AXIS SETUP ---
    xlabel('Time $t$ [s]', 'FontSize', 16, 'Interpreter', 'latex');
    ylabel('Root Bending Moment $M_x(0,t)$ [Nm]', 'FontSize', 17, 'Interpreter', 'latex');
    
    title_str = sprintf('\\textbf{Response to Step Gust (Direct Recovery) ($N_w=%d, N_t=%d$)}', ...
                        sys.num_modes.Nw, sys.num_modes.Nt);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 17);
    
    legend('Location', 'southeast', 'FontSize', 14, 'Interpreter', 'latex', 'Box', 'on');
    xlim([0, max(res.t)]);
    
    %Y-limit 
    y_limits = ylim;
    ylim([min(0, y_limits(1)*1.1), y_limits(2)*1.1]);
end