function plot_flutter(sys)
% PLOT_FLUTTER  Stability boundaries against strut attachment position.
% Flutter speed U_F and divergence speed U_D against the chordwise attachment
% x_B, marking the minimum flutter speed.
%
% Input:   sys, a StrutBracedWing after solve_flutter.
% Output:  one figure.
% Units:   speeds in m/s; x_B in m from the elastic axis, positive aft.
% Toolbox: none (base MATLAB).

    if ~isfield(sys.results, 'pt1c')
        warning('No flutter data found to plot.');
        return;
    end
    
    res = sys.results.pt1c;
    
    % --- COLORS ---
    color_curve = [0.00, 0.40, 0.70]; % Deep Blue
    color_div   = [0.85, 0.32, 0.20]; % Brick Red for Divergence
    color_fill  = [0.90, 0.94, 0.98]; % Ice Blue for the stable flight envelope
    color_min   = [0.95, 0.75, 0.00]; % Golden Yellow
    color_ea    = [0.40, 0.60, 0.40]; % Muted Green
    
    figure('Name', 'Aeroelastic Stability Boundaries', 'Color', 'w');
    ax = gca; hold on; grid on; box on;
    
    % --- VISUAL REFINEMENT ---
    set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 14, 'LineWidth', 1.2);
    ax.GridLineStyle = ':'; ax.GridAlpha = 0.3;
    
    % --- STABILITY ENVELOPE COMPUTATION ---
    UD_safe = res.UD_vec;
    UD_safe(isnan(UD_safe)) = inf;
    U_stable_bound = min(res.UF_vec, UD_safe);
    
    % Shaded Stable Region (Under the lowest critical boundary)
    fill(ax, [res.xB_vec(1), res.xB_vec, res.xB_vec(end)], ...
         [0, U_stable_bound, 0], color_fill, 'EdgeColor', 'none', ...
         'HandleVisibility', 'off');
         
    set(ax, 'Layer', 'top');
    
    % 1. Main Flutter Curve
    plot(res.xB_vec, res.UF_vec, 'LineWidth', 2.5, 'Color', color_curve, ...
        'DisplayName', 'Flutter Boundary $U_F$');
    
    % 2. Minimum Highlight (Cross Marker)  
    str_min = sprintf('Minimum ($x_B = %.2fc$, $U_F = %.0f$ m/s)', ...
                      res.xB_min, res.UF_min);
    plot(res.xB_min, res.UF_min, 'x', 'MarkerSize', 12, 'Color', color_min, ...
         'LineWidth', 3.5, 'DisplayName', str_min);
         
    % 3. Divergence Curve (Dashed)
    plot(res.xB_vec, res.UD_vec, '--', 'LineWidth', 2.5, 'Color', color_div, ...
        'DisplayName', 'Divergence Speed $U_D$');
         
    % --- REFERENCE LINES & ANNOTATIONS ---
    ylim([0, 130]);
    y_lims = ylim;
    y_range = y_lims(2) - y_lims(1);
    
    % Elastic Axis Reference 
    xline(0, '--', 'Color', color_ea, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    text(0.02, y_lims(1) + 0.1*y_range, '\textbf{EA}', 'Color', color_ea, ...
        'Rotation', 90, 'FontSize', 12, 'Interpreter', 'latex', ...
        'VerticalAlignment', 'bottom');
    
   % Wing Edge Labels (Rotated 90 degrees)
    text(-0.46, y_lims(1) + 0.1*y_range, '\textbf{Leading Edge}', ...
        'Color', [0.4 0.4 0.4], 'Rotation', 90, 'FontSize', 12, ...
        'Interpreter', 'latex', 'VerticalAlignment', 'bottom', ...
        'HorizontalAlignment', 'left');
        
    text(0.46, y_lims(1) + 0.1*y_range, '\textbf{Trailing Edge}', ...
        'Color', [0.4 0.4 0.4], 'Rotation', 90, 'FontSize', 12, ...
        'Interpreter', 'latex', 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', 'left');
    
    % --- AXIS SETUP ---
    xlabel('Strut Chordwise Attachment Position, $x_B$ [m]', ...
           'FontSize', 16, 'Interpreter', 'latex');
    ylabel('Critical Instability Speed, $U_{crit}$ [m/s]', ...
           'FontSize', 16, 'Interpreter', 'latex'); 
    
        % Title 
    title_format = ['\\textbf{Flutter and Divergence Speeds ', ...
                    'vs Strut Position ($N_w=%d, N_t=%d$)}'];
    title_str = sprintf(title_format, sys.num_modes.Nw, sys.num_modes.Nt);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 16);
    
    legend('Location', 'northwest', 'FontSize', 12, ...
           'Interpreter', 'latex', 'Box', 'on');
    xlim([-0.5, 0.5]);
end