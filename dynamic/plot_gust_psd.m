function plot_gust_psd(sys)
% PLOT_GUST_PSD  Power spectral density of the root bending moment.
% PSD of Mx(0,t) under a white noise gust, annotated with the variance from
% the Lyapunov equation. The density is two-sided but drawn for f > 0 only:
% the variance is its integral over all frequencies, not the area shown.
%
% Input:   sys, a StrutBracedWing after solve_gust_noise.
% Output:  one figure.
% Units:   f in Hz, PSD in (Nm)^2/Hz, variance in (Nm)^2.
% Toolbox: none (base MATLAB).

    % Safety check
    if ~isfield(sys.results, 'pt1e')
        warning('No Lyapunov data found to plot.');
        return;
    end
    
    res = sys.results.pt1e;
    freq_hz = res.freq_hz;
    S_Mx = res.S_Mx;

    %colors
    color_line = [0.15, 0.45, 0.20];
    
    
    % Create main figure
    figure('Name', 'Power Spectral Density', 'Position', [350, 250, 950, 500], 'Color', 'w');
    
    tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'normal');
    ax = nexttile; hold on; grid on; box on;
    
    % --- VISUAL REFINEMENT ---
    set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 16, 'LineWidth', 1.2);
    ax.GridLineStyle = ':'; ax.GridAlpha = 0.25;
    set(ax, 'YScale', 'log'); % Log scale is standard for PSD
    
    % Main PSD Curve
    plot(freq_hz, S_Mx, 'LineWidth', 2.5, 'Color', color_line, ...
        'DisplayName', 'PSD of $M_x(0,t)$');
    
    % Variance Results 
    str1 = sprintf('$\\sigma_{M_x}^2 = %.2e \\; [\\mathrm{Nm}]^2$', res.var_Mx);
    str2 = sprintf('$\\sigma_{M_x} = %.0f \\; \\mathrm{Nm}$', res.std_Mx);
    var_text = {str1; str2};
    
    text(0.95, 0.90, var_text, 'Units', 'normalized', ...
        'Interpreter', 'latex', 'FontSize', 16, 'BackgroundColor', 'w', ...
        'EdgeColor', 'k', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'Margin', 8);
    
    % --- AXIS SETUP ---
    xlabel('Frequency $f$ [Hz]', 'FontSize', 17, 'Interpreter', 'latex');
    ylabel('PSD $S_{M_x}(f)$ $[(\mathrm{Nm})^2/\mathrm{Hz}]$', 'FontSize', 17, 'Interpreter', 'latex');

     % title
    title_str = sprintf('\\textbf{Stochastic Response - Power Spectral Density ($N_w=%d, N_t=%d$)}', ...
                        sys.num_modes.Nw, sys.num_modes.Nt);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 17);
    
    legend('Location', 'southwest', 'FontSize', 14, 'Interpreter', 'latex', 'Box', 'on');
    xlim([0, max(freq_hz)]);
    
    % Y-limits
    ylim([min(S_Mx)/5, max(S_Mx)*5]);
end