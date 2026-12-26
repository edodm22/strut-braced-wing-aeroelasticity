function plot_frf(sys)
% PLOT_FRF  Bode plot of the aileron frequency response at point P.
%
% Input:   sys, a StrutBracedWing after solve_frf.
% Output:  one figure.
% Units:   frequency in Hz; magnitude in dB of m/rad; phase in deg.
% Toolbox: none (base MATLAB).

 % Safety check
    if ~isfield(sys.results, 'pt1b')
        warning('No FRF data found to plot.');
        return;
    end

    res = sys.results.pt1b;
    freq = res.freq_hz;
    H = res.H_P;
    
    %colors
    color_mag   = [0.00, 0.30, 0.60]; 
    color_phase = [0.75, 0.20, 0.10]; 

    % Create main figure
    figure('Name', 'Bode Plot', 'Position', [200, 100, 950, 750], 'Color', 'w');
    
    %title
    t = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'normal');
    title_str = sprintf('\\textbf{Bode Plot - Point P ($N_w = %d, N_t = %d$)}', ...
                        sys.num_modes.Nw, sys.num_modes.Nt);
    sgtitle(title_str, 'Interpreter', 'latex', 'FontSize', 17);
    
    % --- MAGNITUDE ---
    ax1 = nexttile; hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    set(ax1, 'TickLabelInterpreter', 'latex', 'FontSize', 17, 'LineWidth', 1.2);
    ax1.GridLineStyle = ':'; ax1.GridAlpha = 0.25;
    mag_dB = 20 * log10(abs(H));
    plot(ax1, freq, mag_dB, 'LineWidth', 2.5, 'Color', color_mag);
    ylabel('Magnitude [dB]', 'FontSize', 17, 'Interpreter', 'latex');
    
    % --- PHASE ---
    ax2 = nexttile; hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    set(ax2, 'TickLabelInterpreter', 'latex', 'FontSize', 17, 'LineWidth', 1.2);
    ax2.GridLineStyle = ':'; ax2.GridAlpha = 0.25;
    phase_deg = rad2deg(unwrap(angle(H)));
    plot(ax2, freq, phase_deg, 'LineWidth', 2.5, 'Color', color_phase);
    
    % --- AXIS SETUP ---
    xlabel('Frequency $f$ [Hz]', 'FontSize', 17, 'Interpreter', 'latex');
    ylabel('Phase [deg]', 'FontSize', 17, 'Interpreter', 'latex');
    linkaxes([ax1, ax2], 'x'); 
    set([ax1, ax2], 'XScale', 'log');
    xlim(ax1, [1, max(freq)]);
    
end