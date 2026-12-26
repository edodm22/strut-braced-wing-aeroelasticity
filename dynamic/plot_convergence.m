function plot_convergence(sys)
    % PLOT_CONVERGENCE  Convergence of the first natural frequencies.
    % First bending and torsion frequencies and their relative change against
    % the number of shape functions N, marking the Nw and Nt picked.
    %
    % Input:   sys, a StrutBracedWing after solve_convergence.
    % Output:  one figure.
    % Units:   frequency in Hz, relative error dimensionless.
    % Toolbox: none (base MATLAB).

    % Safety check
    if ~isfield(sys.results, 'pt1a') || ~isfield(sys.num_modes, 'Nw')
        warning('No convergence data found to plot.');
        return;
    end
    
    res = sys.results.pt1a;
    Nw_opt = sys.num_modes.Nw;
    Nt_opt = sys.num_modes.Nt;
    
    % Use the generalized modes from the class to plot up to the maximum iteration
    N_run = res.N_max_run;
    N_valid = 1:N_run;      % Indices of valid iterations up to convergence
    N_err = N_valid(2:end); % Indices for error (starts from N=2)
    
   % --- COLORS ---
    color_shade = [0.93, 0.98, 0.93]; 
    color_yellow = [0.95, 0.75, 0];
    color_dark_green = [0.0, 0.45, 0.15];
    
    % Create main figure
    figure('Name', 'Modal Convergence Study', 'Color', 'w');
      
    t = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'normal');
    title_str = sprintf('\\textbf{Independent Modal Convergence ($N_w = %d, N_t = %d$)}', Nw_opt, Nt_opt);
    sgtitle(title_str, 'Interpreter', 'latex', 'FontSize', 16);   
    
    % ==========================================
    % SUBPLOT 1: FREQUENCY CONVERGENCE
    % ==========================================
    ax1 = nexttile; 
    hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    
    % --- VISUAL REFINEMENT ---
    set(ax1, 'TickLabelInterpreter', 'latex', 'FontSize', 14, 'LineWidth', 1.2); 
    ax1.GridLineStyle = ':'; 
    ax1.GridAlpha = 0.5;
    
    % 1. Main Frequency Curves
    plot(ax1, N_valid, res.f_bending(N_valid), '-o', 'Color', [0 0.447 0.741], ...
        'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'w', ...
        'DisplayName', 'First Bending');
    plot(ax1, N_valid, res.f_torsion(N_valid), '-s', 'Color', [0.850 0.325 0.098], ...
        'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'w', ...
        'DisplayName', 'First Torsion');
        
    % 2. Independent Convergence Markers
    plot(ax1, Nw_opt, res.f_bending(Nw_opt), 'x', 'MarkerSize', 16, ...
        'Color', color_yellow, 'LineWidth', 3.5, ...
        'DisplayName', sprintf('Selected $N_w = %d$', Nw_opt));
    plot(ax1, Nt_opt, res.f_torsion(Nt_opt), 'x', 'MarkerSize', 16, ...
        'Color', color_yellow, 'LineWidth', 3.5, ...
        'DisplayName', sprintf('Selected $N_t = %d$', Nt_opt));
        
    % --- AXIS SETUP ---
    ylabel('Frequency [Hz]', 'FontSize', 16, 'Interpreter', 'latex');
    legend(ax1, 'Location', 'best', 'FontSize', 12, 'Interpreter', 'latex');
    xlim(ax1, [1, max(N_valid)]);
    
    % ==========================================
    % SUBPLOT 2: RELATIVE ERROR
    % ==========================================
    ax2 = nexttile;
    hold(ax2, 'on'); box(ax2, 'on');
    
    % --- VISUAL REFINEMENT ---
    set(ax2, 'TickLabelInterpreter', 'latex', 'FontSize', 14, 'LineWidth', 1.2);
    set(ax2, 'YScale', 'log'); 
    
    % 1. Main Error Curves & Safe Zone
    fill(ax2, [1, max(N_valid), max(N_valid), 1], [1e-10, 1e-10, 1e-3, 1e-3], ...
        color_shade, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    
    
    grid(ax2, 'on');
    ax2.GridLineStyle = ':'; 
    ax2.GridAlpha = 0.5;
    set(ax2, 'Layer', 'top'); 
        
    plot(ax2, N_err, res.err_b(N_err), '-o', 'Color', [0 0.447 0.741], ...
        'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'w', ...
        'DisplayName', 'Bending Error Rate');
    plot(ax2, N_err, res.err_t(N_err), '-s', 'Color', [0.850 0.325 0.098], ...
        'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'w', ...
        'DisplayName', 'Torsion Error Rate');
        
    % 2. Tolerance Threshold Line & Annotation
    yline(ax2, 1e-3, '--', 'Color', color_dark_green, 'LineWidth', 2.5, ...
      'DisplayName', 'Tolerance Threshold ($\varepsilon < 10^{-3}$)');
      
    text(1.2, 1.5e-3, '\textbf{Tolerance Threshold} ($\varepsilon < 10^{-3}$)', ...
        'Color', color_dark_green, 'FontSize', 12, 'Interpreter', 'latex', 'VerticalAlignment', 'bottom');
        
    % --- AXIS SETUP ---
    xlabel('Number of Shape Functions', 'FontSize', 16, 'Interpreter', 'latex');
    ylabel('Relative Error [-]', 'FontSize', 16, 'Interpreter', 'latex');
    legend(ax2, 'Location', 'northeast', 'FontSize', 12, 'Interpreter', 'latex');
    xlim(ax2, [1, max(N_valid)]);
    
    % Enforce a clean Y-limit for the error plot to avoid extreme scaling
    min_err = min([res.err_b(N_err); res.err_t(N_err)]);
    ylim(ax2, [max(1e-6, min_err/10), 1]);
end