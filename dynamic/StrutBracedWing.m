classdef StrutBracedWing
    % STRUTBRACEDWING  Dynamic aeroelastic model of a strut-braced wing.
    % Ritz-Galerkin model of a cantilever wing in bending and torsion, with a
    % strut spring, a point-mass tank and quasi-steady strip aerodynamics.
    %
    % Inputs:  data struct (see main.m) and initial number of shape functions
    %          Nw (bending), Nt (torsion).
    % Outputs: each solve_* method returns the object with obj.results filled.
    % Units:   SI (m, kg, N, s, Hz); angles in rad. Chordwise positions are
    %          measured from the elastic axis, positive towards the trailing
    %          edge.
    % Toolbox: Control System Toolbox (ss, step, lyap).

    properties
        wing        % Structural and inertial data of the wing
        strut       % Geometric and stiffness data of the strut
        tank        % Data for the additional mass (tank)
        aero        % Aerodynamic parameters
        % results fields: pt1a convergence, pt1b FRF, pt1c flutter,
        % pt1d step gust, pt1e white-noise gust
        results
        num_modes   % Stores the chosen number of modes (Nw, Nt)
    end

    methods
        function obj = StrutBracedWing(input, Nw, Nt)
            % CONSTRUCTOR: Initializes data and performs validation
            if nargin < 2, Nw = 1; Nt = 1; end % Default values

            % --- INPUT DATA VALIDATION ---
            if input.b <= 0 || input.c <= 0
                error('StrutBracedWing:InvalidGeometry', 'Span and chord must be positive.');
            end
            if input.EJ <= 0 || input.GJ <= 0 || input.EA <= 0
                error('StrutBracedWing:InvalidStiffness', 'Stiffness parameters must be positive.');
            end

            % Assigning modes
            obj.num_modes.Nw = Nw;
            obj.num_modes.Nt = Nt;

            % --- PARAMETERS ASSIGNMENT ---
            obj.wing = input; 
            obj.wing.e = 0.25 * input.c; % aerodynamic centre c/4 ahead of EA [m]

            % Operating parameters for the FRF and flutter analyses
            obj.results.pt1b.freq_hz = input.f_vec;
            obj.results.pt1b.U_inf = input.U_inf;
            obj.results.pt1c.xB_vec = input.xB_vec;

            % Strut
            obj.strut.EA = input.EA;
            obj.strut.gamma_rad = deg2rad(input.gamma_deg);
            obj.strut.xB = input.xB;        
            obj.strut.yB = input.b / 2;     
            obj.strut.zA = obj.strut.yB * tan(obj.strut.gamma_rad);

            % Tank: spanwise position yT and vertical offset zT [m]
            obj.tank.M  = input.M_T;
            obj.tank.yT = (input.L1 / 26) * input.b;
            obj.tank.zT = -1 - 0.5 * (input.L2 / 26);
            obj.tank.xT = 0; % Tank centered on EA

            % Aerodynamics
            obj.aero.CL_alpha = input.CL_alpha;
            obj.aero.CL_beta = input.CL_beta;
            obj.aero.CMAC_beta = input.CMAC_beta;
            obj.aero.ba = input.ba;
        end

        function [M, K] = build_matrices(obj, Nw, Nt)
            % BUILD_MATRICES Computes Mass and Stiffness matrices for Nw and Nt.
            % The polynomial shape functions satisfy the clamped root and equal
            % 1 at the tip, so the coordinates are tip deflections [m] and tip
            % twists [rad].

            b = obj.wing.b;
            EJ = obj.wing.EJ; GJ = obj.wing.GJ;
            m_w = obj.wing.m; J_cg = obj.wing.J; d = obj.wing.d;
            J_ea = J_cg + m_w * d^2; % inertia about the EA, parallel axis [kg*m^2/m]

            Kww = zeros(Nw, Nw); Ktt = zeros(Nt, Nt);
            Mww = zeros(Nw, Nw); Mtt = zeros(Nt, Nt); Mwt = zeros(Nw, Nt);

            MT = obj.tank.M; 
            eta_T = obj.tank.yT / b;
            zT = obj.tank.zT;

            % Bending and Mass Matrices
            for i = 1:Nw
                % Bending Polynomial i
                pw_i = [i+3, i+2, i+1];
                cw_i = [i*(i+1)/6, -i*(i+3)/3, (i+2)*(i+3)/6];
                cw2_i = cw_i .* pw_i .* (pw_i - 1); % Second derivative coefficients
                pw2_i = pw_i - 2;                   % Second derivative powers
                Phi_w_i_etaT = sum(cw_i .* (eta_T.^pw_i));

                for k = 1:Nw
                    pw_k = [k+3, k+2, k+1];
                    cw_k = [k*(k+1)/6, -k*(k+3)/3, (k+2)*(k+3)/6];
                    cw2_k = cw_k .* pw_k .* (pw_k - 1);
                    pw2_k = pw_k - 2;
                    Phi_w_k_etaT = sum(cw_k .* (eta_T.^pw_k));

                    % Kww = int_0^1 (Phi_w_i'' * Phi_w_k'') d_eta
                    int_Kww = sum(sum((cw2_i' * cw2_k) ./ (pw2_i' + pw2_k + 1)));
                    Kww(i,k) = (EJ / b^3) * int_Kww;

                    % Mww = int_0^1 (Phi_w_i * Phi_w_k) d_eta
                    int_Mww = sum(sum((cw_i' * cw_k) ./ (pw_i' + pw_k + 1)));
                    Mww(i,k) = m_w * b * int_Mww + MT * Phi_w_i_etaT * Phi_w_k_etaT;
                end
            end

            for j = 1:Nt
                % Torsion Polynomial j
                pt_j = [j+1, j];
                ct_j = [-j, j+1];
                ct1_j = ct_j .* pt_j;     % First derivative coefficients
                pt1_j = pt_j - 1;         % First derivative powers
                Phi_t_j_etaT = sum(ct_j .* (eta_T.^pt_j));

                for m = 1:Nt
                    pt_m = [m+1, m];
                    ct_m = [-m, m+1];
                    ct1_m = ct_m .* pt_m;
                    pt1_m = pt_m - 1;
                    Phi_t_m_etaT = sum(ct_m .* (eta_T.^pt_m));

                    % Ktt = int_0^1 (Phi_t_j' * Phi_t_m') d_eta
                    int_Ktt = sum(sum((ct1_j' * ct1_m) ./ (pt1_j' + pt1_m + 1)));
                    Ktt(j,m) = (GJ / b) * int_Ktt;

                    % Mtt = int_0^1 (Phi_t_j * Phi_t_m) d_eta
                    int_Mtt = sum(sum((ct_j' * ct_m) ./ (pt_j' + pt_m + 1)));
                    Mtt(j,m) = J_ea * b * int_Mtt + MT * (zT^2) * Phi_t_j_etaT * Phi_t_m_etaT;
                end
            end

            for i = 1:Nw
                pw_i = [i+3, i+2, i+1];
                cw_i = [i*(i+1)/6, -i*(i+3)/3, (i+2)*(i+3)/6];
                Phi_w_i_etaT = sum(cw_i .* (eta_T.^pw_i));

                for j = 1:Nt
                    pt_j = [j+1, j];
                    ct_j = [-j, j+1];
                    Phi_t_j_etaT = sum(ct_j .* (eta_T.^pt_j));

                    % Mwt = int_0^1 (Phi_w_i * Phi_t_j) d_eta. The tank adds no
                    % coupling because it sits on the EA, hence the zero factor.
                    int_Mwt = sum(sum((cw_i' * ct_j) ./ (pw_i' + pt_j + 1)));
                    Mwt(i,j) = -m_w * d * b * int_Mwt + MT * (0) * Phi_w_i_etaT * Phi_t_j_etaT;
                end
            end

            % Global Assembly
            K_wing = blkdiag(Kww, Ktt);
            M = [Mww, Mwt; Mwt', Mtt];

            % Strut stiffness: vertical spring of stiffness Kz [N/m] acting on
            % the displacement w - xB*theta of the attachment point
            eta_B = obj.strut.yB / b;
            Phi_w = zeros(Nw, 1);
            for i = 1:Nw
                pw_i = [i+3, i+2, i+1];
                cw_i = [i*(i+1)/6, -i*(i+3)/3, (i+2)*(i+3)/6];
                Phi_w(i) = sum(cw_i .* (eta_B.^pw_i));
            end

            Phi_t = zeros(Nt, 1);
            for j = 1:Nt
                pt_j = [j+1, j];
                ct_j = [-j, j+1];
                Phi_t(j) = sum(ct_j .* (eta_B.^pt_j));
            end

            d_s = obj.strut.zA / sin(obj.strut.gamma_rad);
            Kz = (obj.strut.EA / d_s) * sin(obj.strut.gamma_rad)^2;
            H = [Phi_w; -obj.strut.xB * Phi_t];
            K = K_wing + Kz * (H * H');
        end

        function [Ka, Ca] = build_aero_matrices(obj, Nw, Nt, U)
            % BUILD_AERO_MATRICES: Computes the Quasi-Steady matrices
            % of Aerodynamic Stiffness (Ka) and Aerodynamic Damping (Ca)
            % at flight speed U [m/s]. Aerodynamic loads are Ka*q + Ca*q_dot.

            b_val = obj.wing.b;
            c_val = obj.wing.c;
            e_val = obj.wing.e;
            rho = 1.225; % sea-level standard atmosphere [kg/m^3]
            q_inf = 0.5 * rho * U^2;
            cla = obj.aero.CL_alpha;

            Ka_w = zeros(Nw, Nt);
            Ka_t = zeros(Nt, Nt);

            Ca_w  = zeros(Nw, Nw);
            Ca_wt = zeros(Nw, Nt);
            Ca_tw = zeros(Nt, Nw);
            Ca_t  = zeros(Nt, Nt);

            % Constants to simplify writing
            stiff_const = q_inf * c_val * cla * b_val;
            damp_const  = 0.5 * rho * U * c_val * cla * b_val;

            % Coupled terms integration
            for i = 1:Nw
                pw_i = [i+3, i+2, i+1];
                cw_i = [i*(i+1)/6, -i*(i+3)/3, (i+2)*(i+3)/6];

                for k = 1:Nw
                    pw_k = [k+3, k+2, k+1];
                    cw_k = [k*(k+1)/6, -k*(k+3)/3, (k+2)*(k+3)/6];

                    % Integral int_0^1 (Phi_w_i * Phi_w_k) d_eta
                    int_ww = sum(sum((cw_i' * cw_k) ./ (pw_i' + pw_k + 1)));

                    % Ca_ww
                    Ca_w(i,k) = -damp_const * int_ww;
                end

                for j = 1:Nt
                    pt_j = [j+1, j];
                    ct_j = [-j, j+1];

                    % Integral int_0^1 (Phi_w_i * Phi_t_j) d_eta
                    int_wt = sum(sum((cw_i' * ct_j) ./ (pw_i' + pt_j + 1)));

                    % Ka_w_theta
                    Ka_w(i,j) = stiff_const * int_wt;

                    % Ca_w_theta and Ca_theta_w
                    Ca_wt(i,j) = -damp_const * e_val * int_wt;
                    Ca_tw(j,i) = -damp_const * e_val * int_wt; 
                end
            end

            % Pure terms integration
            for j = 1:Nt
                pt_j = [j+1, j];
                ct_j = [-j, j+1];

                for m = 1:Nt
                    pt_m = [m+1, m];
                    ct_m = [-m, m+1];

                    % Integral int_0^1 (Phi_t_j * Phi_t_m) d_eta
                    int_tt = sum(sum((ct_j' * ct_m) ./ (pt_j' + pt_m + 1)));

                    % Ka_theta_theta
                    Ka_t(j,m) = stiff_const * e_val * int_tt;

                    % Ca_theta_theta
                    Ca_t(j,m) = -damp_const * e_val^2 * int_tt;
                end
            end

            % Global Assembly 
            Ka = [zeros(Nw, Nw), Ka_w; 
                  zeros(Nt, Nw), Ka_t];

            Ca = [Ca_w,  Ca_wt; 
                  Ca_tw, Ca_t];
        end

        function obj = solve_convergence(obj)
            % SOLVE_CONVERGENCE: Evaluates independent convergence for Nw and Nt.
            % Includes internal Modal Strain Energy tracking to dynamically identify
            % the first bending and first torsion modes.
            %
            % Nw and Nt are each the first N (with Nw = Nt = N) whose frequency
            % changes by less than toll. For torsion that is not convergence:
            % the error rises above toll again at N = 5.

            max_N = 15;
            toll = 1e-3; % relative change of the natural frequency

            % Vectors for history tracking
            obj.results.pt1a.N_vec = 1:max_N;
            obj.results.pt1a.f_bending = zeros(max_N, 1);
            obj.results.pt1a.f_torsion = zeros(max_N, 1);
            obj.results.pt1a.err_b = ones(max_N, 1);
            obj.results.pt1a.err_t = ones(max_N, 1);

            % Variables to track independent convergence
            Nw_opt = 0;
            Nt_opt = 0;

            for N = 1:max_N
                [M, K] = obj.build_matrices(N, N);

                % Extract eigenvectors (V) and eigenvalues (D)
                [V, D] = eig(K, M);

                % Sort eigenvalues and corresponding eigenvectors
                [sorted_eigvals, sort_idx] = sort(real(diag(D)));
                V_sorted = V(:, sort_idx);
                freqs = sqrt(sorted_eigvals) / (2*pi);

                % Extract stiffness sub-matrices for Modal Strain Energy calculation
                % (Using the diagonal blocks of the assembled global K matrix)
                Kww_sub = K(1:N, 1:N);
                Ktt_sub = K(N+1:2*N, N+1:2*N);

                % Initialize mode indices
                i_flex = 0;
                i_tors = 0;

                % Iterate through sorted modes to identify physical nature
                for k = 1:length(freqs)
                    phi_k = V_sorted(:, k);

                    % Split eigenvector into bending and torsion components
                    phi_w = phi_k(1:N);
                    phi_t = phi_k(N+1:end);

                    % Calculate Modal Strain Energy for each component
                    E_flex = phi_w' * Kww_sub * phi_w;
                    E_tors = phi_t' * Ktt_sub * phi_t;

                    % Identify mode based on dominant energy
                    if E_flex > E_tors && i_flex == 0
                        i_flex = k; % First bending mode found
                    elseif E_tors > E_flex && i_tors == 0
                        i_tors = k; % First torsion mode found
                    end

                    % Break early if both have been found to save computation time
                    if i_flex > 0 && i_tors > 0
                        break;
                    end
                end

                % Fallback safety 
                if i_flex == 0, i_flex = 1; end
                if i_tors == 0, i_tors = 2; end

                % Store identified physical frequencies
                obj.results.pt1a.f_bending(N) = freqs(i_flex);
                obj.results.pt1a.f_torsion(N) = freqs(i_tors);

                % Convergence check
                if N > 1
                    obj.results.pt1a.err_b(N) = abs(obj.results.pt1a.f_bending(N) - obj.results.pt1a.f_bending(N-1)) / obj.results.pt1a.f_bending(N);
                    obj.results.pt1a.err_t(N) = abs(obj.results.pt1a.f_torsion(N) - obj.results.pt1a.f_torsion(N-1)) / obj.results.pt1a.f_torsion(N);

                    % 1. Check if Bending has converged
                    if obj.results.pt1a.err_b(N) < toll && Nw_opt == 0
                        Nw_opt = N;
                    end

                    % 2. Check if Torsion has converged
                    if obj.results.pt1a.err_t(N) < toll && Nt_opt == 0
                        Nt_opt = N;
                    end

                    % 3. Break loop only if both have converged
                    if Nw_opt > 0 && Nt_opt > 0
                        break;
                    end
                end
            end

            % Save decoupled optimal parameters
            if Nw_opt == 0, Nw_opt = max_N; end 
            if Nt_opt == 0, Nt_opt = max_N; end

            obj.num_modes.Nw = Nw_opt;
            obj.num_modes.Nt = Nt_opt;

            % Store maximum number of iterations for plotting
            obj.results.pt1a.N_max_run = N;
        end

        function obj = solve_frf(obj)
            % SOLVE_FRF: Computes the Frequency Response Function H(omega)
            % including quasi-steady aerodynamic loads, from aileron deflection [rad]
            % to the displacement [m] of point P at the tip, w + (c/2)*theta.

            Nw = obj.num_modes.Nw;
            Nt = obj.num_modes.Nt;
            U_inf = obj.wing.U_inf; 
            freq_hz_vec = obj.results.pt1b.freq_hz; 

            b = obj.wing.b; c = obj.wing.c;
            rho = 1.225; q_inf = 0.5 * rho * U_inf^2;

            % Extraction of Structural and Aerodynamic Matrices
            [M, K] = obj.build_matrices(Nw, Nt);
            [Ka, Ca] = obj.build_aero_matrices(Nw, Nt, U_inf);

            % Forcing Vector F_beta 
            eta_start = (b - obj.aero.ba) / b;
            Fw = zeros(Nw, 1); Ft = zeros(Nt, 1);

            for i = 1:Nw
                pw_i = [i+3, i+2, i+1];
                cw_i = [i*(i+1)/6, -i*(i+3)/3, (i+2)*(i+3)/6];
                % Integral of the polynomial from eta_start to 1
                int_val = sum(cw_i .* (1 - eta_start.^(pw_i + 1)) ./ (pw_i + 1));
                Fw(i) = q_inf * c * obj.aero.CL_beta * b * int_val;
            end

            for j = 1:Nt
                pt_j = [j+1, j];
                ct_j = [-j, j+1];
                % Integral of the polynomial from eta_start to 1
                int_val = sum(ct_j .* (1 - eta_start.^(pt_j + 1)) ./ (pt_j + 1));
                m_arm = obj.wing.e * obj.aero.CL_beta + c * obj.aero.CMAC_beta;
                Ft(j) = q_inf * c * m_arm * b * int_val;
            end
            F_beta = [Fw; Ft];

            % FRF Calculation 
            obj.results.pt1b.H_P = zeros(length(freq_hz_vec), 1);

            Phi_P = [ones(Nw, 1); (c/2) * ones(Nt, 1)];

            for k = 1:length(freq_hz_vec)
                omega = 2 * pi * freq_hz_vec(k);

                % Coupled Dynamic Impedance Matrix
                Z = -omega^2 * M - 1i * omega * Ca + (K - Ka);

                q_sol = Z \ F_beta;
                obj.results.pt1b.H_P(k) = Phi_P' * q_sol;
            end
        end

        function obj = solve_flutter(obj)
            % SOLVE_FLUTTER: Finds the strut position xB
            % that minimizes the Flutter velocity U_F.
            % Additionally computes the Divergence speed U_D.
            % Speeds in m/s; NaN if the instability does not appear within the sweep.

            Nw_opt = obj.num_modes.Nw;
            Nt_opt = obj.num_modes.Nt;
            xB_vec = obj.results.pt1c.xB_vec;

            % Speed sweep [m/s]; the 0.1 m/s step is the resolution of U_F and U_D
            U_vec = 1:0.1:200; 
            UF_vec = zeros(size(xB_vec));
            UD_vec = zeros(size(xB_vec)); % Array to store Divergence speeds

            [M, ~] = obj.build_matrices(Nw_opt, Nt_opt);
            xB_baseline = obj.strut.xB; % Save the baseline parameter

            for i = 1:length(xB_vec)
                % Assign the new strut position
                obj.strut.xB = xB_vec(i);

                % Recalculate only the structural stiffness K
                [~, K_struct] = obj.build_matrices(Nw_opt, Nt_opt);
                UF = NaN;
                UD = NaN;

                for U = U_vec
                    % Get aerodynamics for the current velocity U
                    [Ka, Ca] = obj.build_aero_matrices(Nw_opt, Nt_opt, U);

                    % State Space formulation: dx/dt = A * x (with x = [q_dot; q])
                    % A = [ M\Ca , -M\(K-Ka) ; I , 0 ]
                    K_tot = K_struct - Ka;
                    A_mat = [M\Ca, -M\K_tot;
                             eye(Nw_opt+Nt_opt), zeros(Nw_opt+Nt_opt)];

                    % Calculate instability eigenvalues
                    eigs_A = eig(A_mat);
                    is_unstable = real(eigs_A) > 1e-4;
                    is_oscillatory = abs(imag(eigs_A)) > 1e-4;

                    % Check for Divergence (Static Instability: Real > 0, Imag == 0)
                    if isnan(UD) && any(is_unstable & ~is_oscillatory)
                        UD = U;
                    end

                    % Check for Flutter (Dynamic Instability: Real > 0, Imag > 0)
                    if isnan(UF) && any(is_unstable & is_oscillatory)
                        UF = U;
                    end

                    % Break the inner loop only if both instabilities have been found
                    % (or if we reach the end of the velocity sweep)
                    if ~isnan(UF) && ~isnan(UD)
                        break;
                    end
                end
                UF_vec(i) = UF;
                UD_vec(i) = UD;
            end

            % Restore the baseline parameter
            obj.strut.xB = xB_baseline;

            % Find the minimum flutter speed
            obj.results.pt1c.UF_vec = UF_vec;
            obj.results.pt1c.UD_vec = UD_vec; 
            [min_UF, min_idx] = min(UF_vec);
            obj.results.pt1c.UF_min = min_UF;
            obj.results.pt1c.xB_min = xB_vec(min_idx);
            % Baseline is the first sweep point, i.e. the strut at the leading edge
            obj.results.pt1c.UF_baseline = obj.results.pt1c.UF_vec(1);

        end

        function obj = solve_gust_step(obj)
            % SOLVE_GUST_STEP: Computes the time response to a uniform vertical gust
            % step (1 m/s) using the Direct Recovery (Modal Displacement) method to
            % extract the root bending moment Mx(0,t) [Nm] and computes settling time.

            [A_sys, B_sys, C_ss] = obj.gust_model();

            % Step response; no direct feedthrough in the Modal Displacement method
            sys_ss = ss(A_sys, B_sys, C_ss, 0);
            t_vec = linspace(0, 5, 2000); % 5 seconds simulation window
            [Mx_out, t_out] = step(sys_ss, t_vec);

            % Store results
            obj.results.pt1d.t = t_out;
            obj.results.pt1d.Mx = Mx_out;
            [~, max_idx] = max(abs(Mx_out));
            obj.results.pt1d.Mx_max = Mx_out(max_idx);
            obj.results.pt1d.Mx_steady = Mx_out(end);

            % Settling time [s]: last exit from a 2% band around the final value
            tolerance = 0.02 * abs(obj.results.pt1d.Mx_steady);
            is_outside = abs(Mx_out - obj.results.pt1d.Mx_steady) > tolerance;
            last_outside_idx = find(is_outside, 1, 'last');

            if isempty(last_outside_idx)
                obj.results.pt1d.t_settling = 0;
            elseif last_outside_idx == length(t_out)
                obj.results.pt1d.t_settling = NaN;
            else
                obj.results.pt1d.t_settling = t_out(last_outside_idx + 1);
            end
        end

        function obj = solve_gust_noise(obj)
            % SOLVE_GUST_NOISE: Computes the variance of the root bending moment
            % Mx(0,t) [(Nm)^2] in response to a unit intensity white noise gust by
            % solving the continuous Lyapunov equation.

            [A_sys, B_sys, C_ss] = obj.gust_model();

            % With no direct feedthrough (Direct Recovery), the output variance stays
            % finite under white noise.

            % Lyapunov equation: A*Sigma + Sigma*A' + B*W*B' = 0
            % With unit intensity white noise, W = 1.
            % MATLAB's lyap(A, Q) solves A*X + X*A' + Q = 0
            Sigma_x = lyap(A_sys, B_sys * B_sys');

            % Output variance [(Nm)^2]
            var_Mx = C_ss * Sigma_x * C_ss';

            % Store results for plotting and reporting
            obj.results.pt1e.var_Mx = var_Mx;
            obj.results.pt1e.std_Mx = sqrt(var_Mx);

            % Store matrices for PSD plot
            obj.results.pt1e.A = A_sys;
            obj.results.pt1e.B = B_sys;
            obj.results.pt1e.C = C_ss;

            % PSD for the figure: |H(f)|^2, the two-sided density for unit input,
            % evaluated at positive frequencies only
            freq_hz = linspace(0.1, 100, 1000); % Range: 0.1 to 100 Hz
            omega_vec = 2 * pi * freq_hz;
            S_Mx = zeros(length(omega_vec), 1);
            I = eye(size(A_sys));

            for k = 1:length(omega_vec)
                omega = omega_vec(k);
                % H(jw) = C * (jwI - A)^(-1) * B
                H_jw = C_ss * ((1i * omega * I - A_sys) \ B_sys);
                S_Mx(k) = abs(H_jw)^2;
            end

            % Saving vectors for the plot
            obj.results.pt1e.freq_hz = freq_hz;
            obj.results.pt1e.S_Mx = S_Mx;
        end

        function print_report(obj)
            fprintf('\n===============================================================\n');
            fprintf('       AEROELASTIC ANALYSIS REPORT\n');
            fprintf('===============================================================\n');
            if isfield(obj.results, 'pt1a')
                res = obj.results.pt1a;
                fprintf('--- Ritz-Galerkin Convergence ---\n');
                fprintf('  Selected Nw              : %d functions\n', obj.num_modes.Nw);
                fprintf('  Selected Nt              : %d functions\n', obj.num_modes.Nt);
                fprintf('  1st Bending Frequency    : %10.3f [Hz]\n', res.f_bending(obj.num_modes.Nw));
                fprintf('  1st Torsion Frequency    : %10.3f [Hz]\n', res.f_torsion(obj.num_modes.Nt));
            end
            fprintf('===============================================================\n\n');
            if isfield(obj.results, 'pt1b')
                fprintf('\n--- Frequency Response Function ---\n');
                [max_mag, idx] = max(abs(obj.results.pt1b.H_P));
                fprintf('  Operating Speed (U_inf)  : %10.2f [m/s]\n', obj.results.pt1b.U_inf);
                fprintf('  Peak Magnitude at P      : %10.3e [m/rad]\n', max_mag);
                fprintf('  Resonant Frequency       : %10.2f [Hz]\n', obj.results.pt1b.freq_hz(idx));
            end
            fprintf('===============================================================\n\n');
            if isfield(obj.results, 'pt1c')
                fprintf('\n--- Flutter Stability Analysis ---\n');
                fprintf('  Flutter Speed at (xB=-0.5c): %10.2f [m/s]\n', obj.results.pt1c.UF_baseline);
                fprintf('  Min Flutter Speed (U_F)    : %10.2f [m/s]\n', obj.results.pt1c.UF_min);
                fprintf('  Worst Attachment (x_B)     : %10.3f [m] (from Elastic Axis)\n', obj.results.pt1c.xB_min);
            end
            fprintf('===============================================================\n\n');
            if isfield(obj.results, 'pt1d')
                fprintf('\n--- Gust Response (Direct Recovery) ---\n');
                fprintf('  Operating Speed (U_inf)  : %10.2f [m/s]\n', obj.wing.U_inf);
                fprintf('  Max Bending Moment (M_x) : %10.2f [Nm]\n', obj.results.pt1d.Mx_max);
                fprintf('  Steady-State M_x         : %10.2f [Nm]\n', obj.results.pt1d.Mx_steady);
                fprintf('  Settling Time (2%%)      : %10.2f [s]\n', obj.results.pt1d.t_settling);
            end
            fprintf('===============================================================\n\n');
            if isfield(obj.results, 'pt1e')
                fprintf('\n--- Stochastic Gust Response (Lyapunov) ---\n');
                fprintf('  Operating Speed (U_inf)  : %10.2f [m/s]\n', obj.wing.U_inf);
                fprintf('  M_x Variance (Var)       : %10.2e [Nm]^2\n', obj.results.pt1e.var_Mx);
                fprintf('  M_x Standard Dev (1-sigma) : %10.2f [Nm]\n', obj.results.pt1e.std_Mx);

            end

        end
    end

    methods (Access = private)
        function [A_sys, B_sys, C_ss] = gust_model(obj)
            % GUST_MODEL: state-space model shared by both gust analyses, at the
            % current U_inf. State x = [q_dot; q], input vertical gust speed
            % [m/s], output root bending moment Mx(0) [Nm].

            Nw = obj.num_modes.Nw;
            Nt = obj.num_modes.Nt;
            U_inf = obj.wing.U_inf;
            b = obj.wing.b; c = obj.wing.c; e = obj.wing.e;
            rho = 1.225;
            EJ = obj.wing.EJ;

            % Extract Structural and Aerodynamic Matrices
            [M, K] = obj.build_matrices(Nw, Nt);
            [Ka, Ca] = obj.build_aero_matrices(Nw, Nt, U_inf);
            K_tot = K - Ka;

            % 1. Formulate the State-Space system: dx/dt = A*x + B*u
            N_tot = Nw + Nt;
            A_sys = [M\Ca, -M\K_tot;
                eye(N_tot), zeros(N_tot)];

            % Gust Generalized Force Vector (Qg), uniform gust along the span
            q_gust = 0.5 * rho * U_inf * c * obj.aero.CL_alpha;
            Qg_w = zeros(Nw, 1); Qg_t = zeros(Nt, 1);

            % 2/(i+4) and 2/(j+2) are the integrals of the shape functions
            for i = 1:Nw
                Qg_w(i) = q_gust * b * (2 / (i + 4));
            end

            for j = 1:Nt
                Qg_t(j) = q_gust * e * b * (2 / (j + 2));
            end
            Qg = [Qg_w; Qg_t];

            % Input matrix
            B_sys = [M\Qg;
                zeros(N_tot, 1)];

            % 2. Direct Recovery formulation for C matrix: Mx(0) from the root
            % curvature, which only the first bending polynomial has
            V_qw = zeros(1, Nw);
            V_qw(1) = EJ * 4 / b^2;

            V_qt = zeros(1, Nt); % Torsion does not contribute to bending moment

            % The C matrix maps the state [dot_q;q] to the output Mx(0)
            C_ss = [zeros(1, N_tot), V_qw, V_qt];
        end
    end
end
