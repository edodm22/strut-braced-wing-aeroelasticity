% MAIN  Dynamic aeroelastic analysis of a strut-braced wing with a tank.
% Natural frequencies, aileron frequency response, flutter and divergence
% speed against strut position, and response to a step gust and to a
% white-noise gust.
%
% Inputs:  none, all data are defined below.
% Outputs: the object sys (results in sys.results), five figures and a console
%          report.
% Units:   SI (m, kg, N, s, Hz); angles in rad unless the name ends in _deg.
% Toolbox: Control System Toolbox (ss, step, lyap). Written with MATLAB R2025b.
% Run:     run this file from the folder that holds StrutBracedWing.m and the
%          plot_*.m functions.

clear;
close all;
clc;

% 1. Initial Data Definition
% L1, L2 [-] only set the tank position: yT = L1/26*b, zT = -1 - L2/52
input_data.L1 = 5;
input_data.L2 = 13;

% Simulation & Operating Parameters
input_data.U_inf = 25;                     % Flight speed [m/s]
input_data.f_vec = linspace(0, 100, 500);  % Range of frequencies [Hz]
input_data.xB_vec = linspace(-0.5, 0.5, 100); % Sweep strut's position for Flutter [m]

input_data.b  = 14;          % Wing span [m] 
input_data.c  = 1;           % Wing chord [m] 
input_data.EJ = 1e7;         % Bending stiffness [Nm^2] 
input_data.GJ = 1e6;         % Torsional stiffness [Nm^2] 
input_data.EA = 1e8;         % Strut axial stiffness [N] 
input_data.m  = 27;          % Wing mass per unit span [kg/m] 
input_data.J  = 7.56;        % Wing moment of inertia [kg*m^2/m]
input_data.d  = 0.15;        % CG-EA distance [m] 
input_data.gamma_deg = 15;   % Strut angle [deg]
input_data.xB = -0.5;        % Strut chordwise position from EA, leading edge [m]
input_data.M_T = 100;        % Tank mass [kg] 

% Aerodynamic Data 
input_data.CL_alpha = 2*pi;  % [1/rad]
input_data.ba = 2.5;         % Aileron span [m]
input_data.CL_beta = pi;     % [1/rad]
input_data.CMAC_beta = -0.1; % [1/rad]

% 2. System Initialization (Object Creation)
sys = StrutBracedWing(input_data, 1, 1);

% 3. Run Analysis (order matters: convergence sets the number of shape
% functions used by the following methods)
sys = sys.solve_convergence();
sys = sys.solve_frf();
sys = sys.solve_flutter();

% U_inf changes here, before the gust analyses: they run at 75% of the flutter
% speed found with the strut at the leading edge (xB = -0.5c)
sys.wing.U_inf = 0.75 * sys.results.pt1c.UF_baseline;

sys = sys.solve_gust_step();
sys = sys.solve_gust_noise();

% 4. External Plotting Functions
plot_convergence(sys);
plot_frf(sys);
plot_flutter(sys);
plot_gust_step(sys);
plot_gust_psd(sys);

% 5. Results
sys.print_report();