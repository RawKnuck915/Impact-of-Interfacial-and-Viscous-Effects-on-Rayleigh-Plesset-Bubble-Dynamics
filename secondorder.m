% Second-Order Bubble Oscillation Comparison (Rayleigh-Plesset)

clear; clc; close all;

%% 1. Physical Constants (Water & Air at 20 C)
rho   = 1000;       % Density of water (kg/m^3)
P_inf = 101325;     % Ambient static pressure (Pa)
gamma = 1.4;        % Polytropic index (Adiabatic for air)

%% 2. Bubble Parameters
R0_microns = 50;            % Equilibrium radius in micrometers
R0 = R0_microns * 1e-6;     % Convert to meters
epsilon = 0.05;             % Perturbation parameter (5% stretch)

%% 3. Setup the 3 Cases
% Arrays holding [mu, sigma] for Case 1, Case 2, and Case 3
mu_cases    = [0,      0,      0.001]; 
sigma_cases = [0,      0.072,  0.072];
case_names  = {'Case 1: No \mu, No \sigma', ...
               'Case 2: Surface Tension Only (No \mu)', ...
               'Case 3: Both \mu and \sigma present'};

%% 4. Time Vector Setup
% We will base the time vector on the realistic case (Case 3) damping
beta_ref = (2 * mu_cases(3)) / (rho * R0^2);
tau = 1 / beta_ref;
t_max = 2.5 * tau; 
t = linspace(0, t_max, 200); 
t_microsec = t * 1e6;

% Matrix to store results
Rt_microns_all = zeros(3, length(t));

%% 5. Loop over the 3 cases and calculate R(t) up to 2nd Order
for i = 1:3
    mu = mu_cases(i);
    sigma = sigma_cases(i);
    
    % --- System Frequencies and Damping ---
    beta = (2 * mu) / (rho * R0^2); 
    omega_0_sq = (1 / (rho * R0^2)) * (3 * gamma * P_inf + ((6 * gamma - 2) * sigma) / R0);
    omega_d = sqrt(max(0, omega_0_sq - beta^2)); 
    
    % --- First-Order Solution (Dimensional) ---
    R1 = R0 * exp(-beta * t) .* (cos(omega_d * t) + (beta / omega_d) * sin(omega_d * t));
    
    % --- Second-Order Intermediate Constants ---
    K = (9 * gamma * (gamma + 1) * P_inf) / (2 * rho * R0^2) + ...
        ((9 * gamma^2 + 9 * gamma - 4) * sigma) / (rho * R0^3);
        
    % Forcing Amplitudes
    C0 = (omega_0_sq / (2 * omega_d^2)) * (K - 2 * beta^2 - 1.5 * omega_0_sq);
    Cc = (1 / (2 * omega_d^2)) * (K * (omega_d^2 - beta^2) + 2 * beta^2 * omega_0_sq + 1.5 * omega_0_sq^2);
    
    if omega_d > 0
        Cs = (beta / omega_d) * (K - 2 * omega_0_sq);
    else
        Cs = 0; % Edge case safety
    end
    
    % Complex Impedance Denominator Magnitude
    Delta = (4 * beta^2 - 3 * omega_0_sq)^2 + 16 * beta^2 * omega_d^2;
    
    % Particular Solution Amplitudes
    P0 = C0 / omega_0_sq;
    Pc = (Cc * (4 * beta^2 - 3 * omega_0_sq) + 4 * beta * omega_d * Cs) / Delta;
    Ps = (Cs * (4 * beta^2 - 3 * omega_0_sq) - 4 * beta * omega_d * Cc) / Delta;
    
    % Homogeneous Solution Amplitudes (Initial Value Problem)
    Bc = -(P0 + Pc);
    if omega_d > 0
        Bs = (beta / omega_d) * (P0 + Pc) - 2 * Ps;
    else
        Bs = 0;
    end
    
    % --- Second-Order Solution (Dimensionless Amplitude) ---
    R2_dimless = exp(-beta * t) .* (Bc * cos(omega_d * t) + Bs * sin(omega_d * t)) + ...
                 exp(-2 * beta * t) .* (P0 + Pc * cos(2 * omega_d * t) + Ps * sin(2 * omega_d * t));
             
    % --- Total Composite Radius ---
    % R(t) = R0 + eps*R1 + eps^2*(R0 * R2_dimless)
    Rt = R0 + epsilon * R1 + (epsilon^2) * R0 .* R2_dimless;
    
    % Store in micrometers
    Rt_microns_all(i, :) = Rt * 1e6;
end

%% 6. Plotting (Report-Ready Formatting)
figure('Color', 'w', 'Position', [100, 100, 900, 550]);

% Plot the three cases with distinct visual styles
plot(t_microsec, Rt_microns_all(1, :), '-', 'LineWidth', 1.5, 'Color', '#228B22'); hold on;
plot(t_microsec, Rt_microns_all(2, :), '-',  'LineWidth', 1.5, 'Color', '#D95319');
plot(t_microsec, Rt_microns_all(3, :), '-',   'LineWidth', 2.0, 'Color', '#0072BD');

% Add a reference line for the equilibrium radius
yline(R0_microns, ':k', 'Equilibrium R_0', 'LineWidth', 1.5, 'LabelVerticalAlignment', 'bottom');

% Formatting
grid on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
xlabel('Time (\mus)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Bubble Radius R(t) (\mum)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('Second-Order Bubble Oscillation (R_0 = %d \\mum, \\epsilon = %.2f)', R0_microns, epsilon), 'FontSize', 15);

% Add Legend
legend(case_names, 'Location', 'northeast', 'FontSize', 12);
hold off;


%% 7. Decomposition of 2nd-Order Correction (Realistic Case)
% The variables from the end of the loop (i=3) are used here.

% Conversion factor to micrometers for the O(eps^2) physical correction term
conversion_factor = (epsilon^2) * R0 * 1e6;

% 1. Homogeneous Part (Vibrates at natural frequency wd)
R2_hom = exp(-beta * t) .* (Bc * cos(omega_d * t) + Bs * sin(omega_d * t));
R2_hom_microns = R2_hom * conversion_factor;

% 2. Particular Part (Vibrates at double frequency 2*wd with baseline shift P0)
R2_part = exp(-2 * beta * t) .* (P0 + Pc * cos(2 * omega_d * t) + Ps * sin(2 * omega_d * t));
R2_part_microns = R2_part * conversion_factor;

% 3. Total 2nd Order Correction (What you plotted previously)
R2_total_microns = R2_hom_microns + R2_part_microns;

% 4. Baseline Shift Drift Line (To visualize the P0 shift decaying)
R2_drift_microns = exp(-2 * beta * t) * P0 * conversion_factor;

% Create Plot
figure('Color', 'w', 'Position', [150, 150, 900, 550]);

% Plot components
plot(t_microsec, R2_hom_microns, '-', 'LineWidth', 1.5, 'Color', '#77AC30'); hold on;
plot(t_microsec, R2_part_microns, '-', 'LineWidth', 1.5, 'Color', '#D95319');
plot(t_microsec, R2_total_microns, '-', 'LineWidth', 2.5, 'Color', '#7E2F8E');

% Plot baseline drift
plot(t_microsec, R2_drift_microns, ':', 'LineWidth', 1.5, 'Color', 'k');

% Reference zero line
yline(0, '-k', 'LineWidth', 0.5);

% Formatting
grid on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
xlabel('Time (\mus)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('\DeltaR (\mum) [\epsilon^2 R_2]', 'FontSize', 14, 'FontWeight', 'bold');
title('Decomposition of 2nd-Order Correction Term', 'FontSize', 15);

% Legend
legend({'Homogeneous (Natural Freq \omega_d)', ...
        'Particular (Double Freq 2\omega_d)', ...
        'Total Correction (Sum)', ...
        'Baseline Drift (P_0)'}, ...
        'Location', 'northeast', 'FontSize', 12);
hold off;