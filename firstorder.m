clear; clc; close all;

% first order problem

% constants
rho   = 1000;       % Density of water (kg/m^3)
mu    = 0.001;      % Dynamic viscosity (Pa.s)
sigma = 0.072;      % Surface tension (N/m)
P_inf = 101325;     % Ambient static pressure (Pa)
gamma = 1.4;        % Polytropic index (Adiabatic for air)

% params
R0_microns = 50;            % Equilibrium radius in micrometers
R0 = R0_microns * 1e-6;     % Convert to meters
epsilon = 0.05;             % Perturbation parameter (5% stretch)

% Case 1: Ideal (mu = 0, sigma = 0)
beta_1 = 0;
omega_0_sq_1 = (3 * gamma * P_inf) / (rho * R0^2);
omega_d_1 = sqrt(omega_0_sq_1); % No damping, so wd = w0

% Case 2: Surface Tension Only (mu = 0, sigma = 0.072)
beta_2 = 0;
omega_0_sq_2 = (1 / (rho * R0^2)) * (3 * gamma * P_inf + ((6 * gamma - 2) * sigma) / R0);
omega_d_2 = sqrt(omega_0_sq_2); % No damping, so wd = w0

% Case 3: Both Present (mu = 0.001, sigma = 0.072)
beta_3 = (2 * mu) / (rho * R0^2); 
omega_0_sq_3 = omega_0_sq_2; % Same stiffness as Case 2
omega_d_3 = sqrt(omega_0_sq_3 - beta_3^2); 

tau = 1 / beta_3;
t_max = 5 * tau; 
t = linspace(0, t_max, 200); 

% Case 1 (Ideal)
R1_case1 = R0 * exp(-beta_1 * t) .* (cos(omega_d_1 * t) + 0); % beta/wd = 0
Rt_case1 = R0 + epsilon * R1_case1;

% Case 2 (Surface Tension Only)
R1_case2 = R0 * exp(-beta_2 * t) .* (cos(omega_d_2 * t) + 0); % beta/wd = 0
Rt_case2 = R0 + epsilon * R1_case2;

% Case 3 (Realistic)
R1_case3 = R0 * exp(-beta_3 * t) .* (cos(omega_d_3 * t) + (beta_3 / omega_d_3) * sin(omega_d_3 * t));
Rt_case3 = R0 + epsilon * R1_case3;

% Convert results to micrometers and time to microseconds
Rt_case1_microns = Rt_case1 * 1e6;
Rt_case2_microns = Rt_case2 * 1e6;
Rt_case3_microns = Rt_case3 * 1e6;
t_microsec = t * 1e6;

% plot
figure('Color', 'w', 'Position', [100, 100, 900, 550]);

plot(t_microsec, Rt_case1_microns, '-', 'LineWidth', 1.5, 'Color', '#228B22'); hold on;
plot(t_microsec, Rt_case2_microns, '-', 'LineWidth', 1.5, 'Color', '#D95319');
plot(t_microsec, Rt_case3_microns, '-', 'LineWidth', 2, 'Color', '#0072BD');

yline(R0_microns, ':k', 'Equilibrium R_0', 'LineWidth', 1.5, 'LabelVerticalAlignment', 'bottom');

grid off;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
xlabel('Time (\mus)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Bubble Radius R(t) (\mum)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('Bubble Radius v/s Time (R_0 = %d \\mum, \\epsilon = %.2f)', R0_microns, epsilon), 'FontSize', 15);

legend({'Case 1: No \mu, No \sigma', ...
        'Case 2: Surface Tension Only (No \mu)', ...
        'Case 3: Both \mu and \sigma present'}, ...
        'Location', 'northeast', 'FontSize', 12);
hold off;