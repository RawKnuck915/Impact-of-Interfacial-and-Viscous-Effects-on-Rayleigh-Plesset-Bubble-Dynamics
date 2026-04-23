clear; clc; close all;

%% 1. Fluid Properties
P_inf = 101325;     % Ambient pressure (Pa)

% Case 1: Pure Water
rho_w   = 1000; sigma_w = 0.072; gamma_w = 1.40;
% Case 2: Carbonated Cola
rho_c   = 1040; sigma_c = 0.055; gamma_c = 1.28;
% Case 3: Classic Beer
rho_cb  = 1015; sigma_cb = 0.040; gamma_cb = 1.28;
% Case 4: Nitro Beer
rho_nb  = 1015; sigma_nb = 0.040; gamma_nb = 1.40;

%% 2. Bubble Radius Range (0.01 mm to 1.5 mm)
% Zoomed in to clearly see the divergence zone on a linear scale
R0_mm = linspace(0.01, 1.5, 1000); 
R0 = R0_mm * 1e-3; 

%% 3. Frequency Difference Calculation (Realistic - Ideal)
calc_f0 = @(rho, sigma, gamma, R) (1./(2*pi*R)) .* ...
          sqrt( (3*gamma*P_inf)./rho + ((6*gamma - 2)*sigma)./(rho.*R) );

calc_f0_ideal = @(rho, gamma, R) (1./(2*pi*R)) .* sqrt( (3*gamma*P_inf)./rho );

% Calculate the exact Difference in Hz (Delta f)
delta_f_water   = calc_f0(rho_w, sigma_w, gamma_w, R0) - calc_f0_ideal(rho_w, gamma_w, R0);
delta_f_cola    = calc_f0(rho_c, sigma_c, gamma_c, R0) - calc_f0_ideal(rho_c, gamma_c, R0);
delta_f_classic = calc_f0(rho_cb, sigma_cb, gamma_cb, R0) - calc_f0_ideal(rho_cb, gamma_cb, R0);
delta_f_nitro   = calc_f0(rho_nb, sigma_nb, gamma_nb, R0) - calc_f0_ideal(rho_nb, gamma_nb, R0);

%% 4. Define Real-World Typical Radii (in mm)
R_typ_w  = 2.0;    % Water (Calculated off-chart for data purposes)
R_typ_c  = 1.0;    % Cola
R_typ_cb = 0.35;   % Classic Beer
R_typ_nb = 0.1;    % Nitro Beer

% Calculate the exact error at typical sizes
err_w  = calc_f0(rho_w, sigma_w, gamma_w, R_typ_w*1e-3) - calc_f0_ideal(rho_w, gamma_w, R_typ_w*1e-3);
err_c  = calc_f0(rho_c, sigma_c, gamma_c, R_typ_c*1e-3) - calc_f0_ideal(rho_c, gamma_c, R_typ_c*1e-3);
err_cb = calc_f0(rho_cb, sigma_cb, gamma_cb, R_typ_cb*1e-3) - calc_f0_ideal(rho_cb, gamma_cb, R_typ_cb*1e-3);
err_nb = calc_f0(rho_nb, sigma_nb, gamma_nb, R_typ_nb*1e-3) - calc_f0_ideal(rho_nb, gamma_nb, R_typ_nb*1e-3);

%% 5. Plotting the Difference
figure('Color', 'w', 'Position', [150, 150, 900, 600]);
hold on;

% Plot the Delta curves
plot(R0_mm, delta_f_water,   '-',  'LineWidth', 2.5, 'Color', '#0072BD');
plot(R0_mm, delta_f_cola,    '--', 'LineWidth', 2.5, 'Color', '#D95319');
plot(R0_mm, delta_f_classic, '-.', 'LineWidth', 2.5, 'Color', '#EDB120');
plot(R0_mm, delta_f_nitro,   ':',  'LineWidth', 3.0, 'Color', '#7E2F8E');

% Plot vertical markers for the typical radii
plot([R_typ_c R_typ_c],   [0 err_c],   ':', 'LineWidth', 1.5, 'Color', '#D95319', 'HandleVisibility', 'off');
plot([R_typ_cb R_typ_cb], [0 err_cb],  ':', 'LineWidth', 1.5, 'Color', '#EDB120', 'HandleVisibility', 'off');
plot([R_typ_nb R_typ_nb], [0 err_nb],  ':', 'LineWidth', 1.5, 'Color', '#7E2F8E', 'HandleVisibility', 'off');

% Mark intersection points
scatter([R_typ_c, R_typ_cb, R_typ_nb], [err_c, err_cb, err_nb], 80, 'filled', 'k', 'HandleVisibility', 'off');

% Text labels for the exact Hz error
text(R_typ_c + 0.03, err_c + 300, sprintf('Cola Error: +%.0f Hz', err_c), 'Color', '#D95319', 'FontWeight', 'bold');
text(R_typ_cb + 0.03, err_cb + 300, sprintf('Classic Beer Error: +%.0f Hz', err_cb), 'Color', '#EDB120', 'FontWeight', 'bold');
text(R_typ_nb + 0.03, err_nb + 300, sprintf('Nitro Error: +%.0f Hz', err_nb), 'Color', '#7E2F8E', 'FontWeight', 'bold');

% Formatting
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
grid on;
axis([0 1.5 0 5000]); % Limits: 0 to 1.5 mm, 0 to 5000 Hz Error

% Labels and Title
xlabel('Equilibrium Bubble Radius, R_0 (mm)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('\Delta f (Real - Ideal) (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Frequency Error Introduced by Ignoring Surface Tension', 'FontSize', 16);

legend({'Water', 'Cola', 'Classic Beer', 'Nitro Beer'}, 'Location', 'northeast', 'FontSize', 12);
hold off;