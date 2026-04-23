% Acoustic Analysis: Minnaert Frequency with Typical Bubble Sizes

clear; clc; close all;

% 1. Fluid Properties
P_inf = 101325;     % Ambient pressure (Pa)

% Case 1: Pure Water (Air Bubble)
rho_w   = 1000;     % kg/m^3
sigma_w = 0.072;    % N/m
gamma_w = 1.40;     % Air (Diatomic)

% Case 2: Carbonated Cola (CO2 Bubble)
rho_c   = 1040;     % kg/m^3
sigma_c = 0.055;    % N/m
gamma_c = 1.28;     % CO2 (Polyatomic)

% Case 3: Classic Beer (CO2 Bubble)
rho_cb  = 1015;     % kg/m^3
sigma_cb = 0.040;   % N/m
gamma_cb = 1.28;    % CO2 (Polyatomic)

% Case 4: Nitro Beer (Nitrogen Bubble)
rho_nb  = 1015;     % kg/m^3
sigma_nb = 0.040;   % N/m
gamma_nb = 1.40;    % N2 (Diatomic)

%% 2. Bubble Radius Range (0.01 mm to 5 mm)
R0_mm = linspace(0.01, 5, 1000); 
R0 = R0_mm * 1e-3; % Convert to meters for calculation

%% 3. Frequency Calculation
calc_f0 = @(rho, sigma, gamma, R) (1./(2*pi*R)) .* ...
          sqrt( (3*gamma*P_inf)./rho + ((6*gamma - 2)*sigma)./(rho.*R) );

f0_water   = calc_f0(rho_w, sigma_w, gamma_w, R0);
f0_cola    = calc_f0(rho_c, sigma_c, gamma_c, R0);
f0_classic = calc_f0(rho_cb, sigma_cb, gamma_cb, R0);
f0_nitro   = calc_f0(rho_nb, sigma_nb, gamma_nb, R0);

%% 4. Define Real-World Typical Radii (in mm)
R_typ_w  = 2;    % Water
R_typ_c  = 1.0;    % Cola
R_typ_cb = 0.5;   % Classic Beer
R_typ_nb = 0.1;    % Nitro Beer

% Calculate exact frequencies at these typical sizes
f_typ_w  = calc_f0(rho_w, sigma_w, gamma_w, R_typ_w * 1e-3);
f_typ_c  = calc_f0(rho_c, sigma_c, gamma_c, R_typ_c * 1e-3);
f_typ_cb = calc_f0(rho_cb, sigma_cb, gamma_cb, R_typ_cb * 1e-3);
f_typ_nb = calc_f0(rho_nb, sigma_nb, gamma_nb, R_typ_nb * 1e-3);

% Plot
figure('Color', 'w', 'Position', [150, 150, 950, 650]);

% Create a shaded region for the primary audible range (200 Hz - 5000 Hz)
patch([0 5 5 0], [200 200 5000 5000], [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off');
hold on;

% Plot the main frequency curves
plot(R0_mm, f0_water,   '-',  'LineWidth', 2.5, 'Color', '#0072BD');
plot(R0_mm, f0_cola,    '--', 'LineWidth', 2.5, 'Color', '#D95319');
plot(R0_mm, f0_classic, '-.', 'LineWidth', 2.5, 'Color', '#EDB120');
plot(R0_mm, f0_nitro,   ':',  'LineWidth', 3.0, 'Color', '#7E2F8E');

% Draw vertical drop-lines from the typical radii to the x-axis
plot([R_typ_w R_typ_w],   [0 f_typ_w],   ':', 'LineWidth', 1.5, 'Color', '#0072BD', 'HandleVisibility', 'off');
plot([R_typ_c R_typ_c],   [0 f_typ_c],   ':', 'LineWidth', 1.5, 'Color', '#D95319', 'HandleVisibility', 'off');
plot([R_typ_cb R_typ_cb], [0 f_typ_cb],  ':', 'LineWidth', 1.5, 'Color', '#EDB120', 'HandleVisibility', 'off');
plot([R_typ_nb R_typ_nb], [0 f_typ_nb],  ':', 'LineWidth', 1.5, 'Color', '#7E2F8E', 'HandleVisibility', 'off');

% Mark the intersection points with black circles
scatter([R_typ_w, R_typ_c, R_typ_cb, R_typ_nb], ...
        [f_typ_w, f_typ_c, f_typ_cb, f_typ_nb], 80, 'filled', 'k', 'HandleVisibility', 'off');

% Add text labels for the exact frequencies
text(R_typ_w + 0.05, f_typ_w + 400,  sprintf('%.0f Hz', f_typ_w),  'Color', '#0072BD', 'FontWeight', 'bold', 'FontSize', 11);
text(R_typ_c + 0.05, f_typ_c + 400,  sprintf('%.0f Hz', f_typ_c),  'Color', '#D95319', 'FontWeight', 'bold', 'FontSize', 11);
text(R_typ_cb + 0.05, f_typ_cb + 400, sprintf('%.0f Hz', f_typ_cb), 'Color', '#EDB120', 'FontWeight', 'bold', 'FontSize', 11);
text(R_typ_nb + 0.08, f_typ_nb,      sprintf('%.0f Hz (Ultrasonic)', f_typ_nb), 'Color', '#7E2F8E', 'FontWeight', 'bold', 'FontSize', 11);

% Formatting the axes
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
grid on;
axis([0 5 0 10000]); % Set limits: 0 to 5mm, 0 to 10,000 Hz

% Labels and Title
xlabel('Equilibrium Bubble Radius, R_0 (mm)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Natural Acoustic Frequency, f_0 (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
title('Acoustic Profile of Real-World Bubbles & Fluids', 'FontSize', 16);

% % Add background zone labels
% text(2.5, 2600, 'Primary Audible Range', 'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.4 0.4 0.4]);

% Legend
legend({'Water (Air, R_0 = 2.0 mm)', ...
        'Cola (CO_2, R_0 = 1.0 mm)', ...
        'Classic Beer (CO_2, R_0 = 0.5 mm)', ...
        'Nitro Beer (N_2, R_0 = 0.1 mm)'}, ...
        'Location', 'northeast', 'FontSize', 12);
hold off;