%% NON-ISOTHERMAL PACKED-BED CATALYTIC REACTOR (PBR) SIMULATOR
% Process: Partial Oxidation of o-Xylene to Phthalic Anhydride over V2O5/TiO2
% Author:  Andrés Felipe Ospina Osorio
% Description: 1D pseudo-homogeneous steady-state model coupling molar balance,
%              energy balance with external cooling jacket, Ergun pressure drop,
%              and parametric sensitivity of the hot spot vs. coolant temperature.
% Compatible with MATLAB and GNU Octave.

clear; clc; close all;

%% 1. KINETIC, THERMODYNAMIC & OPERATING PARAMETERS
R_gas    = 8.314;            % Universal gas constant [J/(mol·K)]

% Feed conditions: dilute o-xylene (~1.1 mol%) in excess air
y_ox0    = 0.011;            % Inlet o-xylene mole fraction [-]
F_tot0   = 25.0;             % Total molar flow rate per tube/module [mol/s]
F_ox0    = y_ox0 * F_tot0;   % Inlet o-xylene molar flow rate [mol/s]
P0       = 1.40e5;           % Reactor inlet pressure [Pa] (1.40 bar)
T0       = 625.0;            % Gas inlet temperature [K] (352 °C)
C_ox0    = (y_ox0 * P0) / (R_gas * T0); % Inlet o-xylene concentration [mol/m^3]

% Thermodynamics & mixture properties (air-dominated gas phase)
Cp_mix   = 32.0;             % Average molar heat capacity of gas mixture [J/(mol·K)]
dH_rxn   = -1110000.0;       % Heat of reaction for o-xylene partial oxidation [J/mol]

% Pseudo-first-order catalytic kinetics over V2O5/TiO2
% -r'_ox = k(T) * C_ox0 * (1 - X) * (P/P0) * (T0/T)
T_ref    = 630.0;            % Reference temperature [K]
k_ref    = 0.022;            % Apparent rate constant at T_ref [m^3/(kg_cat·s)]
Ea       = 78000.0;          % Apparent activation energy [J/mol]

% Wall heat transfer (molten salt bath) & Ergun pressure-drop parameter
Ua       = 55.0;             % Overall heat-transfer coefficient per catalyst mass [W/(kg_cat·K)]
Ta_base  = 628.0;            % Base coolant bath temperature [K] (355 °C)
alpha_P  = 0.0040;           % Ergun pressure-drop parameter [1/kg_cat]
W_final  = 50.0;             % Total V2O5/TiO2 catalyst mass [kg]

%% 2. NUMERICAL INTEGRATION (FINE-GRID RK4 FOR THERMAL STABILITY)
N_steps = 5000;
W_grid  = linspace(0, W_final, N_steps + 1)';

% Coupled ODE system: Y = [X_ox; T; y_P], where y_P = P / P0
ode_pbr = @(W, Y, Ta) [ ...
    (k_ref * exp(-(Ea / R_gas) * (1 / max(Y(2), 300) - 1 / T_ref)) * C_ox0 * (1 - Y(1)) * max(Y(3), 0.1) * (T0 / max(Y(2), 300))) / F_ox0; ...
    (Ua * (Ta - Y(2)) + (k_ref * exp(-(Ea / R_gas) * (1 / max(Y(2), 300) - 1 / T_ref)) * C_ox0 * (1 - Y(1)) * max(Y(3), 0.1) * (T0 / max(Y(2), 300))) * (-dH_rxn)) / (F_tot0 * Cp_mix); ...
    -alpha_P * (max(Y(2), 300) / T0) / (2 * max(Y(3), 0.1)) ...
];

% Base-case simulation
[X_base, T_base, yP_base] = integrate_rk4(ode_pbr, W_grid, [0.0; T0; 1.0], Ta_base);
[T_hotspot, idx_hs] = max(T_base);
W_hotspot = W_grid(idx_hs);

%% 3. PARAMETRIC SENSITIVITY ANALYSIS (COOLANT TEMPERATURE Ta)
Ta_list      = [618, 628, 635, 642]; % Coolant temperatures [K]
T_sens       = zeros(length(W_grid), length(Ta_list));
X_final_sens = zeros(size(Ta_list));
T_max_sens   = zeros(size(Ta_list));

for j = 1:length(Ta_list)
    [X_tmp, T_tmp, ~] = integrate_rk4(ode_pbr, W_grid, [0.0; T0; 1.0], Ta_list(j));
    T_sens(:, j)    = T_tmp;
    X_final_sens(j) = X_tmp(end);
    T_max_sens(j)   = max(T_tmp);
end

%% 4. CONSOLE SUMMARY REPORT
fprintf('========================================================================\n');
fprintf('  PBR SIMULATOR: o-XYLENE OXIDATION TO PHTHALIC ANHYDRIDE (V2O5/TiO2)\n');
fprintf('========================================================================\n');
fprintf('Catalyst mass (V2O5/TiO2)       : %.1f kg\n', W_final);
fprintf('Feed o-xylene in air            : %.2f mol%% (F_ox0 = %.3f mol/s)\n', y_ox0*100, F_ox0);
fprintf('Inlet gas temperature (T0)      : %.1f K (%.1f °C)\n', T0, T0 - 273.15);
fprintf('Coolant bath temperature (Ta)   : %.1f K (%.1f °C)\n', Ta_base, Ta_base - 273.15);
fprintf('Outlet o-xylene conversion      : %.2f %%\n', X_base(end) * 100);
fprintf('Outlet gas temperature (T_out)  : %.1f K (%.1f °C)\n', T_base(end), T_base(end) - 273.15);
fprintf('Bed hot spot temperature        : %.1f K (%.1f °C) at W = %.1f kg\n', ...
    T_hotspot, T_hotspot - 273.15, W_hotspot);
fprintf('Outlet pressure ratio (P/P0)    : %.3f (P_out = %.2f bar)\n', ...
    yP_base(end), (yP_base(end) * P0) / 1e5);
fprintf('------------------------------------------------------------------------\n');
fprintf('Parametric sensitivity to coolant temperature (Ta):\n');
for j = 1:length(Ta_list)
    fprintf('  Ta = %3.0f K (%3.0f °C) -> T_max = %6.1f K (%5.1f °C) | X_ox = %5.1f %%\n', ...
        Ta_list(j), Ta_list(j)-273.15, T_max_sens(j), T_max_sens(j)-273.15, X_final_sens(j)*100);
end
fprintf('========================================================================\n');

%% 5. TWO-PANEL PORTFOLIO VISUALIZATION
figure('Color', 'w', 'Position', [100, 100, 1220, 500]);

% --- PANEL 1: Axial reactor profiles (o-Xylene conversion, P/P0 & Temperature) ---
subplot(1, 2, 1);
yyaxis left
p1 = plot(W_grid, X_base, '-', 'LineWidth', 2.4, 'Color', [0.00, 0.45, 0.74]); hold on;
p2 = plot(W_grid, yP_base, '--', 'LineWidth', 1.8, 'Color', [0.47, 0.67, 0.19]);
ylabel('o-Xylene Conversion, X [-]  |  P/P_0 [-]', 'FontSize', 10.5, 'FontWeight', 'bold');
ylim([0, 1.05]);

yyaxis right
p3 = plot(W_grid, T_base, '-', 'LineWidth', 2.4, 'Color', [0.85, 0.33, 0.10]);
p4 = plot(W_hotspot, T_hotspot, 'o', 'MarkerSize', 7, 'LineWidth', 2, ...
    'Color', [0.64, 0.08, 0.18], 'MarkerFaceColor', [1.0, 0.85, 0.85]);
ylabel('Catalyst Bed Temperature, T [K]', 'FontSize', 10.5, 'FontWeight', 'bold');
T_min_plot = min([615, floor(min(T_base) - 5)]);
T_max_plot = max(T_base) + 18;
ylim([T_min_plot, T_max_plot]);

grid on; box on;
xlabel('Cumulative V_2O_5/TiO_2 Catalyst Mass, W [kg]', 'FontSize', 10.5, 'FontWeight', 'bold');
title(sprintf('o-Xylene Oxidation Profile (T_a = %.0f K, X_{out} = %.1f%%)', Ta_base, X_base(end)*100), ...
    'FontSize', 11, 'FontWeight', 'bold');

legend([p1, p2, p3, p4], ...
    {'o-Xylene conversion (X)', 'Pressure ratio (P/P_0)', 'Bed temperature (T)', ...
     sprintf('Hot spot (%.1f K)', T_hotspot)}, ...
    'Location', 'southeast', 'FontSize', 9);

% --- PANEL 2: Parametric sensitivity to coolant temperature Ta ---
subplot(1, 2, 2); hold on;
colors = [ ...
    0.00, 0.45, 0.74; ...
    0.47, 0.67, 0.19; ...
    0.93, 0.69, 0.13; ...
    0.85, 0.33, 0.10  ...
];

h_sens   = gobjects(length(Ta_list), 1);
leg_sens = cell(length(Ta_list), 1);

for j = 1:length(Ta_list)
    h_sens(j)   = plot(W_grid, T_sens(:, j), 'LineWidth', 2.2, 'Color', colors(j, :));
    leg_sens{j} = sprintf('T_a = %d K (T_{max} = %.0f K)', Ta_list(j), T_max_sens(j));
end

grid on; box on;
xlabel('Cumulative V_2O_5/TiO_2 Catalyst Mass, W [kg]', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Catalyst Bed Temperature, T [K]', 'FontSize', 10.5, 'FontWeight', 'bold');
title('Parametric Sensitivity: Hot-Spot Runaway Risk vs. T_a', 'FontSize', 11, 'FontWeight', 'bold');
xlim([0, W_final]);
T2_min = min([615, floor(min(T_sens(:)) - 5)]);
T2_max = ceil(max(T_sens(:)) * 1.06);
ylim([T2_min, T2_max]);
legend(h_sens, leg_sens, 'Location', 'northeast', 'FontSize', 8.8);

%% AUXILIARY 4TH-ORDER RUNGE-KUTTA INTEGRATOR
function [X_vec, T_vec, yP_vec] = integrate_rk4(f_ode, W_grid, Y0, Ta)
    n = length(W_grid);
    Y = zeros(3, n);
    Y(:, 1) = Y0;
    for i = 1:(n - 1)
        h  = W_grid(i + 1) - W_grid(i);
        w  = W_grid(i);
        yi = Y(:, i);
        k1 = f_ode(w, yi, Ta);
        k2 = f_ode(w + 0.5*h, yi + 0.5*h*k1, Ta);
        k3 = f_ode(w + 0.5*h, yi + 0.5*h*k2, Ta);
        k4 = f_ode(w + h, yi + h*k3, Ta);
        ynext = yi + (h / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
        ynext(1) = min(max(ynext(1), 0.0), 1.0);
        ynext(2) = min(max(ynext(2), 300.0), 1500.0);
        ynext(3) = min(max(ynext(3), 0.1), 1.5);
        Y(:, i + 1) = ynext;
    end
    X_vec  = Y(1, :)';
    T_vec  = Y(2, :)';
    yP_vec = Y(3, :)';
end