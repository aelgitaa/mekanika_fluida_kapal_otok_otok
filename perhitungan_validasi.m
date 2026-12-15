%% Simulasi & Grafik Analisis Mainan Kapal Otok-Otok (Mekanika Fluida - Modul Part 2)
clear; clc; close all;

% Tetapan baku sesuai modul (Subbab 1.1 & 1.7)
g = 9.81;              % percepatan gravitasi [m/s^2]
rho = 998.0;           % rapat massa air acuan modul [kg/m^3]
mu = 1.002e-3;         % viskositas dinamik air pada 20 C [Pa.s]
p_atm = 101325.0;      % tekanan atmosfer baku [Pa]
p_uap = 2340.0;        % tekanan uap jenuh air pada 20 C [Pa]

% Parameter baseline kapal otok-otok (2 pipa buang paralel)
n_pipa = 2;
d0_base = 3.0e-3;      % diameter dalam pipa baseline [m] (3.0 mm)
L_pipa = 0.120;        % panjang pipa [m]
h_pipa = 0.015;        % kedalaman ujung pipa di bawah muka air [m]
Cd = 0.65;             % koefisien debit efektif pipa
dp_u_base = 1500.0;    % tekanan gauge ruang uap baseline [Pa] (1.5 kPa)
Ab = 1.20e-3;          % luas penampang efektif ruang air boiler [m^2]
hb0 = 0.015;           % tinggi awal kolom air kerja di boiler [m] (15 mm)
V_kerja = Ab * hb0;    % volume air kerja per siklus [m^3]

% Tekanan hidrostatik gauge di kedalaman ujung pipa
p_hid_gauge = rho * g * h_pipa;

%% Grafik 1: Variasi Diameter Pipa Buang (d0 = 2, 3, 4, 5 mm) pada dp_u tetap
d_mm_list = [2.0, 3.0, 4.0, 5.0];
d_m_list = d_mm_list * 1e-3;

dp_ef_1 = max(dp_u_base - p_hid_gauge, 0.0);
v_jet_1 = Cd * sqrt(2.0 * dp_ef_1 / rho);
A0_list = 0.25 * pi * (d_m_list.^2);
Q_total_1 = n_pipa * A0_list * v_jet_1;          % [m^3/s]
Q_Lps_1 = Q_total_1 * 1e3;                       % [L/s]
t_dorong_1 = V_kerja ./ Q_total_1;               % [s]

figure('Name', 'Grafik 1 - Variasi Diameter Pipa', 'Color', 'w', 'Position', [80, 100, 1050, 420]);
subplot(1, 2, 1);
plot(d_mm_list, Q_Lps_1 * 1e3, '-o', 'LineWidth', 2, 'MarkerSize', 7);
grid on;
xlabel('Diameter Dalam Pipa Buang, d_0 (mm)');
ylabel('Debit Keluaran Total, Q_{total} (mL/s)');
title('Debit Total vs Diameter Pipa (\Delta p_u = 1,50 kPa)');

subplot(1, 2, 2);
plot(d_mm_list, t_dorong_1, '-s', 'LineWidth', 2, 'MarkerSize', 7);
grid on;
xlabel('Diameter Dalam Pipa Buang, d_0 (mm)');
ylabel('Durasi Satu Fase Dorong, t_{dorong} (s)');
title('Waktu Pengosongan Siklus vs Diameter Pipa');

%% Grafik 2: Variasi Tekanan Pendorong (dp_u = 0.8, 1.5, 2.5, 3.5 kPa) pada d0 = 3 mm
dp_kpa_list = [0.8, 1.5, 2.5, 3.5];
dp_pa_list = dp_kpa_list * 1e3;
A0_base = 0.25 * pi * (d0_base^2);

dp_ef_2 = max(dp_pa_list - p_hid_gauge, 0.0);
v_jet_2 = Cd * sqrt(2.0 * dp_ef_2 / rho);
Re_2 = rho .* v_jet_2 .* d0_base / mu;

figure('Name', 'Grafik 2 - Variasi Tekanan Uap', 'Color', 'w', 'Position', [120, 140, 1050, 420]);
subplot(1, 2, 1);
plot(dp_kpa_list, v_jet_2, '-o', 'LineWidth', 2, 'MarkerSize', 7);
grid on;
xlabel('Tekanan Gauge Ruang Uap, \Delta p_u (kPa)');
ylabel('Kecepatan Rata-Rata Semburan, v_{jet} (m/s)');
title('Kecepatan Jet vs Tekanan Uap (d_0 = 3,0 mm)');

subplot(1, 2, 2);
plot(dp_kpa_list, Re_2, '-d', 'LineWidth', 2, 'MarkerSize', 7);
hold on;
yline(2300, '--r', 'Batas Laminar (Re = 2300)', 'LineWidth', 1.5);
hold off;
grid on;
xlabel('Tekanan Gauge Ruang Uap, \Delta p_u (kPa)');
ylabel('Bilangan Reynolds, Re (-)');
title('Bilangan Reynolds di Pipa Buang vs Tekanan Uap');

%% Grafik 3: Verifikasi Numerik (Euler & RK4 vs Analitik) pada Pengosongan Ruang Air
% Model linear: dh_b/dt = -Q_total / Ab -> h_b(t) = hb0 - (Q_total / Ab)*t
Q_base = n_pipa * A0_base * Cd * sqrt(2.0 * max(dp_u_base - p_hid_gauge, 0.0) / rho);
k_rate = Q_base / Ab;                              % [m/s]
t_end = hb0 / k_rate;

dt = 0.25;                                         % langkah waktu [s]
t_vec = 0:dt:t_end;
N = length(t_vec);

h_analitik = max(hb0 - k_rate * t_vec, 0.0);
h_euler = zeros(1, N); h_euler(1) = hb0;
h_rk4 = zeros(1, N);   h_rk4(1) = hb0;

f_rhs = @(h) (h > 0) * (-k_rate);
for i = 1:(N-1)
    h_euler(i+1) = max(h_euler(i) + dt * f_rhs(h_euler(i)), 0.0);
    
    k1 = f_rhs(h_rk4(i));
    k2 = f_rhs(h_rk4(i) + 0.5*dt*k1);
    k3 = f_rhs(h_rk4(i) + 0.5*dt*k2);
    k4 = f_rhs(h_rk4(i) + dt*k3);
    h_rk4(i+1) = max(h_rk4(i) + (dt/6.0)*(k1 + 2*k2 + 2*k3 + k4), 0.0);
end

figure('Name', 'Grafik 3 - Verifikasi Numerik', 'Color', 'w', 'Position', [160, 180, 1050, 420]);
subplot(1, 2, 1);
plot(t_vec, h_analitik * 1e3, 'k-', 'LineWidth', 2); hold on;
plot(t_vec, h_euler * 1e3, 'r--', 'LineWidth', 1.5);
plot(t_vec, h_rk4 * 1e3, 'b:', 'LineWidth', 2);
hold off;
grid on;
xlabel('Waktu, t (s)');
ylabel('Tinggi Air di Ruang Boiler, h_b (mm)');
title('Profil h_b(t): Analitik vs Euler vs RK4');
legend('Analitik', 'Euler (\Deltat = 0,25 s)', 'RK4 (\Deltat = 0,25 s)', 'Location', 'northeast');

subplot(1, 2, 2);
galat_euler_mm = abs(h_euler - h_analitik) * 1e3;
galat_rk4_mm = abs(h_rk4 - h_analitik) * 1e3;
plot(t_vec, galat_euler_mm, 'r-o', 'LineWidth', 1.5, 'MarkerSize', 4); hold on;
plot(t_vec, galat_rk4_mm, 'b-s', 'LineWidth', 1.5, 'MarkerSize', 4);
hold off;
grid on;
xlabel('Waktu, t (s)');
ylabel('Galat Mutlak Terhadap Analitik (mm)');
title('Galat Numerik Euler vs RK4');
legend('Galat Euler', 'Galat RK4', 'Location', 'northwest');

%% Grafik 4: Peta Sensitivitas Debit & Marjin Tekanan Mutlak terhadap Kavitasi
[D_grid, P_grid] = meshgrid(linspace(2.0e-3, 5.0e-3, 40), linspace(0.8e3, 3.5e3, 40));
DP_ef_grid = max(P_grid - p_hid_gauge, 0.0);
V_grid = Cd * sqrt(2.0 * DP_ef_grid / rho);
Q_grid_mLs = n_pipa * (0.25 * pi * (D_grid.^2)) .* V_grid * 1e6; % [mL/s]

figure('Name', 'Grafik 4 - Sensitivitas Debit', 'Color', 'w', 'Position', [200, 220, 650, 460]);
contourf(D_grid * 1e3, P_grid * 1e-3, Q_grid_mLs, 15, 'LineStyle', 'none');
cb = colorbar;
cb.Label.String = 'Debit Total, Q_{total} (mL/s)';
xlabel('Diameter Dalam Pipa Buang, d_0 (mm)');
ylabel('Tekanan Gauge Ruang Uap, \Delta p_u (kPa)');
title('Peta Debit Keluaran Kapal Otok-Otok terhadap d_0 dan \Delta p_u');