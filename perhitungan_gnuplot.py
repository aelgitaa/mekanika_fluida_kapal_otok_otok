import math
import numpy as np

G = 9.81
RHO = 998.0
MU = 1.002e-3
P_UAP = 2340.0

N_PIPA = 2
D0_BASE = 3.0e-3
H_PIPA = 0.015
CD = 0.65
DP_U_BASE = 1500.0
AB = 1.20e-3
HB0 = 0.015
V_KERJA = AB * HB0

p_hid = RHO * G * H_PIPA

# 1. Data Grafik 1: Variasi d0 = [2.0, 3.0, 4.0, 5.0] mm pada dp_u = 1.50 kPa
d_mm = np.array([2.0, 3.0, 4.0, 5.0])
dp_ef_1 = max(DP_U_BASE - p_hid, 0.0)
v_jet_1 = CD * math.sqrt(2.0 * dp_ef_1 / RHO)
q_mls_1 = N_PIPA * (0.25 * math.pi * (d_mm * 1e-3) ** 2) * v_jet_1 * 1e6
t_dor_1 = V_KERJA / (q_mls_1 * 1e-6)

with open("data_grafik1_diameter.dat", "w") as f:
    f.write("# d0_mm   Q_mLs   t_dorong_s\n")
    for d, q, td in zip(d_mm, q_mls_1, t_dor_1):
        f.write(f"{d:.2f}  {q:.6f}  {td:.6f}\n")

# 2. Data Grafik 2: Variasi dp_u = [0.8, 1.5, 2.5, 3.5] kPa pada d0 = 3.0 mm
dp_kpa = np.array([0.8, 1.5, 2.5, 3.5])
a0_base = 0.25 * math.pi * (D0_BASE ** 2)

with open("data_grafik2_tekanan.dat", "w") as f:
    f.write("# dp_kpa   v_jet_ms   Re\n")
    for p_k in dp_kpa:
        dp_ef = max(p_k * 1e3 - p_hid, 0.0)
        v_j = CD * math.sqrt(2.0 * dp_ef / RHO)
        re_val = (RHO * v_j * D0_BASE) / MU
        f.write(f"{p_k:.2f}  {v_j:.6f}  {re_val:.4f}\n")

# 3. Data Grafik 3: Verifikasi Numerik (Analitik, Euler, RK4)
q_base = N_PIPA * a0_base * CD * math.sqrt(2.0 * max(DP_U_BASE - p_hid, 0.0) / RHO)
k_rate = q_base / AB
t_end = HB0 / k_rate
dt = 0.25
n_steps = int(math.ceil(t_end / dt))
t_arr = np.linspace(0.0, n_steps * dt, n_steps + 1)

h_ana = np.maximum(HB0 - k_rate * t_arr, 0.0)
h_eul = np.zeros_like(t_arr)
h_rk4 = np.zeros_like(t_arr)
h_eul[0] = HB0
h_rk4[0] = HB0

def rhs(h_val):
    return -k_rate if h_val > 0.0 else 0.0

for i in range(n_steps):
    h_eul[i + 1] = max(h_eul[i] + dt * rhs(h_eul[i]), 0.0)
    hc = h_rk4[i]
    s1 = rhs(hc)
    s2 = rhs(hc + 0.5 * dt * s1)
    s3 = rhs(hc + 0.5 * dt * s2)
    s4 = rhs(hc + dt * s3)
    h_rk4[i + 1] = max(hc + (dt / 6.0) * (s1 + 2 * s2 + 2 * s3 + s4), 0.0)

with open("data_grafik3_verifikasi.dat", "w") as f:
    f.write("# t_s   h_ana_mm   h_eul_mm   h_rk4_mm   err_eul_mm   err_rk4_mm\n")
    for tv, ha, he, hr in zip(t_arr, h_ana, h_eul, h_rk4):
        f.write(
            f"{tv:.4f}  {ha*1e3:.8f}  {he*1e3:.8f}  {hr*1e3:.8f}  "
            f"{abs(he-ha)*1e3:.8e}  {abs(hr-ha)*1e3:.8e}\n"
        )

# 4. Data Grafik 4: Grid Sensitivitas Debit (d0_mm, dp_kpa, Q_mLs)
d_grid = np.linspace(2.0, 5.0, 40)
p_grid = np.linspace(0.8, 3.5, 40)
with open("data_grafik4_peta.dat", "w") as f:
    f.write("# d0_mm   dp_kpa   Q_mLs\n")
    for p_k in p_grid:
        for d_m in d_grid:
            dp_ef = max(p_k * 1e3 - p_hid, 0.0)
            v_j = CD * math.sqrt(2.0 * dp_ef / RHO)
            q_mls = N_PIPA * (0.25 * math.pi * (d_m * 1e-3) ** 2) * v_j * 1e6
            f.write(f"{d_m:.4f}  {p_k:.4f}  {q_mls:.6f}\n")
        f.write("\n")

print("Semua berkas .dat untuk Gnuplot berhasil dibuat.")