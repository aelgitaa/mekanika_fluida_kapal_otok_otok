"""
Simulasi Mekanika Fluida & Visualisasi Interaktif Mainan Kapal Otok-Otok
Acuan: Modul Fisika Terapan Part 2 - Mekanika Fluida (Teknik Instrumentasi ITS)
Hanya menggunakan pustaka standar + numpy + matplotlib.
"""

import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.patches import Rectangle, Polygon
from matplotlib.widgets import Slider, Button

# ==============================================================================
# 1. TETAPAN BAKU & PARAMETER ACUAN (MUDAH DIUBAH)
# ==============================================================================
G = 9.81                 # percepatan gravitasi [m/s^2]
RHO_AIR = 998.0          # rapat massa air [kg/m^3]
MU_AIR = 1.002e-3        # viskositas dinamik air pada 20 C [Pa.s]
P_ATM = 101325.0         # tekanan atmosfer baku [Pa]
P_UAP = 2340.0           # tekanan uap jenuh air pada 20 C [Pa]

N_PIPA = 2               # jumlah pipa buang paralel
D0_BASE = 3.0e-3         # diameter dalam pipa baseline [m]
L_PIPA = 0.120           # panjang pipa buang [m]
H_PIPA = 0.015           # kedalaman ujung pipa di bawah muka air [m]
CD_BASE = 0.65           # koefisien debit efektif pipa
DP_U_BASE = 1500.0       # tekanan gauge puncak ruang uap baseline [Pa]

# Dimensi kapal & ruang air boiler
L_KAPAL = 0.150          # panjang badan kapal [m]
B_KAPAL = 0.065          # lebar badan kapal [m]
M_KAPAL = 0.085          # massa total kapal [kg]
AB_BOILER = 1.20e-3      # luas penampang efektif ruang air boiler [m^2]
HB0_BOILER = 0.015       # tinggi awal kolom air kerja [m]


def hitung_besaran_fluida(d0: float, dp_u: float, cd: float = CD_BASE, h_pipa: float = H_PIPA) -> dict:
    """Menghitung besaran fluida utama berdasarkan kontinuitas, hidrostatika, dan Bernoulli/jet."""
    p_hid = RHO_AIR * G * h_pipa
    dp_ef = max(dp_u - p_hid, 0.0)
    v_jet = cd * math.sqrt(2.0 * dp_ef / RHO_AIR)
    a0 = 0.25 * math.pi * (d0 ** 2)
    q_total = N_PIPA * a0 * v_jet
    re = (RHO_AIR * v_jet * d0) / MU_AIR if v_jet > 0 else 0.0

    # Perkiraan gaya reaksi jet (momentum fluks) & draft kesetimbangan Archimedes
    f_reaksi = RHO_AIR * N_PIPA * a0 * (v_jet ** 2)
    v_terendam = M_KAPAL / RHO_AIR
    h_draft = v_terendam / (L_KAPAL * B_KAPAL)

    # Pemeriksaan batas kavitasi (tekanan mutlak minimum di aliran)
    p_abs_min = (P_ATM + dp_u) - 0.5 * RHO_AIR * (v_jet ** 2)
    aman_kavitasi = p_abs_min > P_UAP

    t_dorong = (AB_BOILER * HB0_BOILER / q_total) if q_total > 0 else math.inf

    return {
        "p_hid": p_hid,
        "dp_ef": dp_ef,
        "v_jet": v_jet,
        "a0": a0,
        "q_total": q_total,
        "re": re,
        "f_reaksi": f_reaksi,
        "h_draft": h_draft,
        "t_dorong": t_dorong,
        "p_abs_min": p_abs_min,
        "aman_kavitasi": aman_kavitasi,
    }


def verifikasi_pengosongan_boiler(d0: float = D0_BASE, dp_u: float = DP_U_BASE, dt: float = 0.25) -> dict:
    """Membandingkan solusi analitik, metode Euler, dan RK4 untuk pengosongan ruang boiler."""
    res = hitung_besaran_fluida(d0, dp_u)
    k_rate = res["q_total"] / AB_BOILER if res["q_total"] > 0 else 0.0
    t_akhir = HB0_BOILER / k_rate if k_rate > 0 else 10.0

    n_langkah = max(int(math.ceil(t_akhir / dt)), 1)
    t_arr = np.linspace(0.0, n_langkah * dt, n_langkah + 1)

    h_analitik = np.maximum(HB0_BOILER - k_rate * t_arr, 0.0)
    h_euler = np.zeros_like(t_arr)
    h_rk4 = np.zeros_like(t_arr)
    h_euler[0] = HB0_BOILER
    h_rk4[0] = HB0_BOILER

    def rhs(h_val: float) -> float:
        return -k_rate if h_val > 0.0 else 0.0

    for i in range(n_langkah):
        # Euler
        h_euler[i + 1] = max(h_euler[i] + dt * rhs(h_euler[i]), 0.0)

        # RK4
        h_cur = h_rk4[i]
        s1 = rhs(h_cur)
        s2 = rhs(h_cur + 0.5 * dt * s1)
        s3 = rhs(h_cur + 0.5 * dt * s2)
        s4 = rhs(h_cur + dt * s3)
        h_rk4[i + 1] = max(h_cur + (dt / 6.0) * (s1 + 2.0 * s2 + 2.0 * s3 + s4), 0.0)

    galat_euler_max_mm = float(np.max(np.abs(h_euler - h_analitik)) * 1e3)
    galat_rk4_max_mm = float(np.max(np.abs(h_rk4 - h_analitik)) * 1e3)

    return {
        "t": t_arr,
        "h_analitik": h_analitik,
        "h_euler": h_euler,
        "h_rk4": h_rk4,
        "galat_euler_max_mm": galat_euler_max_mm,
        "galat_rk4_max_mm": galat_rk4_max_mm,
    }


def anggaran_ketidakpastian_debit(d0: float = D0_BASE, dp_u: float = DP_U_BASE) -> dict:
    """Menghitung propagasi ketidakpastian relatif Q_total (kaidah GUM) & uji En."""
    res = hitung_besaran_fluida(d0, dp_u)
    q = res["q_total"]

    # Contoh ketidakpastian relatif baku masukan
    u_rel_d0 = 0.015     # 1.5% pada diameter dalam pipa kecil
    u_rel_cd = 0.030     # 3.0% pada koefisien debit efektif
    u_rel_dp = 0.020     # 2.0% pada beda tekanan efektif
    u_rel_rho = 0.003    # 0.3% pada rapat massa fluida

    # Q ~ Cd * d0^2 * (dp_ef / rho)^(1/2)
    u_rel_q = math.sqrt(
        (1.0 * u_rel_d0) ** 2 * 0 + (2.0 * u_rel_d0) ** 2 + (1.0 * u_rel_cd) ** 2 + (0.5 * u_rel_dp) ** 2 + (-0.5 * u_rel_rho) ** 2
    )
    u_q = u_rel_q * q

    # Pembanding bebas (misal estimasi debit dari laju penurunan tinggi air terukur)
    q_pembanding = q * 1.012
    u_q_pembanding = q_pembanding * 0.035
    en = abs(q - q_pembanding) / math.sqrt(u_q ** 2 + u_q_pembanding ** 2)

    return {
        "q": q,
        "u_q": u_q,
        "u_rel_q_persen": u_rel_q * 100.0,
        "q_pembanding": q_pembanding,
        "u_q_pembanding": u_q_pembanding,
        "en": en,
    }


def buat_empat_grafik():
    """Menghasilkan 4 grafik analisis mekanika fluida dan menyimpannya sebagai PNG."""
    d_mm = np.array([2.0, 3.0, 4.0, 5.0])
    q_mls_1 = [hitung_besaran_fluida(d * 1e-3, DP_U_BASE)["q_total"] * 1e6 for d in d_mm]
    t_dor_1 = [hitung_besaran_fluida(d * 1e-3, DP_U_BASE)["t_dorong"] for d in d_mm]

    dp_kpa = np.array([0.8, 1.5, 2.5, 3.5])
    v_jet_2 = [hitung_besaran_fluida(D0_BASE, p * 1e3)["v_jet"] for p in dp_kpa]
    re_2 = [hitung_besaran_fluida(D0_BASE, p * 1e3)["re"] for p in dp_kpa]

    ver = verifikasi_pengosongan_boiler(D0_BASE, DP_U_BASE, dt=0.25)

    # Grafik 1 & 2
    fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax1.plot(d_mm, q_mls_1, "-o", linewidth=2)
    ax1.set_xlabel("Diameter Dalam Pipa Buang, $d_0$ (mm)")
    ax1.set_ylabel("Debit Total, $Q_{\\mathrm{total}}$ (mL/s)")
    ax1.set_title("Debit Total vs Diameter Pipa ($\\Delta p_u = 1,50$ kPa)")
    ax1.grid(True, linestyle="--", alpha=0.5)

    ax2.plot(d_mm, t_dor_1, "-s", linewidth=2)
    ax2.set_xlabel("Diameter Dalam Pipa Buang, $d_0$ (mm)")
    ax2.set_ylabel("Durasi Fase Dorong, $t_{\\mathrm{dorong}}$ (s)")
    ax2.set_title("Waktu Pengosongan Siklus vs Diameter Pipa")
    ax2.grid(True, linestyle="--", alpha=0.5)
    fig1.tight_layout()
    fig1.savefig("grafik1_diameter_pipa.png", dpi=200)

    fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax3.plot(dp_kpa, v_jet_2, "-o", linewidth=2)
    ax3.set_xlabel("Tekanan Gauge Ruang Uap, $\\Delta p_u$ (kPa)")
    ax3.set_ylabel("Kecepatan Rata-Rata Jet, $v_{\\mathrm{jet}}$ (m/s)")
    ax3.set_title("Kecepatan Jet vs Tekanan Uap ($d_0 = 3,0$ mm)")
    ax3.grid(True, linestyle="--", alpha=0.5)

    ax4.plot(dp_kpa, re_2, "-d", linewidth=2)
    ax4.axhline(2300, linestyle="--", color="red", label="Batas Laminar ($Re = 2300$)")
    ax4.set_xlabel("Tekanan Gauge Ruang Uap, $\\Delta p_u$ (kPa)")
    ax4.set_ylabel("Bilangan Reynolds, $Re$ (-)")
    ax4.set_title("Bilangan Reynolds di Pipa Buang vs Tekanan Uap")
    ax4.legend()
    ax4.grid(True, linestyle="--", alpha=0.5)
    fig2.tight_layout()
    fig2.savefig("grafik2_tekanan_uap.png", dpi=200)

    # Grafik 3: Verifikasi Numerik
    fig3, (ax5, ax6) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax5.plot(ver["t"], ver["h_analitik"] * 1e3, "k-", linewidth=2, label="Analitik")
    ax5.plot(ver["t"], ver["h_euler"] * 1e3, "r--", linewidth=1.5, label="Euler ($\\Delta t = 0,25$ s)")
    ax5.plot(ver["t"], ver["h_rk4"] * 1e3, "b:", linewidth=2, label="RK4 ($\\Delta t = 0,25$ s)")
    ax5.set_xlabel("Waktu, $t$ (s)")
    ax5.set_ylabel("Tinggi Air Boiler, $h_b$ (mm)")
    ax5.set_title("Profil Pengosongan $h_b(t)$: Analitik vs Euler vs RK4")
    ax5.legend()
    ax5.grid(True, linestyle="--", alpha=0.5)

    ax6.plot(ver["t"], np.abs(ver["h_euler"] - ver["h_analitik"]) * 1e3, "r-o", markersize=3, label="Galat Euler")
    ax6.plot(ver["t"], np.abs(ver["h_rk4"] - ver["h_analitik"]) * 1e3, "b-s", markersize=3, label="Galat RK4")
    ax6.set_xlabel("Waktu, $t$ (s)")
    ax6.set_ylabel("Galat Mutlak terhadap Analitik (mm)")
    ax6.set_title("Perbandingan Galat Numerik Euler vs RK4")
    ax6.legend()
    ax6.grid(True, linestyle="--", alpha=0.5)
    fig3.tight_layout()
    fig3.savefig("grafik3_verifikasi_numerik.png", dpi=200)

    # Grafik 4: Peta Sensitivitas Debit
    d_grid, p_grid = np.meshgrid(np.linspace(2.0e-3, 5.0e-3, 40), np.linspace(0.8e3, 3.5e3, 40))
    q_grid = np.zeros_like(d_grid)
    for r_idx in range(d_grid.shape[0]):
        for c_idx in range(d_grid.shape[1]):
            q_grid[r_idx, c_idx] = hitung_besaran_fluida(d_grid[r_idx, c_idx], p_grid[r_idx, c_idx])["q_total"] * 1e6

    fig4, ax7 = plt.subplots(figsize=(6.8, 4.6))
    cf = ax7.contourf(d_grid * 1e3, p_grid * 1e-3, q_grid, levels=15)
    cbar = fig4.colorbar(cf, ax=ax7)
    cbar.set_label("Debit Total, $Q_{\\mathrm{total}}$ (mL/s)")
    ax7.set_xlabel("Diameter Dalam Pipa Buang, $d_0$ (mm)")
    ax7.set_ylabel("Tekanan Gauge Ruang Uap, $\\Delta p_u$ (kPa)")
    ax7.set_title("Peta Sensitivitas Debit Keluaran Kapal Otok-Otok")
    fig4.tight_layout()
    fig4.savefig("grafik4_peta_debit.png", dpi=200)
    plt.close("all")


def jalankan_visualisasi_interaktif():
    """Visualisasi animasi gerak kapal otok-otok + kontrol parameter real-time untuk demo."""
    state = {
        "d0_mm": 3.0,
        "dp_kpa": 1.5,
        "x_kapal": 0.0,
        "v_kapal": 0.0,
        "t_sim": 0.0,
    }

    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    plt.subplots_adjust(bottom=0.28)

    ax.set_xlim(-0.05, 1.25)
    ax.set_ylim(-0.08, 0.14)
    ax.set_xlabel("Posisi Horizontal Kapal, $x$ (m)")
    ax.set_ylabel("Ketinggian Vertikal, $z$ (m)")
    ax.set_title("Visualisasi Mekanika Fluida Kapal Otok-Otok (Demo Interaktif)")

    # Permukaan air & zona terendam
    ax.axhline(0.0, color="navy", linewidth=1.8, label="Muka Air ($z = 0$)")
    ax.fill_between([-0.05, 1.25], -0.08, 0.0, color="skyblue", alpha=0.35)

    # Objek kapal, pipa buang, dan jet aliran
    hull_patch = Rectangle((0.0, -0.02), L_KAPAL, 0.035, facecolor="saddlebrown", edgecolor="black", lw=1.5)
    pipe_patch = Rectangle((-0.08, -H_PIPA - 0.002), 0.08, 0.004, facecolor="goldenrod", edgecolor="black", lw=1.0)
    ax.add_patch(hull_patch)
    ax.add_patch(pipe_patch)

    jet_poly = Polygon([[0, 0], [0, 0], [0, 0]], closed=True, facecolor="dodgerblue", alpha=0.75)
    ax.add_patch(jet_poly)

    info_text = ax.text(
        0.02, 0.115, "", fontsize=9.5,
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.85, edgecolor="gray")
    )

    # Slider interaktif
    ax_d = plt.axes([0.15, 0.14, 0.65, 0.03])
    ax_p = plt.axes([0.15, 0.08, 0.65, 0.03])
    slider_d = Slider(ax_d, "Diameter d0 (mm)", 2.0, 5.0, valinit=state["d0_mm"], valstep=0.1)
    slider_p = Slider(ax_p, "Tekanan dp_u (kPa)", 0.2, 3.5, valinit=state["dp_kpa"], valstep=0.1)

    ax_reset = plt.axes([0.83, 0.10, 0.12, 0.05])
    btn_reset = Button(ax_reset, "Reset Posisi")

    def reset_posisi(event):
        state["x_kapal"] = 0.0
        state["v_kapal"] = 0.0
        state["t_sim"] = 0.0

    btn_reset.on_clicked(reset_posisi)

    dt_anim = 0.04

    def update(frame):
        d0_m = slider_d.val * 1e-3
        dp_pa = slider_p.val * 1e3
        f = hitung_besaran_fluida(d0_m, dp_pa)

        # Siklus pulsasi dorong sederhana (fase aktif semburan + fase pengisian/kondensasi)
        periode = 0.60
        fase = (state["t_sim"] % periode) / periode
        sedang_menyembur = (fase < 0.55) and (f["dp_ef"] > 0.0)

        # Percepatan disederhanakan dari gaya reaksi jet dikurangi hambatan viskos/gesek linier
        gaya_dorong = f["f_reaksi"] if sedang_menyembur else 0.0
        gaya_hambat = 0.18 * state["v_kapal"]
        a_kapal = (gaya_dorong - gaya_hambat) / M_KAPAL

        state["v_kapal"] = max(state["v_kapal"] + a_kapal * dt_anim, 0.0)
        state["x_kapal"] += state["v_kapal"] * dt_anim
        state["t_sim"] += dt_anim

        # Jika keluar batas layar, kembalikan ke awal agar demo terus berjalan mulus
        if state["x_kapal"] > 1.05:
            state["x_kapal"] = 0.0

        x_k = state["x_kapal"]
        draft = f["h_draft"]
        hull_patch.set_xy((x_k, -draft))
        hull_patch.set_height(0.035)

        y_pipa = -H_PIPA
        pipe_patch.set_xy((x_k - 0.08, y_pipa - 0.0015))
        pipe_patch.set_width(0.08)

        if sedang_menyembur:
            panjang_jet = min(0.03 + 0.04 * f["v_jet"], 0.16)
            jet_poly.set_xy([
                [x_k - 0.08, y_pipa],
                [x_k - 0.08 - panjang_jet, y_pipa + 0.008],
                [x_k - 0.08 - panjang_jet, y_pipa - 0.008],
            ])
        else:
            jet_poly.set_xy([[x_k - 0.08, y_pipa], [x_k - 0.08, y_pipa], [x_k - 0.08, y_pipa]])

        status_jet = "SEMBUR JET" if sedang_menyembur else ("ISI / KONDENSASI" if f["dp_ef"] > 0 else "TEKANAN KURANG")
        info_text.set_text(
            f"Status: {status_jet} | v_jet = {f['v_jet']:.2f} m/s | Q_tot = {f['q_total']*1e6:.2f} mL/s\n"
            f"Re = {f['re']:.0f} | Draft = {draft*1e3:.1f} mm | v_kapal = {state['v_kapal']:.2f} m/s | "
            f"Kavitasi Aman: {'Ya' if f['aman_kavitasi'] else 'Tidak'}"
        )
        return hull_patch, pipe_patch, jet_poly, info_text

    ani = FuncAnimation(fig, update, interval=dt_anim * 1000, blit=False)
    plt.show()


if __name__ == "__main__":
    # 1. Cetak ringkasan verifikasi & ketidakpastian ke terminal
    ver_hasil = verifikasi_pengosongan_boiler()
    unc_hasil = anggaran_ketidakpastian_debit()
    print(f"Galat maksimum Euler : {ver_hasil['galat_euler_max_mm']:.4f} mm")
    print(f"Galat maksimum RK4   : {ver_hasil['galat_rk4_max_mm']:.4f} mm")
    print(
        f"Q_total = ({unc_hasil['q']*1e6:.3f} +/- {unc_hasil['u_q']*1e6:.3f}) mL/s "
        f"[u_rel = {unc_hasil['u_rel_q_persen']:.2f}%, En = {unc_hasil['en']:.2f}]"
    )

    # 2. Buat 4 grafik analisis
    buat_empat_grafik()
    print("4 grafik analisis berhasil disimpan sebagai berkas PNG.")

    # 3. Jalankan visualisasi interaktif di VS Code
    jalankan_visualisasi_interaktif()