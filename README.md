# Pemodelan Hidrodinamika Semburan Jet, Kesetimbangan Apung, dan Instrumentasi Beda Tekanan pada Kapal Otok-Otok

Repositori ini berisi kode sumber simulasi numerik, skrip validasi silang, dan skrip visualisasi grafik beresolusi tinggi untuk studi kasus **Fisika Terapan – Part 2: Mekanika Fluida** di Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS).

---

## 👥 Tim Penulis
* **Muzakki Adi Saputra** — Departemen Teknik Instrumentasi, Vokasi ITS
* **Muhammad Arif Albukhori** — Departemen Teknik Instrumentasi, Vokasi ITS
* **Dosen Pengampu:** Bapak Ahmad Radhy, S.Si., M.Si.

---

## 📋 Deskripsi Proyek
Proyek ini memodelkan fase semburan jet air dan kesetimbangan hidrostatis pada kapal mainan tradisional (**kapal otok-otok**) berdasarkan prinsip Hukum Archimedes, tekanan hidrostatika, persamaan kontinuitas dua cabang paralel, serta teorema Bernoulli–Torricelli. Selain memodelkan dinamika fluida dan verifikasi numerik (Euler vs. Runge-Kutta Orde 4), proyek ini juga mensimulasikan rantai pengukuran tekanan diferensial ruang *boiler* menggunakan sensor **MPX5010DP** dengan konverter **ADC 10-bit**.

### Parameter Acuan (*Baseline*)
* **Dimensi Lambung:** $15,0\text{ cm} \times 6,5\text{ cm} \times 3,5\text{ cm}$ (massa kering $85,0\text{ g}$)
* **Pipa Buang:** 2 pipa tembaga paralel ($d_0 = 3,0\text{ mm}$, $L_{\text{pipa}} = 12,0\text{ cm}$, kedalaman $h_{\text{pipa}} = 1,5\text{ cm}$, $C_d = 0,65$)
* **Ruang *Boiler*:** $A_b = 1,20 \times 10^{-3}\text{ m}^2$, $V_{\text{siklus}} = 1,50\text{ mL}$, tekanan *gauge* $\Delta p_u = 1.500\text{ Pa}$
* **Sensor Instrumentasi:** MPX5010DP ($0\text{--}10\text{ kPa}$, $450\text{ mV/kPa}$) + ADC 10-bit ($10,85\text{ Pa/bit}$)

---

## 📁 Struktur Direktori Repositori

```text
kapal-otok-otok-fluida/
├── python/                        # Simulasi utama & demo interaktif (VS Code)
│   ├── simulasi_kapal_otok.py     # Perhitungan hidrostatika, Bernoulli, variasi & ekspor CSV
│   └── demo_interaktif_kapal.py   # Visualisasi animasi interaktif dengan slider parameter
├── matlab/                        # Validasi numerik & metrologi independen
│   └── validator_kapal_otok.m     # Validasi silang Euler vs RK4, Re, kavitasi & MPX5010DP
├── gnuplot/                       # Skrip plotting grafik berkualitas publikasi
│   ├── plot_diameter_pipa.gp      # Menghasilkan grafik1_diameter_pipa.png
│   ├── plot_tekanan_uap.gp        # Menghasilkan grafik2_tekanan_uap.png
│   ├── plot_verifikasi_numerik.gp # Menghasilkan grafik3_verifikasi_numerik.png
│   └── plot_peta_debit.gp         # Menghasilkan grafik4_peta_debit.png
├── data/                          # Berkas keluaran CSV hasil simulasi Python
├── figures/                       # Hasil render grafik PNG resolusi tinggi
└── README.md                      # Dokumentasi repositori
```

---

## 🛠️ Prasyarat Perangkat Lunak
1. **Python 3.9+** (dijalankan melalui **Visual Studio Code**) dengan pustaka:
   * `numpy`
   * `matplotlib`
   * `pandas` *(opsional, untuk ekspor tabel)*
2. **MATLAB R2021a** atau versi lebih baru (untuk validasi independen).
3. **Gnuplot 5.4+** (untuk menghasilkan plot grafik laporan).

---

## 🚀 Panduan Menjalankan Kode

### 1. Simulasi Utama & Demo Interaktif (Python / VS Code)
Buka folder proyek di **Visual Studio Code**, pastikan interpreter Python aktif, lalu instal dependensi dan jalankan skrip simulasi:

```bash
# Instalasi pustaka yang dibutuhkan
pip install numpy matplotlib

# Menjalankan perhitungan lengkap, variasi parameter, dan ekspor data CSV
python python/simulasi_kapal_otok.py

# Menjalankan simulasi visual interaktif (slider d0 dan delta_p_u)
python python/demo_interaktif_kapal.py
```

### 2. Validasi Independen (MATLAB)
Buka **MATLAB**, arahkan *Current Folder* ke direktori `matlab/`, kemudian jalankan skrip validasi pada *Command Window*:

```matlab
run('validator_kapal_otok.m')
```
Skrip ini akan memverifikasi ketelitian metode integrasi **Euler** dan **Runge-Kutta Orde 4 (RK4)** terhadap solusi analitik pengosongan *boiler* (galat orde $10^{-15}\text{ mm}$) serta menghitung angka kesesuaian metrologis $E_n$ pada sensor **MPX5010DP**.

### 3. Visualisasi Grafik Publikasi (Gnuplot)
Setelah berkas `.csv` terbentuk di folder `data/`, jalankan skrip **Gnuplot** melalui terminal untuk merender seluruh grafik beresolusi tinggi ke folder `figures/`:

```bash
gnuplot gnuplot/plot_diameter_pipa.gp
gnuplot gnuplot/plot_tekanan_uap.gp
gnuplot gnuplot/plot_verifikasi_numerik.gp
gnuplot gnuplot/plot_peta_debit.gp
```

---

## 📊 Ringkasan Hasil Utama
* **Kondisi Acuan ($d_0 = 3,0\text{ mm}$, $\Delta p_u = 1,50\text{ kPa}$):** Menghasilkan *draft* lambung $8,74\text{--}8,89\text{ mm}$, kecepatan semburan $v_{\text{jet}} = 1,070\text{ m/s}$, debit total $Q_{\text{total}} = 15,13\text{ mL/s}$, durasi fase dorong $1,19\text{ s}$, dan bilangan Reynolds $Re = 3198$ (aman dari kavitasi dengan $p_{\text{mutlak,min}} = 100,90\text{ kPa} > 2,34\text{ kPa}$).
* **Variasi Diameter Pipa ($2,0\text{--}5,0\text{ mm}$):** Debit meningkat $6,25\times$ secara kuadratik ($6,72 \rightarrow 42,02\text{ mL/s}$) dan mempercepat pengosongan siklus dari $2,68\text{ s}$ menjadi $0,43\text{ s}$.
* **Variasi Tekanan Ruang Uap ($0,80\text{--}3,50\text{ kPa}$):** Kecepatan jet meningkat dari $0,743\text{ m/s}$ ke $1,685\text{ m/s}$, sekaligus menggeser aliran melewati batas laminar ($Re = 2300$) menuju rezim transisi–turbulen ($Re = 2219 \rightarrow 5037$).
* **Instrumentasi MPX5010DP + ADC 10-bit:** Resolusi kuantisasi sebesar $10,85\text{ Pa/bit}$ dengan angka kesesuaian metrologis $E_n = 0,019 \le 1,0$.

---

## 📚 Referensi Utama
* Radhy, A. *Modul Fisika Terapan – Part 2: Mekanika Fluida (Hidrostatika, Prinsip Archimedes, Kontinuitas, dan Persamaan Bernoulli)*, Edisi 1.0; Departemen Teknik Instrumentasi, Fakultas Vokasi ITS: Surabaya, 2026.