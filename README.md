# Simulasi Mekanika Fluida — Mainan Kapal Otok-Otok

## Prasyarat
- Python 3.x dengan pustaka `numpy` dan `matplotlib`.

## Cara Menjalankan di VS Code
1. Buka folder proyek di VS Code.
2. Jalankan berkas `simulasi_dan_visualisasi.py`.
3. Program akan:
   - Menampilkan ringkasan verifikasi numerik (Euler vs RK4) dan propagasi ketidakpastian/bilangan $E_n$ di terminal,
   - Menyimpan 4 grafik analisis (`grafik1_diameter_pipa.png` s.d. `grafik4_peta_debit.png`),
   - Membuka jendela visualisasi animasi kapal otok-otok dengan slider `d0` dan `dp_u` serta tombol `Reset Posisi`.
