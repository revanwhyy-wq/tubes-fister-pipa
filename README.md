# Karakterisasi Profil Penurunan Tekanan dan Pola Aliran Dua Fase (Air–Udara) dalam Pipa Transparan Horizontal Berbasis Sensor Tekanan dan Pengolahan Sinyal Python

Dokumentasi resmi proyek simulasi numerik dan penyusunan artikel ilmiah (format **IEEEtran**) untuk studi aliran dua fase air–udara pada pipa horizontal.

**Penulis:**
- Revan Wahyu Andika (`2042261043`)
- Alfareza Faiz Pratama (`2242061109`)

**Institusi:**
Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS), Surabaya, Indonesia.

---

## 1. Ringkasan Penelitian

Penelitian ini memodelkan dan memverifikasi secara numerik rantai pengukuran tekanan diferensial untuk aliran dua fase air–udara dalam pipa transparan horizontal (`D = 25 mm`, jarak antar tap tekanan `L = 1,0 m`):

1. **Penurunan Tekanan Gesek:** dihitung dengan korelasi **Lockhart–Martinelli / Chisholm** untuk 24 kombinasi kecepatan superfisial air (`j_L = 0,05; 0,15; 0,4; 1,0 m/s`) dan udara (`j_G = 0,2; 0,5; 1; 3; 8; 20 m/s`).
2. **Peta Pola Aliran:** ditentukan menggunakan model mekanistik **Taitel–Dukler** (pencarian akar tinggi cairan seimbang dengan metode Brent) serta korelasi frekuensi *slug* **Gregory–Scott**.
3. **Sinyal Tekanan Diferensial Sintetis:** dibangkitkan untuk 20 realisasi per kasus (total 480 rekaman berdurasi `120 s`, `f_cup = 200 Hz`) dengan derau pita tertentu, derau sensor Gaussian `0,02% FS`, dan kuantisasi ADC `16 bit`.
4. **Rantai Pengolahan Sinyal & Klasifikasi:** tapis lolos-rendah Butterworth orde 4 (`50 Hz` fase nol), ekstraksi statistik (`CV`, *skewness*, *kurtosis*), rapat spektrum daya Welch (`nperseg = 4096`, jendela Hann, tumpang-tindih `50%`, ekstraksi `f_pk`, *peakiness*, `f_cen`), dan klasifikasi pohon keputusan (kedalaman maks. 4, validasi silang terkelompok per kasus 6-lipatan).
5. **Verifikasi, Konvergensi, dan Sensitivitas:** pemeriksaan limit satu fase, identitas $\phi_G^2 = X^2 \phi_L^2$, residu keseimbangan momentum, uji sinyal sinus `2 Hz`, kesetaraan Parseval, konvergensi durasi rekaman (`5–160 s`), serta analisis sensitivitas parameter ($\pm 20\%$ pada $C$, $\mu_L$, $D$, dan $\rho_G$).

> **Catatan Batas Validasi:** Seluruh hasil yang dilaporkan merupakan keluaran simulasi numerik berbasis korelasi literatur dan parameter asumsi, bukan hasil pengukuran eksperimen pada rangkaian pipa fisik.

---

## 2. Struktur Proyek

```text
├── README.md                           # Dokumentasi paper & panduan simulasi
├── .gitignore                          # Aturan file yang diabaikan Git
├── requirements.txt                    # Daftar dependensi Python
├── two_phase_simulasi.code-workspace   # Workspace VS Code
├── two_phase_python/
│   ├── simulasi_aliran_dua_fase.py     # Skrip simulasi Python lengkap
│   └── .vscode/tasks.json              # Task VS Code folder Python
├── two_phase_gnuplot/
│   ├── simulate.py                     # Generator dataset .dat ke data/
│   ├── plot_all.gp                     # Master skrip Gnuplot (Gambar 2–7)
│   ├── fig2_pressure_drop.gp           # Grafik ΔP vs j_G (Gambar 2)
│   ├── fig3_flow_map.gp                # Peta pola aliran pm3d (Gambar 3)
│   ├── fig4_signals.gp                 # Contoh sinyal 20 s (Gambar 4)
│   ├── fig5_psd.gp                     # PSD Welch ternormalisasi (Gambar 5)
│   ├── fig6_convergence.gp             # Konvergensi durasi rekaman (Gambar 6)
│   ├── fig7_sensitivity.gp             # Tornado sensitivitas ±20% (Gambar 7)
│   ├── data/                           # Dataset .dat hasil simulate.py
│   ├── output/                         # Output grafik .png untuk paper
│   └── .vscode/tasks.json              # Task VS Code folder Gnuplot
└── two_phase_latex/
    ├── main.tex                        # Naskah LaTeX IEEEtran + Lampiran A–D
    ├── main.pdf                        # Hasil kompilasi PDF (11 halaman)
    └── .vscode/
        ├── settings.json               # Konfigurasi LaTeX Workshop
        └── tasks.json                  # Task kompilasi pdflatex (2x)
```

---

## 3. Prasyarat Perangkat Lunak

- **Python 3.13** dengan pustaka:
  - Wajib: `numpy`, `scipy`
  - Opsional (untuk menampilkan plot Matplotlib interaktif & `DecisionTreeClassifier` sklearn):
    ```powershell
    pip install matplotlib scikit-learn
    ```
    *(Jika belum terpasang, `simulasi_aliran_dua_fase.py` otomatis menggunakan implementasi fallback pohon keputusan NumPy murni.)*
- **Gnuplot** (tersedia di `PATH`) untuk merender Gambar 2–7 dari `two_phase_gnuplot/output/*.png`.
- **MiKTeX / TeX Live** (`pdflatex`) dengan paket `IEEEtran`, `tikz`, `listings`, `amsmath`, `amssymb`, `graphicx`, `array`, `url`.
- **Ekstensi VS Code yang direkomendasikan:**
  - `ms-python.python`
  - `james-yu.latex-workshop`
  - `fisheva.gnuplot`

---

## 4. Cara Menjalankan di VS Code

1. Buka file `two_phase_simulasi.code-workspace` di VS Code (`File > Open Workspace from File...`).
2. Gunakan **Default Build Task (`Ctrl+Shift+B`)** untuk menjalankan `simulate.py` dan merender seluruh grafik Gnuplot (`plot_all.gp`).
3. Tekan **`Ctrl+Shift+P` → `Tasks: Run Task`** untuk memilih alur lain:
   - **`Python: Jalankan Simulasi Lengkap`** — menjalankan `simulasi_aliran_dua_fase.py` dan menampilkan Tabel III–VI di terminal.
   - **`Gnuplot: 1) Generate Data (.dat)`** — menghasilkan seluruh file `.dat` di `two_phase_gnuplot/data/`.
   - **`Gnuplot: 2) Render Semua Grafik (.gp)`** — merender ulang Gambar 2–7 ke `two_phase_gnuplot/output/`.
   - **`LaTeX: Compile PDF (pdflatex 2x)`** — mengompilasi `two_phase_latex/main.tex` menjadi `main.pdf`.
   - **`Pipeline Lengkap: py + gp + LaTeX PDF`** — menjalankan simulasi data, render Gnuplot, dan kompilasi ulang PDF paper secara berurutan.
4. Untuk debugging Python dengan breakpoint, tekan **`F5`** dan pilih `Debug: simulasi_aliran_dua_fase.py` atau `Debug: simulate.py (Gnuplot Data)`.

---

## 5. Lampiran Kode di dalam Paper (`main.tex`)

Paper `main.tex` menyertakan kode inti simulasi langsung dari file sumber melalui `\lstinputlisting`:

- **Lampiran A (Model Fisika Dua Fase — Python):**
  - *Kode 1*: `reynolds_superfisial`, `fanning_friction`, `lockhart_martinelli_chisholm`
  - *Kode 2*: `taitel_dukler_geometry`, `momentum_residual`, `classify_taitel_dukler`, `gregory_scott_fs`
- **Lampiran B (Pembangkit Sinyal Sintetis & Pengolahan Sinyal Welch — Python):**
  - *Kode 3*: `select_sensor_range`, `bandpass_noise`, `generate_synthetic_signal`, `process_signal`
- **Lampiran C (Klasifikasi, Verifikasi Numerik, & Sensitivitas — Python):**
  - *Kode 4*: `make_decision_tree`, `cross_validate_grouped`, `cross_validate_random`
  - *Kode 5*: `run_verification`
  - *Kode 6*: `run_convergence`, `run_sensitivity`
- **Lampiran D (Skrip Grafik Gnuplot):**
  - *Kode 7*: `fig2_pressure_drop.gp` (Gambar 2)
  - *Kode 8*: `fig3_flow_map.gp` (Gambar 3)

---

## 6. Pustaka Utama

1. R. W. Lockhart & R. C. Martinelli, *Chem. Eng. Prog.*, vol. 45, no. 1, pp. 39–48, 1949.
2. D. Chisholm, *Int. J. Heat Mass Transfer*, vol. 10, no. 12, pp. 1767–1778, 1967.
3. Y. Taitel & A. E. Dukler, *AIChE J.*, vol. 22, no. 1, pp. 47–55, 1976.
4. J. M. Mandhane, G. A. Gregory, & K. Aziz, *Int. J. Multiphase Flow*, vol. 1, no. 4, pp. 537–553, 1974.
5. G. A. Gregory & D. S. Scott, *AIChE J.*, vol. 15, no. 6, pp. 933–935, 1969.
6. M. G. Hubbard & A. E. Dukler, *Proc. 1966 Heat Transfer and Fluid Mechanics Institute*, pp. 100–121, 1966.
7. P. D. Welch, *IEEE Trans. Audio Electroacoust.*, vol. AU-15, no. 2, pp. 70–73, 1967.
8. P. Virtanen *et al.*, *Nature Methods*, vol. 17, pp. 261–272, 2020.
9. F. Pedregosa *et al.*, *J. Mach. Learn. Res.*, vol. 12, pp. 2825–2830, 2011.
