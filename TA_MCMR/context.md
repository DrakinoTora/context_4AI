# CLAUDE.md — Konteks Skripsi: MCMR vs SRAC-PIJ

Dokumen ini adalah konteks untuk sesi Claude Code pada tugas akhir (skripsi S1) saya.
Bahasa komunikasi default: **Bahasa Indonesia** (istilah teknis boleh bahasa Inggris, kode dan komentar kode dalam bahasa Inggris).

## 1. Identitas proyek

- **Judul (ID):** Studi Perbandingan Metode Monte Carlo Multi-Group dan Collision Probability (SRAC-PIJ) untuk Perhitungan Kisi Reaktor
- **Judul (EN):** A Comparative Study of Multi-Group Monte Carlo and Collision Probability (SRAC-PIJ) Methods for Reactor Lattice Calculations
- **Institusi:** Departemen Teknik Nuklir dan Teknik Fisika, Fakultas Teknik, UGM (skripsi S1)
- **Kode yang dikembangkan:** MCMR (Monte Carlo Multi-Region), repo: https://github.com/DrakinoTora/MCMR
- **Pembanding (praktik industri):** PIJ pada paket SRAC (solver Collision Probability Method / CPM)
- **Acuan "kebenaran" (rencana):** OpenMC

## 2. Latar belakang singkat

Perhitungan kisi reaktor (*reactor lattice*) menghasilkan konstanta kelompok-sedikit terhomogenisasi untuk perhitungan teras penuh. Praktik industri menyelesaikan transport neutron dengan solver deterministik (CPM, MOC, SN) yang memiliki galat diskretisasi spasial dan angular. Monte Carlo continuous-energy menghilangkan galat itu tetapi terlalu mahal untuk penggunaan rutin.

**Gagasan skripsi:** ganti solver deterministik dengan **Monte Carlo multigrup** (tanpa galat diskretisasi spasial/angular, tetapi ada ketidakpastian statistik), lalu nilai apakah performanya lebih baik dengan biaya komputasi yang tetap terjangkau.

Catatan posisi ilmiah: MC multigrup sebagai teknik sudah mapan (MORSE, KENO, mode MG di MCNP/OpenMC). Skripsi ini **bukan klaim metode baru**, melainkan **pengembangan dan evaluasi/perbandingan kuantitatif** terhadap SRAC-PIJ. Jangan menulis klaim kebaruan atau "lebih unggul" tanpa bukti.

## 3. Tentang MCMR (kode saya)

Ringkasan dari README repo (verifikasi ke kode sebelum bergantung padanya):

- Pustaka simulasi transport neutron Monte Carlo **C++17**, dibungkus ke **Python** via pybind11 dan scikit-build-core.
- **2D**, geometri multi-region: grid persegi + region lingkaran (`add_circle()`, intersection garis-lingkaran eksak), teknik analog.
- Dua mode fisika: `mode="continuous"` (default, data bawaan hanya Be, C, Fe, Pb) dan `mode="group"` (multigrup, **mode yang relevan untuk skripsi**).
- Mode group: `GroupMaterial` / `MaterialLibrary` berisi tampang lintang yang disuplai pengguna: sigma_t, sigma_s (matriks hamburan grup-ke-grup lewat `chi_scatter`), sigma_f, nu, spektrum fisi `chi_fission`.
- Campuran isotop: `MaterialLibrary.add_isotope(name, sigma_t=[...], sigma_s=[...], sigma_f=[...], nu=[...])` (data mikroskopik dalam barn), lalu `world.add_mixture("fuel", {"U235": N1, "U238": N2})` (densitas atom absolut, atom/(barn·cm), tidak dinormalisasi). Isotop tumbukan dipilih dengan probabilitas N_i·sigma_t,i / Sigma_t.
- Boundary condition: `vacuum` atau `reflective`, per sisi.
- Kelas utama yang diekspor: `Tally, Simulation, SimulationMG, ResultsPlotter, World, Geometry, GroupMaterial, GroupIsotope, MaterialLibrary, load_all_materials, load_cross_section`.
- Import/export XML untuk World, MaterialLibrary, dan hasil simulasi.
- Struktur direktori: `data/`, `demo/`, `include/`, `mcmr/`, `src/`, `CMakeLists.txt`, `pyproject.toml`.
- Build: `pip install .` (butuh GCC/Clang C++17, CMake >= 3.15, Python >= 3.8; dependensi: scikit-build-core, pybind11, numpy, pandas, beautifulsoup4, matplotlib).

## 4. Desain perbandingan (rencana)

| Kode | Peran |
|---|---|
| OpenMC (mode multigrup, rencana utama) | Acuan pada data multigrup yang sama |
| MCMR (MC multigrup) | Objek yang dievaluasi |
| SRAC-PIJ (CPM) | Pembanding praktik industri |

Prinsip agar adil:
- **Data tampang lintang identik** untuk ketiga kode. Inilah alasan saya sedang mengekstrak pustaka dari SRAC untuk dipakai MCMR (lihat bagian 5).
- **Geometri identik** dan harus dapat direpresentasikan di PIJ (irisan fitur yang didukung ketiga kode).
- **Hamburan isotropik (P0)**, **kondisi batas disamakan** (PIJ biasanya memakai pendekatan seperti white boundary; periksa bedanya dengan MC).
- Jika OpenMC continuous-energy dipakai sebagai acuan (Opsi B), selisih mencakup galat kolaps energi, sehingga interpretasinya harus hati-hati. Opsi A (OpenMC-MG dengan data sama) lebih konsisten untuk tahap ini. **Keputusan A/B belum final.**
- Metrik akan dipertegas nanti: kecepatan/waktu komputasi, ketepatan, galat (mis. selisih k-eff dalam pcm, deviasi fluks, ketidakpastian statistik, figure of merit 1/(sigma^2 · T)). Satu core CPU vs paralel perlu diputuskan.

## 5. Tugas saat ini (fokus sesi)

**Mengekstrak pustaka tampang lintang dari SRAC agar MCMR memakai pustaka yang sama dengan PIJ.**

Yang saya ketahui / belum diketahui:
- Sampai sekarang MCMR memakai data tampang lintang multigrup dari input, belum dari pustaka nyata.
- **Belum dikonfirmasi:** format file pustaka SRAC yang dipakai, struktur grup energi (jumlah grup, batas grup), lokasi file di mesin saya, dan apakah ada data resonansi / faktor self-shielding yang ikut diperlukan.
- Self-shielding dan anisotropi hamburan **di luar cakupan** skripsi. Jangan menambahkan koreksi itu kecuali saya minta, tetapi catat jika ekstraksi memaksa keputusan terkait (mis. memilih data pada suhu/dilusi tertentu).

Langkah yang diharapkan:
1. Tanyakan lokasi pustaka SRAC dan inspeksi format file (jangan menebak format biner/ASCII).
2. Tulis pengurai (parser) ke struktur yang cocok dengan `MaterialLibrary.add_isotope()` MCMR (sigma_t, matriks sigma_s, sigma_f, nu, chi, per grup).
3. Validasi hasil ekstraksi: cek konsistensi (mis. sigma_t >= sigma_s + sigma_a, baris matriks hamburan menjumlah ke sigma_s total, nilai nu/chi masuk akal, normalisasi chi = 1).
4. Buktikan kesetaraan dengan input PIJ pada kasus uji sederhana (mis. medium tak hingga, k-inf).

## 6. Aturan kerja untuk Claude

- **Jangan mengarang** format data SRAC, nilai tampang lintang, atau hasil numerik. Jika tidak yakin, periksa file/dokumentasi, atau tanyakan.
- **Verifikasi sebelum klaim.** Jalankan kode/uji untuk memastikan sesuatu benar, jangan hanya menyimpulkan dari membaca.
- Ubah sesedikit mungkin kode MCMR yang sudah ada. Usulkan perubahan arsitektur dulu, jangan langsung menerapkannya.
- Pisahkan **skrip ekstraksi/utilitas** dari **inti MCMR** (mis. folder `tools/` atau `scripts/`).
- Jaga reproduksibilitas: seed acak eksplisit, versi data dan parameter tercatat, hasil bisa diulang dengan satu perintah.
- Catat satuan dengan jelas (barn vs cm^-1, atom/(barn·cm)).
- Jangan menulis klaim ilmiah yang belum terbukti. Hasil "tidak kompetitif" pun sah.
- Pertanyaan klarifikasi: ajukan seperlunya, ringkas, satu per satu bila bisa.

## 7. Konteks penulisan skripsi (untuk tugas dokumen)

- Skripsi ditulis dalam **LaTeX** memakai template resmi 2025 UGM (gaya sitasi IEEE; penomoran bab/sub-bab seperti I.1, II.1).
- Pedoman 2018: Times New Roman 12, spasi 1,5, margin 4-3-4-3 cm, bahasa baku tanpa kata ganti orang pertama, daftar pustaka tanpa "dkk."/"et al." (nama penulis lengkap), struktur Bab I-VI.
- Judul final, kata kunci, dan deskripsi sudah disusun; penyesuaian akhir dengan dosen pembimbing.
- Kata kunci: Monte Carlo multi-group, collision probability, SRAC-PIJ, kisi reaktor.
- Konsistenkan penulisan "multi-group" (dengan tanda hubung) di seluruh dokumen.

## 8. Pertanyaan terbuka

- Opsi acuan: OpenMC-MG (A) atau OpenMC continuous-energy (B)?
- Definisi final metrik efisiensi dan akurasi.
- Geometri uji final (sederhana dulu; mungkin pin cell nanti).
- Cakupan paralelisasi/performa MCMR yang dikaji.
- Penelusuran literatur: apakah ada karya yang membandingkan MC multigrup dan CPM pada lattice (menentukan research gap).
