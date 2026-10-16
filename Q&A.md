<h2 align="center"><img width="600" height="90" alt="image" src="https://github.com/user-attachments/assets/a69f269e-bdbf-4f88-a9fd-2c91de4b5e45" /></>
	
"QUESTION & ANSWER"
</h2>
<div align="center">
<a href="https://colab.research.google.com/github/pablo-arantes/making-it-rain/blob/main/Protein_ligand.ipynb#scrollTo=LXyL26HCO8Bu">
  <img src="https://img.shields.io/badge/Open%20in%20Colab-F9AB00?logo=googlecolab&logoColor=white&style=for-the-badge" alt="OPENMM: Protein-Ligand"/></a>
<a href="https://github.com/grven5/MD_Protein_Ligand_Modif/blob/main/LICENSE">
  <img src="https://img.shields.io/badge/License-MIT-yellow.svg?style=for-the-badge" alt="License: MIT"/></a>
<a href="https://openmm.org/">
  <img src="https://img.shields.io/badge/OpenMM-MD%20Engine-007ec6?logo=data:image/svg%2Bxml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAxMzAgMTIwIj48cGF0aCBkPSJNODMuMyAzMS43QTQwIDQwIDAgMSAwIDgzLjMgODguMyIgZmlsbD0ibm9uZSIgc3Ryb2tlPSIjZmZmIiBzdHJva2Utd2lkdGg9IjE4IiBzdHJva2UtbGluZWNhcD0icm91bmQiLz48cG9seWdvbiBwb2ludHM9IjEwNiw2MCA5OSw3Mi4xIDg1LDcyLjEgNzgsNjAgODUsNDcuOSA5OSw0Ny45IiBmaWxsPSJub25lIiBzdHJva2U9IiNmYmJmMjQiIHN0cm9rZS13aWR0aD0iOSIgc3Ryb2tlLWxpbmVqb2luPSJyb3VuZCIvPjxsaW5lIHgxPSIxMDYiIHkxPSI2MCIgeDI9IjExOSIgeTI9IjYwIiBzdHJva2U9IiNmYmJmMjQiIHN0cm9rZS13aWR0aD0iOSIgc3Ryb2tlLWxpbmVjYXA9InJvdW5kIi8%2BPC9zdmc%2B&labelColor=555&style=for-the-badge" alt="OpenMM"/></a>
<a href="https://github.com/pablo-arantes/making-it-rain">
  <img src="https://img.shields.io/badge/Making--it--rain-Original%20Repo-007ec6?logo=github&logoColor=white&labelColor=555&style=for-the-badge" alt="Making-it-rain"/></a>
</div>

<h3/>
1. Bagaimana mengatasi grafik dinamika dihasilkan tidak sampai (misal 10) ns, sedangkan MD Production telah melewati 10 ns
</h3>

---
Kami mengambil contoh misalkan produksi diatur 20 ns, saat produksi sedang melewati 10 ns, dan anda lupa menyimpannya ke trajectory, data produksi sebelumnya akan hilang. Perlu diketahui Trajectory berfungsi untuk menyimpan data frame produksi anda sebelumnya. Ketika anda melanjutkan simulasi (continue from checkpoint), maka produksi frame itu dilanjutkan pada waktu saat anda terakhir menyimpan di trajectory (misalkan anda ingat menyimpan di trajectory saat 5 ns, maka produksi sebenarnya akan melanjutkan dari 5 ns bukan 10 ns).

Saran kami adalah
#### 1. Coba periksa frame anda sudah tersimpan berapa ns :
```python
#@title **Recalculate Simulation Time Dinamis**
# Jalankan sel ini setelah menggabungkan trajektori untuk menyesuaikan sumbu X analisis dengan data rill!

actual_frames = traj_load.n_frames
actual_time_ns = (actual_frames * int(traj_save_freq) * int(Skip)) / 1000.0

print(f"Data rill ditemukan:")
print(f"  - Jumlah Frame: {actual_frames}")
print(f"  - Durasi Simulasi Rill: {actual_time_ns:.3f} ns")

# Timpa variabel simulation_ns agar grafik menggunakan durasi rill
simulation_ns = actual_time_ns
```
#### 2. Bila data frame anda tidak tersimpan dengan data MD production diinginkan (misalkan MD Production = 50 ns):
- Gantilah waktu (ns) pada "OpenMM: Run MD Production from Checkpoint" dengan menambahkan jumlah waktu yang kurang (misalkan terpotong adalah 10 ns, maka tambahkan 10 ns, menjadi 60 ns)
- Jika anda akan melanjutkannya kembali pengaturan tetap 60 ns
<img width="2706" height="396" alt="image" src="https://github.com/user-attachments/assets/81c8226a-c167-409d-8488-cd64a98aeded" />

Notes :
- Trajectory tetap 50 ns (jangan mengubahnya menjadi 60 ns)
- Pengaturan Running MD Production tetap 50 ns

<h3/>
2. Mengapa grafik simulasi Protein-Ligand saya untuk Interaction Energy menampilkan fluktuaktif tidak wajar ? sedangkan RMSD dan grafik lainnya terlihat normal
</h3>

---
<div align="center">
  <img width="500" height="250" alt="image" src="https://github.com/user-attachments/assets/cadd0b89-5a1e-415f-a123-5baf207ea7d0" />
</div>

Hipotesis kami, hal ini dikarenakan anda running sempat terjadi putus koneksi, dan melanjutkan simulasi setelah koneksi kembali. Hal lainnya kenapa grafik lainnya tetap aman ? Bayangkan RMSD dan RMSF itu seperti melihat apakah bentuk protein masih mirip dan seberapa banyak protein bergoyang. Keduanya biasanya sudah disejajarkan dulu dengan struktur acuan, jadi kalau protein cuma bergeser posisi atau berputar akibat masalah trajektori, pergeseran itu bisa tidak terlihat. Sementara itu, LIE menghitung energi interaksi antara ligan dan protein berdasarkan jarak antaratom. Kalau ada frame yang koordinatnya tidak konsisten, jarak atom bisa menjadi tidak wajar dan energi langsung melonjak drastis. Jadi, RMSD dan RMSF bisa terlihat normal karena bentuk protein relatif stabil, sedangkan LIE lebih sensitif karena bergantung langsung pada jarak antaratom dan perhitungan energi di setiap frame. Pembuatan LIE di sini sangat sensitif saat anda melakukan produksi

Saran kami :
- periksa grafik RMSD, RMSF, dan lain-lain apakah aman ?
- Data ini tidak bisa dipertahankan bila anda sampai analisis MMPBSA/MMGBSA, sehingga anda harus mengulang simulasi pada waktu ns sebelumnya.
- Setiap periode tertentu anda atur, segera simpan setiap saat di trajectory, dan anda dapat memeriksanya di Interaction Energy

<h3/>
3. Terdapat masalah perubahan enviroment python
</h3>
Selalu pantau di colab, versi python sekarang digunakan google colab, perubahan versi python menyebabkan perubahan enviroment kode colab digunakan :

```python
!python --version
```

Lebih lanjut, gantilah kode menggunakan bahasa python tersebut
