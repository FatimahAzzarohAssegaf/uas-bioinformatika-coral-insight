# CORAL INSIGHT
## Coral Bleaching & Climate Stress Response

**CORAL INSIGHT** merupakan proyek UAS Bioinformatika yang berfokus pada eksplorasi data biologis untuk mempelajari respons organisme karang terhadap tekanan lingkungan, khususnya cekaman panas (*heat stress*) dan fenomena pemutihan karang (*coral bleaching*).

Proyek ini mengimplementasikan pendekatan bioinformatika melalui dua komponen analisis, yaitu **analisis ekspresi gen (Gene Expression Analysis)** dan **analisis diversitas mikrobioma (Microbiome Diversity Analysis)**. Seluruh proses analisis dikembangkan menggunakan bahasa pemrograman R, kemudian hasilnya disajikan melalui dashboard interaktif berbasis R Shiny.

---

## Dashboard Aplikasi

**CORAL INSIGHT Dashboard** dikembangkan menggunakan R Shiny untuk mempermudah eksplorasi, visualisasi, dan interpretasi hasil analisis bioinformatika.

**Akses aplikasi:**

[**Buka CORAL INSIGHT Dashboard**]([https://fatimahassegaf.shinyapps.io/coral-insight/](https://fatimahassegaf.shinyapps.io/CORAL_INSIGHT_DEPLOY_REV/))

### Fitur Dashboard

Dashboard terdiri atas enam halaman utama:

| Halaman | Fungsi |
|---|---|
| Overview | Menampilkan gambaran umum proyek dan ringkasan analisis. |
| Gene Expression | Menyajikan hasil analisis ekspresi gen menggunakan DESeq2. |
| Microbiome Diversity | Menampilkan hasil eksplorasi diversitas mikrobioma. |
| Data Explorer | Memungkinkan pengguna mengeksplorasi data hasil analisis. |
| Interpretation | Menyajikan interpretasi hasil analisis secara ringkas. |
| Export Results | Menyediakan fitur untuk mengekspor hasil analisis. |

---

## Tujuan Proyek

1. Mengimplementasikan tahapan pengolahan dan preprocessing data bioinformatika.
2. Menganalisis perubahan ekspresi gen pada kondisi temperatur Ambient dan Elevated.
3. Mengeksplorasi diversitas mikrobioma karang berdasarkan data mikrobiologi yang tersedia.
4. Menerapkan metode statistik dan visualisasi untuk mendukung eksplorasi data biologis.
5. Mengembangkan dashboard interaktif untuk menyajikan hasil analisis bioinformatika.

---

## Dataset yang Digunakan

Proyek ini memanfaatkan data sekunder dari **NCBI Gene Expression Omnibus (GEO)**.

### 1. Gene Expression – GSE256269

| Informasi | Keterangan |
|---|---|
| GEO Accession | GSE256269 |
| Organisme | *Platygyra daedalea* |
| Jenis data | Gene count matrix |
| Fokus analisis | Perubahan ekspresi gen berdasarkan kondisi temperatur |
| Metode | Differential Gene Expression Analysis |
| Tools utama | DESeq2 |

Dataset ini digunakan untuk menganalisis perbedaan ekspresi gen antara kondisi temperatur **Ambient** dan **Elevated**.

Tahapan pengolahan mencakup penggabungan data ekson berdasarkan identitas gen, penyusunan metadata sampel, penyaringan gen dengan tingkat ekspresi rendah, serta analisis menggunakan DESeq2.

**Sumber dataset:**

[NCBI GEO – GSE256269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269)

### 2. Microbiome Diversity – GSE124256

| Informasi | Keterangan |
|---|---|
| GEO Accession | GSE124256 |
| Organisme | *Acropora palmata* |
| Jenis data | Data mikrobioma 16S dan metadata sampel |
| Data pendukung | Tabel genus dan order |
| Fokus | Eksplorasi komposisi dan diversitas mikrobioma |

Repository juga menyimpan data pendukung dari GSE124256, meliputi:

- `GSE124256_series_matrix.txt.gz`
- `GSE124256_Genus-table_norm.csv`
- `GSE124256_Order-table_norm.csv`
- Metadata pendukung terkait data SRA.

**Sumber dataset:**

[NCBI GEO – GSE124256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256)

### Catatan Konsistensi Dataset

Terdapat perbedaan antara dataset GSE124256 yang disimpan dalam repository dan sumber data yang dipanggil oleh script `02_diversity_analysis.R`.

Script tersebut saat ini mengunduh file `GSE151535_OTU_table.txt.gz` dari NCBI GEO untuk menjalankan analisis diversitas mikrobioma.

Dengan demikian, GSE124256 dan GSE151535 perlu diperlakukan sebagai dua sumber data yang berbeda. File GSE124256 yang tersedia di repository tidak boleh dianggap sebagai input langsung script tersebut sebelum proses integrasinya diverifikasi.

Selain itu, tabel supplementary GSE124256 yang tersedia merupakan data yang telah melalui normalisasi persentil (*percentile normalization*), bukan data raw abundance counts. Karakteristik ini perlu diperhatikan sebelum menerapkan perhitungan diversitas yang membutuhkan data kelimpahan asli.

**Catatan tambahan:** kedua dataset berasal dari penelitian yang berbeda dan menggunakan organisme yang berbeda. Oleh karena itu, hasil analisis ekspresi gen dan mikrobioma tidak merepresentasikan pengukuran berpasangan dari sampel karang yang sama serta tidak dapat digunakan untuk menyimpulkan hubungan sebab-akibat secara langsung.

---

## Alur Kerja Proyek

Secara umum, proyek CORAL INSIGHT dikembangkan melalui beberapa tahapan berikut.

1. **Data Acquisition**

   Mengumpulkan dataset sekunder dari NCBI GEO, termasuk matriks gene counts, data mikrobioma, dan metadata pendukung.

2. **Data Preprocessing**

   Melakukan pemeriksaan struktur data, pengolahan matriks, penyesuaian identitas gen, serta penyusunan metadata sampel.

3. **Gene Expression Analysis**

   Melakukan analisis perbedaan ekspresi gen menggunakan DESeq2 untuk membandingkan kondisi Ambient dan Elevated.

4. **Microbiome Diversity Analysis**

   Melakukan pengolahan data mikrobioma dan eksplorasi diversitas menggunakan metode statistik dan pendekatan ekologi mikroba.

5. **Data Visualization**

   Menghasilkan visualisasi untuk membantu memahami pola data dan hasil analisis.

6. **Dashboard Development**

   Mengintegrasikan hasil analisis ke dalam aplikasi interaktif berbasis R Shiny.

---

## Metode Analisis

### A. Differential Gene Expression Analysis

Analisis ekspresi gen dilakukan menggunakan package DESeq2 pada Bioconductor.

Tahapan analisis meliputi:

1. Membaca matriks gene counts.
2. Menggabungkan data ekson yang memiliki identitas gen yang sama.
3. Menyusun metadata berdasarkan temperatur, symbiont, dan colony.
4. Membentuk objek DESeqDataSet.
5. Melakukan penyaringan gen dengan ekspresi rendah.
6. Menjalankan analisis DESeq2 menggunakan desain:

   `~ colony + symbiont + temperature`

7. Membandingkan kondisi Elevated terhadap Ambient.
8. Menghasilkan nilai log2 Fold Change dan adjusted p-value.

Hasil analisis digunakan untuk mengidentifikasi gen yang menunjukkan perubahan ekspresi berdasarkan perbandingan kondisi temperatur.

Kriteria yang digunakan dalam script untuk klasifikasi visualisasi adalah:

- Adjusted p-value (*padj*) < 0,05.
- log2 Fold Change > 1 untuk kategori Upregulated.
- log2 Fold Change < -1 untuk kategori Downregulated.

### B. Microbiome Diversity Analysis

Script `02_diversity_analysis.R` mengimplementasikan analisis diversitas mikrobioma menggunakan package vegan.

Metode yang terdapat dalam script meliputi:

| Metode | Fungsi |
|---|---|
| Rarefaction | Menyamakan kedalaman pembacaan (*read depth*) antarsampel. |
| Shannon Index | Mengukur diversitas dengan mempertimbangkan kekayaan dan kemerataan taksa. |
| Simpson Index | Mengukur diversitas berdasarkan dominansi dan distribusi taksa. |
| Wilcoxon Test | Membandingkan nilai diversitas antara dua kelompok. |
| Bray-Curtis Dissimilarity | Mengukur perbedaan komposisi komunitas mikrobioma. |
| PCoA | Memvisualisasikan perbedaan komposisi komunitas dalam ruang ordinasi. |
| PERMANOVA | Menguji perbedaan komposisi komunitas berdasarkan kelompok. |
| Betadisper | Mengevaluasi perbedaan dispersi dalam kelompok. |

Pengelompokan kondisi Control dan Heat Stress dalam script dibentuk melalui identifikasi kata kunci pada nama sampel. Oleh karena itu, kesesuaian label kelompok perlu diperiksa terhadap metadata asli sebelum hasilnya digunakan untuk interpretasi biologis.

---

## Hasil dan Output Analisis

Hasil analisis disimpan dalam beberapa format agar dapat digunakan kembali untuk visualisasi, eksplorasi, dan dashboard.

### 1. Output Gene Expression

| File | Keterangan |
|---|---|
| `hasil_DESeq2.csv` | Tabel hasil analisis differential gene expression. |
| `deseq_results.rds` | Objek hasil analisis yang digunakan untuk pengolahan lanjutan dan dashboard. |
| `plot_PCA.png` | Visualisasi Principal Component Analysis. |
| `plot_Volcano.png` | Visualisasi perubahan ekspresi gen. |
| `plot_Heatmap.png` | Visualisasi pola ekspresi 50 gen teratas. |

### 2. Output Microbiome Diversity

| File | Keterangan |
|---|---|
| `diversity_results.rds` | Penyimpanan objek hasil analisis diversitas. |
| `plot_Alpha_Shannon.png` | Visualisasi indeks Shannon. |
| `plot_Alpha_Simpson.png` | Visualisasi indeks Simpson. |
| `plot_Beta_PCoA.png` | Visualisasi ordinasi PCoA berdasarkan Bray-Curtis. |

Output tersebut digunakan sebagai bahan eksplorasi dan penyajian hasil analisis pada dashboard CORAL INSIGHT.

---

## Teknologi dan Package yang Digunakan

| Teknologi / Package | Fungsi |
|---|---|
| R | Bahasa pemrograman utama untuk pengolahan dan analisis data. |
| RStudio | Lingkungan pengembangan dan eksekusi script R. |
| Bioconductor | Ekosistem package untuk analisis bioinformatika. |
| DESeq2 | Analisis differential gene expression. |
| vegan | Analisis ekologi dan diversitas mikrobioma. |
| ggplot2 | Pembuatan visualisasi data. |
| pheatmap | Visualisasi heatmap dan clustering. |
| dplyr | Manipulasi dan pengolahan data. |
| Shiny | Pengembangan dashboard interaktif. |
| bslib | Pengaturan tampilan dan tema dashboard. |
| DT | Penyajian tabel interaktif. |

---

## Struktur Repository

```text
uas-bioinformatika-coral-insight/
│
├── CORAL_INSIGHT_DEPLOY/
│   ├── APP.R
│   ├── deseq_results.rds
│   └── diversity_results.rds
│
├── GSE124256/
│   ├── GSE124256_Genus-table_norm.csv
│   └── GSE124256_Order-table_norm.csv
│
├── GSE124256_SRA/
│   ├── SRA_RunInfo.csv
│   └── SRA_RunInfo_hasil.csv
│
├── GSE124256_supplementary/
│   └── GSE124256/
│       ├── GSE124256_Genus-table_norm.csv.gz
│       └── GSE124256_Order-table_norm.csv.gz
│
├── 01_preprocessing.R
├── 02_diversity_analysis.R
│
├── GSE124256_series_matrix.txt.gz
├── GSE256269_gene_counts_matrix_pdae.txt
│
├── deseq_results.rds
├── diversity_results.rds
├── hasil_DESeq2.csv
│
├── plot_Alpha_Shannon.png
├── plot_Alpha_Simpson.png
├── plot_Beta_PCoA.png
├── plot_Heatmap.png
├── plot_PCA.png
├── plot_Volcano.png
│
├── .gitignore
├── LICENSE
├── README.md
└── UAS Bioinformatika.Rproj
```

---

## Prasyarat

Untuk menjalankan proyek ini secara lokal, diperlukan:

- R.
- RStudio.
- Koneksi internet untuk mengunduh dataset yang belum tersedia secara lokal.
- Package R yang digunakan dalam masing-masing tahapan analisis.

### Instalasi Package

Jalankan perintah berikut pada RStudio.

**1. Instalasi BiocManager dan DESeq2**

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DESeq2")
```

**2. Instalasi package analisis dan visualisasi**

```r
install.packages(c(
  "ggplot2",
  "pheatmap",
  "vegan",
  "dplyr",
  "shiny",
  "bslib",
  "DT"
))
```

Pastikan seluruh package berhasil terpasang sebelum menjalankan script.

---

## Panduan Menjalankan Proyek

### 1. Clone Repository

Buka terminal atau PowerShell, kemudian jalankan:

```bash
git clone https://github.com/FatimahAzzarohAssegaf/uas-bioinformatika-coral-insight.git
```

Masuk ke direktori proyek:

```bash
cd uas-bioinformatika-coral-insight
```

### 2. Buka Project di RStudio

Buka file:

```text
UAS Bioinformatika.Rproj
```

Pastikan working directory mengarah ke folder utama repository.

### 3. Menjalankan Analisis Ekspresi Gen

Jalankan script:

```r
source("01_preprocessing.R")
```

Script akan melakukan pengolahan matriks gene counts, analisis DESeq2, pembuatan visualisasi PCA, Volcano Plot, Heatmap, serta penyimpanan hasil analisis dalam format CSV dan RDS.

### 4. Menjalankan Analisis Diversitas Mikrobioma

Jalankan script:

```r
source("02_diversity_analysis.R")
```

Script akan mengunduh dataset GSE151535 yang dipanggil di dalam kode apabila file belum tersedia, melakukan preprocessing, menghitung indeks diversitas, menjalankan pengujian statistik, serta menghasilkan visualisasi dan objek RDS.

Periksa kembali kesesuaian dataset dan metadata sampel sebelum menginterpretasikan hasilnya.

### 5. Menjalankan Dashboard Secara Lokal

Buka folder:

```text
CORAL_INSIGHT_DEPLOY/
```

Pastikan file berikut tersedia dalam folder yang sama:

- `APP.R`
- `deseq_results.rds`
- `diversity_results.rds`

Buka folder tersebut melalui RStudio, kemudian jalankan:

```r
shiny::runApp()
```

Dashboard akan berjalan melalui browser lokal.

---

## Deployment Dashboard

Aplikasi CORAL INSIGHT telah dipublikasikan menggunakan layanan shinyapps.io.

**URL aplikasi:**

https://fatimahassegaf.shinyapps.io/coral-insight/

Dashboard dirancang untuk menyajikan hasil analisis yang telah disimpan dalam format RDS. Dengan demikian, pengguna dapat mengeksplorasi hasil analisis melalui antarmuka interaktif tanpa harus menjalankan ulang seluruh proses analisis setiap kali membuka aplikasi.

---

## Keterbatasan Analisis

Beberapa hal perlu diperhatikan dalam penggunaan dan interpretasi hasil proyek ini:

1. Dataset GSE256269 dan GSE124256 berasal dari penelitian yang berbeda dan menggunakan organisme yang berbeda. Hasil keduanya tidak dapat diperlakukan sebagai pengukuran berpasangan.

2. Script `02_diversity_analysis.R` saat ini menggunakan GSE151535 sebagai sumber matriks OTU. Oleh karena itu, penggunaan GSE124256 sebagai sumber analisis diversitas memerlukan penyesuaian dan validasi script.

3. Data supplementary GSE124256 yang tersedia telah melalui normalisasi persentil sehingga tidak dapat langsung dianggap sebagai raw abundance counts.

4. Pengelompokan Control dan Heat Stress dalam script mikrobioma menggunakan identifikasi kata kunci pada nama sampel. Hasil klasifikasi perlu diverifikasi menggunakan metadata asli.

5. Interpretasi hasil statistik harus mempertimbangkan karakteristik dataset, ukuran sampel, kualitas data, dan asumsi metode yang digunakan.

6. Hasil analisis ekspresi gen dan diversitas mikrobioma menunjukkan dua aspek biologis yang berbeda. Keduanya dapat memberikan perspektif eksploratif mengenai respons karang terhadap kondisi lingkungan, tetapi tidak cukup untuk menyimpulkan hubungan sebab-akibat secara langsung.

---

## Referensi dan Sumber Data

**Dataset:**

- NCBI GEO – [GSE256269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269)
- NCBI GEO – [GSE124256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256)
- NCBI GEO – [GSE151535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151535)

**Dokumentasi package:**

- [DESeq2 – Bioconductor](https://bioconductor.org/packages/DESeq2/)
- [vegan – R Package](https://cran.r-project.org/package=vegan)
- [ggplot2 – R Package](https://ggplot2.tidyverse.org/)
- [Shiny – Posit](https://shiny.posit.co/)

---

## Lisensi

Proyek ini menggunakan lisensi **MIT License** untuk materi kode orisinal yang tercakup dalam lisensi tersebut.

Penggunaan dataset eksternal tetap mengikuti ketentuan dan atribusi dari sumber data masing-masing.

Lihat file [LICENSE](LICENSE) untuk informasi lebih lanjut.

---

**CORAL INSIGHT – Coral Bleaching & Climate Stress Response**

*Bioinformatics Final Project*  
*Data Processing | Gene Expression | Microbiome Diversity | Interactive Dashboard*
