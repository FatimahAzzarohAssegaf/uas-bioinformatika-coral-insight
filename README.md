# CORAL INSIGHT
## Coral Bleaching & Climate Stress Response

**CORAL INSIGHT** merupakan proyek UAS Bioinformatika yang berfokus pada eksplorasi data biologis untuk mempelajari respons organisme karang terhadap tekanan lingkungan, khususnya cekaman panas (*heat stress*) dan fenomena pemutihan karang (*coral bleaching*).

Proyek ini mengimplementasikan dua komponen analisis bioinformatika, yaitu **analisis ekspresi gen (*Gene Expression Analysis*)** dan **analisis diversitas mikrobioma (*Microbiome Diversity Analysis*)**. Kedua analisis menggunakan dataset sekunder dari sumber penelitian yang berbeda. Seluruh tahapan pengolahan dan analisis dikembangkan menggunakan bahasa pemrograman R, sedangkan hasilnya disajikan melalui dashboard interaktif berbasis R Shiny.

---

## Dashboard Aplikasi

**CORAL INSIGHT Dashboard** dikembangkan menggunakan R Shiny untuk mempermudah eksplorasi, visualisasi, dan interpretasi hasil analisis bioinformatika.

**Akses aplikasi:**

[**CORAL INSIGHT Dashboard**](https://fatimahassegaf.shinyapps.io/coral-insight/)

### Fitur Dashboard

Dashboard dirancang dengan enam halaman utama:

| Halaman | Fungsi |
|---|---|
| Overview | Menampilkan gambaran umum proyek dan ringkasan hasil analisis. |
| Gene Expression | Menyajikan hasil analisis ekspresi gen menggunakan DESeq2, termasuk PCA, Volcano Plot, dan Heatmap. |
| Microbiome Diversity | Menampilkan eksplorasi diversitas alfa dan beta mikrobioma serta hasil pengujian statistik. |
| Data Explorer | Memungkinkan pengguna mengeksplorasi tabel metadata dan hasil analisis. |
| Interpretation | Menyajikan ringkasan hasil analisis dan keterbatasan interpretasi biologis. |
| Export Results | Menyediakan fitur pengunduhan tabel hasil analisis. |

Dashboard menggunakan objek hasil analisis dalam format RDS sehingga proses eksplorasi dapat dilakukan tanpa harus menjalankan ulang seluruh tahapan analisis setiap kali aplikasi dibuka.

---

## Tujuan Proyek

1. Mengimplementasikan tahapan pengolahan dan preprocessing data bioinformatika.
2. Menganalisis perubahan ekspresi gen pada organisme karang *Platygyra daedalea* berdasarkan kondisi temperatur Ambient dan Elevated.
3. Mengeksplorasi komposisi dan diversitas mikrobioma karang *Acropora hyacinthus* berdasarkan kondisi Control dan Heat Stress.
4. Menerapkan metode statistik dan visualisasi untuk mendukung eksplorasi data biologis.
5. Mengembangkan dashboard interaktif untuk menyajikan hasil analisis bioinformatika.
6. Mengidentifikasi pola perubahan biologis yang dapat menjadi bahan eksplorasi terkait respons karang terhadap tekanan lingkungan.

---

## Dataset yang Digunakan

Proyek CORAL INSIGHT menggunakan beberapa sumber data sekunder. Dataset ekspresi gen dan mikrobioma berasal dari penelitian yang berbeda sehingga dianalisis secara terpisah.

### 1. Gene Expression – GSE256269

| Informasi | Keterangan |
|---|---|
| GEO Accession | GSE256269 |
| Organisme | *Platygyra daedalea* |
| Jenis data | Gene count matrix |
| File utama | `GSE256269_gene_counts_matrix_pdae.txt` |
| Jumlah sampel | 48 sampel |
| Kondisi temperatur | Ambient dan Elevated |
| Fokus analisis | Perubahan ekspresi gen berdasarkan kondisi temperatur |
| Metode | Differential Gene Expression Analysis |
| Tools utama | DESeq2 |

Dataset GSE256269 digunakan untuk menganalisis perbedaan ekspresi gen antara kondisi temperatur **Ambient** dan **Elevated**.

Matriks awal terdiri atas 140.484 baris data ekson dan 48 kolom sampel. Data ekson yang memiliki identitas gen sama digabungkan berdasarkan identitas gen sehingga menghasilkan 25.004 identitas gen sebelum proses penyaringan ekspresi rendah.

Metadata sampel dibentuk berdasarkan informasi pada nama kolom matriks, meliputi:

- Temperature: Ambient dan Elevated.
- Symbiont: kategori simbion berdasarkan nama sampel.
- Colony: identitas koloni karang.

Analisis selanjutnya dilakukan menggunakan DESeq2 dengan penyaringan gen berbasiskan jumlah ekspresi dan desain model yang mempertimbangkan colony, symbiont, dan temperature.

**Sumber dataset:**

[NCBI GEO – GSE256269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269)

### 2. Microbiome Diversity – ncomms14213-s2.xlsx

| Informasi | Keterangan |
|---|---|
| File utama | `ncomms14213-s2.xlsx` |
| Sheet | `OTU count table` |
| Organisme | *Acropora hyacinthus* |
| Jenis data | Tabel kelimpahan OTU mikrobioma 16S |
| Jumlah sampel | 92 sampel |
| Jumlah OTU | 4.801 OTU |
| Kondisi eksperimen | Control dan Heat Stress |
| Kedalaman pembacaan minimum | 4.286 reads |
| Fokus analisis | Komposisi dan diversitas mikrobioma |
| Tools utama | vegan, readxl, ggplot2, dplyr |

Analisis diversitas mikrobioma menggunakan file supplementary `ncomms14213-s2.xlsx`, khususnya sheet **OTU count table**.

Workbook tersebut memuat informasi jumlah sekuens, klasifikasi taksonomi, dan data OTU untuk sampel karang. Script `02_diversity_analysis.R` membaca tabel tersebut, mengambil 92 sampel, serta mengekstrak 4.801 OTU untuk membentuk matriks kelimpahan mikrobioma.

Metadata yang digunakan dalam analisis meliputi:

- `Condition`: Control dan Heat Stress.
- `Destination_Pool`: kelompok kolam tujuan.
- `Origin_Pool`: kelompok kolam asal.
- `Genotype`: identitas genotipe.
- `Time`: waktu pengamatan 5h dan 20h.
- `Group_Detail`: kombinasi informasi asal, tujuan, waktu, dan perlakuan.

Distribusi kondisi dalam dataset terdiri atas 48 sampel Control dan 44 sampel Heat Stress. Pengelompokan waktu terdiri atas 50 sampel pada 5h dan 42 sampel pada 20h.

**Catatan sumber data:** file `ncomms14213-s2.xlsx` merupakan input langsung yang digunakan oleh script analisis diversitas dalam versi proyek ini. Dataset ini tidak boleh disamakan dengan GSE124256.

### 3. Data Pendukung – GSE124256

Repository juga menyimpan tabel supplementary dari GSE124256 sebagai data pendukung.

| File | Isi |
|---|---|
| `GSE124256_Genus-table_norm.csv.gz` | Tabel komposisi mikrobioma pada tingkat genus yang telah dinormalisasi. |
| `GSE124256_Order-table_norm.csv.gz` | Tabel komposisi mikrobioma pada tingkat order yang telah dinormalisasi. |

Kedua tabel memiliki 36 kolom sampel. Tabel genus memuat 48 entri taksonomi, sedangkan tabel order memuat 37 entri taksonomi.

Nilai pada tabel tersebut berada pada rentang 0–100 dan merupakan data yang telah dinormalisasi, bukan matriks raw abundance counts.

**Penting:** kedua file GSE124256 tersebut tidak digunakan secara langsung oleh `02_diversity_analysis.R`. Script tersebut menggunakan `ncomms14213-s2.xlsx` sebagai sumber matriks OTU. Oleh karena itu, GSE124256 diperlakukan sebagai data pendukung yang terpisah.

**Sumber dataset:**

[NCBI GEO – GSE124256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256)

### Catatan Konsistensi Dataset

Terdapat dua komponen analisis mikrobiologi dan ekspresi gen yang berasal dari penelitian berbeda:

1. GSE256269 digunakan untuk analisis ekspresi gen pada *Platygyra daedalea*.
2. `ncomms14213-s2.xlsx` digunakan untuk analisis diversitas mikrobioma pada *Acropora hyacinthus*.
3. GSE124256 menyediakan tabel genus dan order yang telah dinormalisasi sebagai data pendukung.

Ketiga sumber tersebut tidak boleh dianggap sebagai pengukuran berpasangan dari sampel karang yang sama.

Dengan demikian, hasil analisis ekspresi gen dan diversitas mikrobioma hanya dapat digunakan untuk memberikan perspektif eksploratif mengenai respons biologis karang terhadap kondisi lingkungan. Hasil keduanya tidak cukup untuk menyimpulkan hubungan sebab-akibat secara langsung.

---

## Alur Kerja Proyek

Secara umum, proyek CORAL INSIGHT dikembangkan melalui beberapa tahapan berikut.

1. **Data Acquisition**

   Mengumpulkan dataset sekunder dari NCBI GEO dan supplementary data penelitian, meliputi matriks gene counts, tabel OTU mikrobioma 16S, serta metadata pendukung.

2. **Data Preprocessing**

   Melakukan pemeriksaan struktur data, pengolahan matriks gene counts, penggabungan data ekson berdasarkan identitas gen, serta penyusunan metadata sampel.

3. **Gene Expression Analysis**

   Melakukan analisis perbedaan ekspresi gen menggunakan DESeq2 untuk membandingkan kondisi Ambient dan Elevated.

4. **Microbiome Diversity Analysis**

   Melakukan ekstraksi matriks OTU dan metadata dari workbook, rarefaksi, perhitungan indeks diversitas alfa, analisis beta-diversity, serta pengujian statistik.

5. **Data Visualization**

   Menghasilkan visualisasi PCA, Volcano Plot, Heatmap, grafik Shannon, grafik Simpson, dan PCoA.

6. **Dashboard Development**

   Mengintegrasikan hasil analisis yang disimpan dalam format RDS ke dalam aplikasi interaktif berbasis R Shiny.

---

## Metode Analisis

### A. Differential Gene Expression Analysis

Analisis ekspresi gen dilakukan menggunakan package **DESeq2** dari Bioconductor.

Tahapan analisis meliputi:

1. Membaca matriks gene counts dari GSE256269.
2. Mengidentifikasi identitas gen berdasarkan nama baris.
3. Menggabungkan data ekson yang memiliki identitas gen sama menggunakan fungsi `rowsum()`.
4. Menyusun metadata sampel berdasarkan informasi temperature, symbiont, dan colony.
5. Membentuk objek `DESeqDataSet`.
6. Melakukan penyaringan gen dengan kriteria jumlah ekspresi minimal 10 pada setidaknya 5 sampel.
7. Menjalankan analisis DESeq2 menggunakan desain:

   `~ colony + symbiont + temperature`

8. Melakukan perbandingan kondisi Elevated terhadap Ambient.
9. Menghasilkan nilai log2 Fold Change, p-value, dan adjusted p-value.
10. Melakukan transformasi Variance Stabilizing Transformation (VST) untuk analisis visualisasi.

Analisis DESeq2 menggunakan pendekatan distribusi binomial negatif dan pengujian Wald untuk mengidentifikasi perbedaan ekspresi gen.

Kriteria signifikansi yang digunakan adalah:

- Adjusted p-value (`padj`) < 0,05.
- log2 Fold Change > 1 untuk kategori Upregulated.
- log2 Fold Change < -1 untuk kategori Downregulated.

Hasil analisis disimpan dalam format CSV dan RDS untuk digunakan dalam eksplorasi serta dashboard.

**Ringkasan hasil berdasarkan `hasil_DESeq2.csv`:**

| Indikator | Hasil |
|---|---:|
| Jumlah gen pada tabel hasil | 20.003 |
| Gen dengan adjusted p-value < 0,05 | 5.487 |
| Gen Upregulated dengan log2FC > 1 dan padj < 0,05 | 309 |
| Gen Downregulated dengan log2FC < -1 dan padj < 0,05 | 542 |

Jumlah gen signifikan berdasarkan adjusted p-value tidak sama dengan jumlah gen yang memenuhi kriteria perubahan ekspresi lebih dari satu kali lipat. Oleh karena itu, kedua indikator tersebut dibedakan dalam interpretasi hasil.

### B. Microbiome Diversity Analysis

Analisis diversitas mikrobioma dilakukan menggunakan package **vegan** dengan bantuan package `readxl`, `dplyr`, dan `ggplot2`.

Tahapan analisis meliputi:

1. Membaca workbook `ncomms14213-s2.xlsx`.
2. Mengambil sheet `OTU count table` dengan melewati dua baris awal.
3. Mengidentifikasi baris metadata dan baris OTU secara otomatis.
4. Mengambil 92 sampel dan 4.801 OTU.
5. Menyusun metadata berdasarkan informasi perlakuan, destination pool, origin pool, genotype, time, dan group detail.
6. Mengelompokkan sampel menjadi Control dan Heat Stress.
7. Melakukan rarefaksi menggunakan fungsi `rrarefy()` dengan kedalaman minimum 4.286 reads.
8. Menghitung indeks diversitas alfa.
9. Melakukan pengujian Wilcoxon untuk membandingkan nilai diversitas antara kelompok kondisi.
10. Menghitung jarak Bray-Curtis untuk analisis beta-diversity.
11. Melakukan PERMANOVA dan Betadisper.
12. Menghasilkan ordinasi PCoA untuk memvisualisasikan perbedaan komposisi komunitas mikrobioma.

Metode yang digunakan:

| Metode | Fungsi |
|---|---|
| Rarefaction | Menyamakan kedalaman pembacaan antarsampel. |
| Shannon Index | Mengukur diversitas dengan mempertimbangkan kekayaan dan kemerataan taksa. |
| Simpson Index | Mengukur diversitas berdasarkan dominansi dan distribusi taksa. |
| Wilcoxon Test | Membandingkan indeks diversitas antara dua kelompok kondisi. |
| Bray-Curtis Dissimilarity | Mengukur perbedaan komposisi komunitas mikrobioma. |
| PCoA | Memvisualisasikan perbedaan komposisi komunitas dalam ruang ordinasi. |
| PERMANOVA | Menguji perbedaan komposisi komunitas berdasarkan faktor pengelompokan. |
| Betadisper | Mengevaluasi homogenitas dispersi multivariat antarkelompok. |

PERMANOVA dilakukan menggunakan 999 permutasi dengan mempertimbangkan faktor `Destination_Pool`, `Genotype`, `Time`, dan `Condition`.

Betadisper digunakan untuk mengevaluasi homogenitas dispersi berdasarkan kondisi perlakuan. Pemeriksaan ini penting karena perbedaan dispersi dapat memengaruhi interpretasi hasil PERMANOVA.

### C. Data Visualization

Visualisasi dibuat untuk membantu eksplorasi pola data dan hasil analisis.

Visualisasi ekspresi gen meliputi:

- PCA untuk melihat pola variasi ekspresi gen antarsampel.
- Volcano Plot untuk menampilkan hubungan log2 Fold Change dan adjusted p-value.
- Heatmap untuk menampilkan pola ekspresi 50 gen teratas berdasarkan adjusted p-value.

Visualisasi diversitas mikrobioma meliputi:

- Boxplot indeks Shannon.
- Boxplot indeks Simpson.
- PCoA berdasarkan jarak Bray-Curtis.

---

## Hasil dan Output Analisis

Hasil analisis disimpan dalam beberapa format agar dapat digunakan kembali untuk visualisasi, eksplorasi, dokumentasi, dan dashboard.

### 1. Output Gene Expression

| File | Keterangan |
|---|---|
| `hasil_DESeq2.csv` | Tabel hasil analisis differential gene expression dengan 20.003 baris hasil. |
| `deseq_results.rds` | Penyimpanan objek hasil DESeq2, matriks VST, dan metadata sampel. |
| `plot_PCA.png` | Visualisasi Principal Component Analysis berdasarkan ekspresi gen. |
| `plot_Volcano.png` | Visualisasi perubahan ekspresi gen berdasarkan log2 Fold Change dan adjusted p-value. |
| `plot_Heatmap.png` | Visualisasi pola ekspresi 50 gen teratas. |

### 2. Output Microbiome Diversity

| File | Keterangan |
|---|---|
| `diversity_results.rds` | Penyimpanan hasil analisis diversitas alfa, beta, dan pengujian statistik. |
| `plot_Alpha_Shannon.png` | Visualisasi indeks diversitas Shannon. |
| `plot_Alpha_Simpson.png` | Visualisasi indeks diversitas Simpson. |
| `plot_Beta_PCoA.png` | Visualisasi ordinasi PCoA berdasarkan jarak Bray-Curtis. |

Objek `diversity_results.rds` mencakup:

- Tabel alpha diversity.
- Hasil Wilcoxon untuk indeks Shannon dan Simpson.
- Koordinat PCoA.
- Nilai variasi eigen.
- Hasil PERMANOVA.
- Hasil Betadisper.
- Objek visualisasi hasil analisis.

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
| readxl | Membaca workbook Excel sebagai input analisis mikrobioma. |
| ggplot2 | Pembuatan visualisasi data. |
| pheatmap | Visualisasi heatmap dan clustering. |
| dplyr | Manipulasi dan pengolahan data. |
| Shiny | Pengembangan dashboard interaktif. |
| bslib | Pengaturan tampilan dan tema dashboard. |
| DT | Penyajian tabel interaktif. |

---

## Struktur Repository

Struktur file utama proyek:

```text
uas-bioinformatika-coral-insight/
│
├── CORAL_INSIGHT_DEPLOY/
│   ├── app.R
│   ├── deseq_results.rds
│   └── diversity_results.rds
│
├── GSE124256/
│   ├── GSE124256_Genus-table_norm.csv.gz
│   └── GSE124256_Order-table_norm.csv.gz
│
├── 01_preprocessing.R
├── 02_diversity_analysis.R
│
├── GSE256269_gene_counts_matrix_pdae.txt
├── ncomms14213-s2.xlsx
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

File `.RData`, `.Rhistory`, dan folder `rsconnect` merupakan file atau metadata lingkungan kerja dan deployment yang tidak diperlukan sebagai bagian dari file utama analisis.

---

## Prasyarat

Untuk menjalankan proyek ini secara lokal, diperlukan:

- R.
- RStudio.
- Koneksi internet untuk instalasi package dan pengunduhan dataset jika diperlukan.
- File input dataset yang digunakan oleh masing-masing script.
- Package R yang digunakan dalam tahapan analisis.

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
  "readxl",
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

Pastikan file berikut tersedia:

```text
GSE256269_gene_counts_matrix_pdae.txt
01_preprocessing.R
```

Jalankan script:

```r
source("01_preprocessing.R")
```

Script akan melakukan:

- Pembacaan matriks gene counts.
- Penggabungan data ekson menjadi identitas gen.
- Penyusunan metadata sampel.
- Penyaringan gen dengan ekspresi rendah.
- Analisis differential gene expression menggunakan DESeq2.
- Transformasi VST.
- Pembuatan visualisasi PCA, Volcano Plot, dan Heatmap.
- Penyimpanan hasil dalam format CSV dan RDS.

### 4. Menjalankan Analisis Diversitas Mikrobioma

Pastikan file berikut tersedia di direktori utama proyek:

```text
02_diversity_analysis.R
ncomms14213-s2.xlsx
```

Jalankan script:

```r
source("02_diversity_analysis.R")
```

Script akan membaca sheet `OTU count table`, mengambil data 92 sampel dan 4.801 OTU, melakukan rarefaksi, menghitung indeks diversitas, menjalankan pengujian statistik, serta menghasilkan visualisasi dan objek RDS.

Pastikan workbook supplementary tersedia sebelum menjalankan script karena file tersebut merupakan input langsung analisis mikrobioma.

### 5. Menjalankan Dashboard Secara Lokal

Buka folder:

```text
CORAL_INSIGHT_DEPLOY/
```

Pastikan file berikut tersedia dalam folder yang sama:

```text
app.R
deseq_results.rds
diversity_results.rds
```

Buka folder tersebut melalui RStudio, kemudian jalankan:

```r
shiny::runApp()
```

Dashboard akan berjalan melalui browser lokal setelah struktur aplikasi dan objek RDS yang digunakan telah sesuai.

---

## Deployment Dashboard

Aplikasi CORAL INSIGHT dipublikasikan menggunakan layanan shinyapps.io.

**URL aplikasi:**

https://fatimahassegaf.shinyapps.io/coral-insight/

Dashboard dirancang untuk menyajikan hasil analisis yang telah disimpan dalam format RDS. Dengan demikian, pengguna dapat mengeksplorasi hasil analisis melalui antarmuka interaktif tanpa harus menjalankan ulang seluruh proses analisis setiap kali membuka aplikasi.

---

## Keterbatasan Analisis

Beberapa hal perlu diperhatikan dalam penggunaan dan interpretasi hasil proyek ini:

1. Dataset GSE256269 dan dataset mikrobioma `ncomms14213-s2.xlsx` berasal dari penelitian yang berbeda serta menggunakan organisme yang berbeda. Hasil keduanya tidak dapat diperlakukan sebagai pengukuran berpasangan.

2. GSE124256 merupakan sumber data pendukung yang disimpan dalam bentuk tabel genus dan order yang telah dinormalisasi. Tabel tersebut bukan input langsung untuk script `02_diversity_analysis.R`.

3. Analisis diversitas mikrobioma menggunakan workbook `ncomms14213-s2.xlsx` sebagai sumber matriks OTU. Kesesuaian metadata dan pengelompokan sampel perlu dipertimbangkan sebelum menarik kesimpulan biologis.

4. Pengelompokan kondisi Control dan Heat Stress dalam script dilakukan berdasarkan nilai kolom `treatment` pada metadata workbook. Validasi metadata tetap diperlukan untuk memastikan interpretasi kelompok sesuai dengan rancangan eksperimen sumber.

5. Analisis diversitas alfa dan beta memiliki tujuan pengukuran yang berbeda. Shannon dan Simpson menggambarkan diversitas dalam sampel, sedangkan Bray-Curtis dan PCoA digunakan untuk mengeksplorasi perbedaan komposisi komunitas antarsampel.

6. Interpretasi PERMANOVA perlu mempertimbangkan hasil Betadisper karena perbedaan dispersi antarkelompok dapat memengaruhi interpretasi perbedaan komposisi komunitas.

7. Hasil analisis ekspresi gen dan diversitas mikrobioma menunjukkan dua aspek biologis yang berbeda. Keduanya dapat memberikan perspektif eksploratif mengenai respons karang terhadap tekanan lingkungan, tetapi tidak cukup untuk menyimpulkan hubungan sebab-akibat secara langsung.

8. File `app.R` harus menggunakan nama dan struktur kolom yang sesuai dengan objek `deseq_results.rds` dan `diversity_results.rds`. Ketidaksesuaian nama kolom antara aplikasi dan hasil analisis dapat menyebabkan proses validasi data atau dashboard gagal dijalankan.

---

## Referensi dan Sumber Data

**Dataset:**

- NCBI GEO – [GSE256269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269)
- NCBI GEO – [GSE124256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256)
- Supplementary Data – `ncomms14213-s2.xlsx`

**Dokumentasi package:**

- [DESeq2 – Bioconductor](https://bioconductor.org/packages/DESeq2/)
- [vegan – R Package](https://cran.r-project.org/package=vegan)
- [readxl – R Package](https://cran.r-project.org/package=readxl)
- [ggplot2 – R Package](https://ggplot2.tidyverse.org/)
- [Shiny – Posit](https://shiny.posit.co/)

---

## Lisensi

Proyek ini menggunakan lisensi **MIT License** untuk materi kode orisinal yang tercakup dalam lisensi tersebut.

Penggunaan dataset eksternal tetap mengikuti ketentuan, lisensi, dan atribusi dari sumber data masing-masing.

Lihat file [LICENSE](LICENSE) untuk informasi lebih lanjut.

---

**CORAL INSIGHT – Coral Bleaching & Climate Stress Response**

*Bioinformatics Final Project*  
*Data Processing | Gene Expression | Microbiome Diversity | Interactive Dashboard*
