\# CORAL INSIGHT

\### Coral Bleaching \& Climate Stress Response



CORAL INSIGHT merupakan proyek UAS Bioinformatika yang berfokus pada analisis data biologis untuk mempelajari respons karang terhadap tekanan lingkungan dan fenomena pemutihan karang (\*coral bleaching\*).



Proyek ini menggabungkan analisis ekspresi gen dan analisis diversitas mikrobioma sebagai dua pendekatan bioinformatika yang dikerjakan menggunakan bahasa pemrograman R. Hasil analisis disajikan melalui dashboard interaktif berbasis Shiny.



\## Dashboard



\*\*CORAL INSIGHT Dashboard\*\* telah dikembangkan menggunakan R Shiny untuk menyajikan hasil analisis secara interaktif.



🔗 \*\*\[Buka CORAL INSIGHT Dashboard](https://fatimahassegaf.shinyapps.io/coral-insight/)\*\*



Fitur dashboard meliputi:

\- Overview

\- Gene Expression

\- Microbiome Diversity

\- Data Explorer

\- Interpretation

\- Export Results



\## Tujuan Proyek



1\. Melakukan pengolahan dan preprocessing data bioinformatika.

2\. Menganalisis perubahan ekspresi gen pada kondisi temperatur yang berbeda.

3\. Mengeksplorasi diversitas mikrobioma pada sampel karang.

4\. Menyajikan hasil analisis dalam bentuk visualisasi dan dashboard interaktif.



\## Dataset



Proyek menggunakan dua sumber data utama.



\### 1. Gene Expression



\- \*\*Dataset:\*\* GSE256269

\- \*\*Organisme:\*\* \*Platygyra daedalea\*

\- \*\*Data:\*\* Matriks gene counts.

\- \*\*Analisis:\*\* Differential gene expression menggunakan DESeq2.



\### 2. Microbiome Diversity



\- \*\*Dataset:\*\* GSE124256

\- \*\*Organisme:\*\* \*Acropora palmata\*

\- \*\*Data pendukung:\*\* Tabel genus dan order serta metadata sampel.

\- \*\*Analisis:\*\* Eksplorasi diversitas mikrobioma.



> \*\*Catatan metodologis:\*\* Kedua dataset berasal dari sumber penelitian yang berbeda. Hasil analisis ekspresi gen dan mikrobioma tidak merepresentasikan pengukuran berpasangan pada sampel karang yang sama.

>

> Tabel supplementary GSE124256 yang digunakan merupakan data yang telah melalui normalisasi persentil, bukan raw abundance counts. Oleh karena itu, interpretasi hasil diversitas perlu mempertimbangkan karakteristik dan keterbatasan data tersebut.



\## Tahapan Proyek



1\. Akuisisi data dari sumber publik.

2\. Preprocessing dan pemeriksaan data.

3\. Analisis ekspresi gen.

4\. Analisis diversitas mikrobioma.

5\. Visualisasi hasil analisis.

6\. Pengembangan dashboard interaktif.



\## Teknologi yang Digunakan



\- \*\*Bahasa pemrograman:\*\* R

\- \*\*Integrated Development Environment:\*\* RStudio

\- \*\*Analisis bioinformatika:\*\* Bioconductor, DESeq2

\- \*\*Visualisasi:\*\* ggplot2, pheatmap

\- \*\*Dashboard interaktif:\*\* Shiny

\- \*\*Penyajian tabel:\*\* DT



\## Struktur Repository



Repository ini berisi:

\- Script preprocessing dan analisis.

\- Dataset dan metadata pendukung.

\- Hasil analisis dalam format RDS dan CSV.

\- Grafik hasil analisis.

\- Aplikasi dashboard CORAL INSIGHT.



\## Menjalankan Dashboard Secara Lokal



Pastikan R dan seluruh paket yang dibutuhkan telah terpasang.



1\. Clone repository ini.

2\. Buka folder `CORAL\_INSIGHT\_DEPLOY` melalui RStudio.

3\. Pastikan file `APP.R`, `deseq\_results.rds`, dan `diversity\_results.rds` tersedia dalam folder yang sama.

4\. Jalankan perintah berikut:



```r

shiny::runApp()

```



\## Sumber Data



\- \[NCBI GEO – GSE256269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269)

\- \[NCBI GEO – GSE124256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256)



\## Catatan



Repository ini disusun sebagai dokumentasi proyek UAS Bioinformatika. Hasil analisis dan interpretasinya perlu dibaca dengan mempertimbangkan karakteristik, sumber, serta keterbatasan masing-masing dataset.

deployapp = https://fatimahassegaf.shinyapps.io/coral-insight/ 
