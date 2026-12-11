CORAL INSIGHT

Coral Bleaching \& Climate Stress Response



CORAL INSIGHT merupakan proyek UAS Bioinformatika yang berfokus pada analisis data biologis untuk mempelajari respons karang terhadap tekanan lingkungan dan fenomena pemutihan karang (\*coral bleaching\*).



Proyek ini menggabungkan analisis ekspresi gen dan analisis diversitas mikrobioma sebagai dua pendekatan bioinformatika yang dikerjakan menggunakan bahasa pemrograman R. Hasil analisis disajikan melalui dashboard interaktif berbasis Shiny.



Tujuan Proyek



1\. Melakukan pengolahan dan preprocessing data bioinformatika.

2\. Menganalisis perubahan ekspresi gen pada kondisi temperatur yang berbeda.

3\. Mengeksplorasi diversitas mikrobioma pada sampel karang.

4\. Menyajikan hasil analisis dalam bentuk visualisasi dan dashboard interaktif.



Dataset



Proyek menggunakan dua sumber data utama:



1\. Gene Expression



\- Dataset: GSE256269

\- Organisme: \*Platygyra daedalea\*

\- Data: Matriks gene counts.

\- Analisis: Differential gene expression menggunakan DESeq2.



2\. Microbiome Diversity



\- Dataset: GSE124256

\- Organisme: \*Acropora palmata\*

\- Data pendukung: Tabel genus dan order serta metadata sampel.

\- Analisis: Eksplorasi diversitas mikrobioma.



Catatan: Kedua dataset berasal dari sumber penelitian yang berbeda. Hasil analisis ekspresi gen dan mikrobioma tidak merepresentasikan pengukuran berpasangan pada sampel karang yang sama.



Tabel supplementary GSE124256 yang digunakan merupakan data yang telah melalui normalisasi persentil, bukan raw abundance counts. Interpretasi hasil diversitas perlu mempertimbangkan karakteristik data tersebut.



Tahapan Proyek



1\. Akuisisi data dari sumber publik.

2\. Preprocessing dan pemeriksaan data.

3\. Analisis ekspresi gen.

4\. Analisis diversitas mikrobioma.

5\. Visualisasi hasil analisis.

6\. Pengembangan dashboard interaktif.



CORAL INSIGHT Dashboard



Dashboard dikembangkan menggunakan R Shiny untuk menyajikan hasil analisis secara interaktif.



Fitur dashboard meliputi:



\- Overview

\- Gene Expression

\- Microbiome Diversity

\- Data Explorer

\- Interpretation

\- Export Results



Teknologi yang Digunakan



\- R

\- RStudio

\- Bioconductor

\- DESeq2

\- Shiny

\- ggplot2

\- pheatmap

\- DT



Struktur Repository



Struktur folder dan file proyek akan didokumentasikan sesuai tahapan pengerjaan, meliputi script analisis, dataset pendukung, hasil analisis, serta aplikasi CORAL INSIGHT.



Menjalankan Dashboard



Pastikan R dan paket-paket yang dibutuhkan telah terpasang.



Buka folder `CORAL\_INSIGHT\_DEPLOY` melalui RStudio, kemudian jalankan aplikasi dengan:



```r

shiny::runApp()

```



Sumber Data



\- GEO GSE256269: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256269

\- GEO GSE124256: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124256



Catatan



Repository ini disusun sebagai dokumentasi proyek UAS Bioinformatika. Hasil analisis dan interpretasinya perlu dibaca dengan mempertimbangkan karakteristik, sumber, serta keterbatasan masing-masing dataset.

deployapp = https://fatimahassegaf.shinyapps.io/coral-insight/ 
