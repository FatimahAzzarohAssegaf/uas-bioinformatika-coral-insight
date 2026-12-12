if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
library(readxl)
library(vegan)
library(ggplot2)
library(dplyr)

# ==============================================================================
# 1. BACA MATRIKS OTU 16S & METADATA SAMPEL DARI ncomms14213-s2.xlsx
# ==============================================================================
file_excel <- "ncomms14213-s2.xlsx"

# Mulai baca dari baris ke-3 (skip = 2) tepat di baris SAMPLE ID
raw_sheet <- read_excel(file_excel, sheet = "OTU count table", skip = 2, col_names = FALSE)

# Ambil nama baris dari kolom 1 & bersihkan spasi
row_labels <- trimws(as.character(raw_sheet[[1]]))

# Cari posisi baris penting secara otomatis berdasarkan labelnya
idx_sample <- which(row_labels == "SAMPLE ID")[1]
idx_otu_start <- which(grepl("^Otu", row_labels))[1]
idx_otu_end <- max(which(grepl("^Otu", row_labels)))

# 92 sampel berada di kolom 2 sampai 93
sample_ids <- trimws(as.character(unlist(raw_sheet[idx_sample, 2:93])))

# Ekstrak baris metadata di antara SAMPLE ID dan baris OTU pertama
meta_rows <- (idx_sample + 1):(idx_otu_start - 1)
meta_raw <- as.data.frame(t(raw_sheet[meta_rows, 2:93]), stringsAsFactors = FALSE)
colnames(meta_raw) <- row_labels[meta_rows]
rownames(meta_raw) <- sample_ids

metadata <- data.frame(
  SampleID         = sample_ids,
  Condition        = factor(ifelse(trimws(meta_raw[["treatment"]]) == "control", "Control", "Heat_Stress"),
                            levels = c("Control", "Heat_Stress")),
  Destination_Pool = factor(trimws(meta_raw[["destination pool"]])),
  Origin_Pool      = factor(trimws(meta_raw[["origin pool"]])),
  Genotype         = factor(trimws(meta_raw[["genotype"]])),
  Time             = factor(trimws(meta_raw[["time"]])),
  Group_Detail     = factor(trimws(meta_raw[["orig-dest-time-treatment"]]))
)

# Ekstrak matriks cacah 4.801 OTU
otu_ids <- row_labels[idx_otu_start:idx_otu_end]
otu_mat <- apply(raw_sheet[idx_otu_start:idx_otu_end, 2:93], 2, as.numeric)
rownames(otu_mat) <- otu_ids
colnames(otu_mat) <- sample_ids

# Transposisi menjadi 92 sampel (baris) x 4.801 OTU (kolom)
otu_t <- t(otu_mat)
otu_t <- otu_t[rowSums(otu_t) > 0, colSums(otu_t) > 0]
metadata <- metadata[match(rownames(otu_t), metadata$SampleID), ]

cat("=== DISTRIBUSI SAMPEL MIKROBIOMA 16S (ZIEGLER ET AL. 2017) ===\n")
print(table(metadata$Condition))
print(table(metadata$Destination_Pool, metadata$Condition))
cat("Jumlah OTU aktif:", ncol(otu_t), "| Kedalaman sekuens minimum:", min(rowSums(otu_t)), "\n")

# ==============================================================================
# 2. RAREFAKSI & ANALISIS ALPHA-DIVERSITY (SHANNON, SIMPSON & UJI WILCOXON)
# ==============================================================================
set.seed(123)
min_depth <- min(rowSums(otu_t))
otu_rarefied <- rrarefy(otu_t, sample = min_depth)

alpha_df <- metadata %>%
  mutate(
    Shannon = diversity(otu_rarefied, index = "shannon"),
    Simpson = diversity(otu_rarefied, index = "simpson")
  )

wilcox_shannon <- wilcox.test(Shannon ~ Condition, data = alpha_df)
wilcox_simpson <- wilcox.test(Simpson ~ Condition, data = alpha_df)

plot_alpha_shannon <- ggplot(alpha_df, aes(x = Condition, y = Shannon, fill = Condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(aes(shape = Destination_Pool), width = 0.15, size = 2.5) +
  scale_fill_manual(values = c("Control" = "#00BFC4", "Heat_Stress" = "#F8766D")) +
  labs(
    title = "Alpha-Diversity Mikrobioma 16S Acropora hyacinthus (Indeks Shannon)",
    subtitle = paste0("Wilcoxon p-value = ", format.pval(wilcox_shannon$p.value, digits = 4),
                      " | Rarefied depth = ", min_depth, " reads"),
    x = "Perlakuan Eksperimen", y = "Indeks Shannon"
  ) +
  theme_minimal()

plot_alpha_simpson <- ggplot(alpha_df, aes(x = Condition, y = Simpson, fill = Condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(aes(shape = Destination_Pool), width = 0.15, size = 2.5) +
  scale_fill_manual(values = c("Control" = "#00BFC4", "Heat_Stress" = "#F8766D")) +
  labs(
    title = "Alpha-Diversity Mikrobioma 16S Acropora hyacinthus (Indeks Simpson)",
    subtitle = paste0("Wilcoxon p-value = ", format.pval(wilcox_simpson$p.value, digits = 4),
                      " | Rarefied depth = ", min_depth, " reads"),
    x = "Perlakuan Eksperimen", y = "Indeks Simpson"
  ) +
  theme_minimal()

# ==============================================================================
# 3. ANALISIS BETA-DIVERSITY (PCOA BRAY-CURTIS, PERMANOVA & BETADISPER)
# ==============================================================================
bray_dist <- vegdist(otu_rarefied, method = "bray")

# PERMANOVA multivariat: mengontrol efek habitat kolam (Destination_Pool), genotipe, & waktu
set.seed(123)
permanova_res <- adonis2(bray_dist ~ Destination_Pool + Genotype + Time + Condition,
                         data = metadata, permutations = 999, by = "margin")

# Uji homogenitas dispersi multivariat (betadisper)
betadisp_res <- betadisper(bray_dist, metadata$Condition)
permutest_disp <- permutest(betadisp_res, permutations = 999)

# Ordinasi PCoA
pcoa_res <- cmdscale(bray_dist, k = 2, eig = TRUE)
eig_var <- round(100 * pcoa_res$eig / sum(pcoa_res$eig), 2)

pcoa_df <- cbind(metadata, PCoA1 = pcoa_res$points[, 1], PCoA2 = pcoa_res$points[, 2])

cond_r2 <- round(permanova_res["Condition", "R2"] * 100, 2)
cond_p  <- permanova_res["Condition", "Pr(>F)"]

plot_pcoa <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = Condition, shape = Destination_Pool)) +
  geom_point(size = 3.2) +
  stat_ellipse(aes(group = Condition), level = 0.95) +
  scale_color_manual(values = c("Control" = "#00BFC4", "Heat_Stress" = "#F8766D")) +
  labs(
    title = "Ordinasi PCoA Komunitas Mikrobioma 16S (Bray-Curtis)",
    subtitle = paste0("PERMANOVA (Condition): R2 = ", cond_r2, "%, p = ", cond_p,
                      " | Betadisper p = ", round(permutest_disp$tab[1, "Pr(>F)"], 3)),
    x = paste0("PCoA 1 (", eig_var[1], "%)"),
    y = paste0("PCoA 2 (", eig_var[2], "%)")
  ) +
  theme_minimal()

# ==============================================================================
# 4. SIMPAN GRAFIK (.PNG) & OBJEK TERPROSES (.RDS) UNTUK R SHINY (ANGGOTA 3)
# ==============================================================================
ggsave("plot_Alpha_Shannon.png", plot = plot_alpha_shannon, width = 6.5, height = 5, dpi = 300)
ggsave("plot_Alpha_Simpson.png", plot = plot_alpha_simpson, width = 6.5, height = 5, dpi = 300)
ggsave("plot_Beta_PCoA.png", plot = plot_pcoa, width = 7.5, height = 5.5, dpi = 300)

diversity_output <- list(
  alpha_table        = alpha_df,
  wilcox_shannon     = wilcox_shannon,
  wilcox_simpson     = wilcox_simpson,
  pcoa_coords        = pcoa_df,
  eig_var            = eig_var,
  permanova          = permanova_res,
  betadisper         = permutest_disp,
  plot_alpha_shannon = plot_alpha_shannon,
  plot_alpha_simpson = plot_alpha_simpson,
  plot_pcoa          = plot_pcoa
)

saveRDS(diversity_output, file = "diversity_results.rds")

# ==============================================================================
# 5. CETAK RINGKASAN STATISTIK KE CONSOLE UNTUK LAPORAN WORD
# ==============================================================================
cat("\n=== RANGKUMAN ALPHA-DIVERSITY ===\n")
print(alpha_df %>% group_by(Condition) %>% summarise(
  N = n(),
  Mean_Shannon = round(mean(Shannon), 4), Median_Shannon = round(median(Shannon), 4),
  Mean_Simpson = round(mean(Simpson), 4), Median_Simpson = round(median(Simpson), 4)
))
print(wilcox_shannon)
print(wilcox_simpson)

cat("\n=== HASIL PERMANOVA MULTIVARIAT ===\n")
print(permanova_res)

cat("\n=== HASIL BETADISPER ===\n")
print(permutest_disp)