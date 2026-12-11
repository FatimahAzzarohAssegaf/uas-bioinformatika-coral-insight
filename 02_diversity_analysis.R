library(vegan)
library(ggplot2)
library(dplyr)

library(vegan)
library(ggplot2)
library(dplyr)

# ==============================================================================
# 1. UNDUH OTOMATIS MATRIKS MIKROBIOMA 16S KARANG (GSE151535) DARI FTP NCBI GEO
# ==============================================================================
options(timeout = 300)

file_gz <- "GSE151535_OTU_table.txt.gz"
url_ftp <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151535/suppl/GSE151535_OTU_table.txt.gz"

if (!file.exists(file_gz)) {
  download.file(url_ftp, destfile = file_gz, mode = "wb")
}

# Baca tabel OTU langsung dari file .gz
otu_raw <- read.delim(file_gz, row.names = 1, check.names = FALSE)

# Ambil HANYA kolom numerik (membuang kolom teks taksonomi jika ada)
otu_numeric <- otu_raw[, sapply(otu_raw, is.numeric)]

# Pastikan baris = sampel, kolom = taksa/OTU
if (nrow(otu_numeric) > ncol(otu_numeric)) {
  otu_t <- t(otu_numeric)
} else {
  otu_t <- as.matrix(otu_numeric)
}

# Bersihkan sampel atau taksa yang totalnya 0
otu_t <- otu_t[rowSums(otu_t) > 0, colSums(otu_t) > 0]

# Cetak nama-nama sampel di Console untuk pengecekan label kelompok
sample_names <- rownames(otu_t)
print(sample_names)

# ==============================================================================
# 2. SUSUN METADATA PERLAKUAN (CONTROL VS HEAT_STRESS)
# ==============================================================================
# Deteksi otomatis kata kunci suhu normal vs cekaman panas pada nama sampel
condition_vec <- ifelse(grepl("ctrl|control|amb|27|28|baseline|t0", sample_names, ignore.case = TRUE), 
                        "Control", "Heat_Stress")

metadata <- data.frame(
  SampleID  = sample_names,
  Condition = factor(condition_vec, levels = c("Control", "Heat_Stress"))
)

print(table(metadata$Condition))

# ==============================================================================
# 3. ANALISIS ALPHA-DIVERSITY (RAREFACTION, SHANNON, SIMPSON & UJI WILCOXON)
# ==============================================================================
set.seed(123)
min_depth <- min(rowSums(otu_t))
otu_rarefied <- rrarefy(otu_t, sample = min_depth)

alpha_df <- metadata %>%
  mutate(
    Read_Depth = rowSums(otu_t),
    Shannon = diversity(otu_rarefied, index = "shannon"),
    Simpson = diversity(otu_rarefied, index = "simpson")
  )

wilcox_shannon <- wilcox.test(Shannon ~ Condition, data = alpha_df)
wilcox_simpson <- wilcox.test(Simpson ~ Condition, data = alpha_df)

plot_alpha_shannon <- ggplot(alpha_df, aes(x = Condition, y = Shannon, fill = Condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2.5) +
  labs(
    title = "Alpha-Diversity Mikrobioma Karang (Indeks Shannon)",
    subtitle = paste0("Rarefied: ", format(min_depth, big.mark = ","), 
                      " reads | Wilcoxon p = ", format.pval(wilcox_shannon$p.value, digits = 4)),
    x = "Perlakuan Suhu", y = "Indeks Shannon"
  ) +
  theme_minimal() + theme(legend.position = "none")

plot_alpha_simpson <- ggplot(alpha_df, aes(x = Condition, y = Simpson, fill = Condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2.5) +
  labs(
    title = "Alpha-Diversity Mikrobioma Karang (Indeks Simpson)",
    subtitle = paste0("Rarefied: ", format(min_depth, big.mark = ","), 
                      " reads | Wilcoxon p = ", format.pval(wilcox_simpson$p.value, digits = 4)),
    x = "Perlakuan Suhu", y = "Indeks Simpson"
  ) +
  theme_minimal() + theme(legend.position = "none")

# ==============================================================================
# 4. ANALISIS BETA-DIVERSITY (PCOA BRAY-CURTIS, PERMANOVA & BETADISPER)
# ==============================================================================
rel_abund <- decostand(otu_t, method = "total")
bray_dist <- vegdist(rel_abund, method = "bray")

set.seed(123)
permanova_res <- adonis2(bray_dist ~ Condition, data = metadata, permutations = 999)

betadisp_res <- betadisper(bray_dist, metadata$Condition)
permutest_disp <- permutest(betadisp_res, permutations = 999)

pcoa_res <- cmdscale(bray_dist, k = 2, eig = TRUE)
eig_var <- round(100 * pcoa_res$eig / sum(pcoa_res$eig), 2)

pcoa_df <- data.frame(
  SampleID  = metadata$SampleID,
  Condition = metadata$Condition,
  PCoA1     = pcoa_res$points[, 1],
  PCoA2     = pcoa_res$points[, 2]
)

plot_pcoa <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = Condition)) +
  geom_point(size = 3.5) +
  stat_ellipse(level = 0.95) +
  labs(
    title = "Ordinasi PCoA Mikrobioma Karang (Bray-Curtis)",
    subtitle = paste0("PERMANOVA R2 = ", round(permanova_res$R2[1] * 100, 2), 
                      "%, p = ", permanova_res$`Pr(>F)`[1],
                      " | Betadisper p = ", round(permutest_disp$tab[1, "Pr(>F)"], 3)),
    x = paste0("PCoA 1 (", eig_var[1], "%)"),
    y = paste0("PCoA 2 (", eig_var[2], "%)")
  ) +
  theme_minimal()

# ==============================================================================
# 5. SIMPAN GRAFIK (.PNG) & OBJEK TERPROSES (.RDS) UNTUK R SHINY
# ==============================================================================
ggsave("plot_Alpha_Shannon.png", plot = plot_alpha_shannon, width = 6, height = 5, dpi = 300)
ggsave("plot_Alpha_Simpson.png", plot = plot_alpha_simpson, width = 6, height = 5, dpi = 300)
ggsave("plot_Beta_PCoA.png", plot = plot_pcoa, width = 7, height = 5, dpi = 300)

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
# 6. CETAK HASIL KE CONSOLE UNTUK PEMBARUAN DOKUMEN LAPORAN
# ==============================================================================
cat("\n=== RANGKUMAN ALPHA-DIVERSITY ===\n")
print(alpha_df %>% group_by(Condition) %>% summarise(
  Mean_Shannon = mean(Shannon), Median_Shannon = median(Shannon),
  Mean_Simpson = mean(Simpson), Median_Simpson = median(Simpson)
))
print(wilcox_shannon)
print(wilcox_simpson)

cat("\n=== HASIL PERMANOVA ===\n")
print(permanova_res)

cat("\n=== HASIL BETADISPER ===\n")
print(permutest_disp)