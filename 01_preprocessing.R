counts <- read.delim("GSE256269_gene_counts_matrix_pdae.txt", row.names = 1)

dim(counts)
head(counts[, 1:5])
colnames(counts)

# ============================================================
# 01_preprocessing.R — Kelompok 6: Cekaman Panas Karang
# Dataset: GSE256269 (Platygyra daedalea, counts inang)
# ============================================================
library(DESeq2)
library(ggplot2)
library(pheatmap)

# ---- 1. Baca data & jumlahkan ekson menjadi gen ----
counts_exon <- read.delim("GSE256269_gene_counts_matrix_pdae.txt", row.names = 1)
gene_id <- sub("\\.exon\\d+$", "", rownames(counts_exon))
counts  <- rowsum(as.matrix(counts_exon), group = gene_id)
cat("Jumlah gen:", nrow(counts), "\n")

# ---- 2. Metadata sampel dari nama kolom ----
parts <- do.call(rbind, strsplit(colnames(counts), "_"))
coldata <- data.frame(
  row.names   = colnames(counts),
  temperature = factor(ifelse(parts[,1] == "Amb", "Ambient", "Elevated"),
                       levels = c("Ambient", "Elevated")),
  symbiont    = factor(parts[,2]),
  colony      = factor(parts[,3])
)
print(table(coldata$temperature, coldata$symbiont))

# ---- 3. DESeq2 ----
dds <- DESeqDataSetFromMatrix(counts, coldata,
                              design = ~ colony + symbiont + temperature)
dds <- dds[rowSums(counts(dds) >= 10) >= 5, ]   # buang gen ekspresi rendah
dds <- DESeq(dds)                                # Binomial Negatif + uji Wald
res <- results(dds, contrast = c("temperature", "Elevated", "Ambient"),
               alpha = 0.05)                     # padj = FDR
summary(res)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]
write.csv(res_df, "hasil_DESeq2.csv", row.names = FALSE)

vsd <- vst(dds, blind = FALSE)

# ---- 4. Plot PCA ----
pca_data <- plotPCA(vsd, intgroup = c("temperature", "symbiont"), returnData = TRUE)
pv <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = temperature, shape = symbiont)) +
  geom_point(size = 3) +
  labs(x = paste0("PC1: ", pv[1], "% variansi"),
       y = paste0("PC2: ", pv[2], "% variansi"),
       title = "PCA — Platygyra daedalea (Ambient vs Elevated)") +
  theme_bw()
ggsave("plot_PCA.png", p_pca, width = 7, height = 5, dpi = 300)

# ---- 5. Volcano Plot ----
lfc_cut <- 1; padj_cut <- 0.05
v <- res_df[!is.na(res_df$padj), ]
v$status <- "Tidak signifikan"
v$status[v$padj < padj_cut & v$log2FoldChange >  lfc_cut] <- "Naik (Up)"
v$status[v$padj < padj_cut & v$log2FoldChange < -lfc_cut] <- "Turun (Down)"
p_vol <- ggplot(v, aes(log2FoldChange, -log10(padj), color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Naik (Up)" = "firebrick",
                                "Turun (Down)" = "steelblue",
                                "Tidak signifikan" = "grey70")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  labs(title = "Volcano Plot — Elevated vs Ambient",
       x = "log2 Fold Change", y = "-log10(padj)") +
  theme_bw()
ggsave("plot_Volcano.png", p_vol, width = 7, height = 5, dpi = 300)
print(table(v$status))

# ---- 6. Clustered Heatmap (50 gen teratas) ----
top50 <- head(res_df$gene[!is.na(res_df$padj)], 50)
mat <- assay(vsd)[top50, ]
mat <- mat - rowMeans(mat)
ann <- coldata[, c("temperature", "symbiont")]
pheatmap(mat, annotation_col = ann, show_colnames = FALSE,
         main = "50 Gen DE Teratas (Elevated vs Ambient)",
         filename = "plot_Heatmap.png", width = 9, height = 10)

# ---- 7. Simpan untuk Shiny (Anggota 3) ----
saveRDS(list(res = res_df, vsd = assay(vsd), coldata = coldata),
        "deseq_results.rds")
cat("Selesai! Cek file PNG, CSV, dan RDS di folder proyek.\n")

