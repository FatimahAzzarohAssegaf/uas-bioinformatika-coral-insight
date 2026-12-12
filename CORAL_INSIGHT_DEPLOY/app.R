
# ============================================================
# CORAL INSIGHT
# Coral Bleaching & Climate Stress Response
# Kelompok Bioinformatika
#
# Sumber analisis:
# 01_preprocessing.R
# 02_diversity_analysis.R
#
# Output yang dibaca:
# deseq_results.rds
# diversity_results.rds
# ============================================================


# ============================================================
# 1. PACKAGE
# ============================================================

library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(pheatmap)


# ============================================================
# 2. MEMBACA FILE HASIL ANALISIS
# ============================================================

# Folder "." berarti folder tempat app.R berada.
# Untuk deployment, kedua file RDS harus berada satu folder
# dengan app.R.

folder_data <- "."

file_deseq <- file.path(folder_data, "deseq_results.rds")
file_diversity <- file.path(folder_data, "diversity_results.rds")

if (!file.exists(file_deseq)) {
  stop(
    paste0(
      "File deseq_results.rds tidak ditemukan. ",
      "Pastikan file berada di folder yang sama dengan app.R. ",
      "Lokasi kerja: ", normalizePath(folder_data)
    )
  )
}

if (!file.exists(file_diversity)) {
  stop(
    paste0(
      "File diversity_results.rds tidak ditemukan. ",
      "Pastikan file berada di folder yang sama dengan app.R. ",
      "Lokasi kerja: ", normalizePath(folder_data)
    )
  )
}

hasil_deseq <- readRDS(file_deseq)
hasil_diversity <- readRDS(file_diversity)


# ============================================================
# 3. VALIDASI STRUKTUR HASIL DESEQ2
# ============================================================

komponen_deseq <- c("res", "vsd", "coldata")

if (!all(komponen_deseq %in% names(hasil_deseq))) {
  stop(
    paste(
      "Struktur deseq_results.rds tidak sesuai.",
      "Komponen wajib:",
      paste(komponen_deseq, collapse = ", ")
    )
  )
}

data_gen <- as.data.frame(hasil_deseq$res)

if (!"gene" %in% names(data_gen)) {
  data_gen$gene <- rownames(data_gen)
}

kolom_gen <- c(
  "gene",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)

if (!all(kolom_gen %in% names(data_gen))) {
  stop(
    paste(
      "Kolom hasil DESeq2 tidak lengkap:",
      paste(kolom_gen, collapse = ", ")
    )
  )
}

# Mengambil matriks VST.
# Script 01 menyimpan assay(vsd), yaitu matriks biasa.

data_vsd <- as.matrix(hasil_deseq$vsd)

data_coldata <- as.data.frame(hasil_deseq$coldata)

if (is.null(rownames(data_vsd)) ||
    is.null(colnames(data_vsd))) {
  stop("Matriks VST harus memiliki nama gen dan nama sampel.")
}

kolom_metadata_gen <- c(
  "temperature",
  "symbiont",
  "colony"
)

if (!all(kolom_metadata_gen %in% names(data_coldata))) {
  stop(
    paste(
      "Metadata ekspresi gen tidak lengkap.",
      "Kolom wajib:",
      paste(kolom_metadata_gen, collapse = ", ")
    )
  )
}

# Menyamakan urutan metadata dengan kolom matriks VST.

if (!is.null(rownames(data_coldata)) &&
    all(colnames(data_vsd) %in% rownames(data_coldata))) {
  
  data_coldata <- data_coldata[
    colnames(data_vsd),
    ,
    drop = FALSE
  ]
  
} else if (nrow(data_coldata) == ncol(data_vsd)) {
  
  rownames(data_coldata) <- colnames(data_vsd)
  
} else {
  
  stop(
    "Jumlah sampel pada coldata tidak cocok dengan matriks VST."
  )
}

# Mengubah metadata menjadi faktor.

data_coldata$temperature <- factor(
  data_coldata$temperature,
  levels = c("Ambient", "Elevated")
)

data_coldata$symbiont <- factor(data_coldata$symbiont)
data_coldata$colony <- factor(data_coldata$colony)


# ============================================================
# 4. VALIDASI STRUKTUR HASIL MICROBIOME
# ============================================================

komponen_diversity <- c(
  "alpha_table",
  "wilcox_shannon",
  "wilcox_simpson",
  "pcoa_coords",
  "permanova",
  "betadisper"
)

if (!all(komponen_diversity %in% names(hasil_diversity))) {
  stop(
    paste(
      "Komponen diversity_results.rds tidak lengkap:",
      paste(komponen_diversity, collapse = ", ")
    )
  )
}

data_alpha <- as.data.frame(
  hasil_diversity$alpha_table
)

data_pcoa <- as.data.frame(
  hasil_diversity$pcoa_coords
)

kolom_alpha <- c(
  "SampleID",
  "Condition",
  "Destination_Pool",
  "Origin_Pool",
  "Genotype",
  "Time",
  "Group_Detail",
  "Shannon",
  "Simpson"
)

if (!all(kolom_alpha %in% names(data_alpha))) {
  stop(
    paste(
      "Kolom alpha diversity tidak sesuai.",
      "Kolom yang dibutuhkan:",
      paste(kolom_alpha, collapse = ", ")
    )
  )
}

kolom_pcoa <- c(
  "SampleID",
  "Condition",
  "Destination_Pool",
  "Origin_Pool",
  "Genotype",
  "Time",
  "Group_Detail",
  "PCoA1",
  "PCoA2"
)

if (!all(kolom_pcoa %in% names(data_pcoa))) {
  stop(
    paste(
      "Kolom PCoA tidak sesuai.",
      "Kolom yang dibutuhkan:",
      paste(kolom_pcoa, collapse = ", ")
    )
  )
}

# Menyesuaikan tipe data.

kolom_faktor <- c(
  "Condition",
  "Destination_Pool",
  "Origin_Pool",
  "Genotype",
  "Time",
  "Group_Detail"
)

data_alpha$SampleID <- as.character(data_alpha$SampleID)

for (nama_kolom in kolom_faktor) {
  data_alpha[[nama_kolom]] <- factor(
    data_alpha[[nama_kolom]]
  )
}

data_alpha$Shannon <- as.numeric(data_alpha$Shannon)
data_alpha$Simpson <- as.numeric(data_alpha$Simpson)

data_pcoa$SampleID <- as.character(data_pcoa$SampleID)

for (nama_kolom in kolom_faktor) {
  data_pcoa[[nama_kolom]] <- factor(
    data_pcoa[[nama_kolom]]
  )
}

data_pcoa$PCoA1 <- as.numeric(data_pcoa$PCoA1)
data_pcoa$PCoA2 <- as.numeric(data_pcoa$PCoA2)


# ============================================================
# 5. RINGKASAN DATA
# ============================================================

jumlah_gen_total <- nrow(data_vsd)

jumlah_sampel_gen <- ncol(data_vsd)

jumlah_gen_signifikan <- sum(
  !is.na(data_gen$padj) &
    data_gen$padj < 0.05
)

jumlah_gen_up <- sum(
  !is.na(data_gen$padj) &
    data_gen$padj < 0.05 &
    data_gen$log2FoldChange > 0,
  na.rm = TRUE
)

jumlah_gen_down <- sum(
  !is.na(data_gen$padj) &
    data_gen$padj < 0.05 &
    data_gen$log2FoldChange < 0,
  na.rm = TRUE
)

jumlah_sampel_diversitas <- nrow(data_alpha)

jumlah_kondisi <- length(
  unique(na.omit(data_alpha$Condition))
)

data_volcano <- data_gen[
  !is.na(data_gen$padj) &
    !is.na(data_gen$log2FoldChange),
  ,
  drop = FALSE
]


# ============================================================
# 6. PCA GENE EXPRESSION
# ============================================================

if (ncol(data_vsd) < 2 || nrow(data_vsd) < 2) {
  stop(
    "PCA membutuhkan minimal dua gen dan dua sampel."
  )
}

hasil_pca <- prcomp(
  t(data_vsd),
  center = TRUE,
  scale. = FALSE
)

if (ncol(hasil_pca$x) < 2) {
  stop("PCA tidak menghasilkan dua komponen utama.")
}

persen_var <- (
  hasil_pca$sdev^2 /
    sum(hasil_pca$sdev^2)
) * 100

data_pca <- data.frame(
  SampleID = rownames(hasil_pca$x),
  PC1 = hasil_pca$x[, 1],
  PC2 = hasil_pca$x[, 2],
  data_coldata[
    rownames(hasil_pca$x),
    ,
    drop = FALSE
  ],
  check.names = FALSE
)

# Menghindari kolom metadata duplikat.
if ("SampleID" %in% names(data_pca)) {
  data_pca$SampleID <- rownames(hasil_pca$x)
}


# ============================================================
# 7. WARNA DAN TEMA
# ============================================================

warna <- list(
  navy = "#172B4D",
  teal = "#087E8B",
  teal_light = "#E5F2F4",
  coral = "#E76F51",
  blue = "#3977A8",
  purple = "#7868A6",
  background = "#F3F6FA",
  white = "#FFFFFF",
  text = "#26364A",
  muted = "#64748B",
  border = "#DCE4ED",
  gray = "#AAB5C2"
)

warna_kondisi <- c(
  "Control" = "#087E8B",
  "Heat_Stress" = "#E76F51"
)

warna_temperature <- c(
  "Ambient" = "#087E8B",
  "Elevated" = "#E76F51"
)

warna_volcano <- c(
  "Upregulated" = "#D95D50",
  "Downregulated" = "#3977A8",
  "Not Significant" = "#AAB5C2"
)

tema_grafik <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      color = warna$navy,
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      color = warna$muted,
      size = 10
    ),
    axis.title = element_text(
      color = warna$text,
      face = "bold"
    ),
    axis.text = element_text(
      color = warna$text
    ),
    legend.title = element_text(
      color = warna$navy,
      face = "bold"
    ),
    legend.text = element_text(
      color = warna$text
    ),
    panel.grid.major = element_line(
      color = "#E5EAF0"
    ),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(
      fill = warna$white,
      color = NA
    ),
    plot.background = element_rect(
      fill = warna$white,
      color = NA
    )
  )


# ============================================================
# 8. FUNGSI BANTU
# ============================================================

format_p <- function(nilai) {
  if (length(nilai) == 0 || is.na(nilai)) {
    return("Tidak tersedia")
  }
  
  format.pval(
    nilai,
    digits = 4,
    eps = 0.0001
  )
}

ambil_p_value <- function(objek) {
  if (is.null(objek) || is.null(objek$p.value)) {
    return(NA_real_)
  }
  
  as.numeric(objek$p.value)
}

buat_kpi <- function(judul, nilai, catatan = NULL) {
  div(
    class = "kpi-card",
    div(judul, class = "kpi-label"),
    div(nilai, class = "kpi-value"),
    if (!is.null(catatan)) {
      div(catatan, class = "kpi-note")
    }
  )
}

# Pilihan filter hanya berasal dari kolom yang tersedia.

pilihan_filter <- function(data, kolom) {
  nilai <- sort(
    unique(as.character(data[[kolom]]))
  )
  
  nilai <- nilai[!is.na(nilai) & nzchar(nilai)]
  
  c("Semua", nilai)
}

# Mengambil hasil Wilcoxon dari objek RDS.

p_shannon <- ambil_p_value(
  hasil_diversity$wilcox_shannon
)

p_simpson <- ambil_p_value(
  hasil_diversity$wilcox_simpson
)


# ============================================================
# 9. CUSTOM CSS
# ============================================================

css_dashboard <- tags$head(
  tags$style(HTML("
    body {
      background: #F3F6FA;
      color: #26364A;
      font-family: 'Segoe UI', sans-serif;
      font-size: 14px;
    }

    .dashboard-sidebar {
      position: fixed;
      top: 0;
      left: 0;
      bottom: 0;
      width: 245px;
      background: #172B4D;
      padding: 25px 16px;
      z-index: 1000;
      overflow-y: auto;
    }

    .brand {
      color: #FFFFFF;
      font-size: 23px;
      font-weight: 800;
      letter-spacing: 1px;
      padding: 8px 12px 2px 12px;
    }

    .brand-subtitle {
      color: #B8C9DB;
      font-size: 10px;
      letter-spacing: 1.3px;
      padding: 0 12px 25px 12px;
    }

    .sidebar-label {
      color: #91A7C0;
      font-size: 10px;
      font-weight: 700;
      letter-spacing: 1.5px;
      padding: 15px 12px 8px 12px;
    }

    .sidebar-btn {
      width: 100%;
      text-align: left;
      background: transparent;
      color: #D7E2EF;
      border: none;
      border-radius: 8px;
      padding: 12px 13px;
      margin: 3px 0;
      font-size: 13px;
      font-weight: 600;
    }

    .sidebar-btn:hover,
    .sidebar-btn:focus {
      background: #087E8B;
      color: #FFFFFF;
      outline: none;
    }

    .sidebar-footer {
      border-top: 1px solid #38506E;
      margin-top: 30px;
      padding: 15px 12px;
      color: #B8C9DB;
      font-size: 11px;
      line-height: 1.7;
    }

    .main-content {
      margin-left: 245px;
      padding: 28px 30px;
      min-height: 100vh;
    }

    .page-heading {
      color: #172B4D;
      font-size: 25px;
      font-weight: 800;
      margin-top: 0;
      margin-bottom: 5px;
    }

    .page-description {
      color: #64748B;
      font-size: 13px;
      margin-bottom: 23px;
    }

    .kpi-card {
      background: #FFFFFF;
      border: 1px solid #DCE4ED;
      border-radius: 11px;
      padding: 17px;
      margin-bottom: 16px;
      min-height: 112px;
      box-shadow: 0 2px 7px rgba(23,43,77,0.04);
    }

    .kpi-label {
      color: #64748B;
      font-size: 12px;
      font-weight: 600;
    }

    .kpi-value {
      color: #172B4D;
      font-size: 28px;
      font-weight: 800;
      margin-top: 7px;
    }

    .kpi-note {
      color: #64748B;
      font-size: 10px;
      margin-top: 2px;
    }

    .panel-card {
      background: #FFFFFF;
      border: 1px solid #DCE4ED;
      border-radius: 11px;
      padding: 19px;
      margin-bottom: 17px;
      box-shadow: 0 2px 7px rgba(23,43,77,0.04);
    }

    .panel-title {
      color: #172B4D;
      font-size: 15px;
      font-weight: 750;
      margin: 0 0 5px 0;
    }

    .panel-description {
      color: #64748B;
      font-size: 11px;
      margin-bottom: 15px;
    }

    .insight-box {
      background: #E5F2F4;
      border-left: 4px solid #087E8B;
      border-radius: 8px;
      padding: 15px 17px;
      margin-bottom: 16px;
      color: #172B4D;
    }

    .soft-coral {
      background: #FCEDE8;
      border-left: 4px solid #E76F51;
      border-radius: 8px;
      padding: 13px;
      color: #713B2D;
    }

    .form-control {
      border: 1px solid #C8D3DF;
      border-radius: 6px;
    }

    .btn-primary {
      background: #087E8B;
      border-color: #087E8B;
      color: #FFFFFF;
      font-weight: 600;
    }

    .btn-primary:hover {
      background: #066570;
      border-color: #066570;
    }

    table.dataTable thead th {
      background: #E8EEF5;
      color: #172B4D;
    }

    @media (max-width: 850px) {
      .dashboard-sidebar {
        position: relative;
        width: 100%;
        height: auto;
      }

      .main-content {
        margin-left: 0;
        padding: 20px 14px;
      }

      .dashboard-sidebar .sidebar-footer {
        display: none;
      }
    }
  "))
)


# ============================================================
# 10. USER INTERFACE
# ============================================================

ui <- fluidPage(
  
  theme = bs_theme(
    version = 5,
    bg = "#F3F6FA",
    fg = "#26364A",
    primary = "#087E8B",
    secondary = "#3977A8"
  ),
  
  css_dashboard,
  
  div(
    class = "dashboard-sidebar",
    
    div(class = "brand", "CORAL INSIGHT"),
    div(
      class = "brand-subtitle",
      "BIOINFORMATICS RESEARCH"
    ),
    
    div(class = "sidebar-label", "MAIN MENU"),
    
    actionButton(
      "nav_overview",
      "▦   Overview",
      class = "sidebar-btn"
    ),
    
    actionButton(
      "nav_gene",
      "⌁   Gene Expression",
      class = "sidebar-btn"
    ),
    
    actionButton(
      "nav_microbiome",
      "◉   Microbiome Diversity",
      class = "sidebar-btn"
    ),
    
    div(class = "sidebar-label", "DATA & RESULTS"),
    
    actionButton(
      "nav_explorer",
      "▤   Data Explorer",
      class = "sidebar-btn"
    ),
    
    actionButton(
      "nav_interpretation",
      "▧   Interpretation",
      class = "sidebar-btn"
    ),
    
    actionButton(
      "nav_export",
      "⇩   Export Results",
      class = "sidebar-btn"
    ),
    
    div(
      class = "sidebar-footer",
      strong("CORAL BLEACHING STUDY"),
      br(),
      "Gene Expression & Microbiome",
      br(),
      "Bioinformatics Dashboard"
    )
  ),
  
  div(
    class = "main-content",
    uiOutput("page_content")
  )
)


# ============================================================
# 11. SERVER
# ============================================================

server <- function(input, output, session) {
  
  halaman <- reactiveVal("overview")
  
  observeEvent(input$nav_overview, {
    halaman("overview")
  })
  
  observeEvent(input$nav_gene, {
    halaman("gene")
  })
  
  observeEvent(input$nav_microbiome, {
    halaman("microbiome")
  })
  
  observeEvent(input$nav_explorer, {
    halaman("explorer")
  })
  
  observeEvent(input$nav_interpretation, {
    halaman("interpretation")
  })
  
  observeEvent(input$nav_export, {
    halaman("export")
  })
  
  
  # ==========================================================
  # 11A. FILTER MICROBIOME
  # ==========================================================
  
  alpha_filtered <- reactive({
    
    data <- data_alpha
    
    filter_map <- list(
      Condition = input$condition_alpha,
      Destination_Pool = input$destination_alpha,
      Origin_Pool = input$origin_alpha,
      Genotype = input$genotype_alpha,
      Time = input$time_alpha
    )
    
    for (nama_kolom in names(filter_map)) {
      
      pilihan <- filter_map[[nama_kolom]]
      
      if (!is.null(pilihan) &&
          pilihan != "Semua") {
        
        data <- data[
          as.character(data[[nama_kolom]]) == pilihan,
          ,
          drop = FALSE
        ]
      }
    }
    
    data
  })
  
  
  # ==========================================================
  # 11B. KONTEN HALAMAN
  # ==========================================================
  
  output$page_content <- renderUI({
    
    page <- halaman()
    
    if (page == "overview") {
      
      tagList(
        
        h2(
          "Research Overview",
          class = "page-heading"
        ),
        
        p(
          "Ringkasan analisis ekspresi gen dan diversitas mikrobioma karang.",
          class = "page-description"
        ),
        
        fluidRow(
          column(
            3,
            buat_kpi(
              "Gene Expression Samples",
              jumlah_sampel_gen
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Microbiome Samples",
              jumlah_sampel_diversitas
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Significant Genes",
              jumlah_gen_signifikan
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Microbiome Conditions",
              jumlah_kondisi
            )
          )
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "PCA - Gene Expression",
                class = "panel-title"
              ),
              plotOutput(
                "overview_pca",
                height = "280px"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Differential Expression",
                class = "panel-title"
              ),
              plotOutput(
                "overview_volcano",
                height = "280px"
              )
            )
          )
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Alpha Diversity",
                class = "panel-title"
              ),
              plotOutput(
                "overview_alpha",
                height = "280px"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Gene Regulation Summary",
                class = "panel-title"
              ),
              plotOutput(
                "overview_regulation",
                height = "280px"
              )
            )
          )
        ),
        
        div(
          class = "insight-box",
          strong("Research Focus"),
          p(
            "Coral Insight menyajikan analisis ekspresi gen karang dan diversitas mikrobioma berdasarkan dua dataset penelitian."
          )
        ),
        
        div(
          class = "soft-coral",
          strong("Research Limitation"),
          p(
            "Dataset ekspresi gen dan mikrobioma dianalisis secara terpisah. Keduanya memiliki sumber dan metadata berbeda sehingga tidak boleh dianggap sebagai sampel berpasangan tanpa bukti pencocokan sampel."
          )
        )
      )
      
      
    } else if (page == "gene") {
      
      tagList(
        
        h2(
          "Gene Expression Analysis",
          class = "page-heading"
        ),
        
        p(
          "Analisis perubahan ekspresi gen Platygyra daedalea menggunakan DESeq2.",
          class = "page-description"
        ),
        
        fluidRow(
          column(
            3,
            buat_kpi("Total Genes", jumlah_gen_total)
          ),
          
          column(
            3,
            buat_kpi("Upregulated", jumlah_gen_up)
          ),
          
          column(
            3,
            buat_kpi("Downregulated", jumlah_gen_down)
          ),
          
          column(
            3,
            buat_kpi("Significant Genes", jumlah_gen_signifikan)
          )
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "Analysis Parameters",
            class = "panel-title"
          ),
          
          fluidRow(
            column(
              6,
              sliderInput(
                "lfc_cut",
                "Log2 Fold Change Threshold",
                min = 0.1,
                max = 3,
                value = 1,
                step = 0.1
              )
            ),
            
            column(
              6,
              sliderInput(
                "padj_cut",
                "Adjusted P-value Threshold",
                min = 0.001,
                max = 0.1,
                value = 0.05,
                step = 0.001
              )
            )
          ),
          
          textInput(
            "cari_gen",
            "Search Gene",
            placeholder = "Masukkan nama gen"
          )
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Principal Component Analysis",
                class = "panel-title"
              ),
              p(
                "Sampel dikelompokkan berdasarkan temperature dan symbiont.",
                class = "panel-description"
              ),
              plotOutput(
                "plot_pca",
                height = "360px"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Volcano Plot",
                class = "panel-title"
              ),
              plotOutput(
                "plot_volcano",
                height = "360px"
              )
            )
          )
        ),
        
        div(
          class = "panel-card",
          h4(
            "Clustered Heatmap",
            class = "panel-title"
          ),
          p(
            "Visualisasi hingga 50 gen dengan adjusted p-value terkecil.",
            class = "panel-description"
          ),
          plotOutput(
            "plot_heatmap",
            height = "650px"
          )
        ),
        
        div(
          class = "panel-card",
          h4(
            "Differential Expression Results",
            class = "panel-title"
          ),
          DTOutput("tabel_gen")
        )
      )
      
      
    } else if (page == "microbiome") {
      
      tagList(
        
        h2(
          "Microbiome Diversity Analysis",
          class = "page-heading"
        ),
        
        p(
          "Analisis alpha-diversity, beta-diversity, dan pengujian statistik mikrobioma 16S.",
          class = "page-description"
        ),
        
        fluidRow(
          column(
            3,
            buat_kpi(
              "Total Samples",
              jumlah_sampel_diversitas
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Conditions",
              jumlah_kondisi
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Genotypes",
              length(unique(na.omit(data_alpha$Genotype)))
            )
          ),
          
          column(
            3,
            buat_kpi(
              "Time Points",
              length(unique(na.omit(data_alpha$Time)))
            )
          )
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "Alpha Diversity Filters",
            class = "panel-title"
          ),
          
          p(
            "Filter sampel berdasarkan metadata yang tersedia pada dataset.",
            class = "panel-description"
          ),
          
          fluidRow(
            column(
              4,
              selectInput(
                "condition_alpha",
                "Condition",
                choices = pilihan_filter(
                  data_alpha,
                  "Condition"
                ),
                selected = "Semua"
              )
            ),
            
            column(
              4,
              selectInput(
                "destination_alpha",
                "Destination Pool",
                choices = pilihan_filter(
                  data_alpha,
                  "Destination_Pool"
                ),
                selected = "Semua"
              )
            ),
            
            column(
              4,
              selectInput(
                "origin_alpha",
                "Origin Pool",
                choices = pilihan_filter(
                  data_alpha,
                  "Origin_Pool"
                ),
                selected = "Semua"
              )
            )
          ),
          
          fluidRow(
            column(
              6,
              selectInput(
                "genotype_alpha",
                "Genotype",
                choices = pilihan_filter(
                  data_alpha,
                  "Genotype"
                ),
                selected = "Semua"
              )
            ),
            
            column(
              6,
              selectInput(
                "time_alpha",
                "Time Point",
                choices = pilihan_filter(
                  data_alpha,
                  "Time"
                ),
                selected = "Semua"
              )
            )
          )
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Shannon Diversity",
                class = "panel-title"
              ),
              plotOutput(
                "plot_shannon",
                height = "340px"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Simpson Diversity",
                class = "panel-title"
              ),
              plotOutput(
                "plot_simpson",
                height = "340px"
              )
            )
          )
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "Alpha Diversity Statistical Test",
            class = "panel-title"
          ),
          
          p(
            "Hasil uji Wilcoxon berdasarkan Condition dari script 02_diversity_analysis.R.",
            class = "panel-description"
          ),
          
          plotOutput(
            "plot_wilcoxon",
            height = "300px"
          ),
          
          DTOutput("tabel_wilcoxon")
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "Beta Diversity - PCoA",
            class = "panel-title"
          ),
          
          p(
            "Visualisasi koordinat PCoA berdasarkan jarak Bray-Curtis.",
            class = "panel-description"
          ),
          
          selectInput(
            "warna_pcoa",
            "Color Samples By",
            choices = c(
              "Condition",
              "Destination_Pool",
              "Origin_Pool",
              "Genotype",
              "Time"
            ),
            selected = "Condition"
          ),
          
          plotOutput(
            "plot_pcoa",
            height = "430px"
          )
        ),
        
        fluidRow(
          column(
            7,
            div(
              class = "panel-card",
              h4(
                "PERMANOVA Results",
                class = "panel-title"
              ),
              DTOutput("tabel_permanova")
            )
          ),
          
          column(
            5,
            div(
              class = "panel-card",
              h4(
                "Betadisper Results",
                class = "panel-title"
              ),
              verbatimTextOutput("hasil_betadisper")
            )
          )
        )
      )
      
      
    } else if (page == "explorer") {
      
      tagList(
        
        h2(
          "Data Explorer",
          class = "page-heading"
        ),
        
        p(
          "Eksplorasi metadata dan hasil analisis dari kedua dataset.",
          class = "page-description"
        ),
        
        tabsetPanel(
          
          tabPanel(
            "Gene Metadata",
            br(),
            div(
              class = "panel-card",
              DTOutput("tabel_metadata_gen")
            )
          ),
          
          tabPanel(
            "DESeq2 Results",
            br(),
            div(
              class = "panel-card",
              DTOutput("tabel_explorer_gen")
            )
          ),
          
          tabPanel(
            "Alpha Diversity",
            br(),
            div(
              class = "panel-card",
              DTOutput("tabel_metadata_alpha")
            )
          ),
          
          tabPanel(
            "PCoA Coordinates",
            br(),
            div(
              class = "panel-card",
              DTOutput("tabel_metadata_pcoa")
            )
          )
        )
      )
      
      
    } else if (page == "interpretation") {
      
      tagList(
        
        h2(
          "Research Interpretation",
          class = "page-heading"
        ),
        
        p(
          "Ringkasan hasil analisis dan batas interpretasi penelitian.",
          class = "page-description"
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "01. Gene Expression",
            class = "panel-title"
          ),
          
          p(
            paste0(
              "Jumlah gen dengan adjusted p-value di bawah 0,05: ",
              jumlah_gen_signifikan,
              "."
            )
          ),
          
          p(
            paste0(
              "Upregulated: ",
              jumlah_gen_up,
              " gen."
            )
          ),
          
          p(
            paste0(
              "Downregulated: ",
              jumlah_gen_down,
              " gen."
            )
          ),
          
          p(
            "Analisis ekspresi gen menggunakan DESeq2 dengan desain ~ colony + symbiont + temperature dan kontras Elevated terhadap Ambient."
          )
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "02. Alpha Diversity",
            class = "panel-title"
          ),
          
          p(
            paste0(
              "Wilcoxon Shannon p-value: ",
              format_p(p_shannon)
            )
          ),
          
          p(
            paste0(
              "Wilcoxon Simpson p-value: ",
              format_p(p_simpson)
            )
          ),
          
          p(
            if (!is.na(p_shannon) && p_shannon < 0.05) {
              "Indeks Shannon menunjukkan perbedaan signifikan antara kelompok Condition pada batas p < 0,05."
            } else {
              "Hasil Shannon tidak menunjukkan bukti perbedaan signifikan pada batas p < 0,05, atau hasil pengujian tidak tersedia."
            }
          ),
          
          p(
            if (!is.na(p_simpson) && p_simpson < 0.05) {
              "Indeks Simpson menunjukkan perbedaan signifikan antara kelompok Condition pada batas p < 0,05."
            } else {
              "Hasil Simpson tidak menunjukkan bukti perbedaan signifikan pada batas p < 0,05, atau hasil pengujian tidak tersedia."
            }
          )
        ),
        
        div(
          class = "panel-card",
          
          h4(
            "03. Beta Diversity",
            class = "panel-title"
          ),
          
          p(
            "Beta-diversity dianalisis menggunakan jarak Bray-Curtis, ordinasi PCoA, PERMANOVA, dan Betadisper."
          ),
          
          p(
            "PERMANOVA menguji perbedaan komposisi komunitas berdasarkan faktor Destination_Pool, Genotype, Time, dan Condition."
          ),
          
          p(
            "Betadisper digunakan untuk mengevaluasi homogenitas dispersi multivariat."
          )
        ),
        
        div(
          class = "insight-box",
          
          strong("Research Limitation"),
          
          p(
            "Dataset ekspresi gen dan mikrobioma berasal dari sumber penelitian berbeda, memiliki jumlah sampel dan metadata berbeda, serta dianalisis secara terpisah. Hasil keduanya tidak dapat langsung dianggap sebagai hubungan sebab-akibat."
          )
        )
      )
      
      
    } else if (page == "export") {
      
      tagList(
        
        h2(
          "Export Results",
          class = "page-heading"
        ),
        
        p(
          "Unduh tabel hasil analisis untuk dokumentasi dan pelaporan.",
          class = "page-description"
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Gene Expression",
                class = "panel-title"
              ),
              p(
                "Unduh hasil differential expression."
              ),
              downloadButton(
                "download_gen",
                "Download DESeq2 Results",
                class = "btn-primary"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Alpha Diversity",
                class = "panel-title"
              ),
              p(
                "Unduh tabel indeks diversitas mikrobioma."
              ),
              downloadButton(
                "download_alpha",
                "Download Alpha Diversity",
                class = "btn-primary"
              )
            )
          )
        ),
        
        fluidRow(
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "PCoA Coordinates",
                class = "panel-title"
              ),
              p(
                "Unduh koordinat PCoA."
              ),
              downloadButton(
                "download_pcoa",
                "Download PCoA Data",
                class = "btn-primary"
              )
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4(
                "Gene Metadata",
                class = "panel-title"
              ),
              p(
                "Unduh metadata sampel ekspresi gen."
              ),
              downloadButton(
                "download_metadata_gen",
                "Download Gene Metadata",
                class = "btn-primary"
              )
            )
          )
        )
      )
    }
  })
  
  
  # ==========================================================
  # 12. OVERVIEW
  # ==========================================================
  
  output$overview_pca <- renderPlot({
    
    ggplot(
      data_pca,
      aes(
        x = PC1,
        y = PC2,
        color = temperature,
        shape = symbiont
      )
    ) +
      
      geom_point(
        size = 3,
        alpha = 0.85
      ) +
      
      scale_color_manual(
        values = warna_temperature
      ) +
      
      labs(
        title = "PCA - Gene Expression",
        x = paste0(
          "PC1 (",
          round(persen_var[1], 2),
          "%)"
        ),
        y = paste0(
          "PC2 (",
          round(persen_var[2], 2),
          "%)"
        )
      ) +
      
      tema_grafik
  })
  
  
  output$overview_volcano <- renderPlot({
    
    data_plot <- data_volcano
    
    data_plot$status <- "Not Significant"
    
    data_plot$status[
      data_plot$padj < 0.05 &
        data_plot$log2FoldChange > 1
    ] <- "Upregulated"
    
    data_plot$status[
      data_plot$padj < 0.05 &
        data_plot$log2FoldChange < -1
    ] <- "Downregulated"
    
    ggplot(
      data_plot,
      aes(
        x = log2FoldChange,
        y = -log10(
          pmax(
            padj,
            .Machine$double.xmin
          )
        ),
        color = status
      )
    ) +
      
      geom_point(
        size = 1.2,
        alpha = 0.7
      ) +
      
      scale_color_manual(
        values = warna_volcano
      ) +
      
      labs(
        title = "Differential Expression",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value"
      ) +
      
      tema_grafik
  })
  
  
  output$overview_alpha <- renderPlot({
    
    ggplot(
      data_alpha,
      aes(
        x = Condition,
        y = Shannon,
        fill = Condition
      )
    ) +
      
      geom_boxplot(
        alpha = 0.8,
        outlier.shape = NA
      ) +
      
      geom_jitter(
        width = 0.12,
        size = 1.8,
        alpha = 0.8
      ) +
      
      scale_fill_manual(
        values = warna_kondisi,
        na.value = warna$gray
      ) +
      
      labs(
        title = "Alpha Diversity",
        x = "Condition",
        y = "Shannon Index"
      ) +
      
      tema_grafik +
      
      theme(
        legend.position = "none"
      )
  })
  
  
  output$overview_regulation <- renderPlot({
    
    data_regulasi <- data.frame(
      Status = factor(
        c(
          "Upregulated",
          "Downregulated"
        ),
        levels = c(
          "Upregulated",
          "Downregulated"
        )
      ),
      
      Jumlah = c(
        jumlah_gen_up,
        jumlah_gen_down
      )
    )
    
    ggplot(
      data_regulasi,
      aes(
        x = Status,
        y = Jumlah,
        fill = Status
      )
    ) +
      
      geom_col(
        width = 0.55
      ) +
      
      geom_text(
        aes(label = Jumlah),
        vjust = -0.5,
        fontface = "bold"
      ) +
      
      scale_fill_manual(
        values = c(
          "Upregulated" = warna$coral,
          "Downregulated" = warna$blue
        )
      ) +
      
      labs(
        title = "Gene Regulation Summary",
        x = NULL,
        y = "Number of Genes"
      ) +
      
      tema_grafik +
      
      theme(
        legend.position = "none"
      )
  })
  
  
  # ==========================================================
  # 13. GENE EXPRESSION
  # ==========================================================
  
  output$plot_pca <- renderPlot({
    
    ggplot(
      data_pca,
      aes(
        x = PC1,
        y = PC2,
        color = temperature,
        shape = symbiont
      )
    ) +
      
      geom_point(
        size = 3,
        alpha = 0.85
      ) +
      
      geom_text(
        aes(label = SampleID),
        size = 2.7,
        vjust = -0.8,
        check_overlap = TRUE
      ) +
      
      scale_color_manual(
        values = warna_temperature
      ) +
      
      labs(
        title = "PCA - Platygyra daedalea",
        subtitle = "Ambient vs Elevated Temperature",
        x = paste0(
          "PC1 (",
          round(persen_var[1], 2),
          "%)"
        ),
        y = paste0(
          "PC2 (",
          round(persen_var[2], 2),
          "%)"
        )
      ) +
      
      tema_grafik
  })
  
  
  output$plot_volcano <- renderPlot({
    
    req(input$lfc_cut, input$padj_cut)
    
    data_plot <- data_volcano
    
    data_plot$status <- "Not Significant"
    
    data_plot$status[
      data_plot$padj < input$padj_cut &
        data_plot$log2FoldChange > input$lfc_cut
    ] <- "Upregulated"
    
    data_plot$status[
      data_plot$padj < input$padj_cut &
        data_plot$log2FoldChange < -input$lfc_cut
    ] <- "Downregulated"
    
    ggplot(
      data_plot,
      aes(
        x = log2FoldChange,
        y = -log10(
          pmax(
            padj,
            .Machine$double.xmin
          )
        ),
        color = status
      )
    ) +
      
      geom_point(
        size = 1.3,
        alpha = 0.7
      ) +
      
      geom_vline(
        xintercept = c(
          -input$lfc_cut,
          input$lfc_cut
        ),
        linetype = "dashed"
      ) +
      
      geom_hline(
        yintercept = -log10(input$padj_cut),
        linetype = "dashed"
      ) +
      
      scale_color_manual(
        values = warna_volcano
      ) +
      
      labs(
        title = "Volcano Plot",
        subtitle = paste(
          "Log2FC threshold:",
          input$lfc_cut,
          "| Adjusted p-value:",
          input$padj_cut
        ),
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value",
        color = "Gene Status"
      ) +
      
      tema_grafik
  })
  
  
  output$plot_heatmap <- renderPlot({
    
    gen_tersedia <- data_gen[
      !is.na(data_gen$padj),
      ,
      drop = FALSE
    ]
    
    gen_tersedia <- gen_tersedia[
      order(gen_tersedia$padj),
      ,
      drop = FALSE
    ]
    
    top50 <- head(
      gen_tersedia$gene,
      50
    )
    
    top50 <- intersect(
      top50,
      rownames(data_vsd)
    )
    
    validate(
      need(
        length(top50) >= 2,
        "Gen yang tersedia tidak cukup untuk membuat heatmap."
      )
    )
    
    mat <- data_vsd[
      top50,
      ,
      drop = FALSE
    ]
    
    mat <- mat - rowMeans(mat)
    
    ann <- data_coldata[
      colnames(mat),
      c("temperature", "symbiont"),
      drop = FALSE
    ]
    
    p <- pheatmap(
      mat,
      annotation_col = ann,
      show_colnames = FALSE,
      main = "Top 50 Differentially Expressed Genes",
      silent = TRUE
    )
    
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
  })
  
  
  output$tabel_gen <- renderDT({
    
    req(input$lfc_cut, input$padj_cut)
    
    data_tabel <- data_volcano[
      abs(data_volcano$log2FoldChange) >= input$lfc_cut &
        data_volcano$padj <= input$padj_cut,
      ,
      drop = FALSE
    ]
    
    if (!is.null(input$cari_gen) &&
        nzchar(input$cari_gen)) {
      
      data_tabel <- data_tabel[
        grepl(
          input$cari_gen,
          data_tabel$gene,
          ignore.case = TRUE
        ),
        ,
        drop = FALSE
      ]
    }
    
    data_tabel <- data_tabel[
      order(data_tabel$padj),
      ,
      drop = FALSE
    ]
    
    data_tabel <- data_tabel[
      ,
      kolom_gen,
      drop = FALSE
    ]
    
    datatable(
      data_tabel,
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        autoWidth = TRUE
      )
    ) |>
      
      formatRound(
        columns = c(
          "baseMean",
          "log2FoldChange",
          "lfcSE",
          "stat",
          "pvalue",
          "padj"
        ),
        digits = 4
      )
  })
  
  
  # ==========================================================
  # 14. MICROBIOME ALPHA DIVERSITY
  # ==========================================================
  
  output$plot_shannon <- renderPlot({
    
    data <- alpha_filtered()
    
    validate(
      need(
        nrow(data) > 0,
        "Tidak ada sampel yang sesuai dengan filter."
      ),
      
      need(
        any(!is.na(data$Shannon)),
        "Nilai Shannon tidak tersedia."
      )
    )
    
    ggplot(
      data,
      aes(
        x = Condition,
        y = Shannon,
        fill = Condition
      )
    ) +
      
      geom_boxplot(
        alpha = 0.75,
        width = 0.5,
        outlier.shape = NA
      ) +
      
      geom_jitter(
        aes(color = Condition),
        width = 0.12,
        size = 2.5,
        alpha = 0.85
      ) +
      
      scale_fill_manual(
        values = warna_kondisi,
        na.value = warna$gray
      ) +
      
      scale_color_manual(
        values = warna_kondisi,
        na.value = warna$gray
      ) +
      
      labs(
        title = "Shannon Diversity",
        subtitle = paste(
          "Jumlah sampel:",
          nrow(data)
        ),
        x = "Experimental Condition",
        y = "Shannon Index"
      ) +
      
      tema_grafik +
      
      theme(
        legend.position = "none"
      )
  })
  
  
  output$plot_simpson <- renderPlot({
    
    data <- alpha_filtered()
    
    validate(
      need(
        nrow(data) > 0,
        "Tidak ada sampel yang sesuai dengan filter."
      ),
      
      need(
        any(!is.na(data$Simpson)),
        "Nilai Simpson tidak tersedia."
      )
    )
    
    ggplot(
      data,
      aes(
        x = Condition,
        y = Simpson,
        fill = Condition
      )
    ) +
      
      geom_boxplot(
        alpha = 0.75,
        width = 0.5,
        outlier.shape = NA
      ) +
      
      geom_jitter(
        aes(color = Condition),
        width = 0.12,
        size = 2.5,
        alpha = 0.85
      ) +
      
      scale_fill_manual(
        values = warna_kondisi,
        na.value = warna$gray
      ) +
      
      scale_color_manual(
        values = warna_kondisi,
        na.value = warna$gray
      ) +
      
      labs(
        title = "Simpson Diversity",
        subtitle = paste(
          "Jumlah sampel:",
          nrow(data)
        ),
        x = "Experimental Condition",
        y = "Simpson Index"
      ) +
      
      tema_grafik +
      
      theme(
        legend.position = "none"
      )
  })
  
  
  # ==========================================================
  # 15. WILCOXON STATISTICAL TEST
  # ==========================================================
  
  data_wilcoxon <- data.frame(
    Index = c(
      "Shannon",
      "Simpson"
    ),
    
    P_Value = c(
      p_shannon,
      p_simpson
    ),
    
    Metode = c(
      "Wilcoxon rank-sum",
      "Wilcoxon rank-sum"
    ),
    
    stringsAsFactors = FALSE
  )
  
  data_wilcoxon$Kesimpulan <- ifelse(
    is.na(data_wilcoxon$P_Value),
    "Tidak tersedia",
    ifelse(
      data_wilcoxon$P_Value < 0.05,
      "Signifikan",
      "Tidak signifikan"
    )
  )
  
  
  output$tabel_wilcoxon <- renderDT({
    
    datatable(
      data_wilcoxon,
      rownames = FALSE,
      options = list(
        pageLength = 5,
        searching = FALSE,
        lengthChange = FALSE,
        scrollX = TRUE
      )
    ) |>
      
      formatRound(
        columns = "P_Value",
        digits = 5
      )
  })
  
  
  output$plot_wilcoxon <- renderPlot({
    
    data_plot <- data_wilcoxon[
      !is.na(data_wilcoxon$P_Value),
      ,
      drop = FALSE
    ]
    
    validate(
      need(
        nrow(data_plot) > 0,
        "Hasil Wilcoxon tidak tersedia."
      )
    )
    
    data_plot$Nilai_plot <- -log10(
      pmax(
        data_plot$P_Value,
        .Machine$double.xmin
      )
    )
    
    data_plot$Status <- ifelse(
      data_plot$P_Value < 0.05,
      "Signifikan",
      "Tidak signifikan"
    )
    
    ggplot(
      data_plot,
      aes(
        x = Index,
        y = Nilai_plot,
        fill = Status
      )
    ) +
      
      geom_col(
        width = 0.5
      ) +
      
      geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        color = warna$coral
      ) +
      
      geom_text(
        aes(
          label = paste0(
            "p = ",
            signif(P_Value, 4)
          )
        ),
        vjust = -0.6,
        size = 4
      ) +
      
      scale_fill_manual(
        values = c(
          "Signifikan" = warna$teal,
          "Tidak signifikan" = warna$coral
        )
      ) +
      
      labs(
        title = "Wilcoxon Test Results",
        subtitle = "Garis putus-putus menunjukkan batas p-value 0,05",
        x = "Diversity Index",
        y = "-Log10 P-value",
        fill = "Result"
      ) +
      
      tema_grafik
  })
  
  
  # ==========================================================
  # 16. BETA DIVERSITY - PCOA
  # ==========================================================
  
  output$plot_pcoa <- renderPlot({
    
    req(input$warna_pcoa)
    
    data <- data_pcoa
    
    validate(
      need(
        nrow(data) > 0,
        "Data koordinat PCoA tidak tersedia."
      ),
      
      need(
        all(c("PCoA1", "PCoA2") %in% names(data)),
        "Kolom koordinat PCoA tidak lengkap."
      )
    )
    
    ggplot(
      data,
      aes(
        x = PCoA1,
        y = PCoA2,
        color = .data[[input$warna_pcoa]],
        shape = Destination_Pool
      )
    ) +
      
      geom_point(
        size = 3.2,
        alpha = 0.85
      ) +
      
      labs(
        title = "PCoA - Bray-Curtis",
        subtitle = paste(
          "Color by:",
          input$warna_pcoa
        ),
        x = "PCoA 1",
        y = "PCoA 2",
        color = input$warna_pcoa,
        shape = "Destination Pool"
      ) +
      
      tema_grafik
  })
  
  
  # ==========================================================
  # 17. PERMANOVA
  # ==========================================================
  
  output$tabel_permanova <- renderDT({
    
    hasil <- hasil_diversity$permanova
    
    data_permanova <- as.data.frame(hasil)
    
    data_permanova$Faktor <- rownames(
      data_permanova
    )
    
    kolom_tampil <- intersect(
      c(
        "Faktor",
        "Df",
        "SumOfSqs",
        "R2",
        "F",
        "Pr(>F)"
      ),
      names(data_permanova)
    )
    
    data_permanova <- data_permanova[
      ,
      kolom_tampil,
      drop = FALSE
    ]
    
    rownames(data_permanova) <- NULL
    
    datatable(
      data_permanova,
      rownames = FALSE,
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    ) |>
      
      formatRound(
        columns = intersect(
          c("SumOfSqs", "R2", "F", "Pr(>F)"),
          names(data_permanova)
        ),
        digits = 4
      )
  })
  
  
  # ==========================================================
  # 18. BETADISPER
  # ==========================================================
  
  output$hasil_betadisper <- renderPrint({
    
    if (is.null(hasil_diversity$betadisper)) {
      
      cat(
        "Hasil Betadisper tidak tersedia."
      )
      
    } else {
      
      cat(
        "Hasil uji homogenitas dispersi multivariat:\n\n"
      )
      
      print(
        hasil_diversity$betadisper
      )
    }
  })
  
  
  # ==========================================================
  # 19. INTERPRETASI ALPHA DIVERSITY
  # ==========================================================
  
  output$interpretasi_alpha <- renderUI({
    
    tagList(
      
      p(
        paste0(
          "Shannon Wilcoxon p-value: ",
          format_p(p_shannon)
        )
      ),
      
      p(
        paste0(
          "Simpson Wilcoxon p-value: ",
          format_p(p_simpson)
        )
      )
    )
  })
  
  
  # ==========================================================
  # 20. DATA EXPLORER
  # ==========================================================
  
  output$tabel_metadata_gen <- renderDT({
    
    data <- data_coldata
    
    data$SampleID <- rownames(data)
    
    data <- data[
      ,
      c(
        "SampleID",
        "temperature",
        "symbiont",
        "colony"
      ),
      drop = FALSE
    ]
    
    datatable(
      data,
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    )
  })
  
  
  output$tabel_explorer_gen <- renderDT({
    
    datatable(
      data_gen[
        ,
        kolom_gen,
        drop = FALSE
      ],
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    )
  })
  
  
  output$tabel_metadata_alpha <- renderDT({
    
    datatable(
      data_alpha,
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    )
  })
  
  
  output$tabel_metadata_pcoa <- renderDT({
    
    datatable(
      data_pcoa,
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    )
  })
  
  
  # ==========================================================
  # 21. EXPORT DATA
  # ==========================================================
  
  output$download_gen <- downloadHandler(
    
    filename = function() {
      "DESeq2_results.csv"
    },
    
    content = function(file) {
      
      write.csv(
        data_gen,
        file,
        row.names = FALSE
      )
    }
  )
  
  
  output$download_alpha <- downloadHandler(
    
    filename = function() {
      "alpha_diversity_results.csv"
    },
    
    content = function(file) {
      
      write.csv(
        data_alpha,
        file,
        row.names = FALSE
      )
    }
  )
  
  
  output$download_pcoa <- downloadHandler(
    
    filename = function() {
      "PCoA_coordinates.csv"
    },
    
    content = function(file) {
      
      write.csv(
        data_pcoa,
        file,
        row.names = FALSE
      )
    }
  )
  
  
  output$download_metadata_gen <- downloadHandler(
    
    filename = function() {
      "gene_expression_metadata.csv"
    },
    
    content = function(file) {
      
      data <- data_coldata
      
      data$SampleID <- rownames(data)
      
      write.csv(
        data,
        file,
        row.names = FALSE
      )
    }
  )
  
}


# ============================================================
# 22. MENJALANKAN APLIKASI
# ============================================================

shinyApp(
  ui = ui,
  server = server
)
