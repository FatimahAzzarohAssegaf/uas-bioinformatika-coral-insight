
# ============================================================
# CORAL INSIGHT
# Coral Bleaching & Climate Stress Response
# Kelompok Bioinformatika
# ============================================================

library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(pheatmap)

# ============================================================
# 1. PALET WARNA
# ============================================================

warna <- list(
  navy       = "#172B4D",
  navy2      = "#243B5A",
  teal       = "#087E8B",
  teal_light = "#E5F2F4",
  coral      = "#E76F51",
  coral_light = "#FCEDE8",
  blue       = "#3977A8",
  purple     = "#7868A6",
  background = "#F3F6FA",
  white      = "#FFFFFF",
  text       = "#26364A",
  muted      = "#64748B",
  border     = "#DCE4ED",
  gray       = "#AAB5C2"
)


warna_kondisi <- c(
  "Control_Normal" = "#087E8B",
  "Heat_Bleached" = "#E76F51"
)


warna_volcano <- c(
  "Upregulated" = "#D95D50",
  "Downregulated" = "#3977A8",
  "Not Significant" = "#AAB5C2"
)

# ============================================================
# 2. MEMBACA DATA
# ============================================================

if (!file.exists("deseq_results.rds")) {
  stop("File deseq_results.rds tidak ditemukan di folder aplikasi.")
}

if (!file.exists("diversity_results.rds")) {
  stop("File diversity_results.rds tidak ditemukan di folder aplikasi.")
}

hasil_deseq <- readRDS("deseq_results.rds")
hasil_diversity <- readRDS("diversity_results.rds")

data_gen <- as.data.frame(hasil_deseq$res)

# Mendukung objek matrix maupun DESeqTransform
objek_vsd <- hasil_deseq$vsd

if (inherits(objek_vsd, "SummarizedExperiment")) {
  data_vsd <- SummarizedExperiment::assay(objek_vsd)
} else {
  data_vsd <- as.matrix(objek_vsd)
}

data_vsd <- as.matrix(data_vsd)
data_coldata <- as.data.frame(hasil_deseq$coldata)

data_alpha <- as.data.frame(hasil_diversity$alpha_table)
data_pcoa <- as.data.frame(hasil_diversity$pcoa_coords)

# Memastikan kolom gene tersedia
if (!"gene" %in% colnames(data_gen)) {
  data_gen$gene <- rownames(data_gen)
}

# Memeriksa kolom DESeq2
kolom_gen <- c(
  "gene", "baseMean", "log2FoldChange",
  "lfcSE", "stat", "pvalue", "padj"
)

if (!all(kolom_gen %in% colnames(data_gen))) {
  stop("Kolom hasil DESeq2 tidak lengkap. Periksa file deseq_results.rds.")
}

# Memeriksa kolom Alpha Diversity
kolom_alpha <- c(
  "Reef", "Condition", "Shannon", "Simpson"
)

if (!all(kolom_alpha %in% colnames(data_alpha))) {
  stop("Kolom alpha diversity tidak lengkap.")
}

# Memeriksa kolom PCoA
if (!all(c("PCoA1", "PCoA2") %in% colnames(data_pcoa))) {
  stop("Kolom PCoA1 dan PCoA2 tidak ditemukan.")
}

# Memastikan metadata mengikuti urutan sampel
if (!is.null(rownames(data_coldata)) &&
    all(colnames(data_vsd) %in% rownames(data_coldata))) {
  
  data_coldata <- data_coldata[
    colnames(data_vsd),
    ,
    drop = FALSE
  ]
}

# Menyiapkan nama gen
if (is.null(rownames(data_vsd))) {
  stop("Matriks VSD tidak memiliki nama gen.")
}

# Ringkasan data
jumlah_gen_total <- nrow(data_vsd)
jumlah_gen_signifikan <- sum(
  !is.na(data_gen$padj) & data_gen$padj < 0.05
)

jumlah_sampel_gen <- ncol(data_vsd)
jumlah_sampel_diversitas <- nrow(data_alpha)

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

data_volcano <- data_gen[
  !is.na(data_gen$padj) &
    !is.na(data_gen$log2FoldChange),
  ,
  drop = FALSE
]

kelompok_pcoa <- intersect(
  c("Condition", "Reef", "Genet"),
  colnames(data_pcoa)
)

if (length(kelompok_pcoa) == 0) {
  stop("Metadata Condition, Reef, dan Genet tidak ditemukan pada data PCoA.")
}

# ============================================================
# 3. PCA
# ============================================================

hasil_pca <- prcomp(
  t(data_vsd),
  center = TRUE,
  scale. = FALSE
)

persen_var <- hasil_pca$sdev^2 /
  sum(hasil_pca$sdev^2) * 100

data_pca <- data.frame(
  hasil_pca$x[, 1:2, drop = FALSE],
  data_coldata
)

# ============================================================
# 4. TEMA GRAFIK
# ============================================================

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
    ),
    legend.background = element_rect(
      fill = warna$white,
      color = NA
    ),
    plot.margin = margin(12, 15, 12, 15)
  )

# ============================================================
# 5. CUSTOM CSS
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
      transition: 0.2s;
    }

    .sidebar-btn:hover {
      background: #2B4568;
      color: #FFFFFF;
    }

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

    .topline {
      display: flex;
      justify-content: space-between;
      align-items: center;
      margin-bottom: 22px;
      gap: 10px;
    }

    .status-pill {
      display: inline-block;
      padding: 6px 11px;
      border-radius: 20px;
      background: #E5F2F4;
      color: #087E8B;
      font-size: 11px;
      font-weight: 700;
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

    .section-title {
      color: #172B4D;
      font-size: 18px;
      font-weight: 750;
      margin: 22px 0 12px 0;
    }

    .insight-box {
      background: #E5F2F4;
      border-left: 4px solid #087E8B;
      border-radius: 8px;
      padding: 15px 17px;
      margin-bottom: 16px;
      color: #172B4D;
    }

    .insight-box p {
      margin-bottom: 4px;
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
      color: #26364A;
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

    .dataTables_wrapper {
      color: #26364A;
    }

    table.dataTable thead th {
      background: #E8EEF5;
      color: #172B4D;
    }

    .dataTables_wrapper .dataTables_paginate
    .paginate_button.current {
      background: #087E8B !important;
      color: white !important;
      border: 1px solid #087E8B !important;
    }

    hr {
      border-top: 1px solid #DCE4ED;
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
# 6. UI UTAMA
# ============================================================

ui <- fluidPage(
  
  theme = bs_theme(
    version = 5,
    bg = "#F3F6FA",
    fg = "#26364A",
    primary = "#087E8B",
    secondary = "#3977A8",
    base_font = font_google("Nunito")
  ),
  
  css_dashboard,
  
  # SIDEBAR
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
  
  # KONTEN UTAMA
  div(
    class = "main-content",
    uiOutput("page_content")
  )
)

# ============================================================
# 7. SERVER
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
  
  # ----------------------------------------------------------
  # HALAMAN DINAMIS
  # ----------------------------------------------------------
  
  output$page_content <- renderUI({
    
    page <- halaman()
    
    if (page == "overview") {
      
      tagList(
        
        div(
          class = "topline",
          div(
            h2(
              "Research Overview",
              class = "page-heading"
            ),
            p(
              "Ringkasan analisis ekspresi gen dan mikrobioma karang.",
              class = "page-description"
            )
          ),
          span(
            class = "status-pill",
            "BIOINFORMATICS DASHBOARD"
          )
        ),
        
        fluidRow(
          
          column(
            3,
            div(
              class = "kpi-card",
              div("TOTAL GEN", class = "kpi-label"),
              div(
                format(jumlah_gen_total, big.mark = "."),
                class = "kpi-value"
              ),
              div("Gene expression dataset", class = "kpi-note")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("SIGNIFICANT GENES", class = "kpi-label"),
              div(
                format(jumlah_gen_signifikan, big.mark = "."),
                class = "kpi-value"
              ),
              div("Adjusted p-value < 0.05", class = "kpi-note")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("RNA SAMPLES", class = "kpi-label"),
              div(
                jumlah_sampel_gen,
                class = "kpi-value"
              ),
              div("Gene expression samples", class = "kpi-note")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("16S SAMPLES", class = "kpi-label"),
              div(
                jumlah_sampel_diversitas,
                class = "kpi-value"
              ),
              div("Microbiome samples", class = "kpi-note")
            )
          )
        ),
        
        fluidRow(
          
          column(
            6,
            div(
              class = "panel-card",
              h4("PCA - Gene Expression", class = "panel-title"),
              p(
                "Pola pengelompokan sampel berdasarkan ekspresi gen.",
                class = "panel-description"
              ),
              plotOutput("overview_pca", height = "260px")
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Differential Expression", class = "panel-title"),
              p(
                "Distribusi gen berdasarkan perubahan ekspresi.",
                class = "panel-description"
              ),
              plotOutput("overview_volcano", height = "260px")
            )
          )
        ),
        
        fluidRow(
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Alpha Diversity", class = "panel-title"),
              p(
                "Distribusi indeks Shannon berdasarkan kondisi bleaching.",
                class = "panel-description"
              ),
              plotOutput("overview_alpha", height = "260px")
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Gene Regulation Summary", class = "panel-title"),
              p(
                "Jumlah gen dengan perubahan ekspresi signifikan.",
                class = "panel-description"
              ),
              plotOutput("overview_regulation", height = "260px")
            )
          )
        ),
        
        div(
          class = "insight-box",
          strong("Research Focus"),
          p(
            "Penelitian ini menggabungkan analisis ekspresi gen pada ",
            "Platygyra daedalea dan analisis diversitas mikrobioma ",
            "karang berdasarkan kondisi bleaching."
          )
        ),
        
        div(
          class = "soft-coral",
          strong("Catatan data: "),
          "Kedua dataset dianalisis secara terpisah karena ",
          "jumlah sampel dan metadata yang berbeda."
        )
      )
      
    } else if (page == "gene") {
      
      tagList(
        
        h2("Gene Expression Analysis", class = "page-heading"),
        
        p(
          "Eksplorasi perubahan ekspresi gen menggunakan hasil DESeq2.",
          class = "page-description"
        ),
        
        fluidRow(
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Upregulated", class = "kpi-label"),
              div(jumlah_gen_up, class = "kpi-value")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Downregulated", class = "kpi-label"),
              div(jumlah_gen_down, class = "kpi-value")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Total Significant", class = "kpi-label"),
              div(jumlah_gen_signifikan, class = "kpi-value")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Total Samples", class = "kpi-label"),
              div(jumlah_sampel_gen, class = "kpi-value")
            )
          )
        ),
        
        div(
          class = "panel-card",
          
          h4("Analysis Parameters", class = "panel-title"),
          
          fluidRow(
            
            column(
              4,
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
              4,
              sliderInput(
                "padj_cut",
                "Adjusted P-value Threshold",
                min = 0.001,
                max = 0.1,
                value = 0.05,
                step = 0.001
              )
            ),
            
            column(
              4,
              textInput(
                "cari_gen",
                "Search Gene",
                placeholder = "Contoh: Pdae8003"
              )
            )
          )
        ),
        
        fluidRow(
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Principal Component Analysis", class = "panel-title"),
              p(
                "Pola variasi ekspresi gen antar sampel.",
                class = "panel-description"
              ),
              plotOutput("plot_pca", height = "350px")
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Volcano Plot", class = "panel-title"),
              p(
                "Hubungan log2 fold change dan adjusted p-value.",
                class = "panel-description"
              ),
              plotOutput("plot_volcano", height = "350px")
            )
          )
        ),
        
        div(
          class = "panel-card",
          h4("Clustered Heatmap", class = "panel-title"),
          p(
            "Pola ekspresi 50 gen dengan adjusted p-value terkecil.",
            class = "panel-description"
          ),
          plotOutput("plot_heatmap", height = "620px")
        ),
        
        div(
          class = "panel-card",
          h4("Differential Expression Table", class = "panel-title"),
          DTOutput("tabel_gen")
        )
      )
      
    } else if (page == "microbiome") {
      
      tagList(
        
        h2("Microbiome Diversity Analysis", class = "page-heading"),
        
        p(
          "Eksplorasi keanekaragaman mikrobioma berdasarkan kondisi bleaching.",
          class = "page-description"
        ),
        
        fluidRow(
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Total Samples", class = "kpi-label"),
              div(jumlah_sampel_diversitas, class = "kpi-value")
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Reef Locations", class = "kpi-label"),
              div(
                length(unique(data_alpha$Reef)),
                class = "kpi-value"
              )
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Bleaching Conditions", class = "kpi-label"),
              div(
                length(unique(data_alpha$Condition)),
                class = "kpi-value"
              )
            )
          ),
          
          column(
            3,
            div(
              class = "kpi-card",
              div("Genet Groups", class = "kpi-label"),
              div(
                if ("Genet" %in% colnames(data_pcoa)) {
                  length(unique(data_pcoa$Genet))
                } else {
                  "N/A"
                },
                class = "kpi-value"
              )
            )
          )
        ),
        
        div(
          class = "panel-card",
          h4("Alpha Diversity Filters", class = "panel-title"),
          fluidRow(
            column(
              6,
              selectInput(
                "reef_alpha",
                "Select Reef",
                choices = c(
                  "Semua",
                  sort(unique(as.character(data_alpha$Reef)))
                )
              )
            ),
            column(
              6,
              selectInput(
                "condition_alpha",
                "Select Condition",
                choices = c(
                  "Semua",
                  sort(unique(as.character(data_alpha$Condition)))
                )
              )
            )
          )
        ),
        
        fluidRow(
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Shannon Diversity", class = "panel-title"),
              plotOutput("plot_shannon", height = "330px")
            )
          ),
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Simpson Diversity", class = "panel-title"),
              plotOutput("plot_simpson", height = "330px")
            )
          )
        ),
        div(
          class = "panel-card",
          h4("Alpha Diversity Data Check", class = "panel-title"),
          verbatimTextOutput("debug_alpha")
        ),  
        div(
          class = "panel-card",
          h4("Wilcoxon Test Results", class = "panel-title"),
          textOutput("hasil_shannon"),
          textOutput("hasil_simpson")
        ),
        
        div(
          class = "panel-card",
          h4("Beta Diversity - PCoA", class = "panel-title"),
          p(
            "Visualisasi komposisi mikrobioma berdasarkan jarak Bray-Curtis.",
            class = "panel-description"
          ),
          selectInput(
            "warna_pcoa",
            "Color samples by",
            choices = kelompok_pcoa
          ),
          plotOutput("plot_pcoa", height = "430px")
        ),
        
        fluidRow(
          
          column(
            7,
            div(
              class = "panel-card",
              h4("PERMANOVA Results", class = "panel-title"),
              DTOutput("tabel_permanova")
            )
          ),
          
          column(
            5,
            div(
              class = "panel-card",
              h4("Betadisper Results", class = "panel-title"),
              verbatimTextOutput("hasil_betadisper")
            )
          )
        )
      )
      
    } else if (page == "explorer") {
      
      tagList(
        
        h2("Data Explorer", class = "page-heading"),
        
        p(
          "Pemeriksaan metadata dan hasil data yang digunakan dalam analisis.",
          class = "page-description"
        ),
        
        tabsetPanel(
          
          tabPanel(
            "Gene Metadata",
            br(),
            div(
              class = "panel-card",
              h4("Gene Expression Sample Metadata", class = "panel-title"),
              DTOutput("tabel_metadata_gen")
            )
          ),
          
          tabPanel(
            "Alpha Diversity Data",
            br(),
            div(
              class = "panel-card",
              h4("Microbiome Alpha Diversity", class = "panel-title"),
              DTOutput("tabel_metadata_alpha")
            )
          ),
          
          tabPanel(
            "PCoA Coordinates",
            br(),
            div(
              class = "panel-card",
              h4("Microbiome PCoA Coordinates", class = "panel-title"),
              DTOutput("tabel_metadata_pcoa")
            )
          ),
          
          tabPanel(
            "DESeq2 Results",
            br(),
            div(
              class = "panel-card",
              h4("Differential Expression Results", class = "panel-title"),
              DTOutput("tabel_explorer_gen")
            )
          )
        )
      )
      
    } else if (page == "interpretation") {
      
      tagList(
        
        h2("Research Interpretation", class = "page-heading"),
        
        p(
          "Ringkasan hasil dan batas interpretasi dari setiap analisis.",
          class = "page-description"
        ),
        
        div(
          class = "panel-card",
          h4("01. Gene Expression", class = "panel-title"),
          
          p(
            paste0(
              "Sebanyak ",
              format(jumlah_gen_signifikan, big.mark = "."),
              " gen memiliki adjusted p-value di bawah 0,05."
            )
          ),
          
          p(
            paste0(
              "Gen upregulated: ",
              jumlah_gen_up,
              " | Gen downregulated: ",
              jumlah_gen_down,
              "."
            )
          ),
          
          p(
            "Hasil ini menggambarkan perubahan ekspresi gen ",
            "berdasarkan kontras yang digunakan dalam analisis DESeq2."
          )
        ),
        
        div(
          class = "panel-card",
          h4("02. Alpha Diversity", class = "panel-title"),
          uiOutput("interpretasi_alpha")
        ),
        
        div(
          class = "panel-card",
          h4("03. Beta Diversity", class = "panel-title"),
          p(
            "PCoA digunakan untuk menggambarkan kemiripan atau ",
            "perbedaan komposisi mikrobioma berdasarkan jarak Bray-Curtis."
          ),
          p(
            "PERMANOVA menguji perbedaan komposisi antarkelompok. ",
            "Interpretasi perlu mempertimbangkan faktor yang diuji, ",
            "derajat kebebasan, dan homogenitas dispersi."
          )
        ),
        
        div(
          class = "insight-box",
          strong("Research Limitation"),
          p(
            "Dataset ekspresi gen dan mikrobioma memiliki sumber, ",
            "jumlah sampel, dan metadata yang berbeda. ",
            "Keduanya tidak dapat langsung diperlakukan sebagai ",
            "sampel berpasangan atau digunakan untuk menyimpulkan ",
            "hubungan sebab-akibat."
          )
        ),
        
        div(
          class = "soft-coral",
          strong("Validasi hasil diversitas: "),
          "Pastikan file diversity_results.rds berasal dari ",
          "data dan prosedur analisis yang benar sebelum ",
          "menarik kesimpulan biologis."
        )
      )
      
    } else if (page == "export") {
      
      tagList(
        
        h2("Export Results", class = "page-heading"),
        
        p(
          "Unduh tabel hasil analisis untuk dokumentasi dan pelaporan.",
          class = "page-description"
        ),
        
        fluidRow(
          
          column(
            6,
            div(
              class = "panel-card",
              h4("Gene Expression", class = "panel-title"),
              p(
                "Unduh hasil differential expression dalam format CSV."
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
              h4("Alpha Diversity", class = "panel-title"),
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
              h4("PCoA Coordinates", class = "panel-title"),
              p(
                "Unduh koordinat hasil Principal Coordinates Analysis."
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
              h4("Sample Metadata", class = "panel-title"),
              p(
                "Unduh metadata sampel ekspresi gen."
              ),
              downloadButton(
                "download_metadata",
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
  # 8. OVERVIEW VISUALIZATIONS
  # ==========================================================
  
  output$overview_pca <- renderPlot({
    
    ggplot(
      data_pca,
      aes(
        x = PC1,
        y = PC2
      )
    ) +
      geom_point(
        aes(
          color = if ("temperature" %in% colnames(data_pca)) {
            temperature
          } else {
            NULL
          }
        ),
        size = 2.8,
        alpha = 0.85
      ) +
      labs(
        x = paste0("PC1 (", round(persen_var[1], 1), "%)"),
        y = paste0("PC2 (", round(persen_var[2], 1), "%)"),
        color = "Temperature"
      ) +
      scale_color_brewer(palette = "Dark2") +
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
        y = -log10(pmax(padj, .Machine$double.xmin)),
        color = status
      )
    ) +
      geom_point(size = 1.2, alpha = 0.7) +
      scale_color_manual(values = warna_volcano) +
      labs(
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value",
        color = "Status"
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
        alpha = 0.85,
        outlier.shape = NA
      ) +
      geom_jitter(
        width = 0.12,
        size = 1.8,
        alpha = 0.8
      ) +
      scale_fill_manual(
        values = warna_kondisi
      ) +
      labs(
        x = "Bleaching Condition",
        y = "Shannon Index"
      ) +
      tema_grafik +
      theme(legend.position = "none")
    
  })
  
  output$overview_regulation <- renderPlot({
    
    data_regulasi <- data.frame(
      Status = factor(
        c("Upregulated", "Downregulated"),
        levels = c("Upregulated", "Downregulated")
      ),
      Jumlah = c(jumlah_gen_up, jumlah_gen_down)
    )
    
    ggplot(
      data_regulasi,
      aes(
        x = Status,
        y = Jumlah,
        fill = Status
      )
    ) +
      geom_col(width = 0.55) +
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
        x = NULL,
        y = "Number of Genes"
      ) +
      tema_grafik +
      theme(legend.position = "none")

# -------------------------------------------------------------------------

    
  })
  
  # ==========================================================
  # 9. GENE EXPRESSION
  # ==========================================================
  
  output$plot_pca <- renderPlot({
    
    if ("temperature" %in% colnames(data_pca)) {
      
      ggplot(
        data_pca,
        aes(
          x = PC1,
          y = PC2,
          color = temperature
        )
      ) +
        geom_point(
          size = 3,
          alpha = 0.85
        ) +
        scale_color_brewer(palette = "Dark2") +
        labs(
          title = "PCA - Gene Expression",
          x = paste0("PC1 (", round(persen_var[1], 2), "%)"),
          y = paste0("PC2 (", round(persen_var[2], 2), "%)"),
          color = "Temperature"
        ) +
        tema_grafik
      
    } else {
      
      ggplot(
        data_pca,
        aes(
          x = PC1,
          y = PC2
        )
      ) +
        geom_point(
          color = warna$teal,
          size = 3
        ) +
        labs(
          title = "PCA - Gene Expression",
          x = paste0("PC1 (", round(persen_var[1], 2), "%)"),
          y = paste0("PC2 (", round(persen_var[2], 2), "%)")
        ) +
        tema_grafik
    }
    
  })
  
  output$plot_volcano <- renderPlot({
    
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
    
    data_plot$neg_log <- -log10(
      pmax(data_plot$padj, .Machine$double.xmin)
    )
    
    ggplot(
      data_plot,
      aes(
        x = log2FoldChange,
        y = neg_log,
        color = status
      )
    ) +
      geom_point(
        size = 1.5,
        alpha = 0.7
      ) +
      geom_vline(
        xintercept = c(
          -input$lfc_cut,
          input$lfc_cut
        ),
        linetype = "dashed",
        color = warna$muted
      ) +
      geom_hline(
        yintercept = -log10(input$padj_cut),
        linetype = "dashed",
        color = warna$muted
      ) +
      scale_color_manual(
        values = warna_volcano
      ) +
      labs(
        title = "Volcano Plot - Elevated vs Ambient",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value",
        color = "Expression Status"
      ) +
      tema_grafik
    
  })
  
  output$plot_heatmap <- renderPlot({
    
    data_urut <- data_gen[
      !is.na(data_gen$padj),
      ,
      drop = FALSE
    ]
    
    data_urut <- data_urut[
      order(data_urut$padj),
      ,
      drop = FALSE
    ]
    
    gen_terpilih <- head(
      data_urut$gene,
      50
    )
    
    gen_terpilih <- intersect(
      gen_terpilih,
      rownames(data_vsd)
    )
    
    if (length(gen_terpilih) < 2) {
      plot.new()
      title("Tidak cukup gen untuk membuat heatmap.")
      return()
    }
    
    mat <- data_vsd[
      gen_terpilih,
      ,
      drop = FALSE
    ]
    
    mat <- mat - rowMeans(mat)
    
    kolom_anotasi <- intersect(
      c("temperature", "symbiont"),
      colnames(data_coldata)
    )
    
    anotasi <- data_coldata[
      colnames(mat),
      kolom_anotasi,
      drop = FALSE
    ]
    
    p <- pheatmap(
      mat,
      annotation_col = anotasi,
      color = colorRampPalette(
        c(warna$blue, "#F7F9FC", warna$coral)
      )(100),
      show_colnames = FALSE,
      show_rownames = TRUE,
      fontsize = 9,
      border_color = NA,
      main = "Top 50 Differentially Expressed Genes",
      silent = TRUE
    )
    
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
    
  })
  
  output$tabel_gen <- renderDT({
    
    data_tabel <- data_volcano
    
    data_tabel <- data_tabel[
      abs(data_tabel$log2FoldChange) >= input$lfc_cut &
        data_tabel$padj <= input$padj_cut,
      ,
      drop = FALSE
    ]
    
    if (nzchar(input$cari_gen)) {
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
          "baseMean", "log2FoldChange",
          "lfcSE", "stat", "pvalue", "padj"
        ),
        digits = 4
      )
    
  })
  
  
  # ==========================================================
  # 10. MICROBIOME DIVERSITY
  # ==========================================================
  
  # Filter data berdasarkan pilihan pengguna
  alpha_filtered <- reactive({
    
    data <- data_alpha
    
    if (!is.null(input$reef_alpha) &&
        input$reef_alpha != "Semua") {
      
      data <- data[
        as.character(data$Reef) == input$reef_alpha,
        ,
        drop = FALSE
      ]
    }
    
    if (!is.null(input$condition_alpha) &&
        input$condition_alpha != "Semua") {
      
      data <- data[
        as.character(data$Condition) == input$condition_alpha,
        ,
        drop = FALSE
      ]
    }
    
    data
  })
  
  # Ringkasan data hasil filter untuk pemeriksaan
  output$debug_alpha <- renderPrint({
    
    data <- alpha_filtered()
    
    cat("Jumlah sampel setelah filter:", nrow(data), "\n")
    cat("Reef:", paste(unique(data$Reef), collapse = ", "), "\n")
    cat("Condition:", paste(unique(data$Condition), collapse = ", "), "\n")
    
    if (nrow(data) > 0) {
      cat("\nData yang digunakan:\n")
      print(data[, c("SampleID", "Reef", "Condition", "Shannon", "Simpson")])
    }
    
  })
  
  # Grafik Shannon
  output$plot_shannon <- renderPlot({
    
    data <- alpha_filtered()
    
    validate(
      need(
        nrow(data) > 0,
        "Tidak ada sampel yang sesuai dengan filter."
      ),
      need(
        sum(!is.na(data$Shannon)) > 0,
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
        size = 3,
        alpha = 0.9
      ) +
      scale_fill_manual(
        values = warna_kondisi,
        drop = FALSE
      ) +
      scale_color_manual(
        values = warna_kondisi,
        drop = FALSE
      ) +
      labs(
        title = "Shannon Diversity",
        subtitle = paste("Jumlah sampel:", nrow(data)),
        x = "Bleaching Condition",
        y = "Shannon Index"
      ) +
      tema_grafik +
      theme(
        legend.position = "none",
        axis.text.x = element_text(
          angle = 15,
          hjust = 1
        )
      )
    
  }, res = 100)
  
  # Grafik Simpson
  output$plot_simpson <- renderPlot({
    
    data <- alpha_filtered()
    
    validate(
      need(
        nrow(data) > 0,
        "Tidak ada sampel yang sesuai dengan filter."
      ),
      need(
        sum(!is.na(data$Simpson)) > 0,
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
        size = 3,
        alpha = 0.9
      ) +
      scale_fill_manual(
        values = warna_kondisi,
        drop = FALSE
      ) +
      scale_color_manual(
        values = warna_kondisi,
        drop = FALSE
      ) +
      labs(
        title = "Simpson Diversity",
        subtitle = paste("Jumlah sampel:", nrow(data)),
        x = "Bleaching Condition",
        y = "Simpson Index"
      ) +
      tema_grafik +
      theme(
        legend.position = "none",
        axis.text.x = element_text(
          angle = 15,
          hjust = 1
        )
      )
    
  }, res = 100)
  
  # Hasil uji Wilcoxon
  output$hasil_shannon <- renderText({
    
    paste(
      "Shannon Wilcoxon p-value:",
      signif(hasil_diversity$wilcox_shannon$p.value, 4)
    )
    
  })
  
  output$hasil_simpson <- renderText({
    
    paste(
      "Simpson Wilcoxon p-value:",
      signif(hasil_diversity$wilcox_simpson$p.value, 4)
    )
    
  })
  
  # Grafik Beta Diversity - PCoA
  output$plot_pcoa <- renderPlot({
    
    kelompok <- input$warna_pcoa
    
    validate(
      need(
        !is.null(kelompok) && kelompok %in% colnames(data_pcoa),
        "Variabel pengelompokan tidak tersedia."
      ),
      need(
        nrow(data_pcoa) > 0,
        "Data PCoA tidak tersedia."
      )
    )
    
    ggplot(
      data_pcoa,
      aes(
        x = PCoA1,
        y = PCoA2,
        color = .data[[kelompok]]
      )
    ) +
      geom_point(
        size = 3.5,
        alpha = 0.85
      ) +
      scale_color_brewer(
        palette = "Dark2"
      ) +
      labs(
        title = "PCoA - Bray-Curtis",
        x = paste0(
          "PCoA 1 (",
          round(hasil_diversity$eig_var[1], 2),
          "%)"
        ),
        y = paste0(
          "PCoA 2 (",
          round(hasil_diversity$eig_var[2], 2),
          "%)"
        ),
        color = kelompok
      ) +
      tema_grafik
    
  })
  
  # Tabel PERMANOVA
  output$tabel_permanova <- renderDT({
    
    data_permanova <- as.data.frame(
      hasil_diversity$permanova
    )
    
    data_permanova$Faktor <- rownames(data_permanova)
    
    kolom_tampil <- intersect(
      c(
        "Faktor", "Df", "SumOfSqs",
        "R2", "F", "Pr(>F)"
      ),
      colnames(data_permanova)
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
    )
    
  })
  
  # Hasil Betadisper
  output$hasil_betadisper <- renderPrint({
    print(hasil_diversity$betadisper)
  })
  
  # ==========================================================
  # 11. INTERPRETASI ALPHA DIVERSITY
  # ==========================================================
  
  output$interpretasi_alpha <- renderUI({
    
    p_shannon <- hasil_diversity$wilcox_shannon$p.value
    p_simpson <- hasil_diversity$wilcox_simpson$p.value
    
    status_shannon <- if (p_shannon < 0.05) {
      "menunjukkan perbedaan signifikan"
    } else {
      "belum menunjukkan perbedaan signifikan"
    }
    
    status_simpson <- if (p_simpson < 0.05) {
      "menunjukkan perbedaan signifikan"
    } else {
      "belum menunjukkan perbedaan signifikan"
    }
    
    tagList(
      
      p(
        paste(
          "Shannon: p-value",
          signif(p_shannon, 4),
          "dan",
          status_shannon,
          "pada batas 0,05."
        )
      ),
      
      p(
        paste(
          "Simpson: p-value",
          signif(p_simpson, 4),
          "dan",
          status_simpson,
          "pada batas 0,05."
        )
      )
    )
    
  })
  
  # ==========================================================
  # 12. DATA EXPLORER
  # ==========================================================
  
  output$tabel_metadata_gen <- renderDT({
    
    data <- data_coldata
    data$Sample <- rownames(data)
    
    datatable(
      data,
      rownames = FALSE,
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
  
  output$tabel_explorer_gen <- renderDT({
    
    datatable(
      data_gen[, kolom_gen, drop = FALSE],
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 10,
        scrollX = TRUE
      )
    )
    
  })
  
  # ==========================================================
  # 13. EXPORT DATA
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
  
  output$download_metadata <- downloadHandler(
    
    filename = function() {
      "gene_expression_metadata.csv"
    },
    
    content = function(file) {
      
      data <- data_coldata
      data$Sample <- rownames(data)
      
      write.csv(
        data,
        file,
        row.names = FALSE
      )
    }
  )
  
}

# ============================================================
# 14. MENJALANKAN APLIKASI
# ============================================================

shinyApp(
  ui = ui,
  server = server
)
