# Supplementary Figure S6g-i - Expression of OxPhos leading-edge genes in mothers and adult offspring
           #
           # Leading-edge genes of "OXPHOS subunits" (fgsea, 03_MitoCarta_offspring.R) in female and
           # male offspring, grouped as shared, female-only and male-only.
           # Expression: logCPM (TMM, prior count 2) with surrogate variables removed by
           # limma::removeBatchEffect, keeping the group design (mothers ~ 0 + Group with SV1-SV3;
           # offspring ~ 0 + Group_Sex with SV1-SV4). Z-scores per gene within each cohort
           # (mothers, female offspring, male offspring). Rows clustered within each block;
           # gene names coloured by respiratory complex.
           #
           # Input : data/rnaseq/PFC_mothers_SE.rds, data/rnaseq/PFC_offspring_SE.rds,
           #         data/rnaseq/PFC_offspring_SVs.csv, data/rnaseq/gene_annotation.csv,
           #         data/genesets/Mouse.MitoCarta3.0.xls,
           #         results/fig3/MitoCarta/fgsea_MitoPathways_<Females|Males>.csv
           # Output: results/fig3/LeadingEdge/
           
           suppressPackageStartupMessages({
           library(SummarizedExperiment); library(edgeR); library(limma); library(readxl)
           library(dplyr); library(tidyr); library(ComplexHeatmap); library(circlize)
           })
           
           OUT_DIR <- "results/fig3/LeadingEdge"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           COMPLEX_COLS <- c("Complex I" = "#4E79A7", "Complex II" = "#76B7B2", "Complex III" = "#B07AA1",
           "Complex IV" = "#F28E2B", "Complex V" = "#E15759")
           GROUP_COLS <- c(Control = "grey80", MSUS = "#E08A2E")
           ZLIM <- 2
           
           # ---- Leading-edge genes -------------------------------------------------------
           le <- lapply(c(Females = "Females", Males = "Males"), function(k) {
           r <- read.csv(file.path("results/fig3/MitoCarta", paste0("fgsea_MitoPathways_", k, ".csv")))
           strsplit(r$leadingEdge[grepl("^oxphos subunits$", r$pathway, ignore.case = TRUE)], ";")[[1]]
           })
           membership <- data.frame(gene = union(le$Females, le$Males)) %>%
           mutate(block = case_when(gene %in% le$Females & gene %in% le$Males ~ "Shared",
           gene %in% le$Females ~ "Female only", TRUE ~ "Male only"),
           block = factor(block, levels = c("Shared", "Female only", "Male only")))
           write.csv(membership, file.path(OUT_DIR, "OxPhos_leading_edge_genes.csv"), row.names = FALSE)
           print(table(membership$block))
           
           mito <- read_excel("data/genesets/Mouse.MitoCarta3.0.xls", sheet = "C MitoPathways") %>%
           select(term = MitoPathway, gene = Genes) %>% separate_rows(gene, sep = ",\\s*") %>%
           filter(term %in% names(COMPLEX_COLS))
           membership$complex <- mito$term[match(membership$gene, mito$gene)]
           
           # ---- SV-corrected expression, z-scored within cohort --------------------------
           annot <- read.csv("data/rnaseq/gene_annotation.csv")
           corrected <- function(se, sv, design) {
           m <- cpm(calcNormFactors(DGEList(assay(se, "counts"))), log = TRUE, prior.count = 2)
           m <- removeBatchEffect(m, covariates = sv, design = design)
           rownames(m) <- annot$symbol[match(sub("\\..*", "", rownames(m)), annot$gene_id)]
           m[!is.na(rownames(m)) & !duplicated(rownames(m)), ]
           }
           zscore <- function(m) t(scale(t(m)))
           
           se_m <- readRDS("data/rnaseq/PFC_mothers_SE.rds")
           sv_m <- as.matrix(as.data.frame(colData(se_m))[, grep("^SV[0-9]+$", names(colData(se_m)))])
           e_m <- corrected(se_m, sv_m, model.matrix(~ 0 + se_m$Group))
           
           se_o <- readRDS("data/rnaseq/PFC_offspring_SE.rds")
           sv_o <- read.csv("data/rnaseq/PFC_offspring_SVs.csv"); rownames(sv_o) <- sv_o$sample
           sv_o <- as.matrix(sv_o[colnames(se_o), grep("^SV", names(sv_o))])
           e_o <- corrected(se_o, sv_o, model.matrix(~ 0 + factor(paste(se_o$Group, se_o$Sex))))
           
           genes <- membership$gene[membership$gene %in% rownames(e_m) & membership$gene %in% rownames(e_o)]
           mem <- membership[match(genes, membership$gene), ]
           cohorts <- list(
           Mothers          = list(z = zscore(e_m[genes, ]), group = se_m$Group),
           `Female offspring` = list(z = zscore(e_o[genes, tolower(se_o$Sex) == "female"]), group = se_o$Group[tolower(se_o$Sex) == "female"]),
           `Male offspring`   = list(z = zscore(e_o[genes, tolower(se_o$Sex) == "male"]), group = se_o$Group[tolower(se_o$Sex) == "male"]))
           
           # ---- Heatmap ------------------------------------------------------------------
           col_fun <- colorRamp2(c(-ZLIM, 0, ZLIM), c("#3B6FB6", "white", "#B5443A"))
           ht <- NULL
           for (k in names(cohorts)) {
           ord <- order(cohorts[[k]]$group)
           h <- Heatmap(pmax(pmin(cohorts[[k]]$z[, ord], ZLIM), -ZLIM), name = k, col = col_fun, heatmap_legend_param = list(title = "z-score"),
           column_title = k, column_title_gp = gpar(fontsize = 7),
           cluster_columns = FALSE, cluster_rows = TRUE, cluster_row_slices = FALSE,
           row_split = mem$block, row_title_gp = gpar(fontsize = 7),
           show_column_names = FALSE, show_heatmap_legend = k == "Mothers",
           top_annotation = HeatmapAnnotation(Group = cohorts[[k]]$group[ord], col = list(Group = GROUP_COLS),
           show_annotation_name = FALSE, show_legend = k == "Mothers",
           simple_anno_size = unit(2, "mm")),
           row_names_gp = gpar(fontsize = 5, col = ifelse(is.na(mem$complex), "black", COMPLEX_COLS[mem$complex])),
           show_row_names = k == "Male offspring")
           ht <- if (is.null(ht)) h else ht + h
           }
           for (dev in c("pdf", "png")) {
           f <- file.path(OUT_DIR, paste0("FigS6gi_OxPhos_leading_edge_heatmap.", dev))
           if (dev == "pdf") cairo_pdf(f, width = 6, height = 6) else png(f, width = 6, height = 6, units = "in", res = 600)
           draw(ht, merge_legend = TRUE)
           dev.off()
           }

