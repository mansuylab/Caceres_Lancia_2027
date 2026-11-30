# Figure 2c and Supplementary Figure S3c - Hallmark gene sets in placenta and fetal brain
           #
           # GSEA (clusterProfiler) on the 50 MSigDB Hallmark gene sets, genes ranked by
           # sign(logFC) x LR from the DEA of 01_DEA_placenta_fetalbrain.R; minGSSize 10,
           # maxGSSize 500, eps 0, seed 1234 set once per tissue before the four contrasts.
           # A gene set is "shared" when FDR < 0.05 in both tissues with the same sign of NES.
           # Fig 2c: shared Hallmarks (females or males). S3c: Hallmarks with FDR < 0.05 in any column.
           #
           # Input : results/fig2/DEA/DEA_<tissue>_<contrast>.csv
           # Output: results/fig2/Hallmark/
           
           suppressPackageStartupMessages({
           library(clusterProfiler); library(dplyr); library(tidyr); library(ggplot2)
           })
           
           DEA_DIR <- "results/fig2/DEA"
           OUT_DIR <- "results/fig2/Hallmark"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           FDR_CUT <- 0.05
           CONTRASTS <- c("Main", "Females", "Males", "Interaction")   # order matters for the random seed
           
# Hallmark gene sets exactly as used in the analysis (exported from the original GSEA objects;
# MSigDB via msigdbr, mouse). Stored as a file so the result does not depend on the msigdbr version.
hallmark <- read.csv("data/genesets/MSigDB_Hallmark_mouse.csv")
           
           make_ranking <- function(dea) {
           dea <- dea %>%
           filter(!is.na(symbol) & symbol != "" & !is.na(LR)) %>%
           mutate(score = sign(logFC) * LR) %>%
           arrange(desc(score)) %>%
           filter(!duplicated(symbol))
           setNames(dea$score, dea$symbol)
           }
           
           # ---- GSEA -------------------------------------------------------------------
           res <- list()
           for (tissue in c("Placenta", "FetalBrain")) {
           set.seed(1234)
           for (k in CONTRASTS) {
           dea <- read.csv(file.path(DEA_DIR, paste0("DEA_", tissue, "_", k, ".csv")))
           g <- GSEA(make_ranking(dea), TERM2GENE = hallmark, minGSSize = 10, maxGSSize = 500,
           pvalueCutoff = 1, eps = 0, verbose = FALSE)
           r <- as.data.frame(g)
           write.csv(r, file.path(OUT_DIR, paste0("GSEA_Hallmark_", tissue, "_", k, ".csv")), row.names = FALSE)
           res[[paste(tissue, k)]] <- data.frame(tissue, contrast = k, pathway = r$ID, NES = r$NES, FDR = r$p.adjust)
           }
           }
           res <- bind_rows(res)
           
           # ---- Shared Hallmarks ---------------------------------------------------------
           by_sex <- res %>%
           filter(contrast %in% c("Females", "Males")) %>%
           pivot_wider(id_cols = c(pathway, contrast), names_from = tissue, values_from = c(NES, FDR)) %>%
           mutate(shared = FDR_Placenta < FDR_CUT & FDR_FetalBrain < FDR_CUT & sign(NES_Placenta) == sign(NES_FetalBrain))
           write.csv(by_sex, file.path(OUT_DIR, "Hallmark_shared_by_sex.csv"), row.names = FALSE)
           print(table(by_sex$contrast[by_sex$shared]))
           
           # ---- Heatmaps -----------------------------------------------------------------
           heat <- res %>%
           filter(contrast %in% c("Females", "Males")) %>%
           mutate(column = factor(paste(ifelse(tissue == "Placenta", "Placenta", "Fetal brain"), contrast),
           levels = c("Fetal brain Females", "Placenta Females", "Fetal brain Males", "Placenta Males")),
           label = tools::toTitleCase(tolower(gsub("_", " ", sub("^HALLMARK_", "", pathway)))),
           NES_shown = ifelse(FDR < FDR_CUT, NES, NA))
           
           draw_heat <- function(pathways, name) {
           d <- filter(heat, pathway %in% pathways)
           ord <- d %>% group_by(label) %>% summarise(m = mean(NES)) %>% arrange(m) %>% pull(label)
           d$label <- factor(d$label, levels = ord)
           p <- ggplot(d, aes(column, label, fill = NES_shown)) +
           geom_tile(colour = "white", linewidth = 0.4) +
           scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B5443A", midpoint = 0,
           na.value = "grey90", name = "NES") +
           scale_x_discrete(position = "top") +
           labs(x = NULL, y = NULL) +
           theme_minimal(base_size = 7) +
           theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, hjust = 0),
           panel.grid = element_blank())
           h <- 25 + 4 * length(ord)
           ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = 90, height = h, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = 90, height = h, units = "mm", dpi = 600, bg = "white")
           }
           draw_heat(unique(by_sex$pathway[by_sex$shared]), "Fig2c_Hallmark_shared")
           draw_heat(unique(heat$pathway[heat$FDR < FDR_CUT]), "FigS3c_Hallmark_all_significant")

