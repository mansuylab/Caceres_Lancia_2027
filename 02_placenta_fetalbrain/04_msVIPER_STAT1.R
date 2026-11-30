# Figure 2d-g and Supplementary Figure S4 - Transcription factor activity in placenta and fetal brain
           #
           # msVIPER with DoRothEA mouse regulons (confidence A and B), genes ranked by
           # sign(logFC) x LR from the per-sex contrasts of 01_DEA_placenta_fetalbrain.R,
           # minsize = 4, adaptive.size = TRUE (as for the mothers, Figure 1e).
           # Fig 2d-g: top 10 TFs per tissue and sex, -log10(FDR) signed by NES.
           # S4a-d  : enrichment of STAT1 targets along the ranking (msVIPER NES and FDR shown).
           # S4e-h  : Stat1 log2 CPM per animal; P from the edgeR contrast.
           #
           # Input : results/fig2/DEA/DEA_<tissue>_<Females|Males>.csv
           #         data/rnaseq/Placenta_SE.rds, data/rnaseq/FetalBrain_SE.rds
           # Output: results/fig2/msVIPER/
           
           suppressPackageStartupMessages({
           library(SummarizedExperiment); library(edgeR); library(viper); library(dorothea)
           library(dplyr); library(ggplot2)
           })
           
           DEA_DIR  <- "results/fig2/DEA"
           DATA_DIR <- "data/rnaseq"
           OUT_DIR  <- "results/fig2/msVIPER"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           STRATA <- expand.grid(sex = c("Females", "Males"), tissue = c("Placenta", "FetalBrain"), stringsAsFactors = FALSE)
           COLS <- c(Down = "#8C8C8C", Up = "#E08A2E")
           theme_fig <- theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"))
           save_fig <- function(p, name, w, h) {
           ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
           }
           
           data(dorothea_mm, package = "dorothea")
           regulons <- df2regulon(filter(dorothea_mm, confidence %in% c("A", "B")))
           stat1_targets <- filter(dorothea_mm, confidence %in% c("A", "B"), tf == "Stat1")$target
           
           # ---- msVIPER per tissue and sex ----------------------------------------------
           tf <- list(); rankings <- list()
           for (i in seq_len(nrow(STRATA))) {
           st <- STRATA[i, ]; key <- paste(st$tissue, st$sex)
           dea <- read.csv(file.path(DEA_DIR, paste0("DEA_", st$tissue, "_", st$sex, ".csv"))) %>%
           filter(!is.na(symbol) & symbol != "" & !is.na(LR)) %>%
           mutate(score = sign(logFC) * LR) %>% arrange(desc(score)) %>% filter(!duplicated(symbol))
           rankings[[key]] <- setNames(dea$score, dea$symbol)
           mrs <- msviper(rankings[[key]], regulons, minsize = 4, adaptive.size = TRUE, verbose = FALSE)
           r <- summary(mrs, mrs = length(mrs$es$nes))
           tf[[key]] <- data.frame(tissue = st$tissue, sex = st$sex, TF = rownames(r), r)
           }
           tf <- bind_rows(tf)
           write.csv(tf, file.path(OUT_DIR, "msviper_placenta_fetalbrain.csv"), row.names = FALSE)
           cat("STAT1 in each stratum:\n"); print(filter(tf, TF == "Stat1")[, c("tissue", "sex", "Size", "NES", "p.value", "FDR")], row.names = FALSE)
           
           # ---- Fig 2d-g: top 10 TFs ----------------------------------------------------
           top <- tf %>% group_by(tissue, sex) %>% slice_min(p.value, n = 10, with_ties = FALSE) %>% ungroup() %>%
           mutate(score = sign(NES) * -log10(FDR), dir = ifelse(NES > 0, "Up", "Down"),
           panel = factor(paste(ifelse(tissue == "Placenta", "Placenta", "Fetal brain"), tolower(sex)),
           levels = c("Placenta females", "Placenta males", "Fetal brain females", "Fetal brain males")),
           label = toupper(TF), key = paste(panel, label)) %>%
           arrange(panel, score) %>% mutate(key = factor(key, levels = key))
           lim <- max(abs(top$score)) * 1.05
           p_tf <- ggplot(top, aes(score, key, fill = dir)) +
           annotate("rect", xmin = -Inf, xmax = log10(0.05), ymin = -Inf, ymax = Inf, fill = "grey92") +
           annotate("rect", xmin = -log10(0.05), xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey92") +
           geom_col(width = 0.7) +
           geom_vline(xintercept = 0, linewidth = 0.3) +
           facet_wrap(~ panel, scales = "free_y", nrow = 1) +
           scale_y_discrete(labels = function(x) {                       # STAT1 in bold
           l <- sub("^.* ", "", x); parse(text = ifelse(l == "STAT1", "bold(STAT1)", paste0("'", l, "'"))) }) +
           scale_x_continuous(limits = c(-lim, lim)) +
           scale_fill_manual(values = COLS, guide = "none") +
           labs(x = expression(Signed~-log[10]~FDR), y = NULL) +
           theme_fig + theme(strip.background = element_blank())
           save_fig(p_tf, "Fig2dg_msviper_top10", 180, 55)
           
           # ---- S4a-d: running enrichment of STAT1 targets ------------------------------
           enr <- list()
           for (key in names(rankings)) {
           r <- rankings[[key]]; hit <- names(r) %in% stat1_targets
           step <- ifelse(hit, abs(r) / sum(abs(r[hit])), -1 / sum(!hit))
           enr[[key]] <- data.frame(stratum = key, rank = seq_along(r), es = cumsum(step), hit = hit)
           }
           enr <- bind_rows(enr)
           lab <- tf %>% filter(TF == "Stat1") %>% mutate(stratum = paste(tissue, sex),
           txt = sprintf("NES = %.2f\nFDR = %.2g", NES, FDR))
           p_enr <- ggplot(enr, aes(rank, es)) +
           geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
           geom_line(colour = "#E08A2E", linewidth = 0.4) +
           geom_rug(data = filter(enr, hit), sides = "b", linewidth = 0.1, length = unit(1.5, "mm")) +
           geom_text(data = lab, aes(x = Inf, y = Inf, label = txt), hjust = 1.05, vjust = 1.2, size = 2) +
           facet_wrap(~ stratum, nrow = 1) +
           labs(x = "Genes ranked by change in MSUS (up to down)", y = "Running enrichment score (STAT1 targets)") +
           theme_fig + theme(strip.background = element_blank())
           save_fig(p_enr, "FigS4ad_STAT1_enrichment", 180, 50)
           
           # ---- S4e-h: Stat1 expression -------------------------------------------------
           expr <- list(); pvals <- list()
           for (tissue in c("Placenta", "FetalBrain")) {
           se <- readRDS(file.path(DATA_DIR, paste0(tissue, "_SE.rds")))
           counts <- assay(se, "counts"); keep <- filterByExpr(counts, group = se$Group)
           lcpm <- cpm(calcNormFactors(DGEList(counts[keep, ])), log = TRUE)
           for (sex in c("Females", "Males")) {
           dea <- read.csv(file.path(DEA_DIR, paste0("DEA_", tissue, "_", sex, ".csv")))
           g <- dea$gene_id[which(dea$symbol == "Stat1")][1]
           idx <- which(sub("\\..*", "", rownames(lcpm)) == g)
           cols <- tolower(se$Sex) == tolower(sub("s$", "", sex))
           expr[[paste(tissue, sex)]] <- data.frame(stratum = paste(tissue, sex), Group = se$Group[cols], log2CPM = lcpm[idx, cols])
           pvals[[paste(tissue, sex)]] <- data.frame(stratum = paste(tissue, sex),
           txt = sprintf("P = %.2g", dea$PValue[dea$gene_id == g][1]))
           }
           }
           expr <- bind_rows(expr); pvals <- bind_rows(pvals)
           p_cpm <- ggplot(expr, aes(Group, log2CPM, fill = Group)) +
           geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.3) +
           geom_jitter(width = 0.12, size = 0.8) +
           geom_text(data = pvals, aes(x = 1.5, y = Inf, label = txt), inherit.aes = FALSE, vjust = 1.3, size = 2) +
           facet_wrap(~ stratum, nrow = 1, scales = "free_y") +
           scale_fill_manual(values = c(Control = "grey80", MSUS = "#E08A2E"), guide = "none") +
           labs(x = NULL, y = expression(italic(Stat1)~log[2]~CPM)) +
           theme_fig + theme(strip.background = element_blank())
           save_fig(p_cpm, "FigS4eh_Stat1_CPM", 150, 50)

