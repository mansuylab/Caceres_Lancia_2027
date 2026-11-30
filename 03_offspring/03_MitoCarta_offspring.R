# Figure 3b,e and Supplementary Figure S6a-f - MitoCarta3.0 pathways in the PFC
           #
           # fgsea on MitoCarta3.0 MitoPathways (sets of 5-500 genes), genes ranked by
           # sign(logFC) x LR; minSize 5, maxSize 500, eps 0, nPermSimple 10000,
           # seed 20260729 set before each run.
           # Fig 3b,e: NES vs -log10(FDR) of all MitoPathways in female and male offspring;
           #           OxPhos and respiratory-complex sets coloured; shaded area FDR < 0.05.
           # S6a,c,e : enrichment plots of OxPhos subunit genes in mothers, female and male offspring.
           # S6b,d,f : log2 fold change of each OxPhos subunit gene by respiratory complex.
           #
           # Input : results/fig3/DEA/DEA_PFC_offspring_<Females|Males>.csv
           #         results/fig1/Fig1c_DEA_PFC_mothers.csv
           #         data/genesets/Mouse.MitoCarta3.0.xls (sheet "C MitoPathways")
           # Output: results/fig3/MitoCarta/
           
           suppressPackageStartupMessages({
           library(fgsea); library(readxl); library(dplyr); library(tidyr); library(ggplot2)
           })
           
           OUT_DIR <- "results/fig3/MitoCarta"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           COMPLEXES <- c("Complex I", "Complex II", "Complex III", "Complex IV", "Complex V")
           COMPLEX_COLS <- c("Complex I" = "#4E79A7", "Complex II" = "#76B7B2", "Complex III" = "#B07AA1",
           "Complex IV" = "#F28E2B", "Complex V" = "#E15759")
           DEA <- c(Mothers = "results/fig1/Fig1c_DEA_PFC_mothers.csv",
           Females = "results/fig3/DEA/DEA_PFC_offspring_Females.csv",
           Males   = "results/fig3/DEA/DEA_PFC_offspring_Males.csv")
           theme_fig <- theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), strip.background = element_blank())
           save_fig <- function(p, name, w, h) {
           ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
           }
           
           # ---- Gene sets and rankings ---------------------------------------------------
           mito <- read_excel("data/genesets/Mouse.MitoCarta3.0.xls", sheet = "C MitoPathways") %>%
           select(term = MitoPathway, symbol = Genes) %>%
           mutate(symbol = trimws(symbol)) %>%
           separate_rows(symbol, sep = ",\\s*") %>%
           filter(!is.na(symbol) & symbol != "")
           sets <- lapply(split(mito$symbol, mito$term), unique)
           sets <- sets[lengths(sets) >= 5 & lengths(sets) <= 500]
           OXPHOS <- grep("^oxphos subunits$", names(sets), value = TRUE, ignore.case = TRUE)   # MitoCarta3.0 OxPhos subunit set
           stopifnot(length(OXPHOS) == 1, all(COMPLEXES %in% names(sets)))
           COMPLEX_COLS <- c(COMPLEX_COLS, setNames("black", OXPHOS))
           cat("MitoPathways tested:", length(sets), "\n")
           
           ranking <- function(file) {
           d <- read.csv(file) %>%
           filter(!is.na(symbol) & symbol != "" & !is.na(LR)) %>%
           mutate(score = sign(logFC) * LR) %>%
           distinct(symbol, .keep_all = TRUE) %>%
           arrange(desc(score))
           setNames(d$score, d$symbol)
           }
           ranks <- lapply(DEA, ranking)
           
           # ---- fgsea --------------------------------------------------------------------
           res <- list()
           for (k in names(ranks)) {
           set.seed(20260729)
           r <- fgsea(pathways = sets, stats = ranks[[k]], minSize = 5, maxSize = 500, eps = 0, nPermSimple = 10000)
           r$leadingEdge <- sapply(r$leadingEdge, paste, collapse = ";")
           res[[k]] <- data.frame(group = k, r)
           write.csv(res[[k]], file.path(OUT_DIR, paste0("fgsea_MitoPathways_", k, ".csv")), row.names = FALSE)
           cat(sprintf("%-8s FDR < 0.05: %d sets | %s NES = %.2f, FDR = %.2g\n", k, sum(r$padj < 0.05),
           OXPHOS, r$NES[r$pathway == OXPHOS], r$padj[r$pathway == OXPHOS]))
           }
           res <- bind_rows(res)
           
           # ---- Fig 3b,e: volcano of MitoPathways ----------------------------------------
           vol <- res %>% filter(group != "Mothers") %>%
           mutate(set = ifelse(pathway %in% names(COMPLEX_COLS), pathway, "Other"),
           set = factor(set, levels = c(names(COMPLEX_COLS), "Other")))
           n_sig <- vol %>% group_by(group) %>% summarise(n = sum(padj < 0.05), .groups = "drop")
           p_vol <- ggplot(vol, aes(NES, -log10(padj))) +
           annotate("rect", xmin = -Inf, xmax = Inf, ymin = -log10(0.05), ymax = Inf, fill = "grey93") +
           geom_point(data = filter(vol, set == "Other"), colour = "grey70", size = 0.8) +
           geom_point(data = filter(vol, set != "Other"), aes(colour = set), size = 1.5) +
           geom_text(data = n_sig, aes(x = -Inf, y = Inf, label = paste0("n = ", n)), hjust = -0.3, vjust = 1.5, size = 2.3) +
           facet_wrap(~ group) +
           scale_colour_manual(values = COMPLEX_COLS, name = NULL) +
           labs(x = "NES", y = expression(-log[10]~FDR)) +
           theme_fig
           save_fig(p_vol, "Fig3be_MitoPathways_volcano", 130, 60)
           
           # ---- S6a,c,e: enrichment plots of OxPhos subunits -----------------------------
           enr <- bind_rows(lapply(names(ranks), function(k) {
           p <- plotEnrichment(sets[[OXPHOS]], ranks[[k]])
           data.frame(group = k, rank = p$data$x, ES = p$data$y)   # running enrichment score from fgsea
           }))
           lab <- res %>% filter(pathway == OXPHOS) %>% mutate(txt = sprintf("NES = %.2f\nq = %.2g", NES, padj))
           enr$group <- factor(enr$group, levels = names(DEA)); lab$group <- factor(lab$group, levels = names(DEA))
           p_enr <- ggplot(enr, aes(rank, ES)) +
           geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
           geom_line(colour = "#4E79A7", linewidth = 0.4) +
           geom_text(data = lab, aes(x = Inf, y = Inf, label = txt), hjust = 1.05, vjust = 1.2, size = 2, inherit.aes = FALSE) +
           facet_wrap(~ group, nrow = 1) +
           labs(x = "Genes ranked by change in MSUS", y = "Enrichment score (OxPhos subunits)") +
           theme_fig
           save_fig(p_enr, "FigS6ace_OxPhos_enrichment", 150, 50)
           
           # ---- S6b,d,f: logFC of OxPhos subunit genes by complex ------------------------
           cx <- stack(sets[COMPLEXES]); names(cx) <- c("symbol", "complex")
           lfc <- bind_rows(lapply(names(DEA), function(k)
           read.csv(DEA[[k]]) %>% filter(symbol %in% sets[[OXPHOS]]) %>% distinct(symbol, .keep_all = TRUE) %>%
           select(symbol, logFC) %>% mutate(group = k))) %>%
           inner_join(cx, by = "symbol") %>%
           mutate(group = factor(group, levels = names(DEA)), complex = sub("Complex ", "C", complex))
           p_lfc <- ggplot(lfc, aes(complex, logFC)) +
           annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "grey93") +
           geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
           geom_jitter(width = 0.15, size = 0.4) +
           facet_wrap(~ group, nrow = 1) +
           labs(x = NULL, y = expression(log[2]~FC~(MSUS/Control))) +
           theme_fig
           save_fig(p_lfc, "FigS6bdf_OxPhos_logFC_by_complex", 150, 50)

