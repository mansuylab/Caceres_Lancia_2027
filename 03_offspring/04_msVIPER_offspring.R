# Supplementary Figure S5d,e - Transcription factor activity in the PFC of adult offspring
           #
           # msVIPER with DoRothEA mouse regulons (confidence A and B), genes ranked by
           # sign(logFC) x LR from the per-sex contrasts of 01_DEA_PFC_offspring.R,
           # minsize = 4, adaptive.size = TRUE (as in Figures 1e and 2d-g).
           # Figure: top 10 TFs per sex, -log10(FDR) signed by NES; grey area FDR < 0.05.
           #
           # Input : results/fig3/DEA/DEA_PFC_offspring_<Females|Males>.csv
           # Output: results/fig3/msVIPER/
           
           suppressPackageStartupMessages({ library(viper); library(dorothea); library(dplyr); library(ggplot2) })
           
           OUT_DIR <- "results/fig3/msVIPER"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           data(dorothea_mm, package = "dorothea")
           regulons <- df2regulon(filter(dorothea_mm, confidence %in% c("A", "B")))
           
           tf <- list()
           for (sex in c("Females", "Males")) {
           dea <- read.csv(file.path("results/fig3/DEA", paste0("DEA_PFC_offspring_", sex, ".csv"))) %>%
           filter(!is.na(symbol) & symbol != "" & !is.na(LR)) %>%
           mutate(score = sign(logFC) * LR) %>% arrange(desc(score)) %>% filter(!duplicated(symbol))
           mrs <- msviper(setNames(dea$score, dea$symbol), regulons, minsize = 4, adaptive.size = TRUE, verbose = FALSE)
           r <- summary(mrs, mrs = length(mrs$es$nes))
           tf[[sex]] <- data.frame(sex, TF = rownames(r), r)
           cat(sex, ": regulons tested", nrow(r), "| FDR < 0.05:", sum(r$FDR < 0.05), "\n")
           }
           tf <- bind_rows(tf)
           write.csv(tf, file.path(OUT_DIR, "msviper_PFC_offspring.csv"), row.names = FALSE)
           
           top <- tf %>% group_by(sex) %>% slice_min(p.value, n = 10, with_ties = FALSE) %>% ungroup() %>%
           mutate(score = sign(NES) * -log10(FDR), dir = ifelse(NES > 0, "Up", "Down"), key = paste(sex, toupper(TF))) %>%
           arrange(sex, score) %>% mutate(key = factor(key, levels = key))
           lim <- max(abs(top$score)) * 1.05
           p <- ggplot(top, aes(score, key, fill = dir)) +
           annotate("rect", xmin = -Inf, xmax = log10(0.05), ymin = -Inf, ymax = Inf, fill = "grey92") +
           annotate("rect", xmin = -log10(0.05), xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey92") +
           geom_col(width = 0.7) +
           geom_vline(xintercept = 0, linewidth = 0.3) +
           facet_wrap(~ sex, scales = "free_y", nrow = 1) +
           scale_y_discrete(labels = function(x) sub("^[A-Za-z]+ ", "", x)) +
           scale_x_continuous(limits = c(-lim, lim)) +
           scale_fill_manual(values = c(Down = "#8C8C8C", Up = "#E08A2E"), guide = "none") +
           labs(x = expression(Signed~-log[10]~FDR), y = NULL) +
           theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), strip.background = element_blank())
           ggsave(file.path(OUT_DIR, "FigS5de_msviper_top10.pdf"), p, width = 100, height = 55, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, "FigS5de_msviper_top10.png"), p, width = 100, height = 55, units = "mm", dpi = 600, bg = "white")

