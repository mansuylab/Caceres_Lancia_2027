# Supplementary Figure S2e,f - DNA methylation changes vs transcript changes of the nearest gene
           #
           # Each DMR is assigned to the gene with the nearest transcription start site (annotation of the DMR table).
           # One point per gene: when several DMRs share a gene, the DMR with the largest |methylation difference| is kept.
           # Genes are matched by symbol to the RNA-seq DEA of the same tissue (mothers: Fig 1c model; offspring:
           # sexes pooled, main effect). Inverse = methylation and transcript changes in opposite directions.
           # Statistics per cohort, for all genes and for genes with a promoter DMR: Spearman correlation and a
           # two-sided exact binomial test of the share of inverse pairs against 50%. Genes are the units (exploratory).
           #
           # Input : data/methylation/Annotated_PFC_F1_diff10.csv, data/methylation/Annotated_PFC_F2_diff10.csv
           #         results/fig1/Fig1c_DEA_PFC_mothers.csv            (01_mothers/02_RNAseq_PFC_mothers.R)
           #         results/fig3/DEA/DEA_PFC_offspring_Main.csv        (03_offspring/01_DEA_PFC_offspring.R)
           # Output: results/methylation/DMR_RNA_statistics.csv, DMR_RNA_genes_<cohort>.csv, S2e-f_DMR_vs_RNA.pdf
           
           suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
           
           OUT_DIR <- "results/methylation"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           cohorts <- data.frame(
           name = c("Mothers", "Adult offspring"),
           dmr = c("data/methylation/Annotated_PFC_F1_diff10.csv", "data/methylation/Annotated_PFC_F2_diff10.csv"),
           rna = c("results/fig1/Fig1c_DEA_PFC_mothers.csv", "results/fig3/DEA/DEA_PFC_offspring_Main.csv"))
           
           integrate <- function(i) {
           d <- read.csv(cohorts$dmr[i], check.names = FALSE)
           d <- d[!is.na(d$Gene_Symbol) & d$Gene_Symbol != "", ]
           d <- d[order(-abs(d$meth.diff)), ]; d <- d[!duplicated(d$Gene_Symbol), ]        # one DMR per gene
           r <- read.csv(cohorts$rna[i])
           r <- r[!is.na(r$symbol) & r$symbol != "" & !is.na(r$logFC), ]; r <- r[!duplicated(r$symbol), ]
           m <- merge(d, r[, c("symbol", "logFC", "PValue")], by.x = "Gene_Symbol", by.y = "symbol")
           m$relation <- ifelse(sign(m$meth.diff) != sign(m$logFC), "Inverse", "Same direction")
           m$region <- factor(ifelse(m$Gene_Region == "Promoter", "Promoter", "Elsewhere"), levels = c("Promoter", "Elsewhere"))
           m
           }
           M <- setNames(lapply(seq_len(nrow(cohorts)), integrate), cohorts$name)
           
           stats_of <- function(x) {
           ct <- suppressWarnings(cor.test(x$meth.diff, x$logFC, method = "spearman", exact = FALSE))
           k <- sum(x$relation == "Inverse")
           data.frame(n_genes = nrow(x), spearman_rho = unname(ct$estimate), p_spearman = ct$p.value,
           inverse = k, p_binomial = binom.test(k, nrow(x), 0.5)$p.value)
           }
           st <- do.call(rbind, lapply(names(M), function(k) rbind(
           cbind(cohort = k, subset = "All genes", stats_of(M[[k]])),
           cbind(cohort = k, subset = "Promoter DMR", stats_of(M[[k]][M[[k]]$region == "Promoter", ])))))
           write.csv(st, file.path(OUT_DIR, "DMR_RNA_statistics.csv"), row.names = FALSE)
           for (k in names(M)) write.csv(M[[k]][, c("Gene_Symbol", "meth.diff", "Gene_Region", "logFC", "PValue", "relation")],
           file.path(OUT_DIR, paste0("DMR_RNA_genes_", gsub(" ", "_", k), ".csv")), row.names = FALSE)
           
           # figure: common symmetric axes
           xm <- ceiling(max(abs(unlist(lapply(M, `[[`, "meth.diff")))) / 10) * 10
           ym <- ceiling(max(abs(unlist(lapply(M, `[[`, "logFC")))) * 1.05 * 4) / 4
           panel <- function(k) {
           x <- M[[k]]; s <- st[st$cohort == k, ]
           lab <- sprintf("All: n = %d, rho = %.2f, P = %.3f\nPromoter: n = %d, rho = %.2f, P = %.3f",
           s$n_genes[1], s$spearman_rho[1], s$p_spearman[1], s$n_genes[2], s$spearman_rho[2], s$p_spearman[2])
           ggplot(x, aes(meth.diff, logFC)) +
           annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf, fill = "#BFE0DC", alpha = 0.45) +
           annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#BFE0DC", alpha = 0.45) +
           geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey45") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey45") +
           geom_point(aes(shape = region, fill = region), size = 2, stroke = 0.3, colour = "black") +
           scale_shape_manual(values = c(Promoter = 24, Elsewhere = 21), labels = c("DMR in promoter", "DMR elsewhere"), name = NULL) +
           scale_fill_manual(values = c(Promoter = "#E69F00", Elsewhere = "#7C8DB5"), labels = c("DMR in promoter", "DMR elsewhere"), name = NULL) +
           coord_cartesian(xlim = c(-xm, xm), ylim = c(-ym, ym)) +
           labs(title = k, subtitle = lab, x = "DNA methylation difference (%)", y = expression(log[2]~"FC (RNA)")) +
           theme_classic(base_size = 8) +
           theme(plot.title = element_text(hjust = 0.5, size = 8.5), plot.subtitle = element_text(size = 6.3), axis.text = element_text(colour = "black"))
           }
           fig <- (panel("Mothers") | panel("Adult offspring")) + plot_layout(guides = "collect") +
           plot_annotation(tag_levels = list(c("e", "f"))) & theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))
           ggsave(file.path(OUT_DIR, "S2e-f_DMR_vs_RNA.pdf"), fig, width = 5.4, height = 3.6)
           
           print(st, row.names = FALSE, digits = 3)
           
