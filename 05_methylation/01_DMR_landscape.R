# Supplementary Figure S2a-d - Differentially methylated regions in the PFC of mothers and adult offspring
           #
           # DMRs: 500-bp tiles with |methylation difference| >= 10% and q < 0.05 (methylKit; RRBS pipeline not included here).
           # (a) number of DMRs with higher / lower DNA methylation in MSUS; (b-d) share of DMRs by gene region,
           # CpG context and ENCODE cCRE class. DMRs with a combined cCRE label (e.g. "pELS | PLS") count equally
           # towards each of their classes.
           #
           # Input : data/methylation/Annotated_PFC_F1_diff10.csv (mothers), data/methylation/Annotated_PFC_F2_diff10.csv (offspring)
           #         columns meth.diff (MSUS - Control, %), qvalue, Gene_Region, CGI_Category, ENCODE_cCRE
           # Output: results/methylation/S2a-d_DMR_landscape.pdf, results/methylation/DMR_counts.csv
           
           suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
           
           OUT_DIR <- "results/methylation"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           files <- c("Mothers" = "data/methylation/Annotated_PFC_F1_diff10.csv",
           "Adult offspring" = "data/methylation/Annotated_PFC_F2_diff10.csv")
           dmr <- do.call(rbind, lapply(names(files), function(k) {
           x <- read.csv(files[[k]], check.names = FALSE)
           data.frame(cohort = k, meth.diff = x$meth.diff, q = x$qvalue, region = x$Gene_Region, cgi = x$CGI_Category, ccre = x$ENCODE_cCRE)
           }))
           dmr$cohort <- factor(dmr$cohort, levels = names(files))
           stopifnot(all(abs(dmr$meth.diff) >= 10), all(dmr$q < 0.05))
           
           # (a) counts
           dmr$dir <- factor(ifelse(dmr$meth.diff > 0, "Higher in MSUS", "Lower in MSUS"), levels = c("Higher in MSUS", "Lower in MSUS"))
           cnt <- as.data.frame(table(cohort = dmr$cohort, dir = dmr$dir))
           write.csv(cnt, file.path(OUT_DIR, "DMR_counts.csv"), row.names = FALSE)
           
           # (b-d) composition
           region_lev <- c("Promoter", "5'UTR", "Exon", "Intron", "3'UTR", "Intergenic")
           cgi_lev <- c("CGI", "Shore", "Shelf", "Open Sea")
           ccre_lev <- c("PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "CA", "TF", "No-cCRE")
           share <- function(lab, lev, na_to = NA) {        # % of regions per class; combined labels split equally
           do.call(rbind, lapply(levels(dmr$cohort), function(k) {
           l <- as.character(lab[dmr$cohort == k]); l[l %in% ""] <- NA
           if (is.na(na_to)) l <- l[!is.na(l)] else l[is.na(l)] <- na_to
           parts <- lapply(strsplit(l, " | ", fixed = TRUE), trimws)
           cls <- unlist(parts); w <- unlist(lapply(parts, function(p) rep(1 / length(p), length(p))))
           stopifnot(all(cls %in% lev))
           s <- tapply(w, factor(cls, levels = lev), sum); s[is.na(s)] <- 0
           data.frame(cohort = k, class = factor(lev, levels = lev), share = 100 * as.numeric(s) / sum(s))
           }))
           }
           comp <- list(region = share(dmr$region, region_lev), cgi = share(dmr$cgi, cgi_lev), ccre = share(dmr$ccre, ccre_lev, na_to = "No-cCRE"))
           for (k in names(comp)) comp[[k]]$cohort <- factor(comp[[k]]$cohort, levels = names(files))
           
           # figure
           th <- theme_classic(base_size = 8) +
           theme(axis.text = element_text(colour = "black", size = 7), axis.text.x = element_text(angle = 30, hjust = 1),
           legend.title = element_blank(), legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6.5))
           pa <- ggplot(cnt, aes(cohort, Freq, fill = dir)) +
           geom_col(position = position_dodge(0.75), width = 0.7, colour = "grey20", linewidth = 0.25) +
           geom_text(aes(label = Freq), position = position_dodge(0.75), vjust = -0.4, size = 2.3) +
           scale_fill_manual(values = c("Higher in MSUS" = "#E69F00", "Lower in MSUS" = "#7F7F7F")) +
           scale_y_continuous(expand = expansion(mult = c(0, 0.12))) + labs(x = NULL, y = "DMRs") +
           th + theme(legend.position = "top", legend.direction = "vertical")
           stack <- function(d, pal) ggplot(d, aes(cohort, share, fill = class)) +
           geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
           scale_fill_manual(values = pal) + scale_y_continuous(expand = c(0, 0)) + labs(x = NULL, y = "Share of DMRs (%)") + th
           pb <- stack(comp$region, setNames(RColorBrewer::brewer.pal(6, "Set2"), region_lev))
           pc <- stack(comp$cgi, setNames(RColorBrewer::brewer.pal(4, "Dark2"), cgi_lev))
           pd <- stack(comp$ccre, c("PLS" = "#E41A1C", "pELS" = "#F28E2B", "dELS" = "#F2C94C", "CA-H3K4me3" = "#FF9DA7", "CA-CTCF" = "#4E79A7",
           "CA-TF" = "#9C755F", "CA" = "#59A14F", "TF" = "#B07AA1", "No-cCRE" = "#D9D9D9"))
           fig <- (pa | pb | pc | pd) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 10))
           ggsave(file.path(OUT_DIR, "S2a-d_DMR_landscape.pdf"), fig, width = 9, height = 3)
           
           print(cnt)
           for (k in names(comp)) { cat("\n", k, "(% of DMRs)\n"); print(round(xtabs(share ~ class + cohort, comp[[k]]), 1)) }

