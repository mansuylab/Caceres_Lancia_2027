# Supplementary Figure S5b,c - Differential expression in the PFC of adult offspring
           #
           # One model with both sexes (5 Control and 5 MSUS per sex): edgeR,
           # ~ 0 + Group_Sex + SV1..SV4, likelihood-ratio tests. The 4 surrogate variables were
           # estimated with SVA (logCPM, full model ~ Group_Sex, null model ~ 1) and are read
           # from file so the model is reproduced exactly.
           # Contrasts: Females, Males, Main (mean of the two) and Interaction (Females - Males).
           # The DEA tables are the input of the GO, MitoCarta, msVIPER and OxPhos score scripts.
           #
           # Input : data/rnaseq/PFC_offspring_SE.rds   assay "counts"; colData Group, Sex
           #         data/rnaseq/PFC_offspring_SVs.csv  sample, SV1..SV4
           #         data/rnaseq/gene_annotation.csv
           # Output: results/fig3/DEA/
           
           suppressPackageStartupMessages({
           library(SummarizedExperiment); library(edgeR); library(limma); library(dplyr); library(ggplot2)
           })
           
           DATA_DIR <- "data/rnaseq"
           OUT_DIR  <- "results/fig3/DEA"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           se <- readRDS(file.path(DATA_DIR, "PFC_offspring_SE.rds"))
           cd <- as.data.frame(colData(se))
           sv <- read.csv(file.path(DATA_DIR, "PFC_offspring_SVs.csv")); rownames(sv) <- sv$sample
           sv <- as.matrix(sv[colnames(se), grep("^SV", names(sv))])
           stopifnot(!anyNA(sv))
           group_sex <- factor(paste(cd$Group, tolower(cd$Sex), sep = "_"))
           print(table(group_sex))
           
           annot <- read.csv(file.path(DATA_DIR, "gene_annotation.csv"))
           counts <- assay(se, "counts")
           keep <- filterByExpr(counts, group = cd$Group)
           dge <- calcNormFactors(DGEList(counts[keep, ]), method = "TMM")
           cat("Genes tested:", nrow(dge), "\n")
           
           design <- cbind(model.matrix(~ 0 + group_sex), sv)
           colnames(design) <- c(levels(group_sex), colnames(sv))
           dge <- estimateDisp(dge, design)
           fit <- glmFit(dge, design)
           contrasts <- makeContrasts(
           Females     = MSUS_female - Control_female,
           Males       = MSUS_male - Control_male,
           Main        = (MSUS_female - Control_female + MSUS_male - Control_male) / 2,
           Interaction = (MSUS_female - Control_female) - (MSUS_male - Control_male),
           levels = design)
           
           gene_id <- sub("\\..*", "", rownames(dge))
           summary_tab <- list(); dea <- list()
           for (k in colnames(contrasts)) {
           res <- glmLRT(fit, contrast = contrasts[, k])$table
           res <- data.frame(gene_id, symbol = annot$symbol[match(gene_id, annot$gene_id)], res)
           res$FDR <- p.adjust(res$PValue, "BH")
           write.csv(res, file.path(OUT_DIR, paste0("DEA_PFC_offspring_", k, ".csv")), row.names = FALSE)
           dea[[k]] <- res
           summary_tab[[k]] <- data.frame(contrast = k, genes = nrow(res), p05 = sum(res$PValue < 0.05),
           FDR05_down = sum(res$FDR < 0.05 & res$logFC < 0),
           FDR05_up = sum(res$FDR < 0.05 & res$logFC > 0))
           }
           summary_tab <- bind_rows(summary_tab)
           write.csv(summary_tab, file.path(OUT_DIR, "DEA_summary.csv"), row.names = FALSE)
           print(summary_tab, row.names = FALSE)
           
           # ---- S5b,c volcano plots -----------------------------------------------------
           vol <- bind_rows(lapply(c("Females", "Males"), function(k) mutate(dea[[k]], contrast = k)))
           p_lim <- vol %>% group_by(contrast) %>%
           summarise(fdr_line = suppressWarnings(max(PValue[FDR < 0.05])), .groups = "drop")
           n_lab <- summary_tab %>% filter(contrast %in% c("Females", "Males"))
           p <- ggplot(vol, aes(logFC, -log10(PValue))) +
           annotate("rect", xmin = -Inf, xmax = Inf, ymin = -log10(0.05), ymax = Inf, fill = "grey93") +
           geom_rect(data = filter(p_lim, is.finite(fdr_line)), aes(xmin = -Inf, xmax = Inf, ymin = -log10(fdr_line), ymax = Inf),
           inherit.aes = FALSE, fill = "grey80") +
           geom_point(size = 0.3, colour = "grey30") +
           geom_text(data = n_lab, aes(x = -Inf, y = Inf, label = FDR05_down), hjust = -0.5, vjust = 1.5, size = 2.5, inherit.aes = FALSE) +
           geom_text(data = n_lab, aes(x = Inf, y = Inf, label = FDR05_up), hjust = 1.5, vjust = 1.5, size = 2.5, inherit.aes = FALSE) +
           facet_wrap(~ contrast) +
           labs(x = expression(log[2]~fold~change~(MSUS/Control)), y = expression(-log[10]~italic(P))) +
           theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), strip.background = element_blank())
           ggsave(file.path(OUT_DIR, "FigS5bc_volcano_PFC_offspring.pdf"), p, width = 120, height = 60, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, "FigS5bc_volcano_PFC_offspring.png"), p, width = 120, height = 60, units = "mm", dpi = 600, bg = "white")

