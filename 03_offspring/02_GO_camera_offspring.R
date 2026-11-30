# Figure 3a,d - GO biological processes in the PFC of adult offspring (CAMERA)
           #
           # voom on all 20 samples with the design ~ 0 + Group_Sex + SV1..SV4 (surrogate
           # variables stored in the colData of the input object), contrasts MSUS - Control
           # within each sex, CAMERA with MSigDB C5 GO:BP (default inter-gene correlation 0.01),
           # as for the mothers (Figure 1d).
           # Figure: top 10 terms per sex by P; light circles lower, dark circles higher
           # expression in MSUS; grey area FDR < 0.05.
           #
           # Input : data/rnaseq/PFC_offspring_SE.rds (assay counts; colData Group, Sex, SV1..SV4)
           #         data/rnaseq/gene_annotation.csv
           # Output: results/fig3/GO/
           
           suppressPackageStartupMessages({
           library(SummarizedExperiment); library(edgeR); library(limma); library(msigdbr)
           library(dplyr); library(ggplot2)
           })
           
           DATA_DIR <- "data/rnaseq"
           OUT_DIR  <- "results/fig3/GO"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           se <- readRDS(file.path(DATA_DIR, "PFC_offspring_SE.rds"))
           cd <- as.data.frame(colData(se))
           cd$Group_Sex <- paste(cd$Group, tolower(cd$Sex), sep = "_")
           sv <- grep("^SV[0-9]+$", names(cd), value = TRUE)
           stopifnot(length(sv) == 4)
           design <- model.matrix(reformulate(c("0 + Group_Sex", sv)), data = cd)
           colnames(design) <- sub("^Group_Sex", "", colnames(design))
           contrasts <- makeContrasts(Females = MSUS_female - Control_female,
           Males   = MSUS_male - Control_male, levels = design)
           
           v <- voom(calcNormFactors(DGEList(assay(se, "counts"))), design)
           annot <- read.csv(file.path(DATA_DIR, "gene_annotation.csv"))
           gene_id <- sub("\\..*", "", rownames(v))
           symbol <- annot$symbol[match(gene_id, annot$gene_id)]
           rownames(v$E) <- ifelse(is.na(symbol) | symbol == "", gene_id, symbol)
           
           go <- tryCatch(msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP"),
           error = function(e) msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP"))
           idx <- ids2indices(split(go$gene_symbol, go$gs_name), rownames(v))
           
           res <- list()
           for (k in colnames(contrasts)) {
           cam <- camera(v, idx, design, contrast = contrasts[, k])
           cam <- data.frame(sex = k, term = rownames(cam), cam)
           write.csv(cam, file.path(OUT_DIR, paste0("GOBP_camera_PFC_offspring_", k, ".csv")), row.names = FALSE)
           cat(k, ": GO:BP terms with FDR < 0.05 =", sum(cam$FDR < 0.05), "\n")
           res[[k]] <- head(cam[order(cam$PValue), ], 10)
           }
           
           top <- bind_rows(res) %>%
           mutate(label = tools::toTitleCase(tolower(gsub("_", " ", sub("^GOBP_", "", term)))),
           mlogp = -log10(PValue), key = paste(sex, label)) %>%
           group_by(sex) %>% arrange(mlogp, .by_group = TRUE) %>% ungroup() %>%
           mutate(key = factor(key, levels = key))
           fdr_line <- top %>% group_by(sex) %>%
           summarise(x = if (any(FDR < 0.05)) min(mlogp[FDR < 0.05]) else Inf, .groups = "drop")
           
           p <- ggplot(top, aes(mlogp, key)) +
           geom_rect(data = fdr_line, aes(xmin = x, xmax = Inf, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
           geom_segment(aes(x = 0, xend = mlogp, yend = key), colour = "grey40", linewidth = 0.3) +
           geom_point(aes(fill = Direction), shape = 21, size = 2, stroke = 0.3) +
           facet_wrap(~ sex, scales = "free_y", ncol = 1) +
           scale_y_discrete(labels = function(x) sub("^[A-Za-z]+ ", "", x)) +
           scale_fill_manual(values = c(Down = "grey85", Up = "grey25"), name = NULL) +
           labs(x = expression(-log[10]~italic(P)), y = NULL) +
           theme_classic(base_size = 7) +
           theme(axis.text = element_text(colour = "black"), strip.background = element_blank())
           ggsave(file.path(OUT_DIR, "Fig3ad_GOBP_camera.pdf"), p, width = 110, height = 100, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, "Fig3ad_GOBP_camera.png"), p, width = 110, height = 100, units = "mm", dpi = 600, bg = "white")

