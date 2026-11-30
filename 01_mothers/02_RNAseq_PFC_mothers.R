# Figure 1c-e - RNA-seq of the PFC of gestating mothers (GD18, 5 Control vs 5 MSUS)
           #
           # 1c Differential expression: edgeR, ~ Group + SV1 + SV2 + SV3, likelihood-ratio test.
           #    The 3 surrogate variables are those estimated with SVA and stored in the
           #    colData of the input object, so the model is reproduced exactly.
           # 1d GO biological processes (MSigDB C5 GO:BP): CAMERA on voom with the same
           #    design (default inter-gene correlation 0.01).
           # 1e Transcription-factor activity: msVIPER with DoRothEA mouse regulons
           #    (confidence A and B), genes ranked by sign(logFC) x LR, minsize = 4.
           #
           # Input : data/rnaseq/PFC_mothers_SE.rds   SummarizedExperiment with assay "counts" and
           #                                          colData columns Group (Control/MSUS) and SV1-SV3
           #         data/rnaseq/gene_annotation.csv   gene_id (Ensembl), symbol
           # Output: results/fig1/
           
           suppressPackageStartupMessages({
           library(SummarizedExperiment); library(edgeR); library(limma)
           library(msigdbr); library(viper); library(dorothea)
           library(dplyr); library(ggplot2); library(ggrepel)
           })
           
           # ---- Paths and style --------------------------------------------------------
           DATA_DIR <- "data/rnaseq"
           OUT_DIR  <- "results/fig1"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           FDR_GENE <- 0.05   # DEGs
           FDR_SET  <- 0.05   # GO terms and regulons shown
           COLS <- c(Down = "#3B6FB6", Up = "#B5443A", ns = "grey75")
           theme_fig <- theme_classic(base_size = 7) +
           theme(axis.text = element_text(colour = "black"), legend.title = element_blank())
           save_fig <- function(p, name, w, h) {
           ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
           }
           
           # ---- Data -------------------------------------------------------------------
           se <- readRDS(file.path(DATA_DIR, "PFC_mothers_SE.rds"))
           cd <- as.data.frame(colData(se))
           cd$Group <- factor(cd$Group, levels = c("Control", "MSUS"))
           sv <- grep("^SV[0-9]+$", names(cd), value = TRUE)
           stopifnot(length(sv) == 3)
           print(table(cd$Group))
           
           annot <- read.csv(file.path(DATA_DIR, "gene_annotation.csv"))
           gene_id <- sub("\\..*", "", rownames(se))
           symbol  <- annot$symbol[match(gene_id, sub("\\..*", "", annot$gene_id))]
           
           design <- model.matrix(reformulate(c("Group", sv)), data = cd)
           dge <- calcNormFactors(DGEList(assay(se, "counts")))
           cat("Genes tested:", nrow(dge), "\n")
           
           # ---- 1c Differential expression ---------------------------------------------
           dge <- estimateDisp(dge, design)
           lrt <- glmLRT(glmFit(dge, design), coef = "GroupMSUS")
           dea <- data.frame(gene_id, symbol, lrt$table)
           dea$FDR <- p.adjust(dea$PValue, "BH")
           dea <- arrange(dea, PValue)
           write.csv(dea, file.path(OUT_DIR, "Fig1c_DEA_PFC_mothers.csv"), row.names = FALSE)
           cat("DEGs FDR <", FDR_GENE, ":", sum(dea$FDR < FDR_GENE),
           "| up:", sum(dea$FDR < FDR_GENE & dea$logFC > 0), "| down:", sum(dea$FDR < FDR_GENE & dea$logFC < 0), "\n")
           
           dea$dir <- ifelse(dea$FDR >= FDR_GENE, "ns", ifelse(dea$logFC > 0, "Up", "Down"))
           p_volcano <- ggplot(dea, aes(logFC, -log10(PValue), colour = dir)) +
           geom_point(size = 0.4) +
           geom_text_repel(data = filter(dea, dir != "ns"), aes(label = symbol), size = 2, colour = "black",
           fontface = "italic", segment.size = 0.2, max.overlaps = Inf) +
           scale_colour_manual(values = COLS, guide = "none") +
           labs(x = expression(log[2]~fold~change~(MSUS/Control)), y = expression(-log[10]~italic(P))) +
           theme_fig
           save_fig(p_volcano, "Fig1c_volcano_PFC_mothers", 70, 65)
           
           # ---- 1d GO:BP with CAMERA ----------------------------------------------------
           v <- voom(dge, design)
           rownames(v$E) <- ifelse(is.na(symbol) | symbol == "", gene_id, symbol)
           go <- tryCatch(msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP"),
           error = function(e) msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP"))
           go_sets <- split(go$gene_symbol, go$gs_name)
           cam <- camera(v, ids2indices(go_sets, rownames(v)), design, contrast = "GroupMSUS")
           cam <- data.frame(term = rownames(cam), cam)
           write.csv(cam, file.path(OUT_DIR, "Fig1d_GOBP_camera_PFC_mothers.csv"), row.names = FALSE)
           cat("GO:BP terms FDR <", FDR_SET, ":", sum(cam$FDR < FDR_SET), "\n")
           
           go_plot <- cam %>%
           filter(FDR < FDR_SET) %>%
           mutate(score = ifelse(Direction == "Up", 1, -1) * -log10(PValue),
           term  = tools::toTitleCase(tolower(gsub("_", " ", sub("^GOBP_", "", term))))) %>%
           arrange(score) %>%
           mutate(term = factor(term, levels = term))
           p_go <- ggplot(go_plot, aes(score, term, fill = ifelse(score > 0, "Up", "Down"))) +
           geom_col(width = 0.7) +
           geom_vline(xintercept = 0, linewidth = 0.3) +
           scale_fill_manual(values = COLS, guide = "none") +
           labs(x = expression(Signed~-log[10]~italic(P)), y = NULL) +
           theme_fig
           save_fig(p_go, "Fig1d_GOBP_camera_PFC_mothers", 110, 20 + 4 * nrow(go_plot))
           
           # ---- 1e msVIPER with DoRothEA ------------------------------------------------
           data(dorothea_mm, package = "dorothea")
           regulons <- df2regulon(filter(dorothea_mm, confidence %in% c("A", "B")))
           
           ranking <- dea %>%
           filter(!is.na(symbol) & symbol != "") %>%
           mutate(score = sign(logFC) * LR) %>%
           arrange(desc(score)) %>%
           distinct(symbol, .keep_all = TRUE)
           ranking <- setNames(ranking$score, ranking$symbol)
           
           mrs <- msviper(ranking, regulons, minsize = 4, adaptive.size = TRUE, verbose = FALSE)
           tf <- summary(mrs, mrs = length(mrs$es$nes))
           tf <- data.frame(TF = rownames(tf), tf)
           write.csv(tf, file.path(OUT_DIR, "Fig1e_msviper_PFC_mothers.csv"), row.names = FALSE)
           cat("Regulons tested:", nrow(tf), "| FDR <", FDR_SET, ":", sum(tf$FDR < FDR_SET), "\n")
           
           tf_plot <- tf %>%
           filter(FDR < FDR_SET) %>%
           arrange(NES) %>%
           mutate(TF = factor(toupper(TF), levels = toupper(TF)))
           p_tf <- ggplot(tf_plot, aes(NES, TF, fill = ifelse(NES > 0, "Up", "Down"))) +
           geom_col(width = 0.7) +
           geom_vline(xintercept = 0, linewidth = 0.3) +
           scale_fill_manual(values = COLS, guide = "none") +
           labs(x = "Normalized enrichment score (msVIPER)", y = NULL) +
           theme_fig
           save_fig(p_tf, "Fig1e_msviper_PFC_mothers", 60, 20 + 4 * nrow(tf_plot))

