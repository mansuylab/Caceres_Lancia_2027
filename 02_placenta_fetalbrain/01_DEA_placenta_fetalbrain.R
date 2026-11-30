# Figure 2 - Differential expression in placenta and fetal brain (GD18, 20 fetuses per tissue)
           #
           # One model per tissue with both sexes: edgeR, ~ 0 + Group_Sex + PC1, likelihood-ratio tests.
           # PC1 is the first principal component of logCPM (stored in the input object), scaled.
           # Contrasts: Females (MSUS - Control in females), Males, Main (mean of the two) and
           # Interaction (Females - Males).
           # The DEA tables are the input of the Hallmark, RRHO and msVIPER scripts of Figure 2.
           #
           # Input : data/rnaseq/Placenta_SE.rds, data/rnaseq/FetalBrain_SE.rds
           #           SummarizedExperiment with assay "counts" and colData Group, Sex, logCPM_PC1
           #         data/rnaseq/gene_annotation.csv   gene_id (Ensembl), symbol
           # Output: results/fig2/DEA/
           
           suppressPackageStartupMessages({ library(SummarizedExperiment); library(edgeR); library(limma) })
           
           DATA_DIR <- "data/rnaseq"
           OUT_DIR  <- "results/fig2/DEA"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           TISSUES  <- c(Placenta = "Placenta_SE.rds", FetalBrain = "FetalBrain_SE.rds")
           
           annot <- read.csv(file.path(DATA_DIR, "gene_annotation.csv"))
           annot$gene_id <- sub("\\..*", "", annot$gene_id)
           
           summary_tab <- list()
           for (tissue in names(TISSUES)) {
           se <- readRDS(file.path(DATA_DIR, TISSUES[[tissue]]))
           cd <- as.data.frame(colData(se))
           group_sex <- factor(paste(cd$Group, tolower(cd$Sex), sep = "_"))
           pc1 <- as.numeric(scale(cd$logCPM_PC1))
           cat("\n=====", tissue, "=====\n"); print(table(group_sex))
           
           counts <- assay(se, "counts")
           keep <- filterByExpr(counts, group = cd$Group)
           dge <- calcNormFactors(DGEList(counts[keep, ]), method = "TMM")
           cat("Genes tested:", nrow(dge), "\n")
           
           design <- model.matrix(~ 0 + group_sex + pc1)
           colnames(design) <- c(levels(group_sex), "PC1")
           dge <- estimateDisp(dge, design)
           fit <- glmFit(dge, design)
           
           contrasts <- makeContrasts(
           Females     = MSUS_female - Control_female,
           Males       = MSUS_male - Control_male,
           Main        = (MSUS_female - Control_female + MSUS_male - Control_male) / 2,
           Interaction = (MSUS_female - Control_female) - (MSUS_male - Control_male),
           levels = design)
           
           gene_id <- sub("\\..*", "", rownames(dge))
           for (k in colnames(contrasts)) {
           res <- glmLRT(fit, contrast = contrasts[, k])$table
           res <- data.frame(gene_id, symbol = annot$symbol[match(gene_id, annot$gene_id)], res)
           res$FDR <- p.adjust(res$PValue, "BH")
           write.csv(res, file.path(OUT_DIR, paste0("DEA_", tissue, "_", k, ".csv")), row.names = FALSE)
           summary_tab[[paste(tissue, k)]] <- data.frame(tissue, contrast = k, genes = nrow(res),
           p05 = sum(res$PValue < 0.05), FDR05 = sum(res$FDR < 0.05))
           }
           }
           summary_tab <- do.call(rbind, summary_tab)
           write.csv(summary_tab, file.path(OUT_DIR, "DEA_summary.csv"), row.names = FALSE)
           print(summary_tab, row.names = FALSE)

