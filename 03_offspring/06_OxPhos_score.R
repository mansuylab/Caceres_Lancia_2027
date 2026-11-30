# OxPhos score of the PFC of adult offspring (input of Figure 3i and Supplementary Figure S7)
           #
           # logCPM within each sex from the unfiltered gene counts (all genes from tximport; TMM computed
           # within sex; prior count 1). Genes are then restricted to those tested in the DEA.
           # Per animal: mean z-score (per gene, within sex) of the MitoCarta3.0 "OXPHOS subunits" genes,
           # z-scored again within sex.
           #
           # Input : data/rnaseq/PFC_offspring_counts_unfiltered.rds (gene x sample counts, tximport)
           #         data/rnaseq/PFC_offspring_SE.rds (sample sex and group; genes tested in the DEA)
           #         data/rnaseq/gene_annotation.csv, data/genesets/Mouse.MitoCarta3.0.xls
           # Output: results/fig3/OxPhos_score/OxPhos_score_PFC_offspring.csv
           
           suppressPackageStartupMessages({ library(SummarizedExperiment); library(edgeR); library(readxl) })
           
           OUT_DIR <- "results/fig3/OxPhos_score"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           mito <- read_excel("data/genesets/Mouse.MitoCarta3.0.xls", sheet = "C MitoPathways")
           oxphos <- trimws(strsplit(mito$Genes[tolower(mito$MitoPathway) == "oxphos subunits"], ",")[[1]])
           
           se <- readRDS("data/rnaseq/PFC_offspring_SE.rds")
           counts <- readRDS("data/rnaseq/PFC_offspring_counts_unfiltered.rds")
           annot <- read.csv("data/rnaseq/gene_annotation.csv")
           score <- list()
           for (sx in c("female", "male")) {
           cols <- colnames(se)[tolower(se$Sex) == sx]
           m <- cpm(calcNormFactors(DGEList(counts[, cols])), log = TRUE, prior.count = 1)
           m <- m[rownames(m) %in% rownames(se), ]                       # genes tested in the DEA
           sym <- annot$symbol[match(sub("\\..*", "", rownames(m)), annot$gene_id)]
           keep <- !is.na(sym) & !duplicated(sym); m <- m[keep, ]; rownames(m) <- sym[keep]
           z <- t(scale(t(m[intersect(oxphos, rownames(m)), ])))
           v <- colMeans(z, na.rm = TRUE)
           score[[sx]] <- data.frame(sample_id = names(v), sex = sx, Group = se$Group[match(names(v), colnames(se))],
           n_genes = nrow(z), OXPHOS_score = as.numeric(scale(v)))
           }
           score <- do.call(rbind, score)
           write.csv(score, file.path(OUT_DIR, "OxPhos_score_PFC_offspring.csv"), row.names = FALSE)
           cat("OXPHOS subunit genes used:", unique(score$n_genes), "\n")

