# Figure 2a,b - Rank-rank hypergeometric overlap (RRHO) between placenta and fetal brain
           #
           # For each sex, genes present in both tissues are ranked by sign(logFC) x LR (DEA of
           # 01_DEA_placenta_fetalbrain.R). In each quadrant (Down/Up in placenta x Down/Up in
           # fetal brain) the overlap between the top-n genes of each tissue is tested with a
           # one-sided hypergeometric test, in steps of round(sqrt(number of genes)).
           # The map is descriptive: p-values are not corrected and genes are not independent.
           #
           # Input : results/fig2/DEA/DEA_<tissue>_<Females|Males>.csv
           # Output: results/fig2/RRHO/
           
           suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
           
           DEA_DIR <- "results/fig2/DEA"
           OUT_DIR <- "results/fig2/RRHO"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           read_metric <- function(tissue, sex) {
           d <- read.csv(file.path(DEA_DIR, paste0("DEA_", tissue, "_", sex, ".csv"))) %>%
           filter(!is.na(symbol) & symbol != "") %>%
           filter(!duplicated(symbol))
           setNames(sign(d$logFC) * d$LR, d$symbol)
           }
           
           # rank within each direction: 1 = most extreme gene of that direction
           ext_rank <- function(m, up) {
           e <- integer(length(m))
           e[up]  <- rank(-m[up],  ties.method = "first")
           e[!up] <- rank( m[!up], ties.method = "first")
           e
           }
           steps <- function(n, step) { t <- seq(step, n, by = step); if (tail(t, 1) < n) t <- c(t, n); t }
           
           rrho <- function(mx, my) {
           N <- length(mx); step <- round(sqrt(N)); gap <- 0.03 * N
           up_x <- mx > 0; up_y <- my > 0
           ex <- ext_rank(mx, up_x); ey <- ext_rank(my, up_y)
           grid <- list()
           for (dx in c("Down", "Up")) for (dy in c("Down", "Up")) {
           in_x <- if (dx == "Up") up_x else !up_x
           in_y <- if (dy == "Up") up_y else !up_y
           tx <- steps(sum(in_x), step); ty <- steps(sum(in_y), step)
           sel <- in_x & in_y
           bx <- findInterval(ex[sel], tx, left.open = TRUE) + 1
           by <- findInterval(ey[sel], ty, left.open = TRUE) + 1
           ov <- unclass(table(factor(bx, levels = seq_along(tx)), factor(by, levels = seq_along(ty))))
           ov <- t(apply(apply(ov, 2, cumsum), 1, cumsum))        # overlap of the top-tx and top-ty genes
           if (length(ty) == 1) ov <- t(ov)
           M <- matrix(tx, length(tx), length(ty)); K <- matrix(ty, length(tx), length(ty), byrow = TRUE)
           mlp <- pmax(0, -phyper(ov - 1, M, N - M, K, lower.tail = FALSE, log.p = TRUE) / log(10))
           ix <- as.vector(row(M)); iy <- as.vector(col(M))
           sx <- if (dx == "Up") 1 else -1; sy <- if (dy == "Up") 1 else -1
           grid[[paste(dx, dy)]] <- data.frame(
           quadrant = paste0("Placenta ", dx, " / Fetal brain ", dy),
           top_placenta = tx[ix], top_fetalbrain = ty[iy], overlap = as.vector(ov),
           expected = as.vector(M * K / N), mlog10p = as.vector(mlp),
           xmin = sx * (gap + sum(in_x) - c(0, tx)[ix]), xmax = sx * (gap + sum(in_x) - tx[ix]),
           ymin = sy * (gap + sum(in_y) - c(0, ty)[iy]), ymax = sy * (gap + sum(in_y) - ty[iy]))
           }
           list(grid = bind_rows(grid), N = N, step = step, rho = cor(mx, my, method = "spearman"))
           }
           
           all_grid <- list(); summ <- list()
           for (sex in c("Females", "Males")) {
           pl <- read_metric("Placenta", sex); fb <- read_metric("FetalBrain", sex)
           shared <- intersect(names(pl), names(fb))
           r <- rrho(pl[shared], fb[shared])
           all_grid[[sex]] <- cbind(sex, r$grid)
           s <- r$grid %>% group_by(quadrant) %>% slice_max(mlog10p, n = 1, with_ties = FALSE) %>%
           ungroup() %>% select(quadrant, max_mlog10p = mlog10p, top_placenta, top_fetalbrain, overlap, expected)
           summ[[sex]] <- cbind(sex, genes = r$N, step = r$step, spearman_rho = r$rho, s)
           }
           all_grid <- bind_rows(all_grid); summ <- bind_rows(summ)
           write.csv(all_grid, file.path(OUT_DIR, "RRHO_grid.csv"), row.names = FALSE)
           write.csv(summ, file.path(OUT_DIR, "RRHO_quadrant_summary.csv"), row.names = FALSE)
           print(summ, row.names = FALSE, digits = 3)
           
           # ---- Figure -----------------------------------------------------------------
           p <- ggplot(all_grid) +
           geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = mlog10p, colour = mlog10p),
           linewidth = 0.05) +
           geom_hline(yintercept = 0, colour = "white", linewidth = 0.4) +
           geom_vline(xintercept = 0, colour = "white", linewidth = 0.4) +
           scale_fill_gradientn(colours = c("#00007F", "blue", "#007FFF", "cyan", "#7FFF7F", "yellow", "#FF7F00", "red", "#7F0000"),
           aesthetics = c("fill", "colour"), name = expression(-log[10]~italic(P))) +
           facet_wrap(~ sex) +
           coord_fixed() +
           labs(x = "Placenta (down \u2190 \u2192 up in MSUS)", y = "Fetal brain (down \u2190 \u2192 up in MSUS)") +
           theme_minimal(base_size = 7) +
           theme(panel.grid = element_blank(), axis.text = element_blank(), strip.text = element_text(size = 7))
           ggsave(file.path(OUT_DIR, "Fig2ab_RRHO.pdf"), p, width = 120, height = 65, units = "mm", device = cairo_pdf)
           ggsave(file.path(OUT_DIR, "Fig2ab_RRHO.png"), p, width = 120, height = 65, units = "mm", dpi = 600, bg = "white")

