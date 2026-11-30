# Social-test variables: MSUS vs Control per sex (Supplementary Figure S7a,d)
           #
           # Model per sex and variable (all 101 animals): y ~ day + MSUS + (1 | litter) + (1 | cage),
           # Kenward-Roger SE and df. Standardised effect = estimate / sqrt(sum of variance components).
           # Multiple testing: Holm over the 6 social variables and BH over all 7, per sex.
           #
           # Input : results/behaviour/behaviour_animal_values.csv
           # Output: results/behaviour/MSUS_vs_Control_per_sex.csv, results/behaviour/S7_MSUS_vs_Control.pdf
           
           suppressPackageStartupMessages({ library(data.table); library(lme4); library(pbkrtest); library(ggplot2) })
           
           OUT_DIR <- "results/behaviour"
           d <- fread(file.path(OUT_DIR, "behaviour_animal_values.csv"))
           
           spec <- data.table(
           variable = c("social_zone_time_pct", "social_preference_index", "social_zone_entries", "social_bout_median_s",
           "latency_first_social_s", "interaction_time_s", "total_distance_px"),
           label = c("Time in zone (%)", "Preference index", "Entries into zone", "Median visit duration (s)",
           "Latency to first entry (s)", "Interaction time (s)", "Distance travelled (px)"),
           transform = c("identity", "identity", "log", "log", "log1p", "log1p", "log"))
           
           fit_sex <- function(y, sx) {
           dd <- copy(d)[, yy := y][sex == sx & is.finite(yy)]
           dd[, `:=`(day_f = factor(day), litter_f = factor(litter), cage_f = factor(cage), msus = as.numeric(condition == "MSUS"))]
           m <- suppressMessages(suppressWarnings(lmer(yy ~ day_f + msus + (1 | litter_f) + (1 | cage_f), data = dd)))
           b <- fixef(m); L <- matrix(as.numeric(names(b) == "msus"), nrow = 1)
           V0 <- as.matrix(vcov(m)); Vkr <- vcovAdj(m)
           se <- sqrt(as.numeric(L %*% as.matrix(Vkr) %*% t(L))); df <- as.numeric(Lb_ddf(L, V0, Vkr))
           est <- b[["msus"]]; tq <- qt(0.975, df); sd_tot <- sqrt(sum(as.data.frame(VarCorr(m))$vcov))
           data.table(sex = sx, n = nrow(dd), est = est, lo = est - tq * se, hi = est + tq * se, df = df,
           p = 2 * pt(-abs(est / se), df), std = est / sd_tot, std_lo = (est - tq * se) / sd_tot,
           std_hi = (est + tq * se) / sd_tot)
           }
           res <- rbindlist(lapply(c("Female", "Male"), function(sx) rbindlist(lapply(seq_len(nrow(spec)), function(i) {
           x <- d[[spec$variable[i]]]
           x <- switch(spec$transform[i], identity = x, log = log(x), log1p = log1p(x)); x[!is.finite(x)] <- NA
           cbind(spec[i], fit_sex(x, sx))
           }))))
           res[variable != "total_distance_px", p_holm_social6 := p.adjust(p, "holm"), by = sex]
           res[, p_BH_all7 := p.adjust(p, "BH"), by = sex]
           fwrite(res, file.path(OUT_DIR, "MSUS_vs_Control_per_sex.csv"))
           
           res[, label := factor(label, levels = rev(spec$label))]
           res[, sex_lab := sprintf("%s (n = %d)", sex, n)]
           g <- ggplot(res, aes(std, label)) +
           geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
           geom_linerange(aes(xmin = std_lo, xmax = std_hi), colour = "grey30") +
           geom_point(colour = "#E04B4B", size = 1.8) +
           facet_wrap(~ sex_lab) +
           labs(x = "MSUS - Control (standardised, 95% CI)", y = NULL) +
           theme_classic(base_size = 8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
           ggsave(file.path(OUT_DIR, "S7_MSUS_vs_Control.pdf"), g, width = 5, height = 2.6)
           
           print(res[, .(sex, variable, n, std = signif(std, 3), p = signif(p, 3),
           p_holm = signif(p_holm_social6, 3), p_BH = signif(p_BH_all7, 3))])

