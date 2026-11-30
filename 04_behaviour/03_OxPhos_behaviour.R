# PFC OxPhos score vs social-test variables (Figure 3i, Supplementary Figure S7b,c,e)
           #
           # 20 sequenced animals (5 Control + 5 MSUS per sex). Behaviour: z-scores from 01_behaviour_variables.R.
           # Per sex     : Pearson r (95% CI) between OxPhos score and each variable; BH over the 7 variables.
           # Both sexes  : lm(y ~ OxPhos_z + sex + condition) (common slope); sex difference from the
           #               OxPhos_z x sex interaction; BH over the 7 variables.
           # Mirror zone : same measures in the band of equal width at the opposite wall; the zone difference in
           #               slope is tested with lmer(y ~ OxPhos_z * zone + sex + condition + (1 | animal)), KR.
           #               Partial model: social visit duration ~ OxPhos_z + mirror visit duration + sex + condition.
           #
           # Input : results/behaviour/behaviour_animal_values.csv,
           #         results/fig3/OxPhos_score/OxPhos_score_PFC_offspring.csv
           # Output: results/behaviour/OxPhos_behaviour_*.csv, Fig3i_OxPhos_visit_duration.pdf,
           #         S7_OxPhos_mirror_control.pdf
           
           suppressPackageStartupMessages({
           library(data.table); library(lme4); library(pbkrtest); library(ggplot2); library(gtable); library(grid)
           })
           
           OUT_DIR <- "results/behaviour"
           cols <- c(Control = "#5B9BD5", MSUS = "#E04B4B")
           
           beh <- fread(file.path(OUT_DIR, "behaviour_animal_values.csv"))
           ox <- fread("results/fig3/OxPhos_score/OxPhos_score_PFC_offspring.csv")[, .(sample_id, OXPHOS_score)]
           d <- merge(beh, ox, by = "sample_id"); stopifnot(nrow(d) == 20)
           d[, OXPHOS_z := as.numeric(scale(OXPHOS_score)), by = sex]
           
           core <- c("social_zone_time_pct", "social_preference_index", "social_zone_entries", "social_bout_median_s",
           "latency_first_social_s", "interaction_time_s", "total_distance_px")
           
           # -----------------------------------------------------------------------------
           # Correlations per sex and common slope (7 core variables)
           # -----------------------------------------------------------------------------
           cor_row <- function(x, y) { ok <- is.finite(y); ct <- cor.test(x[ok], y[ok])
           data.table(n = sum(ok), r = unname(ct$estimate), r_lo = ct$conf.int[1], r_hi = ct$conf.int[2], p = ct$p.value) }
           per_sex <- rbindlist(lapply(c("Female", "Male"), function(sx) rbindlist(lapply(core, function(v) {
           s <- d[sex == sx]; cbind(sex = sx, variable = v, cor_row(s$OXPHOS_score, s[[paste0("z_", v)]]))
           }))))
           per_sex[, p_BH := p.adjust(p, "BH"), by = sex]
           
           pooled <- rbindlist(lapply(core, function(v) {
           s <- copy(d)[, y := get(paste0("z_", v))][is.finite(y)]
           m <- lm(y ~ OXPHOS_z + sex + condition, data = s); cf <- summary(m)$coefficients
           ci <- confint(m)["OXPHOS_z", ]; c2 <- summary(lm(y ~ OXPHOS_z * sex + condition, data = s))$coefficients
           data.table(variable = v, n = nrow(s), slope = cf["OXPHOS_z", 1], lo = ci[1], hi = ci[2],
           p = cf["OXPHOS_z", 4], p_sex_difference = c2[grep(":", rownames(c2)), 4])
           }))
           pooled[, p_BH := p.adjust(p, "BH")]
           
           # -----------------------------------------------------------------------------
           # Mirror-zone control
           # -----------------------------------------------------------------------------
           pairs <- data.table(measure = c("Visit duration", "Time in zone", "Entries"),
           social = c("z_social_bout_median_s", "z_social_zone_time_pct", "z_social_zone_entries"),
           mirror = c("z_mirror_bout_median_s", "z_mirror_zone_time_pct", "z_mirror_zone_entries"))
           mirror_per_sex <- rbindlist(lapply(c("Female", "Male"), function(sx) rbindlist(lapply(seq_len(nrow(pairs)), function(i)
           rbindlist(lapply(c("social", "mirror"), function(zn) {
           s <- d[sex == sx]; cbind(sex = sx, measure = pairs$measure[i], zone = zn, cor_row(s$OXPHOS_score, s[[pairs[[zn]][i]]]))
           }))))))
           
           kr_term <- function(m, term) {
           b <- fixef(m); L <- matrix(as.numeric(names(b) == term), nrow = 1)
           V0 <- as.matrix(vcov(m)); Vkr <- vcovAdj(m)
           se <- sqrt(as.numeric(L %*% as.matrix(Vkr) %*% t(L))); df <- as.numeric(Lb_ddf(L, V0, Vkr)); tq <- qt(0.975, df)
           c(est = b[[term]], lo = b[[term]] - tq * se, hi = b[[term]] + tq * se, p = 2 * pt(-abs(b[[term]] / se), df))
           }
           zone_tests <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
           slopes <- rbindlist(lapply(c("social", "mirror"), function(zn) {
           s <- copy(d)[, y := get(pairs[[zn]][i])][is.finite(y)]
           m <- lm(y ~ OXPHOS_z + sex + condition, data = s); ci <- confint(m)["OXPHOS_z", ]
           data.table(zone = zn, slope = coef(m)[["OXPHOS_z"]], lo = ci[1], hi = ci[2], p = summary(m)$coefficients["OXPHOS_z", 4])
           }))
           long <- rbind(d[, .(animal_id, sex, condition, OXPHOS_z, zone = "social", y = get(pairs$social[i]))],
           d[, .(animal_id, sex, condition, OXPHOS_z, zone = "mirror", y = get(pairs$mirror[i]))])[is.finite(y)]
           long[, zone := factor(zone, levels = c("social", "mirror"))]
           ix <- kr_term(suppressMessages(lmer(y ~ OXPHOS_z * zone + sex + condition + (1 | animal_id), data = long)),
           "OXPHOS_z:zonemirror")
           cbind(measure = pairs$measure[i], slopes, slope_diff_mirror_minus_social = ix[["est"]],
           diff_lo = ix[["lo"]], diff_hi = ix[["hi"]], p_zone_difference = ix[["p"]])
           }))
           
           cf <- summary(lm(z_social_bout_median_s ~ OXPHOS_z + z_mirror_bout_median_s + sex + condition, data = d))$coefficients
           partial <- data.table(OXPHOS_slope = cf["OXPHOS_z", 1], p = cf["OXPHOS_z", 4],
           mirror_slope = cf["z_mirror_bout_median_s", 1], p_mirror = cf["z_mirror_bout_median_s", 4])
           
           fwrite(per_sex, file.path(OUT_DIR, "OxPhos_behaviour_per_sex.csv"))
           fwrite(pooled, file.path(OUT_DIR, "OxPhos_behaviour_both_sexes.csv"))
           fwrite(mirror_per_sex, file.path(OUT_DIR, "OxPhos_behaviour_mirror_per_sex.csv"))
           fwrite(zone_tests, file.path(OUT_DIR, "OxPhos_behaviour_zone_comparison.csv"))
           fwrite(partial, file.path(OUT_DIR, "OxPhos_behaviour_partial_model.csv"))
           
           # -----------------------------------------------------------------------------
           # Figure 3i: scatter per sex with marginal densities by condition
           # -----------------------------------------------------------------------------
           theme_fig <- theme_classic(base_size = 8)
           joint_one <- function(dd, yvar, ylab, title) {
           ct <- cor.test(dd$OXPHOS_z, dd[[yvar]])
           xr <- range(dd$OXPHOS_z); xr <- xr + c(-1, 1) * 0.12 * diff(xr)
           yr <- range(dd[[yvar]]); yr <- yr + c(-1, 1) * 0.12 * diff(yr)
           main <- ggplot(dd, aes(OXPHOS_z, .data[[yvar]])) +
           geom_smooth(method = "lm", formula = y ~ x, colour = "grey30", fill = "grey85", linewidth = 0.6) +
           geom_point(aes(colour = condition), size = 2) +
           annotate("text", x = xr[1] + 0.03 * diff(xr), y = yr[2], hjust = 0, vjust = 1, size = 2.3,
           label = sprintf("r = %.2f [%.2f, %.2f]\np = %.3f", ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value)) +
           scale_colour_manual(values = cols, guide = "none") + coord_cartesian(xlim = xr, ylim = yr, expand = FALSE) +
           labs(x = "PFC OxPhos score (z)", y = ylab) + theme_fig
           dens <- function(v, lim) ggplot(dd, aes(.data[[v]], fill = condition, colour = condition)) +
           geom_density(alpha = 0.35, linewidth = 0.3, adjust = 1.2) +
           scale_fill_manual(values = cols, guide = "none") + scale_colour_manual(values = cols, guide = "none") +
           scale_x_continuous(limits = lim, expand = c(0, 0)) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
           theme_void()
           gm <- ggplotGrob(main); gt <- ggplotGrob(dens("OXPHOS_z", xr)); gr <- ggplotGrob(dens(yvar, yr) + coord_flip())
           gt$widths <- gm$widths; gr$heights <- gm$heights
           out <- gtable(widths = unit(c(4, 1), "null"), heights = unit(c(1.2, 1, 4), c("lines", "null", "null")))
           out <- gtable_add_grob(out, textGrob(title, gp = gpar(fontsize = 8, fontface = "bold")), t = 1, l = 1)
           out <- gtable_add_grob(out, gt, t = 2, l = 1)
           out <- gtable_add_grob(out, gm, t = 3, l = 1)
           gtable_add_grob(out, gr, t = 3, l = 2)
           }
           legend_grob <- function() {
           g <- ggplotGrob(ggplot(d, aes(OXPHOS_z, OXPHOS_z, colour = condition)) + geom_point() +
           scale_colour_manual(values = cols, name = NULL) + theme_fig + theme(legend.position = "bottom"))
           g$grobs[[grep("guide-box", g$layout$name)[1]]]
           }
           joint_pair <- function(yvar, ylab, file) {
           parts <- lapply(c("Female", "Male"), function(sx) joint_one(d[sex == sx & is.finite(get(yvar))], yvar, ylab, sx))
           gt <- gtable(widths = unit(c(1, 1), "null"), heights = unit(c(1, 1.4), c("null", "lines")))
           gt <- gtable_add_grob(gt, parts[[1]], t = 1, l = 1)
           gt <- gtable_add_grob(gt, parts[[2]], t = 1, l = 2)
           gt <- gtable_add_grob(gt, legend_grob(), t = 2, l = 1, r = 2)
           pdf(file, width = 6, height = 3.2); grid.newpage(); grid.draw(gt); dev.off()
           }
           joint_pair("z_social_bout_median_s", "Median visit duration, social zone (z)",
           file.path(OUT_DIR, "Fig3i_OxPhos_visit_duration.pdf"))
           joint_pair("z_mirror_bout_median_s", "Median visit duration, mirror zone (z)",
           file.path(OUT_DIR, "S7_OxPhos_visit_duration_mirror.pdf"))
           
           # Supplementary: OxPhos slope (both sexes) in the social vs mirror zone
           zt <- copy(zone_tests)[, zone := factor(zone, levels = c("social", "mirror"), labels = c("Social zone", "Mirror zone"))]
           zt[, lab := factor(sprintf("%s\n(zone difference p = %.3f)", measure, p_zone_difference))]
           g <- ggplot(zt, aes(slope, lab, colour = zone)) +
           geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
           geom_linerange(aes(xmin = lo, xmax = hi)) + geom_point(size = 1.8) + facet_wrap(~ zone) +
           scale_colour_manual(values = c(`Social zone` = "#E04B4B", `Mirror zone` = "grey40"), guide = "none") +
           labs(x = "OxPhos slope (z per z, 95% CI)", y = NULL) +
           theme_fig + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
           ggsave(file.path(OUT_DIR, "S7_OxPhos_mirror_control.pdf"), g, width = 5, height = 2.4)
           
           f3 <- function(x) if (is.numeric(x)) signif(x, 3) else x
           cat("\nPer sex:\n"); print(per_sex[, lapply(.SD, f3)])
           cat("\nBoth sexes:\n"); print(pooled[, lapply(.SD, f3)])
           cat("\nMirror control per sex:\n"); print(mirror_per_sex[, lapply(.SD, f3)])
           cat("\nZone comparison:\n"); print(zone_tests[, lapply(.SD, f3)])
           cat("\nPartial model:\n"); print(partial[, lapply(.SD, f3)])

