# Social-test variables per animal (input of Figure 3i and Supplementary Figure S7)
           #
           # Common window: frames 0-7474 (299 s at 25 fps) for all 101 animals.
           # Social zone : X < 161 px (cropped frame; band next to the barrier, ROI of the tracking pipeline).
           # Mirror zone : band of the same width at the opposite wall (X > x_right - (161 - x_left)), where
           #               x_left / x_right are the 0.05% / 99.95% quantiles of X over all animals.
           # Visits      : 5-px spatial hysteresis on the zone border (enter beyond border - 5, leave beyond border + 5).
           # Interaction : experimental and stimulus animal both near the barrier (distance < pooled 33rd
           #               percentile of each role) and facing each other (|dY| < 40 px); gaps < 0.5 s
           #               bridged, bouts < 0.5 s discarded. Barrier = line midway between the right
           #               envelope of the stimulus and the left envelope of the experimental animal.
           # z-scores    : transformed value centred on the sex x day mean, divided by the within-sex SD
           #               (all animals of that sex as reference).
           #
           # Input : data/behaviour/tracking_experimental.csv (animal_id, Frame, X, Y; cropped coordinates)
           #         data/behaviour/tracking_stimulus.csv     (animal_id, Frame, Xs, Ys; original coordinates, valid frames)
           #         data/behaviour/animal_metadata.csv       (animal_id, sample_id, sex, condition, litter, cage, day)
           # Output: results/behaviour/behaviour_animal_values.csv
           
           suppressPackageStartupMessages(library(data.table))
           
           OUT_DIR <- "results/behaviour"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           FPS <- 25; WINDOW <- 7475L; FRONTIER <- 161; HYST <- 5
           OFFSET <- c(x = 573, y = 172)              # crop offset of the experimental arena in the original video
           ALIGN_PX <- 40; MIN_BOUT <- 13L; MAX_GAP <- 13L
           
           meta <- fread("data/behaviour/animal_metadata.csv")
           ex <- fread("data/behaviour/tracking_experimental.csv")[Frame < WINDOW]
           st <- fread("data/behaviour/tracking_stimulus.csv")[Frame < WINDOW]
           setkey(ex, animal_id, Frame); setkey(st, animal_id, Frame)
           stopifnot(all(ex[, .N, by = animal_id]$N == WINDOW), uniqueN(ex$animal_id) == nrow(meta))
           
           # -----------------------------------------------------------------------------
           # Zones and visits
           # -----------------------------------------------------------------------------
           x_left <- unname(quantile(ex$X, 0.0005)); x_right <- unname(quantile(ex$X, 0.9995))
           MIRROR <- x_right - (FRONTIER - x_left)
           
           hyst_state <- function(inside, outside, first) {     # TRUE inside, FALSE outside, previous state in between
           s <- ifelse(inside, 1L, ifelse(outside, 0L, NA_integer_))
           if (is.na(s[1])) s[1] <- as.integer(first)
           as.logical(nafill(s, type = "locf"))
           }
           visits <- function(state) {                          # entries, median complete visit, first entry
           r <- rle(state); n <- length(r$lengths); i <- seq_len(n)
           starts <- cumsum(c(1L, head(r$lengths, -1L))); complete <- r$values & i > 1 & i < n
           list(entries = sum(r$values & i > 1),
           bout = if (any(complete)) median(r$lengths[complete]) / FPS else NA_real_,
           latency = if (state[1]) 0 else if (any(r$values)) (starts[which(r$values)[1]] - 1) / FPS else length(state) / FPS)
           }
           
           ex[, step := sqrt((X - shift(X))^2 + (Y - shift(Y))^2), by = animal_id]
           zones <- ex[, {
           in_s <- X < FRONTIER; in_m <- X > MIRROR
           vs <- visits(hyst_state(X < FRONTIER - HYST, X >= FRONTIER + HYST, X[1] < FRONTIER))
           vm <- visits(hyst_state(X > MIRROR + HYST, X <= MIRROR - HYST, X[1] > MIRROR))
           list(social_zone_time_pct = 100 * mean(in_s),
           social_preference_index = (sum(in_s) - sum(in_m)) / (sum(in_s) + sum(in_m)),
           social_zone_entries = vs$entries,
           social_bout_median_s = vs$bout,
           latency_first_social_s = vs$latency,
           total_distance_px = sum(step, na.rm = TRUE),
           mirror_zone_time_pct = 100 * mean(in_m),
           mirror_zone_entries = vm$entries,
           mirror_bout_median_s = vm$bout)
           }, by = animal_id]
           
           # -----------------------------------------------------------------------------
           # Interaction time with the stimulus animal
           # -----------------------------------------------------------------------------
           pr <- merge(ex[, .(animal_id, Frame, Xe = X + OFFSET[["x"]], Ye = Y + OFFSET[["y"]])],
           st[, .(animal_id, Frame, Xs, Ys)], by = c("animal_id", "Frame"), all.x = TRUE)
           pr[, paired := !is.na(Xs)]
           
           band <- 20                                            # barrier: midline of the envelopes per 20-px band of Y
           env <- merge(pr[paired == TRUE, .(n_s = .N, s_hi = quantile(Xs, 0.999)), by = .(yb = floor(Ys / band) * band)],
           pr[, .(n_e = .N, e_lo = quantile(Xe, 0.001)), by = .(yb = floor(Ye / band) * band)],
           by = "yb")[n_s >= 2000 & n_e >= 2000]
           env[, `:=`(y_mid = yb + band / 2, x_mid = (s_hi + e_lo) / 2)]
           b <- coef(lm(x_mid ~ y_mid, data = env, weights = pmin(n_s, n_e)))
           pr[, `:=`(d_exp = Xe - (b[1] + b[2] * Ye), d_stim = (b[1] + b[2] * Ys) - Xs, dy = abs(Ye - Ys))]
           thr_exp <- unname(quantile(pr$d_exp, 1 / 3)); thr_stim <- unname(quantile(pr[paired == TRUE, d_stim], 1 / 3))
           
           clean_bouts <- function(s) {                          # bridge gaps < MAX_GAP, drop bouts < MIN_BOUT
           r <- rle(s); n <- length(r$lengths); i <- seq_len(n)
           r$values[!r$values & r$lengths < MAX_GAP & i > 1 & i < n] <- TRUE
           r <- rle(inverse.rle(r)); r$values[r$values & r$lengths < MIN_BOUT] <- FALSE
           inverse.rle(r)
           }
           inter <- pr[paired == TRUE][order(animal_id, Frame), .(
           interaction_time_s = sum(clean_bouts(d_exp < thr_exp & d_stim < thr_stim & dy < ALIGN_PX)) / FPS),
           by = animal_id]
           
           # -----------------------------------------------------------------------------
           # Transform and z-score within sex
           # -----------------------------------------------------------------------------
           d <- merge(meta, merge(zones, inter, by = "animal_id"), by = "animal_id")
           transforms <- c(social_zone_time_pct = "identity", social_preference_index = "identity",
           social_zone_entries = "log", social_bout_median_s = "log", latency_first_social_s = "log1p",
           interaction_time_s = "log1p", total_distance_px = "log",
           mirror_zone_time_pct = "identity", mirror_zone_entries = "log1", mirror_bout_median_s = "log")
           for (v in names(transforms)) {
           x <- d[[v]]
           x <- switch(transforms[[v]], identity = x, log = log(x), log1p = log1p(x), log1 = log(pmax(x, 1)))
           x[!is.finite(x)] <- NA
           xc <- x - ave(x, paste(d$sex, d$day), FUN = function(z) mean(z, na.rm = TRUE))
           d[, (paste0("z_", v)) := xc / ave(xc, sex, FUN = function(z) sd(z, na.rm = TRUE))]
           }
           setorder(d, animal_id)
           fwrite(d, file.path(OUT_DIR, "behaviour_animal_values.csv"))
           
           cat(sprintf("Social zone X < %d px | mirror zone X > %.1f px | near thresholds: exp %.1f, stim %.1f px\n",
           FRONTIER, MIRROR, thr_exp, thr_stim))
           print(d[, .(n = .N, time_pct = median(social_zone_time_pct), bout_s = median(social_bout_median_s, na.rm = TRUE),
           interaction_s = median(interaction_time_s)), keyby = .(sex, condition)])

