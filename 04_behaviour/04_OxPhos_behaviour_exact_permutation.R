# Association between the PFC OxPhos score and median visit duration in the social zone
           # (exact permutation test, per sex; litter-level sensitivity)
           #
           # Model per sex: y ~ OxPhos score + condition, statistic = t of the score coefficient.
           # Null: behaviour permuted WITHIN each condition, score fixed (5! x 5! = 14,400 arrangements for
           # 5 + 5 animals, enumerated exactly). Two-sided P = proportion of arrangements with |t| >= |t observed|
           # (the observed arrangement is included, so the smallest possible P is 1/14,400).
           # Litter level: the same test on litter means (exact enumeration).
           # One pre-selected behavioural variable; exploratory.
           #
           # Input : results/fig3/OxPhos_score/OxPhos_score_PFC_offspring.csv
           #         results/behaviour/behaviour_animal_values.csv  (sample_id, sex, condition, litter, z_social_bout_median_s)
           # Output: results/behaviour/OxPhos_behaviour_exact_permutation.csv
           
           suppressPackageStartupMessages(library(data.table))
           
           OUT_DIR <- "results/behaviour"
           dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
           
           score <- fread("results/fig3/OxPhos_score/OxPhos_score_PFC_offspring.csv")[, .(sample_id, OXPHOS_score)]
           beh <- fread("results/behaviour/behaviour_animal_values.csv")
           d <- merge(beh[, .(sample_id, sex, condition, litter, y = z_social_bout_median_s)], score, by = "sample_id")
           stopifnot(nrow(d) == 20)
           
           # all permutations of a vector of indices
           perms <- function(v) {
           if (length(v) <= 1) return(matrix(v, nrow = 1))
           do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], perms(v[-i]))))
           }
           # every arrangement of y within condition (column 1 = observed)
           perm_Y <- function(y, cond) {
           grp <- split(seq_along(y), cond)
           P <- lapply(grp, function(ix) perms(seq_along(ix)))
           combo <- as.matrix(expand.grid(lapply(P, function(p) seq_len(nrow(p)))))
           Y <- matrix(NA_real_, length(y), nrow(combo))
           for (g in seq_along(grp)) { ix <- grp[[g]]; Y[ix, ] <- t(matrix(y[ix][P[[g]][combo[, g], , drop = FALSE]], nrow = nrow(combo))) }
           stopifnot(all(Y[, 1] == y))
           Y
           }
           # t of the score coefficient for every column of Y
           t_score <- function(Y, X) {
           XtXi <- solve(crossprod(X)); B <- XtXi %*% t(X) %*% Y
           df <- nrow(X) - ncol(X); se <- sqrt(colSums((Y - X %*% B)^2) / df * XtXi[2, 2])
           B[2, ] / se
           }
           perm_test <- function(y, score, cond, level) {
           X <- cbind(1, score_z = as.numeric(scale(score)), MSUS = as.numeric(cond == "MSUS"))
           Y <- perm_Y(y, cond); t <- t_score(Y, X)
           data.table(level, n = length(y), permutations = ncol(Y), r = cor(y, score), t = t[1],
           p_lm = 2 * pt(-abs(t[1]), length(y) - 3), p_exact = mean(abs(t) >= abs(t[1]) - 1e-9))
           }
           
           res <- rbindlist(lapply(c("female", "male"), function(sx) {
           s <- d[tolower(sex) == sx]
           lit <- s[, .(y = mean(y), OXPHOS_score = mean(OXPHOS_score)), by = .(litter, condition)]
           rbind(cbind(sex = sx, perm_test(s$y, s$OXPHOS_score, s$condition, "animals")),
           cbind(sex = sx, perm_test(lit$y, lit$OXPHOS_score, lit$condition, "litter means")))
           }))
           fwrite(res, file.path(OUT_DIR, "OxPhos_behaviour_exact_permutation.csv"))
           print(res[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

