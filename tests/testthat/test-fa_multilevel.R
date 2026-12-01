# Simulated ESM-like data: participants x prompts, 6 items, 2 correlated
# within-person factors (items 1-3 and 4-6), plus participant-specific item
# averages (random intercepts). The true within-person factor scores are
# returned as attributes, to check the factor scores. `day_sd > 0` adds
# item-specific shocks shared by all participants at the same prompt index
# (a crossed random effect).
sim_fa_data <- function(
    n_id = 25,
    n_t = 20,
    phi = 0.3,
    id_sd = 0.7,
    day_sd = 0,
    seed = 1
) {
    set.seed(seed)
    L <- cbind(c(.8, .7, .6, 0, 0, 0), c(0, 0, 0, .8, .7, .6))
    C <- chol(matrix(c(1, phi, phi, 1), 2))
    day <- if (day_sd > 0) {
        matrix(stats::rnorm(n_t * 6, sd = day_sd), n_t, 6)
    } else {
        0
    }
    true_f <- list()
    rows <- lapply(seq_len(n_id), function(i) {
        f <- matrix(stats::rnorm(n_t * 2), n_t, 2) %*% C
        true_f[[i]] <<- f
        y <- f %*% t(L) + matrix(stats::rnorm(n_t * 6, sd = .6), n_t, 6) + day
        y <- sweep(y, 2, stats::rnorm(6, sd = id_sd), `+`)
        colnames(y) <- paste0("item", 1:6)
        data.frame(Participant = paste0("P", i), Prompt = seq_len(n_t), y)
    })
    d <- do.call(rbind, rows)
    attr(d, "true_factors") <- do.call(rbind, true_f)
    d
}
fa_items <- paste0("item", 1:6)

# Align factor order and sign of `L` to `target` (columns matched greedily)
align_to <- function(L, target) {
    L <- unclass(L)
    target <- unclass(target)
    ord <- apply(abs(stats::cor(target, L)), 1, which.max)
    L <- L[, ord, drop = FALSE]
    sweep(L, 2, sign(colSums(L * target)), `*`)
}

# -----------------------------------------------------------------------------
# Equivalence with a standard EFA
# -----------------------------------------------------------------------------

test_that("random = NULL reproduces stats::factanal()", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data()
    ref <- stats::factanal(
        covmat = stats::cor(d[fa_items]),
        factors = 2,
        n.obs = nrow(d),
        rotation = "none"
    )
    ref_L <- unclass(ref$loadings)

    # Same fit: uniquenesses and the (rotation-invariant) common part L L'
    unrot <- fa_multilevel(
        d,
        nfactors = 2,
        items = fa_items,
        rotate = "none",
        scores = FALSE,
        verbose = FALSE
    )
    expect_equal(
        unname(unrot$uniquenesses),
        unname(ref$uniquenesses),
        tolerance = 1e-3
    )
    expect_equal(
        unname(tcrossprod(unclass(unrot$loadings))),
        unname(tcrossprod(ref_L)),
        tolerance = 1e-3
    )

    # Same rotated loadings, given the same rotation algorithm
    res <- fa_multilevel(
        d,
        nfactors = 2,
        items = fa_items,
        rotate = "varimax",
        verbose = FALSE
    )
    expect_equal(
        unname(unclass(res$loadings)),
        unname(.fa_rotate(ref_L, "varimax")$loadings),
        tolerance = 1e-3
    )
    expect_equal(unname(res$Phi), diag(2), tolerance = 1e-8)
})

test_that("varimax rotation reaches the optimum of the criterion", {
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 30, n_t = 40)
    centred <- d[fa_items] -
        apply(d[fa_items], 2, function(v) stats::ave(v, d$Participant))
    L0 <- unclass(
        stats::factanal(
            covmat = stats::cor(centred),
            factors = 2,
            n.obs = nrow(d) - 30,
            rotation = "none"
        )$loadings
    )
    # Kaiser-normalised varimax criterion
    vcrit <- function(L) sum(apply((L / sqrt(rowSums(L^2)))^2, 2, stats::var))
    # With 2 factors, rotations are indexed by one angle: brute-force optimum
    angles <- seq(0, pi / 2, length.out = 4001)
    best <- max(vapply(
        angles,
        function(a) vcrit(L0 %*% matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)),
        numeric(1)
    ))

    expect_equal(vcrit(.fa_rotate(L0, "varimax")$loadings), best, tolerance = 1e-4)
})

test_that("random = NULL with oblimin matches psych::fa(fm = 'ml')", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    skip_if_not_installed("psych")
    d <- sim_fa_data()

    res <- fa_multilevel(d, nfactors = 2, items = fa_items, verbose = FALSE)
    ref <- psych::fa(
        d[fa_items],
        nfactors = 2,
        fm = "ml",
        rotate = "oblimin"
    )
    ref_L <- align_to(ref$loadings, res$loadings)

    expect_equal(
        unname(unclass(res$loadings)),
        unname(ref_L),
        tolerance = 0.01
    )
    expect_equal(abs(res$Phi[1, 2]), abs(ref$Phi[1, 2]), tolerance = 0.01)
})

# -----------------------------------------------------------------------------
# One random factor (participants)
# -----------------------------------------------------------------------------

test_that("fa_multilevel returns the documented structure", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data()

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )

    expect_s3_class(res, "experdyn_fa_multilevel")
    expect_true(all(
        c(
            "loadings",
            "Phi",
            "communality",
            "uniquenesses",
            "variance",
            "scores",
            "fit_indices",
            "converged",
            "pd_hessian",
            "model",
            "items",
            "nfactors",
            "rotate",
            "random",
            "groups",
            "n_obs",
            "n_groups"
        ) %in%
            names(res)
    ))
    expect_s3_class(res$loadings, "loadings")
    expect_equal(dim(res$loadings), c(6L, 2L))
    expect_equal(colnames(res$loadings), c("F1", "F2"))
    expect_equal(rownames(res$loadings), fa_items)
    expect_equal(unname(diag(res$Phi)), c(1, 1))
    expect_equal(res$groups, "Participant")
    expect_equal(unname(res$n_groups), 25L)
    expect_equal(res$n_obs, nrow(d))
    expect_true(res$converged)
    expect_s3_class(res$model, "glmmTMB")
    expect_named(res$fit_indices, c("logLik", "df", "AIC", "BIC"))
    expect_equal(
        unname(res$communality + res$uniquenesses),
        rep(1, 6),
        tolerance = 1e-10
    )
})

test_that("fa_multilevel recovers the within-person structure", {
    skip_on_cran() # slower: larger simulated samples
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 40, n_t = 30)

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )
    L <- unclass(res$loadings)
    # True standardised within-person loadings (residual variance = .36)
    lam <- c(.8, .7, .6) / sqrt(c(.8, .7, .6)^2 + .36)
    true_L <- cbind(c(lam, 0, 0, 0), c(0, 0, 0, lam))
    L <- align_to(L, true_L)

    expect_lt(max(abs(L - true_L)), 0.08)
    expect_equal(abs(res$Phi[1, 2]), 0.3, tolerance = 0.1)

    # Ignoring the nesting attenuates the loadings (participant variance is
    # treated as unique variance)
    naive <- fa_multilevel(
        d,
        nfactors = 2,
        items = fa_items,
        verbose = FALSE
    )
    expect_lt(
        mean(apply(abs(unclass(naive$loadings)), 1, max)),
        mean(apply(abs(L), 1, max)) - 0.1
    )
})

test_that("fa_multilevel matches an EFA on person-mean-centred data", {
    skip_on_cran() # slower: larger simulated samples
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 30, n_t = 40)

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        rotate = "varimax",
        verbose = FALSE
    )
    centred <- d[fa_items] -
        apply(d[fa_items], 2, function(v) stats::ave(v, d$Participant))
    ref <- stats::factanal(
        covmat = stats::cor(centred),
        factors = 2,
        n.obs = nrow(d) - 30,
        rotation = "none"
    )
    ref_L <- .fa_rotate(unclass(ref$loadings), "varimax")$loadings

    expect_equal(
        unname(unclass(res$loadings)),
        unname(align_to(ref_L, res$loadings)),
        tolerance = 0.03
    )
})

test_that("variance decomposition sums to one per item", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data()

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )
    v <- res$variance

    expect_equal(colnames(v), c("Item", "Participant", "Factors", "Residual"))
    expect_equal(v$Item, fa_items)
    expect_equal(rowSums(v[-1]), rep(1, 6), tolerance = 1e-10)
    # Simulated participant share is about .49 / (.49 + h2 + .36)
    expect_true(all(v$Participant > 0.15 & v$Participant < 0.6))
})

# -----------------------------------------------------------------------------
# Factor scores and missing data
# -----------------------------------------------------------------------------

test_that("factor scores are aligned with rows and track the true factors", {
    skip_on_cran() # slower: larger simulated samples
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 30, n_t = 30)
    true_f <- attr(d, "true_factors")

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )
    sc <- res$scores

    expect_s3_class(sc, "data.frame")
    expect_equal(nrow(sc), nrow(d))
    expect_equal(colnames(sc), c("Participant", "Prompt", "F1", "F2"))
    expect_equal(sc$Participant, d$Participant)
    expect_equal(sc$Prompt, d$Prompt)

    # Each estimated factor should correlate strongly with one true factor
    r <- abs(stats::cor(sc[c("F1", "F2")], true_f))
    expect_true(all(apply(r, 1, max) > 0.8))
    expect_false(which.max(r[1, ]) == which.max(r[2, ]))
    # The rotation is carried over to the scores: their correlation has the
    # same sign as the factor correlation
    expect_equal(
        sign(stats::cor(sc$F1, sc$F2)),
        sign(res$Phi[1, 2])
    )
})

test_that("fast latent scores equal glmmTMB's documented conditional modes", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    fl <- res$model$obj$env$report(res$model$fit$parfull)$fact_load
    L_raw <- fl[[which(vapply(fl, length, integer(1)) > 0)]]

    u <- .fa_latent_scores(res$model, L_raw)
    b <- as.matrix(glmmTMB::ranef(res$model, condVar = TRUE)$cond$.obs)
    expect_equal(rownames(u), rownames(b))
    expect_equal(unname(u %*% t(L_raw)), unname(b), tolerance = 1e-6)
})

test_that("missing item values are handled and empty rows get NA scores", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data()
    set.seed(2)
    d$item2[sample(nrow(d), 40)] <- NA
    empty <- c(3, 50, 120)
    d[empty, fa_items] <- NA

    expect_message(
        res <- fa_multilevel(
            d,
            nfactors = 2,
            random = ~ (1 | Participant),
            items = fa_items
        ),
        "3 row\\(s\\) with all items missing"
    )
    expect_equal(res$n_obs, nrow(d) - 3L)
    expect_equal(nrow(res$scores), nrow(d))
    expect_true(all(is.na(res$scores[empty, c("F1", "F2")])))
    expect_false(anyNA(res$scores[-empty, c("F1", "F2")]))
})

test_that("scores = FALSE skips factor scores", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 15)
    res <- fa_multilevel(
        d,
        nfactors = 1,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    expect_null(res$scores)
})

# -----------------------------------------------------------------------------
# Comparing numbers of factors
# -----------------------------------------------------------------------------

test_that("several nfactors return a comparison with the best solution", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data()

    cmp <- fa_multilevel(
        d,
        nfactors = 1:3,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )

    expect_s3_class(cmp, "experdyn_fa_multilevel_comparison")
    expect_named(cmp, c("performance", "best", "solutions"))
    expect_named(cmp$solutions, c("n1", "n2", "n3"))
    for (k in 1:3) {
        expect_s3_class(cmp$solutions[[k]], "experdyn_fa_multilevel")
        expect_equal(cmp$solutions[[k]]$nfactors, k)
    }

    perf <- cmp$performance
    expect_s3_class(perf, "data.frame")
    expect_named(
        perf,
        c(
            "Factors",
            "Parameters",
            "logLik",
            "AIC",
            "BIC",
            "Delta_BIC",
            "BIC_weight",
            "Explained",
            "Converged"
        )
    )
    expect_equal(perf$Factors, 1:3)
    expect_equal(
        perf$BIC,
        unname(vapply(cmp$solutions, function(s) s$fit_indices[["BIC"]], 1))
    )
    expect_equal(sum(perf$BIC_weight), 1)
    expect_equal(min(perf$Delta_BIC[perf$Converged]), 0)
    expect_true(all(diff(perf$Parameters) > 0))
    expect_true(all(perf$Explained > 0 & perf$Explained < 1))

    # The simulated data have 2 within-person factors
    expect_equal(cmp$best$nfactors, 2L)
    expect_identical(cmp$best, cmp$solutions$n2)
})

test_that("nfactors vectors are sorted and de-duplicated", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    cmp <- fa_multilevel(
        d,
        nfactors = c(2, 1, 2),
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    expect_named(cmp$solutions, c("n1", "n2"))
    expect_equal(cmp$performance$Factors, 1:2)
})

test_that("the best solution is chosen among converged solutions", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    cmp <- fa_multilevel(
        d,
        nfactors = 1:2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    sols <- cmp$solutions
    lowest <- which.min(cmp$performance$BIC)

    sols[[lowest]]$converged <- FALSE
    res <- .fa_comparison(sols)
    expect_equal(res$best$nfactors, cmp$performance$Factors[-lowest])
    expect_equal(res$performance$BIC_weight[lowest], 0)
    expect_equal(sum(res$performance$BIC_weight), 1)

    sols[[1]]$converged <- FALSE
    sols[[2]]$converged <- FALSE
    expect_warning(res <- .fa_comparison(sols), "None of the solutions")
    expect_equal(res$best$nfactors, cmp$performance$Factors[lowest])
})

test_that("solutions without a valid BIC are not chosen, with a fallback", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    cmp <- fa_multilevel(
        d,
        nfactors = 1:2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    sols <- cmp$solutions
    lowest <- which.min(cmp$performance$BIC)

    sols[[lowest]]$fit_indices[["BIC"]] <- NA
    expect_warning(res <- .fa_comparison(sols), "BIC could not be computed")
    expect_equal(res$best$nfactors, cmp$performance$Factors[-lowest])
    expect_equal(res$performance$BIC_weight[lowest], 0)

    # No valid BIC at all: fall back to the fewest factors
    sols[[setdiff(1:2, lowest)]]$fit_indices[["BIC"]] <- NA
    expect_warning(
        res <- .fa_comparison(sols),
        "No solution has a valid BIC.*fewest factors \\(1\\) among the converged"
    )
    expect_identical(res$best, sols$n1)
    expect_true(all(is.na(res$performance$BIC_weight)))
    out <- capture.output(print(res))
    expect_true(any(grepl("Best solution \\(fewest factors\\) : 1 factor", out)))
    expect_true(any(grepl("<- best", out)))

    # ... preferring converged solutions
    sols$n1$converged <- FALSE
    expect_warning(res <- .fa_comparison(sols), "fewest factors \\(2\\)")
    expect_identical(res$best, sols$n2)
    sols$n2$converged <- FALSE
    expect_warning(res <- .fa_comparison(sols), "fewest factors \\(1\\)\\.")
    expect_identical(res$best, sols$n1)
})

test_that("non-positive-definite Hessians still give comparable solutions", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    # No differences between participants: the participant-level variances
    # are estimated at zero, so the Hessian is not positive definite and
    # glmmTMB's logLik() returns NA
    d <- sim_fa_data(n_id = 15, n_t = 20, id_sd = 0)
    cmp <- suppressWarnings(fa_multilevel(
        d,
        nfactors = 1:2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    ))
    expect_s3_class(cmp, "experdyn_fa_multilevel_comparison")
    expect_true(all(is.finite(cmp$performance$BIC)))
    expect_equal(cmp$best$nfactors, 2L)
    for (s in cmp$solutions) {
        expect_equal(s$fit_indices[["logLik"]], -s$model$fit$objective)
    }
})

test_that("a failing solution is dropped with a warning", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    rotate_orig <- .fa_rotate
    local_mocked_bindings(.fa_rotate = function(L, rotate) {
        if (ncol(L) >= 2L) stop("rotation exploded")
        rotate_orig(L, rotate)
    })

    expect_warning(
        cmp <- fa_multilevel(
            d,
            nfactors = 1:2,
            random = ~ (1 | Participant),
            items = fa_items,
            scores = FALSE,
            verbose = FALSE
        ),
        "2-factor solution failed.*rotation exploded"
    )
    expect_named(cmp$solutions, "n1")
    expect_equal(cmp$performance$Factors, 1L)
    expect_equal(cmp$best$nfactors, 1L)

    # All solutions failing is an error, listing each failure
    expect_error(
        suppressWarnings(fa_multilevel(
            d,
            nfactors = 2:3,
            items = fa_items,
            scores = FALSE,
            verbose = FALSE
        )),
        "All solutions failed.*2 factor.*3 factor"
    )
})

test_that("BIC is based on the number of observations", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    fi <- res$fit_indices
    expect_equal(
        fi[["BIC"]],
        -2 * fi[["logLik"]] + log(nrow(d)) * fi[["df"]]
    )
    expect_equal(fi[["AIC"]], stats::AIC(res$model))
    # glmmTMB's BIC counts each item response as an observation
    expect_gt(stats::BIC(res$model), fi[["BIC"]])
})

test_that("comparison print method runs and returns invisibly", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    cmp <- fa_multilevel(
        d,
        nfactors = 1:2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    out <- capture.output(ret <- print(cmp))
    expect_identical(ret, cmp)
    expect_true(any(grepl("comparing numbers of factors", out)))
    expect_true(any(grepl("<- best", out)))
    expect_false(any(grepl("Converged", out))) # only shown if some failed
})

# -----------------------------------------------------------------------------
# Items, rotations, printing
# -----------------------------------------------------------------------------

test_that("items are auto-detected, excluding grouping variables", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 15)
    d$Prompt <- NULL
    d$Participant <- as.integer(factor(d$Participant)) # numeric grouping

    expect_message(
        res <- fa_multilevel(
            d,
            nfactors = 1,
            random = ~ (1 | Participant)
        ),
        "Using 6 numeric columns as items"
    )
    expect_equal(res$items, fa_items)
})

test_that("rotation options give valid solutions", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 20)

    for (rot in c("none", "varimax", "promax", "geominQ", "quartimin")) {
        res <- fa_multilevel(
            d,
            nfactors = 2,
            random = ~ (1 | Participant),
            items = fa_items,
            rotate = rot,
            scores = FALSE,
            verbose = FALSE
        )
        expect_equal(unname(diag(res$Phi)), c(1, 1), tolerance = 1e-8)
        # Rotation does not change communalities
        expect_equal(
            unname(rowSums((unclass(res$loadings) %*% res$Phi) *
                unclass(res$loadings))),
            unname(res$communality),
            tolerance = 1e-6,
            label = paste("communalities after", rot)
        )
        if (rot %in% c("none", "varimax")) {
            expect_equal(unname(res$Phi), diag(2), tolerance = 1e-8)
        }
    }
})

test_that("print method runs and returns invisibly", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 15, n_t = 15)
    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )
    out <- capture.output(ret <- print(res))
    expect_identical(ret, res)
    expect_true(any(grepl("Multilevel Exploratory Factor Analysis", out)))
    expect_true(any(grepl("within-level loadings", out)))
    expect_true(any(grepl("Factor correlations", out)))
})

# -----------------------------------------------------------------------------
# easystats compatibility (parameters, see)
# -----------------------------------------------------------------------------

test_that("model_parameters() returns a parameters_efa table", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    skip_if_not_installed("parameters")
    d <- sim_fa_data(n_id = 15, n_t = 20)
    empty <- c(3, 50)
    d[empty, fa_items] <- NA
    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        verbose = FALSE
    )
    mp <- parameters::model_parameters(res)

    expect_s3_class(mp, "parameters_efa")
    expect_named(mp, c("Variable", "F1", "F2", "Complexity", "Uniqueness"))
    expect_equal(mp$Variable, fa_items)
    expect_equal(
        as.matrix(mp[c("F1", "F2")]),
        unclass(res$loadings),
        ignore_attr = TRUE
    )
    expect_equal(mp$Uniqueness, unname(res$uniquenesses))
    expect_identical(attr(mp, "model"), res)
    expect_equal(attr(mp, "rotation"), "oblimin")
    expect_equal(
        unname(parameters::closest_component(mp)),
        c(1, 1, 1, 2, 2, 2)
    )

    # Variance explained (accounting for the factor correlation) sums to the
    # mean communality; factor correlations are in the summary
    vs <- attr(mp, "summary")
    expect_equal(vs$Component, c("F1", "F2"))
    expect_equal(sum(vs$Variance), mean(res$communality), tolerance = 1e-10)
    s <- summary(mp)
    expect_equal(
        as.matrix(attr(s, "factor_correlations")[c("F1", "F2")]),
        res$Phi,
        ignore_attr = TRUE
    )

    # predict() gives the factor scores, aligned with the rows of the data
    sc <- predict(mp)
    expect_equal(nrow(sc), nrow(d))
    expect_equal(sc$F1, res$scores$F1)
    expect_equal(sc$F2, res$scores$F2)
    expect_true(all(is.na(sc[empty, ])))
    expect_equal(nrow(predict(mp, keep_na = FALSE)), nrow(d) - 2L)

    # Printing options, and the comparison object (best solution)
    out <- capture.output(print(parameters::model_parameters(
        res,
        sort = TRUE,
        threshold = 0.3
    )))
    expect_true(any(grepl("Rotated loadings from Factor Analysis", out)))
    expect_true(any(grepl("2 latent factors", out)))
    cmp <- .fa_comparison(list(n2 = res))
    expect_equal(parameters::model_parameters(cmp), mp, ignore_attr = TRUE)
})

test_that("model_parameters() handles a single factor and no scores", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    skip_if_not_installed("parameters")
    d <- sim_fa_data(n_id = 15, n_t = 15)
    res <- fa_multilevel(
        d,
        nfactors = 1,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    mp <- parameters::model_parameters(res)
    expect_named(mp, c("Variable", "F1", "Complexity", "Uniqueness"))
    expect_equal(attr(mp, "rotation"), "none")
    expect_equal(mp$Complexity, rep(1, 6))
    expect_null(attr(mp, "scores"))
    expect_equal(
        attr(mp, "summary")$Variance,
        mean(res$communality),
        tolerance = 1e-10
    )
})

test_that("see plots the loadings", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    skip_if_not_installed("parameters")
    skip_if_not_installed("see")
    d <- sim_fa_data(n_id = 15, n_t = 15)
    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    mp <- parameters::model_parameters(res)

    for (type in c("bar", "line")) {
        p <- plot(mp, type = type)
        expect_s3_class(p, "ggplot")
        expect_no_error(ggplot2::ggplot_build(p))
    }
    skip_if_not_installed("ggraph")
    skip_if_not_installed("tidygraph")
    expect_no_error(ggplot2::ggplot_build(plot(mp, type = "graph")))
})

# -----------------------------------------------------------------------------
# Several random factors (light check)
# -----------------------------------------------------------------------------

test_that("crossed random intercepts are supported", {
    skip_on_cran()
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    # Each grouping variable has an unstructured item covariance, so it needs
    # enough levels: 30 days for 6 items (15 days fails to converge)
    d <- sim_fa_data(n_id = 20, n_t = 30, day_sd = 0.5)
    d$Day <- d$Prompt

    res <- fa_multilevel(
        d,
        nfactors = 2,
        random = ~ (1 | Participant) + (1 | Day),
        items = fa_items,
        scores = FALSE,
        verbose = FALSE
    )
    expect_true(res$converged)
    expect_equal(res$groups, c("Participant", "Day"))
    expect_equal(
        colnames(res$variance),
        c("Item", "Participant", "Day", "Factors", "Residual")
    )
    expect_true(all(res$variance$Day > 0.05))
})

# -----------------------------------------------------------------------------
# Formula parsing and input validation
# -----------------------------------------------------------------------------

test_that(".fa_parse_random handles crossed and nested terms", {
    expect_equal(.fa_parse_random(NULL), character(0))
    expect_equal(.fa_parse_random(~ (1 | Participant)), "Participant")
    expect_equal(
        .fa_parse_random(~ (1 | Participant) + (1 | Day)),
        c("Participant", "Day")
    )
    expect_equal(
        .fa_parse_random(~ (1 | Site / Participant)),
        c("Site", "Site:Participant")
    )
    expect_equal(
        .fa_parse_random(~ (1 | a / b / c)),
        c("a", "a:b", "a:b:c")
    )
    expect_error(.fa_parse_random(~ (x | Participant)), "random intercepts")
    expect_error(.fa_parse_random(~Participant), "\\(1 \\| group\\)")
    expect_error(.fa_parse_random(y ~ (1 | Participant)), "one-sided")
    expect_error(.fa_parse_random("Participant"), "one-sided")
})

test_that("fa_multilevel validates its inputs", {
    skip_if_not_installed("glmmTMB")
    skip_if_not_installed("GPArotation")
    d <- sim_fa_data(n_id = 5, n_t = 10)

    expect_error(
        fa_multilevel(d, random = ~ (1 | Nope), items = fa_items),
        "Grouping variable\\(s\\) not found"
    )
    expect_error(
        fa_multilevel(d, nfactors = 4, items = fa_items),
        "too many"
    )
    expect_error(
        fa_multilevel(d, nfactors = 0, items = fa_items),
        "positive integer"
    )
    expect_error(
        fa_multilevel(d, nfactors = c(1, NA), items = fa_items),
        "positive integer"
    )
    expect_error(
        fa_multilevel(d, nfactors = 1.5, items = fa_items),
        "positive integer"
    )
    expect_error(
        fa_multilevel(d, nfactors = 1:4, items = fa_items),
        "4 factors are too many"
    )
    expect_error(
        fa_multilevel(d, items = c("item1", "item2")),
        "At least 3 items"
    )
    expect_error(
        fa_multilevel(d, items = c("item1", "item2", "Participant")),
        "must be numeric"
    )
    expect_error(
        fa_multilevel(d, items = c(fa_items, "nope")),
        "not found"
    )
    expect_error(
        fa_multilevel(d, items = fa_items, rotate = "nonsense"),
        "should be one of"
    )
    expect_error(
        fa_multilevel(structure(list(), class = "experdyn_resampled")),
        "before `resample_timeseries\\(\\)`"
    )
    expect_error(fa_multilevel(as.matrix(d[fa_items])), "data frame")
})
