# =============================================================================
# Internal helpers
# =============================================================================

# Split a formula right-hand side on `+` into a list of terms.
.fa_split_plus <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
        return(c(.fa_split_plus(e[[2L]]), .fa_split_plus(e[[3L]])))
    }
    list(e)
}

# Expand a grouping expression: `a/b` (nested) becomes `a` and `a:b`.
.fa_expand_nesting <- function(g) {
    if (is.call(g) && identical(g[[1L]], as.name("/"))) {
        left <- .fa_expand_nesting(g[[2L]])
        right <- paste(deparse(g[[3L]]), collapse = "")
        return(c(left, paste(left[length(left)], right, sep = ":")))
    }
    paste(deparse(g), collapse = "")
}

# Parse `random = ~ (1 | g1) + (1 | g2/g3)` into grouping terms
# (character vector, e.g. c("g1", "g2", "g2:g3")).
.fa_parse_random <- function(random) {
    if (is.null(random)) {
        return(character(0L))
    }
    if (!inherits(random, "formula") || length(random) != 2L) {
        stop(
            "`random` must be a one-sided formula such as `~ (1 | Participant)`.",
            call. = FALSE
        )
    }
    out <- character(0L)
    for (tm in .fa_split_plus(random[[2L]])) {
        while (is.call(tm) && identical(tm[[1L]], as.name("("))) {
            tm <- tm[[2L]]
        }
        if (!is.call(tm) || !identical(tm[[1L]], as.name("|"))) {
            stop(
                "Each term in `random` must look like `(1 | group)`; got `",
                paste(deparse(tm), collapse = ""),
                "`.",
                call. = FALSE
            )
        }
        lhs <- tm[[2L]]
        if (!is.numeric(lhs) || length(lhs) != 1L || lhs != 1) {
            stop(
                "Only random intercepts are supported, i.e. `(1 | group)`; got `",
                paste(deparse(tm), collapse = ""),
                "`.",
                call. = FALSE
            )
        }
        out <- c(out, .fa_expand_nesting(tm[[3L]]))
    }
    unique(out)
}

.fa_gpa_rotations <- c(
    "oblimin",
    "quartimin",
    "geominQ",
    "geominT",
    "bentlerQ",
    "bentlerT",
    "simplimax",
    "quartimax",
    "equamax",
    "infomaxQ",
    "infomaxT",
    "bifactorQ",
    "bifactorT"
)

# Run a GPArotation method (with random starts, to avoid local optima) and
# return the rotated loadings.
.fa_gpa <- function(method, L, ...) {
    fun <- getExportedValue("GPArotation", method)
    args <- list(L, ...)
    if ("randomStarts" %in% names(formals(fun))) {
        args$randomStarts <- 10L
    }
    matrix(unclass(do.call(fun, args)$loadings), nrow = nrow(L))
}

# Conditional modes of the (unrotated) latent factor scores of the `rr()`
# term, one row per observation (rownames = observation index).
#
# glmmTMB's ranef(condVar = FALSE) returns the raw latent values for rr()
# terms (factor scores in the first d columns, zeros elsewhere), whereas the
# default condVar = TRUE returns the item-level effects L %*% u, but computes
# standard errors for every random effect (very slow on large data). The
# layout is checked, falling back to the slow (documented) route if needed.
.fa_latent_scores <- function(model, L_raw) {
    p <- nrow(L_raw)
    k <- ncol(L_raw)
    re <- as.matrix(glmmTMB::ranef(model, condVar = FALSE)$cond$.obs)
    if (ncol(re) == p && all(re[, -seq_len(k)] == 0)) {
        return(re[, seq_len(k), drop = FALSE])
    }
    b <- as.matrix(glmmTMB::ranef(model, condVar = TRUE)$cond$.obs)
    u <- t(qr.solve(L_raw, t(b)))
    rownames(u) <- rownames(b)
    u
}

# Rotate a (standardised) loading matrix. Returns the rotated loadings, the
# factor correlation matrix, and the transformation matrix `M` such that
# `rotated = L %*% M` (used to carry the rotation over to the factor scores).
#
# Varimax uses GPArotation (with Kaiser normalisation, like stats::varimax())
# because stats::varimax() can stop before reaching the optimum; promax is
# built on that varimax solution (same algorithm as stats::promax(), m = 4).
.fa_rotate <- function(L, rotate) {
    k <- ncol(L)
    if (k == 1L || rotate == "none") {
        Lr <- L
    } else if (rotate == "varimax") {
        Lr <- .fa_gpa("Varimax", L, normalize = TRUE)
    } else if (rotate == "promax") {
        x <- .fa_gpa("Varimax", L, normalize = TRUE)
        U <- stats::lm.fit(x, x * abs(x)^3)$coefficients
        U <- U %*% diag(sqrt(diag(solve(crossprod(U)))))
        Lr <- x %*% U
    } else {
        Lr <- .fa_gpa(rotate, L)
    }
    Lr <- matrix(Lr, nrow = nrow(L))

    # General relations: rotated = L %*% M, so factor covariance = (M'M)^-1
    M <- qr.solve(L, Lr)
    Phi <- solve(crossprod(M))
    s <- sqrt(diag(Phi))
    Phi <- Phi / outer(s, s)
    Lr <- sweep(Lr, 2L, s, `*`)
    M <- sweep(M, 2L, s, `*`)

    # Order factors by variance accounted for, and make loadings mostly positive
    ss <- diag(Phi %*% crossprod(Lr))
    ord <- order(ss, decreasing = TRUE)
    Lr <- Lr[, ord, drop = FALSE]
    M <- M[, ord, drop = FALSE]
    Phi <- Phi[ord, ord, drop = FALSE]
    sgn <- ifelse(colSums(Lr) < 0, -1, 1)
    Lr <- sweep(Lr, 2L, sgn, `*`)
    M <- sweep(M, 2L, sgn, `*`)
    Phi <- Phi * outer(sgn, sgn)

    list(loadings = Lr, Phi = Phi, M = M)
}


# Compare solutions with different numbers of factors (a named list of
# `experdyn_fa_multilevel` objects): performance table and best solution
# (lowest BIC among the converged solutions). Solutions without a finite BIC
# are not considered; if none has one, the solution with the fewest factors
# is chosen instead (preferring converged solutions), with a warning.
.fa_comparison <- function(solutions) {
    fi <- t(vapply(
        solutions,
        function(s) s$fit_indices[c("logLik", "df", "AIC", "BIC")],
        numeric(4L)
    ))
    n_fac <- vapply(solutions, function(s) s$nfactors, integer(1L))
    converged <- vapply(solutions, function(s) s$converged, logical(1L))
    has_bic <- is.finite(fi[, "BIC"])

    if (any(has_bic)) {
        if (!all(has_bic)) {
            warning(
                "The BIC could not be computed for the solution(s) with ",
                paste(n_fac[!has_bic], collapse = ", "),
                " factor(s), which are not considered for the best solution.",
                call. = FALSE
            )
        }
        candidates <- converged & has_bic
        if (!any(candidates)) {
            candidates <- has_bic
            warning(
                "None of the solutions converged; the best solution is ",
                "chosen among all of them.",
                call. = FALSE
            )
        }
        delta <- fi[, "BIC"] - min(fi[candidates, "BIC"])
        w <- ifelse(candidates, exp(-0.5 * delta), 0)
        w <- w / sum(w)
        best <- which(candidates)[which.min(fi[candidates, "BIC"])]
    } else {
        # No BIC at all (every fit has a non-finite likelihood): fall back to
        # the most parsimonious solution, preferring converged ones
        pool <- if (any(converged)) which(converged) else seq_along(solutions)
        best <- pool[which.min(n_fac[pool])]
        warning(
            "No solution has a valid BIC; the best solution is the one with ",
            "the fewest factors (",
            n_fac[[best]],
            ")",
            if (any(converged)) " among the converged ones",
            ". Check `$solutions` before relying on it.",
            call. = FALSE
        )
        delta <- w <- rep(NA_real_, nrow(fi))
    }

    performance <- data.frame(
        Factors = unname(n_fac),
        Parameters = as.integer(fi[, "df"]),
        logLik = fi[, "logLik"],
        AIC = fi[, "AIC"],
        BIC = fi[, "BIC"],
        Delta_BIC = delta,
        BIC_weight = w,
        Explained = vapply(
            solutions,
            function(s) mean(s$communality),
            numeric(1L)
        ),
        Converged = converged,
        row.names = NULL
    )

    out <- list(
        performance = performance,
        best = solutions[[best]],
        solutions = solutions
    )
    class(out) <- "experdyn_fa_multilevel_comparison"
    out
}


# Represent a solution with the elements of a psych::fa() result, so that
# parameters::model_parameters() can process it with its `fa` method (and the
# result works with the rest of easystats). Factor scores are kept for the
# observed rows only (as with psych), and `complete` flags those rows.
.fa_as_psych <- function(x) {
    L <- unclass(x$loadings)
    p <- nrow(L)
    k <- ncol(L)

    # Variance accounted for, computed like psych::fa() (accounting for the
    # factor correlations with oblique rotations)
    ss <- diag(x$Phi %*% crossprod(L))
    names(ss) <- colnames(L)
    vaccounted <- rbind(`SS loadings` = ss, `Proportion Var` = ss / p)
    if (k > 1L) {
        vaccounted <- rbind(
            vaccounted,
            `Cumulative Var` = cumsum(ss / p),
            `Proportion Explained` = ss / sum(ss),
            `Cumulative Proportion` = cumsum(ss / sum(ss))
        )
    }

    scores <- NULL
    complete <- NULL
    if (!is.null(x$scores)) {
        scores <- as.matrix(x$scores[colnames(L)])
        complete <- stats::complete.cases(scores)
        scores <- scores[complete, , drop = FALSE]
        rownames(scores) <- NULL
    }

    out <- list(
        loadings = x$loadings,
        Phi = x$Phi,
        factors = k,
        # Eigenvalues of the common part (reduced correlation matrix)
        values = eigen(
            L %*% x$Phi %*% t(L),
            symmetric = TRUE,
            only.values = TRUE
        )$values,
        Vaccounted = vaccounted,
        communality = x$communality,
        uniquenesses = x$uniquenesses,
        # Hofmann's index of complexity, as in psych::fa()
        complexity = rowSums(L^2)^2 / rowSums(L^4),
        # A single factor is not rotated
        rotation = if (k == 1L) "none" else x$rotate,
        scores = scores,
        fn = "fa"
    )
    class(out) <- c("psych", "fa")
    list(fa = out, complete = complete)
}


# =============================================================================
# Exported functions
# =============================================================================

#' Multilevel Exploratory Factor Analysis
#'
#' @description
#' Exploratory factor analysis (EFA) for repeated-measures data, such as an
#' ESM/EMA questionnaire answered many times by each participant.
#'
#' The factor model is fitted as a **mixed model** (via \pkg{glmmTMB}). Each
#' grouping variable listed in `random` gets *item-specific random intercepts*
#' (e.g., each participant's own average on each item, with an unstructured
#' covariance between items). The factors then describe how the items
#' **co-fluctuate around those averages**, i.e., the within-level structure.
#' The result is a *single* set of loadings, interpreted like a regular EFA.
#'
#' With `random = NULL`, the model reduces to a standard maximum-likelihood
#' EFA (the same model as [stats::factanal()] or `psych::fa(fm = "ml")`).
#'
#' @details
#' **Model.** Items are reshaped to long format and modelled as
#' `value ~ 0 + item + (0 + item | group) + rr(0 + item | observation, d = nfactors)`,
#' with one residual variance per item. The reduced-rank `rr()` term is the
#' factor model: each observation (row of `data`) has `nfactors` latent scores
#' that load on the items. Each `(1 | group)` in `random` adds a
#' `(0 + item | group)` term, absorbing stable differences between groups.
#' Several grouping variables can be combined, crossed
#' (`~ (1 | Participant) + (1 | Day)`) or nested (`~ (1 | Site/Participant)`).
#'
#' **Loadings** are standardised relative to the observation-level (within)
#' variance of each item, then rotated with \pkg{GPArotation} (10 random
#' starts, to avoid local optima). Varimax uses Kaiser normalisation, like
#' [stats::varimax()]; promax is computed from that varimax solution, like
#' [stats::promax()]. With a single grouping variable and many observations
#' per group, the loadings are close to those of an EFA run on
#' person-mean-centred data.
#'
#' **Missing data.** Item-level missing values are handled by full-information
#' maximum likelihood (all available responses are used). Rows where all items
#' are missing are excluded and get `NA` factor scores.
#'
#' **Choosing the number of factors.** The model has a proper likelihood, so
#' solutions with different numbers of factors can be compared with
#' information criteria. Passing a vector to `nfactors` (e.g., `1:4`) fits all
#' of them and returns a comparison (see *Value*); the best solution is the one
#' with the lowest BIC. The BIC uses the number of observations (rows of
#' `data`), as in standard factor analysis, rather than the number of item
#' responses (which [glmmTMB::glmmTMB()] would count, over-penalising
#' additional factors). The AIC is also reported, but it tends to favour too
#' many factors in large samples. A solution that fails with an error is
#' dropped from the comparison with a warning, and solutions that did not
#' converge are only chosen as best if none of them converged.
#'
#' **Recommended use in experdyn.** Run `fa_multilevel()` on the raw data,
#' *before* [resample_timeseries()]: interpolated data would artificially
#' inflate the sample size. The `$scores` data frame keeps the original
#' non-item columns (participant, timestamp, ...), so it can be passed directly
#' to [resample_timeseries()].
#'
#' **Number of groups.** Each grouping variable gets an unstructured item
#' covariance matrix (`p(p + 1) / 2` parameters for `p` items), which needs
#' enough groups to be estimated. Grouping variables with few levels (e.g.,
#' fewer than a few times the number of items) may fail to converge.
#'
#' **Limitations.** Items are treated as continuous (Gaussian). Autocorrelation
#' between successive observations is not modelled: loadings remain unbiased,
#' but the model treats observations as exchangeable within each group, so no
#' standard errors are reported. Fitting can take a minute or more for large
#' datasets.
#'
#' @param data A data frame with one row per observation (e.g., one ESM
#'   prompt), item columns, and the grouping column(s) used in `random`.
#' @param nfactors `[integer: 1]`\cr
#'   Number of factors. If several values are given (e.g., `1:4`), each
#'   solution is fitted and compared (see *Value*).
#' @param random `[formula or NULL: NULL]`\cr
#'   One-sided formula of random intercepts, e.g. `~ (1 | Participant)`. Only
#'   intercepts are supported (`(1 | group)`), possibly crossed or nested.
#'   `NULL` fits a standard (single-level) EFA.
#' @param rotate `[character(1): "oblimin"]`\cr
#'   Rotation method: `"none"`, `"varimax"`, `"promax"`, or one of the
#'   \pkg{GPArotation} methods `"oblimin"`, `"quartimin"`, `"geominQ"`,
#'   `"geominT"`, `"bentlerQ"`, `"bentlerT"`, `"simplimax"`, `"quartimax"`,
#'   `"equamax"`, `"infomaxQ"`, `"infomaxT"`, `"bifactorQ"`, `"bifactorT"`.
#' @param items `[character or NULL: NULL]`\cr
#'   Names of the item columns. If `NULL`, all numeric columns except the
#'   grouping variables are used.
#' @param scores `[logical(1): TRUE]`\cr
#'   Whether to compute factor scores.
#' @param verbose `[logical(1): TRUE]`\cr
#'   Print progress messages.
#' @param ... Additional arguments passed to [glmmTMB::glmmTMB()] (e.g.,
#'   `control`).
#'
#' @return With a single value of `nfactors`, an object of class
#'   `experdyn_fa_multilevel` — a named list with:
#'
#'   | Element | Description |
#'   |---------|-------------|
#'   | `loadings` | Standardised, rotated loadings (items × factors; class `loadings`). |
#'   | `Phi` | Factor correlation matrix. |
#'   | `communality` | Within-level communalities (`h2`). |
#'   | `uniquenesses` | Within-level uniquenesses (`u2 = 1 - h2`). |
#'   | `variance` | Data frame decomposing each item's total variance into the share due to each grouping variable, the factors, and the residual. |
#'   | `scores` | `data` with the item columns replaced by factor scores (conditional modes, analogous to regression scores); `NULL` if `scores = FALSE`. |
#'   | `fit_indices` | Named vector with `logLik`, `df` (number of parameters), `AIC`, `BIC` (based on the number of observations). The log-likelihood is reported even when the Hessian is not positive definite (where `stats::logLik()` on the `glmmTMB` model returns `NA`). |
#'   | `converged` | Whether the optimiser converged. |
#'   | `pd_hessian` | Whether the Hessian is positive definite. `FALSE` often means that a variance is estimated at zero (e.g., an item with no differences between groups); the loadings can still be usable. |
#'   | `model` | The underlying `glmmTMB` model. |
#'   | `items`, `nfactors`, `rotate`, `random`, `groups`, `n_obs`, `n_groups` | Settings and sample sizes. |
#'
#'   With several values of `nfactors`, an object of class
#'   `experdyn_fa_multilevel_comparison` — a named list with:
#'
#'   | Element | Description |
#'   |---------|-------------|
#'   | `performance` | Data frame with one row per solution (printed by default): `Factors`, `Parameters`, `logLik`, `AIC`, `BIC`, `Delta_BIC` (difference from the lowest BIC), `BIC_weight` (relative support for each solution, summing to 1), `Explained` (proportion of the within-level item variance explained by the factors) and `Converged`. |
#'   | `best` | The solution with the lowest BIC among the converged ones (an `experdyn_fa_multilevel` object). If no solution has a valid BIC, the solution with the fewest factors (preferring converged ones), with a warning. |
#'   | `solutions` | List of all successfully fitted solutions, named `n` followed by their number of factors (e.g., `$solutions$n3` for the 3-factor solution). |
#'
#' @seealso [resample_timeseries()] to process the factor scores further.
#'   [model_parameters()][model_parameters.experdyn_fa_multilevel] to get the
#'   loadings as a \pkg{parameters} table, which can be plotted with
#'   \pkg{see} and processed like the output of
#'   [parameters::factor_analysis()].
#'
#' @examples
#' \donttest{
#' if (requireNamespace("glmmTMB", quietly = TRUE) &&
#'     requireNamespace("GPArotation", quietly = TRUE)) {
#'     # 30 participants x 30 prompts, 6 items, 2 within-person factors
#'     set.seed(1)
#'     L <- cbind(c(.8, .7, .6, 0, 0, 0), c(0, 0, 0, .8, .7, .6))
#'     d <- do.call(rbind, lapply(1:30, function(i) {
#'         f <- matrix(rnorm(30 * 2), 30, 2)
#'         y <- f %*% t(L) + matrix(rnorm(30 * 6, sd = .6), 30, 6)
#'         y <- sweep(y, 2, rnorm(6, sd = .7), `+`) # participant's own averages
#'         data.frame(Participant = i, Prompt = 1:30, y)
#'     }))
#'
#'     efa <- fa_multilevel(
#'         d,
#'         nfactors = 2,
#'         random = ~ (1 | Participant),
#'         items = paste0("X", 1:6)
#'     )
#'     efa
#'     head(efa$scores)
#' }
#' }
#'
#' @export
fa_multilevel <- function(
    data,
    nfactors = 1,
    random = NULL,
    rotate = "oblimin",
    items = NULL,
    scores = TRUE,
    verbose = TRUE,
    ...
) {
    # --- 1. Validate input ---
    if (inherits(data, "experdyn_resampled")) {
        stop(
            "`fa_multilevel()` should be run on the raw (non-resampled) data: ",
            "interpolated observations would inflate the sample size. ",
            "Run it before `resample_timeseries()`.",
            call. = FALSE
        )
    }
    if (!is.data.frame(data)) {
        stop("`data` must be a data frame.", call. = FALSE)
    }
    for (pkg in c("glmmTMB", "GPArotation")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(
                "Package `",
                pkg,
                "` is required for `fa_multilevel()`. ",
                "Install it with `install.packages(\"",
                pkg,
                "\")`.",
                call. = FALSE
            )
        }
    }
    if (
        !is.numeric(nfactors) ||
            length(nfactors) < 1L ||
            anyNA(nfactors) ||
            any(nfactors < 1) ||
            any(nfactors != round(nfactors))
    ) {
        stop(
            "`nfactors` must be a positive integer, or a vector of positive ",
            "integers (e.g., `1:4`).",
            call. = FALSE
        )
    }
    nfactors <- sort(unique(as.integer(nfactors)))
    rotate <- match.arg(
        rotate,
        choices = c("none", "varimax", "promax", .fa_gpa_rotations)
    )

    groups <- .fa_parse_random(random)
    group_vars <- unique(unlist(lapply(groups, function(g) {
        all.vars(str2lang(g))
    })))
    missing_groups <- setdiff(group_vars, colnames(data))
    if (length(missing_groups) > 0L) {
        stop(
            "Grouping variable(s) not found in `data`: ",
            paste(missing_groups, collapse = ", "),
            call. = FALSE
        )
    }
    reserved <- intersect(c(".value", ".item", ".obs"), colnames(data))
    if (length(reserved) > 0L) {
        stop(
            "`data` must not contain columns named ",
            paste0("`", reserved, "`", collapse = ", "),
            ".",
            call. = FALSE
        )
    }

    # --- 2. Items ---
    if (is.null(items)) {
        is_num <- vapply(data, is.numeric, logical(1L))
        items <- setdiff(colnames(data)[is_num], group_vars)
        if (verbose) {
            message(
                "Using ",
                length(items),
                " numeric columns as items: ",
                paste(items, collapse = ", ")
            )
        }
    } else {
        missing_items <- setdiff(items, colnames(data))
        if (length(missing_items) > 0L) {
            stop(
                "Item column(s) not found in `data`: ",
                paste(missing_items, collapse = ", "),
                call. = FALSE
            )
        }
        non_num <- items[!vapply(data[items], is.numeric, logical(1L))]
        if (length(non_num) > 0L) {
            stop(
                "Item column(s) must be numeric: ",
                paste(non_num, collapse = ", "),
                call. = FALSE
            )
        }
    }
    overlap <- intersect(items, group_vars)
    if (length(overlap) > 0L) {
        stop(
            "Grouping variable(s) cannot also be items: ",
            paste(overlap, collapse = ", "),
            call. = FALSE
        )
    }
    p <- length(items)
    if (p < 3L) {
        stop("At least 3 items are required.", call. = FALSE)
    }
    k_max <- max(nfactors)
    if ((p - k_max)^2 < (p + k_max)) {
        stop(
            k_max,
            " factors are too many for ",
            p,
            " items (the factor model would not be identified).",
            call. = FALSE
        )
    }

    # --- Several numbers of factors: fit each and compare ---
    # A solution that fails (error) is dropped with a warning, so that one
    # problematic number of factors does not lose the others.
    if (length(nfactors) > 1L) {
        errors <- character(0L)
        solutions <- lapply(nfactors, function(k) {
            t0 <- Sys.time()
            sol <- tryCatch(
                fa_multilevel(
                    data,
                    nfactors = k,
                    random = random,
                    rotate = rotate,
                    items = items,
                    scores = scores,
                    verbose = FALSE,
                    ...
                ),
                error = function(e) {
                    errors[[as.character(k)]] <<- conditionMessage(e)
                    NULL
                }
            )
            if (is.null(sol)) {
                warning(
                    "The ",
                    k,
                    "-factor solution failed and was dropped from the ",
                    "comparison: ",
                    errors[[as.character(k)]],
                    call. = FALSE
                )
            } else if (verbose) {
                message(sprintf(
                    "Fitted %d factor(s) in %.1f seconds.",
                    k,
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))
                ))
            }
            sol
        })
        names(solutions) <- paste0("n", nfactors)
        solutions <- Filter(Negate(is.null), solutions)
        if (length(solutions) == 0L) {
            stop(
                "All solutions failed:\n",
                paste0("  - ", names(errors), " factor(s): ", errors, collapse = "\n"),
                call. = FALSE
            )
        }
        return(.fa_comparison(solutions))
    }

    x <- as.matrix(data[items])
    item_sd <- apply(x, 2L, stats::sd, na.rm = TRUE)
    if (any(!is.finite(item_sd) | item_sd == 0)) {
        stop(
            "Item(s) with zero or undefined variance: ",
            paste(items[!is.finite(item_sd) | item_sd == 0], collapse = ", "),
            call. = FALSE
        )
    }
    # Standardise for numerical stability (standardised results are unaffected)
    z <- scale(x)
    observed_rows <- which(rowSums(!is.na(z)) > 0L)
    if (length(observed_rows) < nrow(z) && verbose) {
        message(
            nrow(z) - length(observed_rows),
            " row(s) with all items missing were excluded."
        )
    }

    # --- 3. Long format ---
    n <- nrow(z)
    long <- data.frame(
        .obs = factor(rep(seq_len(n), times = p)),
        .item = factor(rep(items, each = n), levels = items),
        .value = as.vector(z)
    )
    for (v in group_vars) {
        long[[v]] <- factor(rep(data[[v]], times = p))
    }
    long <- long[!is.na(long$.value), , drop = FALSE]
    if (length(group_vars) > 0L && anyNA(long[group_vars])) {
        stop(
            "Grouping variable(s) contain missing values for some observations.",
            call. = FALSE
        )
    }

    n_groups <- vapply(
        groups,
        function(g) {
            length(unique(interaction(
                long[all.vars(str2lang(g))],
                drop = TRUE
            )))
        },
        integer(1L)
    )
    for (g in groups[n_groups < p]) {
        warning(
            "Grouping term `",
            g,
            "` has fewer groups (",
            n_groups[[g]],
            ") than items (",
            p,
            "); its item covariance matrix may be poorly estimated.",
            call. = FALSE
        )
    }

    # --- 4. Fit the mixed-model factor analysis ---
    re_terms <- vapply(
        groups,
        function(g) paste0("(0 + .item | ", g, ")"),
        character(1L)
    )
    rhs <- c(
        "0 + .item",
        re_terms,
        paste0("rr(0 + .item | .obs, d = ", nfactors, ")")
    )
    model_formula <- stats::as.formula(paste(
        ".value ~",
        paste(rhs, collapse = " + ")
    ))

    # Called through a small wrapper so that the stored model call refers to
    # `long` by name (rather than embedding the data), while letting users
    # override `control` through `...`.
    fit_model <- function(
        ...,
        control = glmmTMB::glmmTMBControl(
            optCtrl = list(iter.max = 5000, eval.max = 5000)
        )
    ) {
        glmmTMB::glmmTMB(
            model_formula,
            dispformula = ~ 0 + .item,
            data = long,
            REML = FALSE,
            control = control,
            ...
        )
    }
    if (verbose) {
        message("Fitting the factor model with glmmTMB (may take a while)...")
    }
    t0 <- Sys.time()
    model <- fit_model(...)
    if (verbose) {
        message(sprintf(
            "Done in %.1f seconds.",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))
        ))
    }
    converged <- isTRUE(model$fit$convergence == 0)
    pd_hessian <- isTRUE(model$sdr$pdHess)

    # --- 5. Loadings ---
    fact_load <- model$obj$env$report(model$fit$parfull)$fact_load
    L_raw <- fact_load[[which(vapply(fact_load, length, integer(1L)) > 0L)]]
    L_raw <- matrix(L_raw, nrow = p)

    # Residual SD per item (glmmTMB's Gaussian dispersion is on the SD scale)
    resid_sd <- stats::predict(model, type = "disp")[match(items, long$.item)]
    theta <- unname(resid_sd)^2
    within_var <- rowSums(L_raw^2) + theta
    L_std <- L_raw / sqrt(within_var)

    rot <- .fa_rotate(L_std, rotate)
    fnames <- paste0("F", seq_len(nfactors))
    loadings <- rot$loadings
    dimnames(loadings) <- list(items, fnames)
    Phi <- rot$Phi
    dimnames(Phi) <- list(fnames, fnames)
    communality <- stats::setNames(rowSums(L_std^2), items)

    # --- 6. Variance decomposition (proportion of total variance) ---
    vc <- glmmTMB::VarCorr(model)$cond
    comp <- lapply(groups, function(g) diag(as.matrix(vc[[g]])))
    names(comp) <- groups
    comp$Factors <- rowSums(L_raw^2)
    comp$Residual <- theta
    comp <- as.data.frame(lapply(comp, unname), check.names = FALSE)
    comp <- comp / rowSums(comp)
    variance <- data.frame(Item = items, comp, check.names = FALSE)

    # --- 7. Factor scores (conditional modes of the latent factors) ---
    score_df <- NULL
    if (isTRUE(scores)) {
        u <- .fa_latent_scores(model, L_raw)
        u_rot <- u %*% t(solve(rot$M))
        f_mat <- matrix(NA_real_, nrow = n, ncol = nfactors)
        f_mat[as.integer(rownames(u)), ] <- u_rot
        colnames(f_mat) <- fnames
        clash <- intersect(fnames, setdiff(colnames(data), items))
        if (length(clash) > 0L) {
            warning(
                "Column(s) ",
                paste(clash, collapse = ", "),
                " of `data` were replaced by the factor scores in `$scores`.",
                call. = FALSE
            )
        }
        score_df <- data.frame(
            data[setdiff(colnames(data), c(items, fnames))],
            f_mat,
            check.names = FALSE
        )
    }

    # BIC with the number of observations (rows), as in standard factor
    # analysis: stats::BIC() would count every item response.
    # The log-likelihood is taken from the optimiser: stats::logLik() returns
    # NA whenever the Hessian is not positive definite, which is common here
    # (a variance at zero) and would make solutions impossible to compare.
    ll <- -model$fit$objective
    n_par <- attr(stats::logLik(model), "df")
    fit_indices <- c(
        logLik = ll,
        df = n_par,
        AIC = -2 * ll + 2 * n_par,
        BIC = -2 * ll + log(length(observed_rows)) * n_par
    )

    out <- list(
        loadings = structure(loadings, class = "loadings"),
        Phi = Phi,
        communality = communality,
        uniquenesses = 1 - communality,
        variance = variance,
        scores = score_df,
        fit_indices = fit_indices,
        converged = converged,
        pd_hessian = pd_hessian,
        model = model,
        items = items,
        nfactors = nfactors,
        rotate = rotate,
        random = random,
        groups = groups,
        n_obs = length(observed_rows),
        n_groups = n_groups
    )
    class(out) <- "experdyn_fa_multilevel"
    out
}


#' Print an experdyn_fa_multilevel object
#'
#' @param x An `experdyn_fa_multilevel` object.
#' @param digits `[integer(1): 2]`\cr
#'   Number of decimal places.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#' @export
print.experdyn_fa_multilevel <- function(x, digits = 2L, ...) {
    cat("===== Multilevel Exploratory Factor Analysis =====\n")
    cat(sprintf("  Items        : %d\n", length(x$items)))
    cat(sprintf("  Observations : %d\n", x$n_obs))
    if (length(x$groups) == 0L) {
        cat("  Random       : none (standard EFA)\n")
    } else {
        cat(sprintf(
            "  Random       : %s\n",
            paste(deparse(x$random), collapse = "")
        ))
        cat(sprintf(
            "  Groups       : %s\n",
            paste(
                sprintf("%s = %d", names(x$n_groups), x$n_groups),
                collapse = ", "
            )
        ))
    }
    cat(sprintf(
        "  Factors      : %d (rotation: %s)\n",
        x$nfactors,
        x$rotate
    ))
    if (!x$converged) {
        cat("  WARNING      : the optimiser did not converge.\n")
    } else if (!isTRUE(x$pd_hessian)) {
        cat(
            "  Note         : non-positive-definite Hessian, often a variance",
            "estimated at zero\n                 (see the variance decomposition",
            "below).\n"
        )
    }

    level <- if (length(x$groups) == 0L) "" else " within-level"
    cat(sprintf("\nStandardised%s loadings:\n", level))
    L <- unclass(x$loadings)
    tbl <- round(cbind(L, h2 = x$communality, u2 = x$uniquenesses), digits)
    print(tbl)

    ss <- diag(x$Phi %*% crossprod(L))
    cat("\n")
    print(round(
        rbind(
            "SS loadings" = ss,
            "Proportion Var" = ss / length(x$items)
        ),
        digits
    ))

    if (x$nfactors > 1L) {
        cat("\nFactor correlations:\n")
        print(round(x$Phi, digits))
    }

    cat("\nVariance decomposition (share of each item's total variance):\n")
    v <- x$variance
    num <- vapply(v, is.numeric, logical(1L))
    v[num] <- lapply(v[num], round, digits = digits)
    print(v, row.names = FALSE)

    cat(sprintf(
        "\nFit: logLik = %.1f, AIC = %.1f, BIC = %.1f (df = %d)\n",
        x$fit_indices[["logLik"]],
        x$fit_indices[["AIC"]],
        x$fit_indices[["BIC"]],
        as.integer(x$fit_indices[["df"]])
    ))
    if (!is.null(x$scores)) {
        cat("  Factor scores : use `$scores`\n")
    }
    cat("  glmmTMB model : use `$model`\n")
    cat("==================================================\n")
    invisible(x)
}


#' Print an experdyn_fa_multilevel_comparison object
#'
#' @param x An `experdyn_fa_multilevel_comparison` object, returned by
#'   [fa_multilevel()] when several values of `nfactors` are given.
#' @param digits `[integer(1): 2]`\cr
#'   Number of decimal places for `BIC_weight` and `Explained` (log-likelihood
#'   and information criteria are shown with 1 decimal).
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#' @export
print.experdyn_fa_multilevel_comparison <- function(x, digits = 2L, ...) {
    best <- x$best
    cat("===== Multilevel EFA: comparing numbers of factors =====\n")
    cat(sprintf("  Items        : %d\n", length(best$items)))
    cat(sprintf("  Observations : %d\n", best$n_obs))
    if (length(best$groups) == 0L) {
        cat("  Random       : none (standard EFA)\n")
    } else {
        cat(sprintf(
            "  Random       : %s\n",
            paste(deparse(best$random), collapse = "")
        ))
    }
    cat(sprintf("  Rotation     : %s\n\n", best$rotate))

    perf <- x$performance
    tbl <- data.frame(
        Factors = perf$Factors,
        logLik = sprintf("%.1f", perf$logLik),
        AIC = sprintf("%.1f", perf$AIC),
        BIC = sprintf("%.1f", perf$BIC),
        Delta_BIC = sprintf("%.1f", perf$Delta_BIC),
        BIC_weight = formatC(perf$BIC_weight, format = "f", digits = digits),
        Explained = formatC(perf$Explained, format = "f", digits = digits),
        check.names = FALSE
    )
    if (!all(perf$Converged)) {
        tbl$Converged <- ifelse(perf$Converged, "yes", "no")
    }
    tbl[[" "]] <- ifelse(perf$Factors == best$nfactors, "<- best", "")
    print(tbl, row.names = FALSE, right = TRUE)
    cat(
        "\n  Explained: proportion of within-level item variance explained",
        "by the factors.\n"
    )

    label <- sprintf(
        "Best solution (%s)",
        if (any(is.finite(perf$BIC))) "lowest BIC" else "fewest factors"
    )
    cat(sprintf(
        "  %s : %d factor(s), use `$best`\n",
        label,
        best$nfactors
    ))
    cat(sprintf(
        "  %-*s : %s\n",
        nchar(label),
        "All solutions",
        paste0("`$solutions$", names(x$solutions), "`", collapse = ", ")
    ))
    cat("========================================================\n")
    invisible(x)
}


#' Loadings of a multilevel factor analysis as a parameters table
#'
#' @description
#' Methods for [parameters::model_parameters()], returning the loadings of
#' [fa_multilevel()] in the same format as [parameters::factor_analysis()]
#' (an object of class `parameters_efa`). The result can then be used with
#' the usual \pkg{easystats} tools: printing (with `threshold`, `sort`,
#' `labels`), `summary()` (variance explained and factor correlations),
#' `predict()` (factor scores), [parameters::closest_component()],
#' [parameters::convert_efa_to_cfa()], and `plot()` from the \pkg{see}
#' package (`type = "bar"`, `"line"` or `"graph"`).
#'
#' @details
#' As in the print method of [fa_multilevel()], the loadings, uniquenesses
#' and variance explained are **within-level** quantities when `random` is
#' used (relative to the observation-level variance of each item, once the
#' differences between groups are removed).
#'
#' `predict()` without `newdata` returns the factor scores (one row per row of
#' the original data, `NA` for rows with all items missing). Scores for new
#' data are not available. The `fa_multilevel()` object is stored in the
#' `model` attribute.
#'
#' For a comparison of several numbers of factors (`nfactors = 1:4`), the
#' parameters of the best solution (`$best`) are returned.
#'
#' @param model An object returned by [fa_multilevel()].
#' @param sort `[logical(1): FALSE]`\cr
#'   Sort the items by their main factor.
#' @param threshold `[numeric(1), "max" or NULL: NULL]`\cr
#'   Loadings below this (absolute) value are hidden when printing; `"max"`
#'   only shows the highest loading of each item.
#' @param labels `[character or NULL: NULL]`\cr
#'   Labels for the items (e.g., the questions), added as a `Label` column.
#' @param verbose `[logical(1): TRUE]`\cr
#'   Toggle warnings.
#' @param ... Passed to [parameters::model_parameters()].
#'
#' @return A data frame of class `parameters_efa`, with one row per item: the
#'   loadings on each factor, the item `Complexity` (Hofmann's index) and its
#'   `Uniqueness`.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("glmmTMB", quietly = TRUE) &&
#'     requireNamespace("GPArotation", quietly = TRUE) &&
#'     requireNamespace("parameters", quietly = TRUE)) {
#'     set.seed(1)
#'     L <- cbind(c(.8, .7, .6, 0, 0, 0), c(0, 0, 0, .8, .7, .6))
#'     d <- do.call(rbind, lapply(1:30, function(i) {
#'         f <- matrix(rnorm(30 * 2), 30, 2)
#'         y <- f %*% t(L) + matrix(rnorm(30 * 6, sd = .6), 30, 6)
#'         y <- sweep(y, 2, rnorm(6, sd = .7), `+`)
#'         data.frame(Participant = i, Prompt = 1:30, y)
#'     }))
#'     efa <- fa_multilevel(
#'         d,
#'         nfactors = 2,
#'         random = ~ (1 | Participant),
#'         items = paste0("X", 1:6),
#'         verbose = FALSE
#'     )
#'
#'     loadings <- parameters::model_parameters(efa, sort = TRUE, threshold = 0.3)
#'     print(loadings)
#'     print(summary(loadings))
#'     print(head(predict(loadings))) # factor scores
#'
#'     if (requireNamespace("see", quietly = TRUE)) {
#'         print(plot(loadings))
#'     }
#' }
#' }
#'
#' @exportS3Method parameters::model_parameters
model_parameters.experdyn_fa_multilevel <- function(
    model,
    sort = FALSE,
    threshold = NULL,
    labels = NULL,
    verbose = TRUE,
    ...
) {
    as_fa <- .fa_as_psych(model)
    out <- parameters::model_parameters(
        as_fa$fa,
        sort = sort,
        threshold = threshold,
        labels = labels,
        verbose = verbose,
        ...
    )
    attr(out, "model") <- model
    attr(out, "complete_cases") <- as_fa$complete
    out
}


#' @rdname model_parameters.experdyn_fa_multilevel
#' @exportS3Method parameters::model_parameters
model_parameters.experdyn_fa_multilevel_comparison <- function(model, ...) {
    parameters::model_parameters(model$best, ...)
}
