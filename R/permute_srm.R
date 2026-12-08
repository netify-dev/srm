#' Permutation test for SRM variance components
#'
#' Compares observed SRM variance and covariance components against a
#' permutation (randomization) null distribution that preserves network
#' size and the marginal distribution of tie values but destroys
#' relational structure.
#'
#' @param mat A square matrix, list of square matrices, `netify` object, or
#'   an object of class `srm`. Two-mode networks are not supported; an
#'   error is raised for rectangular input or a two-mode design.
#' @param mode Network design, as in [srm()]. An explicit bipartite
#'   design is refused even when its matrix is square. A fitted `srm`
#'   object retains its declared design.
#' @param n_perms Number of permutations (default 1000).
#' @param time Optional time points to subset to.
#' @param seed Optional random seed for reproducibility.
#' @param method Permutation null. `"entry"` (default) shuffles the
#'   observed off-diagonal entries across the observed off-diagonal cells,
#'   a no-structure reference for all components. `"relabel"` permutes
#'   rows and columns independently; under that null only the
#'   relationship-covariance (reciprocity) comparison is informative.
#'   See Details.
#'
#' @return An object of class `srm_permtest` containing:
#' \describe{
#'   \item{observed}{Named vector of observed variance components.}
#'   \item{perm_dist}{Matrix of permuted variance components
#'     (`n_perms` x components).}
#'   \item{p_values}{One-tailed p-values for each component.}
#'   \item{n_perms}{Number of permutations used.}
#'   \item{method}{Permutation method used (`"entry"` or `"relabel"`).}
#' }
#'
#' @details
#' With `method = "entry"`, the observed (non-missing) off-diagonal
#' entries of each matrix are shuffled without replacement and reassigned
#' to the same off-diagonal cells. The diagonal and the missingness
#' pattern are preserved. This destroys actor structure, partner
#' structure, and the pairing of \eqn{(i,j)} with \eqn{(j,i)}, while
#' keeping the marginal distribution of tie values. It is a no-structure
#' reference for actor variance, partner variance, relationship
#' covariance, and actor-partner covariance.
#'
#' With `method = "relabel"`, rows and columns are permuted independently.
#' This rearranges row and column means but leaves their multiset
#' essentially intact, so the null distributions of actor variance,
#' partner variance, and actor-partner covariance track the observed
#' values and do not test actor or partner heterogeneity. Only the
#' relationship-covariance comparison is informative, because independent
#' relabeling destroys the \eqn{(i,j)}/\eqn{(j,i)} pairing.
#'
#' Under either null, the structure removed from the other components
#' moves into the dyadic residual, so the permuted unique variance is
#' typically at least as large as the observed value. A p-value near 1 for
#' unique variance is uninformative and does not imply that dyadic effects
#' are absent.
#'
#' For longitudinal input (a list of matrices), each time period is
#' permuted independently and components are averaged across periods.
#'
#' The plot method ([plot.srm_permtest()]) shows each null distribution
#' as a histogram with the observed value marked.
#'
#' @examples
#' \donttest{
#' data(classroom)
#' pt = permute_srm(classroom, n_perms = 200, seed = 6886)
#' print(pt)
#' }
#'
#' @importFrom stats setNames
#' @export
permute_srm <- function(
	mat,
	n_perms = 1000,
	time = NULL,
	seed = NULL,
	method = c("entry", "relabel"),
	mode = c("auto", "unipartite", "bipartite")
) {

	method <- match.arg(method)
	mode <- match.arg(mode)

	if (!is.null(seed)) set.seed(seed)

	# accept srm objects directly
	if (inherits(mat, "srm")) {
		declared_bip <- identical(mode, "bipartite")
		conflict <- !identical(mode, "auto") && declared_bip != isTRUE(mat$bipartite)
		if (conflict) {
			cli::cli_abort(
				"{.arg mode} conflicts with the fitted model's design.",
				class = "srm_mode"
			)
		}
		if (mat$bipartite) {
			cli::cli_abort(c(
				"Permutation testing is only supported for unipartite (square) networks.",
				"i" = "Bipartite networks require a different permutation scheme."
			))
		}
		matrices <- mat$matrices
		# apply time filter if requested
		if (!is.null(time)) {
			invalid_t <- time[!time %in% names(matrices)]
			if (length(invalid_t) > 0) {
				cli::cli_abort("Time point(s) not found: {.val {invalid_t}}.")
			}
			matrices <- matrices[time]
		}
	} else {
		matrices <- .prepare_input(mat, time)
	}

	# the permutation scheme requires a one-mode design
	if (.srm_is_bipartite(matrices, mode)) {
		cli::cli_abort(c(
			"Permutation testing is only supported for unipartite (square) networks.",
			"i" = "Bipartite networks require a different permutation scheme."
		))
	}

	# observed
	obs_fit <- lapply(matrices, .srm_decompose)
	obs_stats <- lapply(obs_fit, function(r) {
		s <- r$stats
		stats::setNames(s$variance, s$component)
	})

	# average across time
	comps <- names(obs_stats[[1]])
	obs_avg <- vapply(comps, function(vc) {
		mean(vapply(obs_stats, function(s) s[vc], numeric(1)))
	}, numeric(1))

	# permutation loop
	perm_mat <- matrix(NA, nrow = n_perms, ncol = length(comps),
		dimnames = list(NULL, comps))

	for (p in seq_len(n_perms)) {
		perm_stats <- lapply(matrices, function(x) {
			if (method == "entry") {
				# entry-level shuffle of observed off-diagonal values
				x_perm <- .entry_shuffle(x)
			} else {
				# independent row and column permutation
				n <- nrow(x)
				row_perm <- sample.int(n)
				col_perm <- sample.int(n)
				x_perm <- x[row_perm, col_perm]
				diag(x_perm) <- 0
				rownames(x_perm) <- rownames(x)
				colnames(x_perm) <- colnames(x)
			}
			r <- .srm_decompose(x_perm)
			stats::setNames(r$stats$variance, r$stats$component)
		})
		perm_avg <- vapply(comps, function(vc) {
			mean(vapply(perm_stats, function(s) s[vc], numeric(1)))
		}, numeric(1))
		perm_mat[p, ] <- perm_avg
	}

	# one-tailed p-values (observed >= null)
	p_values <- vapply(comps, function(vc) {
		if (is.na(obs_avg[vc])) return(NA_real_)
		(sum(perm_mat[, vc] >= obs_avg[vc], na.rm = TRUE) + 1) / (n_perms + 1)
	}, numeric(1))

	out <- structure(
		list(
			observed  = obs_avg,
			perm_dist = perm_mat,
			p_values  = p_values,
			n_perms   = n_perms,
			method    = method
		),
		class = "srm_permtest"
	)
	out
}


# shuffle observed off-diagonal values among the observed off-diagonal cells
.entry_shuffle <- function(x) {
	idx <- which(row(x) != col(x) & !is.na(x))
	x[idx] <- x[idx][sample.int(length(idx))]
	x
}


#' Print a permutation test result
#'
#' Displays observed variance components, the mean of the null
#' distribution, one-tailed p-values, and significance codes.
#'
#' The significance stars summarize tail position only. Under
#' `method = "relabel"` only the relationship-covariance row is
#' informative, and the unique-variance row is uninformative under either
#' null; see [permute_srm()].
#'
#' @param x An object of class `srm_permtest`.
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns `x`.
#' @export
print.srm_permtest <- function(x, ...) {
	cat("SRM Permutation Test\n")
	cat(sprintf("Permutations: %d\n", x$n_perms))
	if (!is.null(x$method)) {
		meth_lab <- switch(
			x$method,
			entry = "entry (off-diagonal entry shuffle)",
			relabel = "relabel (independent row/column permutation)",
			x$method
		)
		cat(sprintf("Null: %s\n", meth_lab))
	}
	cat(paste0(rep("-", 50), collapse = ""), "\n")

	pretty <- c(
		actor_var = "Actor Var",
		partner_var = "Partner Var",
		unique_var = "Unique Var",
		relationship_cov = "Relationship Cov",
		actor_partner_cov = "Actor-Partner Cov"
	)

	cat(sprintf("%-22s %10s %10s %6s\n", "Component", "Observed", "Mean(Null)", "p"))
	cat(paste0(rep("-", 50), collapse = ""), "\n")

	for (vc in names(x$observed)) {
		nm <- pretty[vc]
		if (is.na(nm)) nm <- vc
		null_mean <- mean(x$perm_dist[, vc], na.rm = TRUE)
		pv <- x$p_values[vc]
		sig <- ""
		if (!is.na(pv)) {
			if (pv < 0.001) sig <- "***"
			else if (pv < 0.01) sig <- "**"
			else if (pv < 0.05) sig <- "*"
			else if (pv < 0.1) sig <- "."
		}

		obs_str <- if (is.na(x$observed[vc])) "      NA" else sprintf("%10.4f", x$observed[vc])
		null_str <- if (is.na(null_mean)) "      NA" else sprintf("%10.4f", null_mean)
		p_str <- if (is.na(pv)) "    NA" else sprintf("%6.3f", pv)

		cat(sprintf("%-22s %s %s %s %s\n", nm, obs_str, null_str, p_str, sig))
	}
	cat("---\nSignif. codes: 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1\n")

	invisible(x)
}


#' Plot permutation test null distributions
#'
#' Creates a faceted histogram of the permuted null distributions with
#' vertical dashed lines showing the observed values.
#'
#' @param x An object of class `srm_permtest`.
#' @param ... Additional arguments (ignored).
#' @return A `ggplot` object.
#' @export
plot.srm_permtest <- function(x, ...) {
	pretty <- c(
		actor_var = "Actor Var",
		partner_var = "Partner Var",
		unique_var = "Unique Var",
		relationship_cov = "Relationship Cov",
		actor_partner_cov = "Actor-Partner Cov"
	)

	# reshape perm_dist to long form
	comps <- colnames(x$perm_dist)
	long <- data.frame(
		component = rep(comps, each = x$n_perms),
		value     = as.vector(x$perm_dist),
		stringsAsFactors = FALSE
	)
	long$label <- pretty[long$component]

	obs_df <- data.frame(
		component = comps,
		value = x$observed[comps],
		label = pretty[comps],
		stringsAsFactors = FALSE
	)

	ggplot2::ggplot(long, ggplot2::aes(x = value)) +
		ggplot2::geom_histogram(bins = 30) +
		ggplot2::geom_vline(
			data = obs_df,
			ggplot2::aes(xintercept = value),
			color = "#d62728", linewidth = 0.8, linetype = "dashed"
		) +
		ggplot2::facet_wrap(~ label, scales = "free") +
		ggplot2::labs(x = "Value", y = "Count",
			title = "Permutation Null Distributions") +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text.x = ggplot2::element_text(color = "white", hjust = 0),
			panel.grid.minor = ggplot2::element_blank()
		)
}
