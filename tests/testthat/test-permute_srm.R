test_that("permute_srm returns correct structure", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 50, seed = 6886)

	expect_s3_class(pt, "srm_permtest")
	expect_equal(pt$n_perms, 50)
	expect_equal(length(pt$observed), 5)
	expect_equal(nrow(pt$perm_dist), 50)
	expect_equal(ncol(pt$perm_dist), 5)
	expect_equal(length(pt$p_values), 5)
})

test_that("permute_srm p-values are in [0, 1]", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 50, seed = 6886)

	expect_true(all(pt$p_values >= 0 & pt$p_values <= 1))
})

test_that("permute_srm accepts srm objects", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	fit = srm(sim$Y)
	pt = permute_srm(fit, n_perms = 30, seed = 6886)

	expect_s3_class(pt, "srm_permtest")
})

test_that("permute_srm print works", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 30, seed = 6886)
	out = capture.output(print(pt))
	expect_true(any(grepl("Permutation Test", out)))
})

test_that("permute_srm plot returns ggplot", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 30, seed = 6886)
	p = plot(pt)
	expect_true(inherits(p, "ggplot"))
})

test_that("permute_srm with strong signal has low p-values", {
	skip_on_cran()
	sim = sim_srm(n_actors = 30, actor_var = 8, partner_var = 8,
	              unique_var = 0.3, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 500, seed = 6886)

	# with very strong actor/partner variance relative to unique,
	# those p-values should be well below 0.05
	expect_true(pt$p_values["actor_var"] < 0.05)
	expect_true(pt$p_values["partner_var"] < 0.05)
})

test_that("permute_srm handles small (n=3) matrices gracefully", {
	skip_on_cran()
	mat = matrix(c(0, 1, 2, 2, 0, 1, 1, 2, 0), 3, 3)
	rownames(mat) = colnames(mat) = c("A", "B", "C")

	pt = permute_srm(mat, n_perms = 30, seed = 6886)
	expect_s3_class(pt, "srm_permtest")
	expect_true(all(is.na(pt$p_values)))
})

test_that("permute_srm rejects bipartite srm objects", {
	sim = sim_srm(n_actors = c(6, 8), bipartite = TRUE, seed = 6886)
	fit = srm(sim$Y)

	expect_error(permute_srm(fit, n_perms = 5), "unipartite")
})

test_that("permute_srm rejects rectangular matrices", {
	set.seed(6886)
	mat = matrix(rnorm(24), 4, 6)
	rownames(mat) = paste0("S", 1:4)
	colnames(mat) = paste0("R", 1:6)

	expect_error(permute_srm(mat, n_perms = 5), "unipartite")
})

test_that("permute_srm is reproducible with same seed", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)
	pt1 = permute_srm(sim$Y, n_perms = 50, seed = 6886)
	pt2 = permute_srm(sim$Y, n_perms = 50, seed = 6886)

	expect_equal(pt1$perm_dist, pt2$perm_dist)
	expect_equal(pt1$p_values, pt2$p_values)
})

test_that("permute_srm works with longitudinal input", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, n_time = 3, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 50, seed = 6886)

	expect_s3_class(pt, "srm_permtest")
	expect_equal(pt$n_perms, 50)
	expect_equal(length(pt$observed), 5)
	expect_true(all(pt$p_values >= 0 & pt$p_values <= 1))
})

test_that("permute_srm time filter works on srm objects", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, n_time = 3, seed = 6886)
	fit = srm(sim$Y)

	# filter via raw matrices
	pt_raw = permute_srm(sim$Y, n_perms = 50, seed = 6886, time = "t2")

	# filter via srm object should give same result
	pt_fit = permute_srm(fit, n_perms = 50, seed = 6886, time = "t2")

	expect_equal(pt_raw$observed, pt_fit$observed, tolerance = 1e-10)
	expect_equal(pt_raw$p_values, pt_fit$p_values)
})

test_that("permute_srm rejects invalid time on srm objects", {
	sim = sim_srm(n_actors = 8, n_time = 2, seed = 6886)
	fit = srm(sim$Y)

	expect_error(permute_srm(fit, n_perms = 5, time = "t99"), "not found")
})

test_that("entry null does not flag actor variance in pure-noise networks", {
	skip_on_cran()
	sim = sim_srm(
		n_actors = 12,
		actor_var = 0,
		partner_var = 0,
		unique_var = 1,
		seed = 6886
	)
	pt = permute_srm(sim$Y, n_perms = 500, seed = 6886, method = "entry")

	null_draws = pt$perm_dist[, "actor_var"]
	expect_true(pt$observed["actor_var"] > min(null_draws))
	expect_true(pt$observed["actor_var"] < max(null_draws))
	expect_true(pt$p_values["actor_var"] > 0.05)
})

test_that("entry null detects actor variance; relabel null cannot", {
	skip_on_cran()
	sim = sim_srm(
		n_actors = 20,
		actor_var = 9,
		partner_var = 1,
		unique_var = 1,
		seed = 6886
	)

	pt_entry = permute_srm(sim$Y, n_perms = 500, seed = 6886, method = "entry")
	pt_relabel = permute_srm(sim$Y, n_perms = 500, seed = 6886, method = "relabel")

	obs = pt_entry$observed["actor_var"]
	expect_equal(obs, pt_relabel$observed["actor_var"])
	expect_true(obs > max(pt_entry$perm_dist[, "actor_var"]))

	# relabel null mean stays near the observed value, entry null mean does not
	relabel_mean = mean(pt_relabel$perm_dist[, "actor_var"])
	entry_mean = mean(pt_entry$perm_dist[, "actor_var"])
	expect_true(abs(relabel_mean - obs) / obs < 0.25)
	expect_true(entry_mean < 0.3 * obs)
})

test_that("entry null centers reciprocity near zero and detects it", {
	skip_on_cran()
	sim = sim_srm(
		n_actors = 20,
		actor_var = 0.1,
		partner_var = 0.1,
		unique_var = 1,
		relationship_cov = 0.8,
		seed = 6886
	)
	pt = permute_srm(sim$Y, n_perms = 500, seed = 6886, method = "entry")

	obs = pt$observed["relationship_cov"]
	null_draws = pt$perm_dist[, "relationship_cov"]
	expect_true(abs(mean(null_draws)) < 0.15)
	expect_true(obs > max(null_draws))
	expect_true(pt$p_values["relationship_cov"] < 0.05)
})

test_that("entry shuffle preserves missingness pattern and diagonal", {
	set.seed(6886)
	n = 8
	mat = matrix(rnorm(n * n), n, n)
	diag(mat) = 99
	mat[1, 4] = NA
	mat[6, 2] = NA
	mat[3, 8] = NA

	shuffled = srm:::.entry_shuffle(mat)

	expect_identical(is.na(shuffled), is.na(mat))
	expect_identical(diag(shuffled), diag(mat))
	off = row(mat) != col(mat)
	expect_identical(
		sort(mat[off & !is.na(mat)]),
		sort(shuffled[off & !is.na(shuffled)])
	)
	expect_identical(dim(shuffled), dim(mat))
	expect_identical(dimnames(shuffled), dimnames(mat))
})

test_that("both methods are reproducible with a seed and differ from each other", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, seed = 6886)

	e1 = permute_srm(sim$Y, n_perms = 50, seed = 6886, method = "entry")
	e2 = permute_srm(sim$Y, n_perms = 50, seed = 6886, method = "entry")
	r1 = permute_srm(sim$Y, n_perms = 50, seed = 6886, method = "relabel")
	r2 = permute_srm(sim$Y, n_perms = 50, seed = 6886, method = "relabel")

	expect_equal(e1$perm_dist, e2$perm_dist)
	expect_equal(e1$p_values, e2$p_values)
	expect_equal(r1$perm_dist, r2$perm_dist)
	expect_equal(r1$p_values, r2$p_values)

	expect_equal(e1$method, "entry")
	expect_equal(r1$method, "relabel")
	expect_false(isTRUE(all.equal(e1$perm_dist, r1$perm_dist)))
})

test_that("permute_srm rejects bipartite input under both methods", {
	sim = sim_srm(n_actors = c(6, 8), bipartite = TRUE, seed = 6886)
	fit = srm(sim$Y)

	expect_error(permute_srm(fit, n_perms = 5, method = "entry"), "unipartite")
	expect_error(permute_srm(fit, n_perms = 5, method = "relabel"), "unipartite")
})

test_that("permute_srm rejects invalid method", {
	sim = sim_srm(n_actors = 8, seed = 6886)
	expect_error(permute_srm(sim$Y, n_perms = 5, method = "banana"))
})

test_that("entry method works with longitudinal input", {
	skip_on_cran()
	sim = sim_srm(n_actors = 8, n_time = 3, seed = 6886)
	pt = permute_srm(sim$Y, n_perms = 50, seed = 6886, method = "entry")

	expect_s3_class(pt, "srm_permtest")
	expect_equal(pt$method, "entry")
	expect_true(all(pt$p_values >= 0 & pt$p_values <= 1))
})

test_that("plot.srm_permtest works with n=3 all-NA results", {
	skip_on_cran()
	mat = matrix(c(0, 1, 2, 2, 0, 1, 1, 2, 0), 3, 3)
	rownames(mat) = colnames(mat) = c("A", "B", "C")
	pt = permute_srm(mat, n_perms = 20, seed = 6886)

	expect_true(all(is.na(pt$p_values)))
	p = plot(pt)
	expect_true(inherits(p, "ggplot"))
})
