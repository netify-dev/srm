test_that("declared square two-mode data retain every cell", {
	x = matrix(
		c(10, 3, 6, 2, 20, 5, 7, 1, 30),
		3,
		3,
		dimnames = list(paste0("r", 1:3), paste0("c", 1:3))
	)
	f = srm(x, mode = "bipartite")
	a = f$actor_effects[[1]][, 1]
	b = f$partner_effects[[1]][, 1]
	expect_true(f$bipartite)
	expect_equal(unname(f$grand_mean), mean(x))
	expect_equal(unname(a), unname(rowMeans(x) - mean(x)))
	expect_equal(unname(b), unname(colMeans(x) - mean(x)))
	recovered = f$grand_mean[1] + outer(a, b, "+") + f$unique_effects[[1]]
	expect_equal(unname(recovered), unname(x))
	expect_setequal(f$stats$component, c("actor_var", "partner_var", "unique_var"))
	expect_false(srm(x)$bipartite)
	expect_identical(srm(x), srm(x, mode = "unipartite"))
})

test_that("mode declarations propagate to panels and permutation refusals", {
	x = matrix(seq_len(16), 4, 4)
	f = srm(list(first = x, second = x + 3), mode = "bipartite")
	expect_true(f$bipartite)
	expect_equal(unname(f$grand_mean), c(mean(x), mean(x + 3)))
	expect_error(permute_srm(x, n_perms = 2, mode = "bipartite"), "unipartite")
	expect_error(permute_srm(f, n_perms = 2), "unipartite")
	expect_error(permute_srm(f, n_perms = 2, mode = "unipartite"), class = "srm_mode")
	expect_error(srm(matrix(1, 3, 4), mode = "unipartite"), class = "srm_mode")
	expect_identical(
		permute_srm(x, n_perms = 5, seed = 2),
		permute_srm(x, n_perms = 5, seed = 2, mode = "unipartite")
	)
})

test_that("a declared square two-mode fit prints, summarises and plots as two-mode", {
	set.seed(6886)
	x = matrix(
		rnorm(25),
		5,
		5,
		dimnames = list(paste0("r", 1:5), paste0("c", 1:5))
	)
	f = srm(x, mode = "bipartite")
	expect_output(print(f), "bipartite")
	expect_false("relationship_cov" %in% summary(f)$variance_table$component)
	expect_s3_class(plot(f, type = "actor"), "ggplot")
	expect_s3_class(plot(f, type = "partner"), "ggplot")
	expect_s3_class(plot(f, type = "variance"), "ggplot")
	expect_s3_class(plot(f, type = "dyadic", n = 3), "ggplot")
})
