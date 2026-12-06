testthat::test_that(
  desc = "appropriately validates input arguments",
  code = {
    testthat::expect_error(
      object = plausiblecor::run_plausible_cor(
        parameter = "Lorum_ipsum",
        covariate = "striatum",
        mcmc_data = plausiblecor::Forstmann_LBA,
        covariate_data = plausiblecor::Forstmann_fMRI
      ),
      regexp = "^Assertion on 'mcmc_data' failed:"
    )
    testthat::expect_error(
      object = plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "Lorum_ipsum",
        mcmc_data = plausiblecor::Forstmann_LBA,
        covariate_data = plausiblecor::Forstmann_fMRI
      ),
      regexp = "^Covariate 'Lorum_ipsum' not found"
    )
    testthat::expect_error(
      object = plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "striatum",
        mcmc_data = plausiblecor::Forstmann_LBA
      ),
      regexp = "^Covariate 'striatum' not found in 'mcmc_data'"
    )
    testthat::expect_error(
      object = plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "striatum",
        mcmc_data = as.matrix(plausiblecor::Forstmann_LBA),
        covariate_data = plausiblecor::Forstmann_fMRI
      ),
      regexp = "^Assertion on 'mcmc_data' failed:"
    )
    testthat::expect_error(
      object = plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "striatum",
        mcmc_data = plausiblecor::Forstmann_LBA,
        covariate_data = plausiblecor::Forstmann_fMRI,
        confounders = "pre_sma",
        method = "kendall"
      ),
      regexp = "^Partial correlation is not implemented for Kendall's"
    )
  }
)

testthat::test_that(
  desc = "returns 'plausible_cor' object that can be summarised",
  code = {
    out <- plausiblecor::run_plausible_cor(
      parameter = "caution_effect_speed",
      covariate = "striatum",
      mcmc_data = plausiblecor::Forstmann_LBA,
      covariate_data = plausiblecor::Forstmann_fMRI,
      n_draws = 5L,
      rng_seed = 123L
    )
    testthat::expect_s3_class(
      object = out,
      class = c("plausible_cor", "tbl_df", "tbl", "data.frame"),
      exact = TRUE
    )
    testthat::expect_named(
      object = out,
      expected = c(".draw", "r", "n", "k", "posterior_updf")
    )
    testthat::expect_identical(
      object = nrow(out),
      expected = 5L
    )
    testthat::expect_identical(
      object = out[[".draw"]],
      expected = c(526L, 2227L, 2463L, 2511L, 4291L)
    )
    testthat::expect_identical(
      object = round(out[["r"]], digits = 3),
      expected = c(-0.254, -0.291, -0.115, -0.552, -0.273)
    )
    testthat::expect_identical(
      object = unique(out[["n"]]),
      expected = 19L
    )
    testthat::expect_identical(
      object = unique(out[["k"]]),
      expected = 0L
    )
    summary_out <- summarise_plausible_cor(
      out,
      point_interval_args = list(interval_width = c(0.8, 0.95)),
      rope_range = c(-0.1, 0.1)
    )
    testthat::expect_s3_class(
      object = summary_out,
      class = c("tbl_df", "tbl", "data.frame"),
      exact = TRUE
    )
    testthat::expect_named(
      object = summary_out,
      expected = c("type", "mean", "lower", "upper", "width", "p_dir", "p_rope")
    )
    testthat::expect_identical(
      object = nrow(summary_out),
      expected = 4L
    )
    testthat::expect_identical(
      object = unique(summary_out[["type"]]),
      expected = factor(c("sample", "population"))
    )
    testthat::expect_identical(
      object = round(unique(summary_out[["mean"]]), digits = 3),
      expected = c(-0.297, -0.253)
    )
    testthat::expect_identical(
      object = round(summary_out[["lower"]], digits = 3),
      expected = c(-0.422, -0.552, -0.583, -0.706)
    )
    testthat::expect_identical(
      object = round(summary_out[["upper"]], digits = 3),
      expected = c(-0.115, -0.115, 0.041, 0.205)
    )
    testthat::expect_identical(
      object = unique(summary_out[["width"]]),
      expected = c(0.8, 0.95)
    )
    testthat::expect_identical(
      object = round(unique(summary_out[["p_dir"]]), digits = 3),
      expected = c(1, 0.847)
    )
    testthat::expect_identical(
      object = round(summary_out[["p_rope"]], digits = 3),
      expected = c(0, 0, 0.181, 0.194)
    )
  }
)

testthat::test_that(
  desc = "returns full output with expected S3 methods",
  code = {
    testthat::skip_on_cran()
    testthat::skip_on_ci()
    out <- plausiblecor::run_plausible_cor(
      parameter = "caution_effect_speed",
      covariate = "striatum",
      mcmc_data = plausiblecor::Forstmann_LBA,
      covariate_data = plausiblecor::Forstmann_fMRI
    )
    summary_out <- summary(out)
    population_plot <- plot(out, type = "population", rng_seed = 123L)
    sample_plot <- plot(out, type = "sample")
    sample_plot_hist <- plot(out, type = "sample", style = "hist")
    testthat::expect_snapshot(out)
    testthat::expect_snapshot(print(out))
    testthat::expect_snapshot(summary_out)
    testthat::expect_snapshot(print(summary_out))
    expect_doppelganger(
      title = "population-level distribution",
      fig = population_plot
    )
    expect_doppelganger(
      title = "sample-level dotplot",
      fig = sample_plot
    )
    expect_doppelganger(
      title = "sample-level histogram",
      fig = sample_plot_hist
    )
  }
)

testthat::test_that(
  desc = "returns 'plausible_cor' object for plausible partial correlation",
  code = {
    out <- plausiblecor::run_plausible_cor(
      parameter = "caution_effect_speed",
      covariate = "striatum",
      mcmc_data = plausiblecor::Forstmann_LBA,
      covariate_data = plausiblecor::Forstmann_fMRI,
      confounders = "pre_sma",
      n_draws = 5L,
      rng_seed = 123L
    )
    testthat::expect_identical(
      object = unique(out[["k"]]),
      expected = 1L
    )
  }
)

testthat::test_that(
  desc = "performs comparison of 'plausible_cor' objects",
  code = {
    out_a <- plausiblecor::run_plausible_cor(
      parameter = "caution_effect_speed",
      covariate = "striatum",
      mcmc_data = plausiblecor::Forstmann_LBA,
      covariate_data = plausiblecor::Forstmann_fMRI,
      n_draws = 5L,
      rng_seed = 123L
    )
    out_b <- plausiblecor::run_plausible_cor(
      parameter = "caution_effect_speed",
      covariate = "pre_sma",
      mcmc_data = plausiblecor::Forstmann_LBA,
      covariate_data = plausiblecor::Forstmann_fMRI,
      n_draws = 5L,
      rng_seed = 123L
    )
    out <- plausiblecor::compare_plausible_cors(
      x = out_a,
      y = out_b,
      rng_seed = c(123L, 456L)
    )
    out_nsamples <- plausiblecor::compare_plausible_cors(
      x = out_a,
      y = out_b,
      n_samples = 10L,
      rng_seed = c(123L, 456L)
    )
    out_nsamples_pop <- out_nsamples[out_nsamples[["type"]] == "population", ]
    testthat::expect_s3_class(
      object = out,
      class = c("tbl_df", "tbl", "data.frame"),
      exact = TRUE
    )
    testthat::expect_named(
      object = out,
      expected = c("type", "mean", "lower", "upper", "p_dir")
    )
    testthat::expect_identical(
      object = out[["type"]],
      expected = factor(c("sample", "population"))
    )
    testthat::expect_identical(
      object = round(out[["mean"]], digits = 3),
      expected = c(0.050, 0.183)
    )
    testthat::expect_identical(
      object = round(out[["lower"]], digits = 3),
      expected = c(-0.045, 0.075)
    )
    testthat::expect_identical(
      object = round(out[["upper"]], digits = 3),
      expected = c(0.122, 0.404)
    )
    testthat::expect_identical(
      object = round(out[["p_dir"]], digits = 3),
      expected = c(0.6, 1.0)
    )
    testthat::expect_identical(
      object = round(out_nsamples_pop[["mean"]], digits = 3),
      expected = 0.099
    )
    testthat::expect_identical(
      object = round(out_nsamples_pop[["lower"]], digits = 3),
      expected = -0.298
    )
    testthat::expect_identical(
      object = round(out_nsamples_pop[["upper"]], digits = 3),
      expected = 0.842
    )
    testthat::expect_identical(
      object = round(out_nsamples_pop[["p_dir"]], digits = 3),
      expected = 0.68
    )
  }
)

testthat::test_that(
  desc = "non-default methods",
  code = {
    testthat::expect_warning(
      object = plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "striatum",
        mcmc_data = plausiblecor::Forstmann_LBA,
        covariate_data = plausiblecor::Forstmann_fMRI,
        alternative = "less",
        method = "kendall",
        n_draws = 5L,
        rng_seed = 123L
      ),
      regexp = "Normal approximation for Kendall's tau"
    )
    out_a <- suppressWarnings(
      plausiblecor::run_plausible_cor(
        parameter = "caution_effect_speed",
        covariate = "striatum",
        mcmc_data = plausiblecor::Forstmann_LBA,
        covariate_data = plausiblecor::Forstmann_fMRI,
        alternative = "less",
        method = "kendall",
        n_draws = 5L,
        rng_seed = 123L
      )
    )
    testthat::expect_warning(
      object = summary(
        out_a,
        point_interval_args = list(
          point_method = "median",
          interval_method = "qi",
          interval_width = c(0.8, 0.95)
        ),
        rope_range = c(-0.1, 0.1)
      ),
      regexp = "^Second element of `rope_range` exceeds zero"
    )
    out <- suppressWarnings(
      summary(
        out_a,
        point_interval_args = list(
          point_method = "median",
          interval_method = "qi",
          interval_width = c(0.8, 0.95)
        ),
        rope_range = c(-0.1, 0.1)
      )
    )
    testthat::expect_named(
      object = out,
      expected = c("type", "median", "lower", "upper", "width", "p_dir", "p_rope")
    )
    testthat::expect_identical(
      object = round(unique(out[["median"]]), digits = 3),
      expected = c(-0.159, -0.196)
    )
    testthat::expect_identical(
      object = round(out[["lower"]], digits = 3),
      expected = c(-0.272, -0.298, -0.395, -0.506)
    )
    testthat::expect_identical(
      object = round(out[["upper"]], digits = 3),
      expected = c(-0.108, -0.082, -0.048, -0.013)
    )
    testthat::expect_identical(
      object = unique(out[["p_dir"]]),
      expected = NA_real_
    )
    testthat::expect_identical(
      object = round(out[["p_rope"]], digits = 3),
      expected = c(0, 0, 0.161, 0.215)
    )
  }
)
