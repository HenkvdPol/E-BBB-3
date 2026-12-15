## Expanded observation ranges must not turn representable log weights into NaN.
local({
  check_error("Simon rejects a misspelled optimization target instead of silently choosing optimal",
              simon_design(0.1, 0.3, 0.05, 0.2, type = "minmax"))
  check_error("Simon rejects reversed hypotheses", simon_design(0.3, 0.1, 0.05, 0.2))
  check_error("Simon rejects an invalid search horizon", simon_design(0.1, 0.3, 0.05, 0.2, n_limit = 1))
  g <- theta_grid(0.1)
  lay <- grid_layout(1, 1)
  a <- 101; b <- 51
  cells <- beta_cells(g, a, b)
  check("large cohort: Beta grid cells retain finite extreme-tail log weights",
        all(is.finite(cells)) && min(cells) < -745)
  e <- engine_ebbb(g, lay, "EX/NEX", p_ex = 0.5)
  po <- e$posterior(matrix(100, 1, 1), matrix(150, 1, 1))
  w <- restrict(matrix(po$logpost[1, 1, ], 1), g)
  check("large cohort: identical EX/NEX components give the conjugate posterior without NaN",
        !anyNA(po$logpost) &&
        max(abs(w - restrict(cells, g))) < 1e-12 && abs(sum(w) - 1) < 1e-12)
  check("log addition handles two exact zero masses and large tail differences",
        identical(logspace_add(c(-Inf, -1000, 0), c(-Inf, -1001, -Inf)),
                  c(-Inf, -1000 + log1p(exp(-1)), 0)))

  base <- list(layout = grid_layout(2, 1), n_max = 10, rate = c(1, 0.5),
               entry = 0, look_every = 1, alpha = 0.05, futility = "none")
  for(value in list(c(1, 2, 3), 0, -1, Inf, NA_real_)){
    check_error("design rejects incompatible or nonpositive/nonfinite recruitment rates",
                complete_design(modifyList(base, list(rate = value))))
  }
  check_error("design rejects an unrecognized expansion option",
    complete_design(modifyList(base, list(expansion = list(enabld = TRUE)))))
  check_error("design rejects a rate multiplier below one",
    complete_design(modifyList(base, list(expansion = list(enabled = TRUE, rate_multiplier = 0.5)))))
  check_error("design rejects fractional expansion patient quotas",
    complete_design(modifyList(base, list(expansion = list(additional_n = 1.5)))))
  check_error("design rejects an infinite expansion quota",
    complete_design(modifyList(base, list(expansion = list(additional_n = Inf)))))
  check_error("design rejects an invalid alpha",
    complete_design(modifyList(base, list(alpha = 1))))
  d <- complete_design(modifyList(base, list(entry = c(0.25, 0), close_time = c(3.75, 4),
                                            expansion = list(enabled = TRUE, additional_n = c(2, 4)))))
  check("design keeps original test limits separate from potential expansion outcomes",
        identical(as.numeric(d$n_test), c(10, 10)) && identical(as.numeric(d$n_sim), c(12, 14)))
  check("calendar accrual at a late look cannot include arrivals after closure",
        identical(as.numeric(planned_n(d, 100)), c(3, 2)))
})
