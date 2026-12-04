test_that("specific omega uses .30 without changing other reliability thresholds", {
  raw <- data.frame(metric = c("omega_hs", "omega_hs", "omega_h", "ave"),
    value = c(.30, .299, .699, .50), status = "ok", reason = NA_character_)
  for (language in c("eng", "esp")) {
    out <- .pm_coefficient_evaluation(raw, "value", "metric", language)
    expect_identical(out$reason, c(">= 0.30", "< 0.30", "< 0.70", ">= 0.50"))
  }
})

test_that("non-ML estimators omit information criteria even if measures are supplied", {
  for (estimator in c("DWLS", "WLSMV", "WLSM", "WLS", "ULS", "ULSMV")) {
    expect_null(.pm_cfa_information_criteria(c(aic = 1, bic = 2, bic2 = 3),
      estimator = estimator))
  }
})

test_that("bifactor interpretation requires joint evidence and handles unavailable PUC", {
  rel <- list(type = "bifactor", groups = list(group1 = list(
    omega_h = .75, ecv = .61, puc = .81, omega_hs = c(S1 = .30, S2 = .20))))
  expect_match(.pm_bifactor_conclusion(rel), "is consistent")
  rel$groups$group1$ecv <- .50
  expect_match(.pm_bifactor_conclusion(rel), "does not meet")
  rel$groups$group1$puc <- NA_real_
  expect_match(.pm_bifactor_conclusion(rel), "unavailable")
  expect_match(.pm_bifactor_conclusion(rel, "esp"), "no garantiza")
})

test_that("CFA likelihood criteria match lavaan for ML and MLR and survive reports", {
  skip_if_not_installed("lavaan")
  model <- 'visual =~ x1 + x2 + x3
            textual =~ x4 + x5 + x6
            speed =~ x7 + x8 + x9'
  for (estimator in c("ML", "MLR", "WLSMV")) {
    data <- lavaan::HolzingerSwineford1939
    if (estimator == "WLSMV") {
      data[paste0("x", 1:9)] <- lapply(data[paste0("x", 1:9)], function(v)
        ordered(cut(v, breaks = unique(stats::quantile(v, 0:4 / 4)), include.lowest = TRUE)))
    }
    x <- cfa_auto(data, model,
      estimator = estimator, ordered = estimator == "WLSMV", verbose = FALSE)
    sections <- .pm_analysis_sections(x, "eng", destination = "report")$sections
    if (estimator == "WLSMV") {
      expect_null(x$information_criteria)
      expect_false("information_criteria" %in% names(x$tables))
      expect_false("Information criteria" %in% names(sections))
      expect_false(any(grepl("SABIC", capture.output(print(x)), fixed = TRUE)))
    } else {
      expected <- vapply(c("aic", "bic", "bic2"), function(key)
        .pm_fit_measure_value(x$all_fit_measures, key), numeric(1))
      expect_equal(x$information_criteria$Value, unname(expected), tolerance = 1e-8)
      expect_equal(x$tables$information_criteria, x$information_criteria, tolerance = 1e-8)
      expect_identical(sections[["Information criteria"]]$Index, c("AIC", "BIC", "SABIC"))
      expect_match(paste(capture.output(print(x)), collapse = "\n"), "SABIC")
    }
    if (estimator == "ML") {
      skip_if_not_installed("openxlsx")
      skip_if_not_installed("officer")
      skip_if_not_installed("flextable")
      dir <- tempfile(); dir.create(dir)
      on.exit(unlink(dir, recursive = TRUE), add = TRUE)
      paths <- export_cfa(x, format = c("excel", "word"), file_name = file.path(dir, "cfa"))
      sheets <- openxlsx::getSheetNames(paths[["excel"]])
      tables <- lapply(sheets, function(s) openxlsx::read.xlsx(paths[["excel"]], sheet = s))
      expect_true(any(vapply(tables, function(t) any(t == "SABIC", na.rm = TRUE), logical(1))))
      text <- officer::docx_summary(officer::read_docx(paths[["word"]]))$text
      expect_true(any(grepl("SABIC", text, fixed = TRUE)))
    }
  }
})


test_that("real bifactor fits receive guarded conclusions and current references", {
  set.seed(2505)
  g <- stats::rnorm(500)
  specific <- matrix(stats::rnorm(1500), 500, 3)
  d <- as.data.frame(sapply(1:9, function(j)
    .65 * g + .40 * specific[, ceiling(j / 3)] + stats::rnorm(500, sd = sqrt(1 - .65^2 - .40^2))))
  names(d) <- paste0("i", 1:9)
  model <- paste("g =~", paste(names(d), collapse = " + "),
    "\ns1 =~ i1 + i2 + i3\ns2 =~ i4 + i5 + i6\ns3 =~ i7 + i8 + i9")
  x <- cfa_auto(d, model, estimator = "ML", ordered = FALSE, verbose = FALSE)
  expect_identical(x$reliability$type, "bifactor")
  expect_true(any(grepl("omega_h", x$conclusion, fixed = TRUE)))
  expect_true(any(grepl("10.24016/2017.v3n2.51", x$references, fixed = TRUE)))
  expect_equal(summary(x)$information_criteria, x$information_criteria, tolerance = 1e-8)
  expect_true("conclusion" %in% names(x$tables))
  x$diagnostics$admissibility$reason_codes <- "negative_variance"
  x$conclusion <- .pm_not_evaluable("The CFA solution is inadmissible.")
  expect_false(grepl("essential unidimensionality", .pm_cfa_conclusion(x, "eng")))
})
