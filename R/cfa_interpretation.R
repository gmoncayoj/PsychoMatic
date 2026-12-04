# Likelihood criteria are not absolute-fit tests or robust/scaled fit indices.
.pm_cfa_information_criteria <- function(measures, language = "eng", estimator = "ML") {
  if (!estimator %in% c("ML", "MLR")) return(NULL)
  values <- vapply(c("aic", "bic", "bic2"), function(key)
    .pm_fit_measure_value(measures, key), numeric(1))
  data.frame(Index = c("AIC", "BIC", "SABIC"), Value = unname(values),
    Status = ifelse(is.finite(values), "ok", "not_evaluable"),
    Note = ifelse(is.finite(values),
      if (language == "esp") "Menor valor relativo" else "Lower relative value",
      if (language == "esp") "No disponible en lavaan" else "Not available in lavaan"),
    row.names = NULL)
}

# Descriptive rules from Dominguez-Lara & Rodriguez (2017), pp. 62-63.
# They support a cautious scoring interpretation, not a dimensionality test.
.pm_bifactor_conclusion <- function(reliability, language = "eng") {
  es <- identical(language, "esp")
  tr <- function(esp, eng) if (es) esp else eng
  if (!identical(reliability$type, "bifactor") || !length(reliability$groups)) {
    return(tr("Interpretacion bifactor no evaluable: indices insuficientes.",
      "Bifactor interpretation is not evaluable: insufficient indices."))
  }
  vapply(names(reliability$groups), function(group) {
    r <- reliability$groups[[group]]
    values <- c(r$omega_h, r$ecv, r$puc)
    usable <- length(values) == 3L && all(is.finite(values)) &&
      all(values >= 0 & values <= 1)
    favorable <- usable && r$omega_h >= .70 &&
      ((r$ecv > .70 && r$puc > .70) || (r$puc > .80 && r$ecv > .60))
    evidence <- if (!usable) tr(
      "No se puede evaluar conjuntamente omega_h, ECV y PUC; revise los diagnosticos y la ortogonalidad.",
      "Joint evaluation of omega_h, ECV and PUC is unavailable; inspect diagnostics and orthogonality.") else paste0(
        sprintf("omega_h = %.3f; ECV = %.3f; PUC = %.3f. ", r$omega_h, r$ecv, r$puc),
        if (favorable) tr(
          "El patron conjunto es compatible con unidimensionalidad esencial como orientacion descriptiva.",
          "The joint pattern is consistent with essential unidimensionality as a descriptive guideline.") else tr(
          "El patron conjunto no cumple las orientaciones descriptivas para apoyar unidimensionalidad esencial.",
          "The joint pattern does not meet the descriptive guidelines supporting essential unidimensionality."))
    rules <- tr(
      "Criterios orientativos: omega_h >= .70 y ECV > .70 con PUC > .70; alternativamente, PUC > .80 con ECV > .60 y omega_h >= .70.",
      "Descriptive guidelines: omega_h >= .70 and ECV > .70 with PUC > .70; alternatively, PUC > .80 with ECV > .60 and omega_h >= .70.")
    specific <- r$omega_hs
    valid <- is.finite(specific) & specific >= 0 & specific <= 1
    specific_text <- paste0(tr(
      "Omega especifico >= .30: ", "Specific omega >= .30: "),
      sum(valid & specific >= .30), "/", length(specific), ". ", tr(
      "Este umbral sugiere contribucion especifica, pero no garantiza por si solo confiabilidad suficiente para usar subescalas.",
      "This threshold suggests specific contribution but does not alone establish sufficient reliability for subscale scoring."))
    paste0(group, ": ", paste(evidence, rules, specific_text, tr(
      "Ni el buen ajuste ni omega_h aislado demuestran unidimensionalidad. Revise cargas, admisibilidad y contenido. Referencia: Dominguez-Lara y Rodriguez (2017).",
      "Neither good fit nor omega_h alone establishes unidimensionality. Review loadings, admissibility and content. Reference: Dominguez-Lara and Rodriguez (2017).")))
  }, character(1), USE.NAMES = FALSE)
}
