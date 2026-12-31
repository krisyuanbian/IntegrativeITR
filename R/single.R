fit_single_itr <- function(data, outcome = "Y", treatment = "A",
                           positive_treatment = 1, covariates = NULL,
                           probability = 0.5, method = c("SepL", "OWL", "RWL", "AOL", "Q"), ...) {
  if (!is.data.frame(data)) stop("Supply one trial as a data frame.")
  if ("shared_treatment" %in% ...names())
    stop("Use positive_treatment to specify the +1 arm in fit_single_itr().")
  method <- match.arg(method)
  # Preserve missing(outcome) so a formula may name a different response.
  if (missing(outcome)) {
    return(fit_itr(data, treatment = treatment, shared_treatment = positive_treatment,
                   covariates = covariates, probability = probability, method = method,
                   donor = NULL, ...))
  }
  fit_itr(data, outcome = outcome, treatment = treatment,
          shared_treatment = positive_treatment, covariates = covariates,
          probability = probability, method = method, donor = NULL, ...)
}
