#' CLDRana: tools for the analysis of causal loop diagrams
#'
#' @description
#' CLDRana constructs, validates and analyzes causal loop diagrams (CLDs) in
#' base R: diagrams are imported from signed edge lists, `igraph` or `network`
#' objects into a common validated data object (class `cldrana`), on top of
#' which the package provides feedback-loop enumeration and counting,
#' loop-participation and leverage-point analysis with CUG-validated
#' centrality measures, Fuzzy Causal Loop Diagrams (FCLDs) whose edge weights
#' are learned from the diagram's own structure, plus a fuzzy flow capacity
#' pre-processing layer for community detection.
#'
#' @details
#' # Disclaimer
#'
#' CLDRana is research software for the structural analysis of qualitative
#' causal loop diagrams. Its outputs are descriptive indicators of system
#' structure; they do not demonstrate empirical causal effects and are not a
#' substitute for domain expertise, stakeholder validation, or system
#' dynamics simulation.
#'
#' Leverage-point identification depends on centrality measures passing the
#' conditional uniform graph (CUG) validation; on small or sparse diagrams all
#' measures may legitimately fail validation and the analysis then rests on
#' loop participation alone. Always inspect the validation table and the
#' per-family ranks before drawing conclusions.
#'
#' FCLD weights returned by [cld_fuzzy()] are inferred from the diagram's
#' topology by a stochastic random-walk procedure. They represent structural
#' importance as estimated by the algorithm, not elicited causal strengths or
#' empirical magnitudes; assess their stability with [cld_fuzzy_stability()]
#' and report the parameters used. The signed centrality options
#' (`signed`, `beta`) encode interpretive conventions that must be chosen and
#' reported deliberately. Functions with random components are reproducible
#' only when a `seed` is set.
#'
#' The package is provided "as is", without warranty of any kind; the authors
#' accept no liability for decisions made on the basis of its outputs.
#'
#' @keywords internal
"_PACKAGE"
