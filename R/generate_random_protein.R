#' Generate a Random Protein Sequence
#'
#' Samples independently and uniformly from the 20 standard amino acids,
#' using their one-letter codes.
#'
#' @param n A non-negative whole number specifying the sequence length.
#'
#' @return A single character string. Returns an empty string when `n` is zero.
#'
#' @examples
#' set.seed(42)
#' generate_random_protein(20)
#' generate_random_protein(0)
#'
#' @export
generate_random_protein <- function(n) {
  if (!is.numeric(n) || length(n) != 1L ||
      !is.finite(n) || n < 0 || n != floor(n)) {
    stop("`n` must be a single non-negative whole number.", call. = FALSE)
  }

  amino_acids <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1L]]

  paste0(sample(amino_acids, size = n, replace = TRUE), collapse = "")
}
