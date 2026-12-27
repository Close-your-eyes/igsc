#' Reverse-translate a protein using random codons
#'
#' Randomly selects a DNA codon for each amino acid using
#' \code{Biostrings::GENETIC_CODE}. Synonymous codons are selected with equal
#' probability. The original DNA sequence cannot be recovered uniquely.
#'
#' @param protein A single, non-missing character string containing one-letter
#'   amino acid codes. Lowercase letters are accepted. Use \code{*} for a stop
#'   codon. An empty string returns an empty string.
#'
#' @return A single character string containing the DNA sequence.
#'
#' @details
#' Unsupported amino acid codes cause an error. Use \code{set.seed()} before
#' calling this function to obtain reproducible results.
#'
#' @examples
#' set.seed(123)
#' translate_reverse("MFG*")
#' translate_reverse("")
#'
#' @export
translate_reverse <- function(protein) {
  if (!is.character(protein) || length(protein) != 1L || is.na(protein)) {
    stop("protein must be a single, non-missing character string.")
  }

  code <- Biostrings::GENETIC_CODE
  codons_by_aa <- split(names(code), unname(code))
  amino_acids <- strsplit(toupper(protein), "", fixed = TRUE)[[1L]]

  unknown <- setdiff(amino_acids, names(codons_by_aa))
  if (length(unknown) > 0L) {
    stop("Unsupported amino acids: ", paste(unknown, collapse = ", "))
  }

  chosen <- vapply(amino_acids, function(aa) {
    sample(codons_by_aa[[aa]], size = 1L)
  }, character(1))

  paste(chosen, collapse = "")
}

