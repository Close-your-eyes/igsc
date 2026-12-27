#' Generate a Random DNA Sequence from IUPAC Codes
#'
#' Replaces each IUPAC ambiguity code with a randomly selected compatible
#' DNA base. Each compatible base is equally likely to be selected.
#' Unambiguous bases are preserved.
#'
#' @param sequence A single, non-missing character string containing IUPAC
#'   DNA codes: A, C, G, T, R, Y, S, W, K, M, B, D, H, V, or N.
#'   Lowercase input is accepted. An empty string returns an empty string.
#'
#' @return A single uppercase character string of the same length as
#'   \code{sequence}, containing only A, C, G, and T.
#'
#' @details
#' Ambiguity codes represent the following bases:
#' \describe{
#'   \item{R}{A or G}
#'   \item{Y}{C or T}
#'   \item{S}{G or C}
#'   \item{W}{A or T}
#'   \item{K}{G or T}
#'   \item{M}{A or C}
#'   \item{B}{C, G, or T}
#'   \item{D}{A, G, or T}
#'   \item{H}{A, C, or T}
#'   \item{V}{A, C, or G}
#'   \item{N}{A, C, G, or T}
#' }
#' Bases are sampled independently at each position. Use \code{set.seed()}
#' before calling the function for reproducible results.
#'
#' @examples
#' set.seed(123)
#' generate_random_dna2("ATGNNRS")
#' generate_random_dna2("atgn")
#' replicate(5, generate_random_dna2("ATGNNRS"))
#'
#' @export
generate_random_dna2 <- function(sequence) {
  if (!is.character(sequence) || length(sequence) != 1L || is.na(sequence)) {
    stop("sequence must be a single, non-missing character string.")
  }

  # Biostrings::IUPAC_CODE_MAP
  iupac <- igsc:::dna_codes_iupac$char


  bases <- strsplit(toupper(sequence), "", fixed = TRUE)[[1]]
  invalid <- setdiff(bases, names(iupac))

  if (length(invalid) > 0L) {
    stop("Invalid DNA code(s): ", paste(invalid, collapse = ", "))
  }

  choices <- strsplit(unname(iupac[bases]), "", fixed = TRUE)
  sampled <- vapply(
    choices,
    function(x) sample(x, size = 1L),
    character(1)
  )

  paste(sampled, collapse = "")
}
