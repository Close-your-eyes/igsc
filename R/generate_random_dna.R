#' Generate random DNA sequences
#'
#' Independently sample A, T, C, and G with equal probability and replacement.
#' Optionally reject sequences containing stop codons in selected reading frames.
#'
#' @param n Positive integer giving the number of sequences to generate.
#' @param length Non-negative integer giving the number of bases per sequence.
#' @param stop_free Reading frames that must contain no stop codons:
#'   `"none"` (default), `"first"`, `"second"`, `"third"`, or `"any"`.
#'   `"any"` requires all three forward reading frames to be stop-free.
#' @param max_attempts Maximum total number of candidate sequences to sample.
#'   Must be at least `n`. Raises an error if this limit is reached before
#'   generating `n` acceptable sequences.
#'
#' @return A character vector of `n` DNA sequences, each containing `length`
#'   bases and satisfying the requested stop-codon restriction.
#'
#' @details
#' Stop codons are TAA, TAG, and TGA under the standard genetic code.
#' Reading frames start at positions 1, 2, and 3, respectively. Incomplete
#' final codons are ignored. Reverse-complement frames are not checked.
#'
#' Rejected sequences are replaced by newly sampled sequences. Duplicates are
#' allowed. Long sequences with restrictions may require many attempts.
#'
#' Uses R's global random-number generator. Call [base::set.seed()] beforehand
#' for reproducible results.
#'
#' @export
#'
#' @examples
#' set.seed(42)
#' generate_random_dna(n = 3, length = 12)
#' generate_random_dna(n = 3, length = 12, stop_free = "first")
#' generate_random_dna(n = 3, length = 12, stop_free = "second")
#' generate_random_dna(n = 3, length = 12, stop_free = "third")
#' generate_random_dna(n = 3, length = 12, stop_free = "any")
generate_random_dna <- function(
    n,
    length,
    stop_free = c("none", "first", "second", "third", "any"),
    max_attempts = max(10000, 100 * n)
) {
  is_count <- function(x, minimum) {
    is.numeric(x) && !is.complex(x) && base::length(x) == 1L &&
      is.finite(x) && x >= minimum && x == floor(x)
  }

  if (!is_count(n, 1)) {
    stop("`n` must be a positive integer.", call. = FALSE)
  }
  if (!is_count(length, 0)) {
    stop("`length` must be a non-negative integer.", call. = FALSE)
  }
  if (!is_count(max_attempts, n)) {
    stop(
      "`max_attempts` must be an integer at least as large as `n`.",
      call. = FALSE
    )
  }

  stop_free <- match.arg(stop_free)

  # see igsc::translate2

  pattern <- switch(
    stop_free,
    none = NULL,
    first = "^(?:[ACGT]{3})*(?:TAA|TAG|TGA)",
    second = "^[ACGT](?:[ACGT]{3})*(?:TAA|TAG|TGA)",
    third = "^[ACGT]{2}(?:[ACGT]{3})*(?:TAA|TAG|TGA)",
    any = "TAA|TAG|TGA"
  )

  result <- character(n)
  accepted <- 0
  attempts <- 0

  while (accepted < n && attempts < max_attempts) {
    candidate <- paste0(
      sample(c("A", "T", "C", "G"), size = length, replace = TRUE),
      collapse = ""
    )
    attempts <- attempts + 1

    if (is.null(pattern) || !grepl(pattern, candidate, perl = TRUE)) {
      accepted <- accepted + 1
      result[accepted] <- candidate
    }
  }

  if (accepted < n) {
    stop(
      "Generated only ", accepted, " of ", n, " sequences after ",
      attempts, " attempts. Increase `max_attempts` or relax the restriction.",
      call. = FALSE
    )
  }

  result
}

