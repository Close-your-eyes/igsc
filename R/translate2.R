#' Translate DNA or RNA sequences into amino acids
#'
#' @param x A character vector of DNA or RNA sequences, without missing values.
#' @param incomplete How to handle incomplete final codons: `"error"` (default)
#'   raises an error; `"trim"` discards trailing bases from affected sequences.
#'
#' @returns A character vector with the same length, order, and names as `x`.
#'   Stop codons are represented by `"*"`. Empty sequences, and sequences with
#'   no complete codons after trimming, return `""`.
#'
#' @details
#' U is converted to T before translation, accepting either letter case.
#' An individual sequence containing both T and U is rejected.
#'
#' Translation starts at the first nucleotide of each sequence and uses the
#' standard genetic code with the default settings of [Biostrings::translate()],
#' including initiation-codon handling. Codons containing ambiguous bases raise
#' an error. Trimming does not correct an incorrect reading frame.
#'
#' @seealso [Biostrings::translate()]
#' @export
#'
#' @examples
#' translate2(c(dna = "ATGGCCATT", rna = "AUGGCCAUU"))
#' #   dna   rna
#' # "MAI" "MAI"
#'
#' translate2(c("ATGGCCA", "AUGUA"), incomplete = "trim")
#' # "MA" "M"
translate2 <- function(x, incomplete = c("error", "trim")) {
  incomplete <- match.arg(incomplete)

  if (!is.character(x) || !is.null(dim(x)) || anyNA(x)) {
    stop("`x` must be a character vector without missing values.", call. = FALSE)
  }

  mixed <- which(
    grepl("T", x, ignore.case = TRUE) & grepl("U", x, ignore.case = TRUE)
  )

  if (length(mixed)) {
    stop(
      "Sequences contain both T and U at positions: ",
      paste(mixed, collapse = ", "),
      call. = FALSE
    )
  }

  # Validate all bases before trimming.
  sequences <- Biostrings::DNAStringSet(chartr("Uu", "Tt", x))
  widths <- Biostrings::width(sequences)
  trailing <- widths %% 3L
  affected <- which(trailing > 0L)

  if (length(affected)) {
    if (incomplete == "error") {
      stop(
        "Incomplete final codons at positions: ",
        paste(affected, collapse = ", "),
        '. Use `incomplete = "trim"` to discard trailing bases.',
        call. = FALSE
      )
    }

    sequences <- Biostrings::DNAStringSet(
      sequences, start = 1L, width = widths - trailing
    )
  }

  result <- rep.int("", length(x))
  names(result) <- names(x)
  has_codons <- widths - trailing > 0L

  if (any(has_codons)) {
    result[has_codons] <- as.character(
      Biostrings::translate(sequences[has_codons])
    )
  }

  result
}
