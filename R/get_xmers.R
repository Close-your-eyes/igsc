#' Extract overlapping windows from a character string
#'
#' Extracts fixed-length substrings (x-mers) with a specified overlap from
#' amino acid, DNA, or RNA sequences, or from any other character string.
#'
#' @param sequence A single non-missing character string.
#' @param x A positive integer specifying the maximum length of each
#'   window in characters. Defaults to `15`.
#' @param overlap A non-negative integer specifying the number of characters
#'   shared by consecutive full-length windows. It must be smaller than
#'   `x`. Defaults to `11`.
#' @param include_incomplete Logical. If `TRUE`, include trailing subsequences
#'   shorter than `x`. If `FALSE`, only complete x-mers are returned.
#'   Defaults to `FALSE`.
#' @param count return count of xmer species
#'
#' @return A character vector containing the substrings in order of their
#'   starting positions. The result is empty if the processed string is
#'   empty or if it is shorter than `x` and incomplete windows are excluded.
#'
#' @details
#' The function removes spaces, tabs, and line breaks, preserves case,
#' and accepts any alphabet. With `include_incomplete = TRUE`, it keeps
#' taking windows at the same spacing until their starts pass the end of
#' the string. This can yield more than one short trailing window.
#'
#' @examples
#' get_xmers("MKTIIALSYIFCLVFADYKDDDDKGGGGS")
#' get_xmers("ACGTACGT", x = 4L, overlap = 2L)
#' get_xmers("ACGUACGU", x = 4L, overlap = 2L, include_incomplete = TRUE)
#' get_xmers(sequence = "a-b.c!", x = 3L, overlap = 1L)
#' get_xmers("ACGTACGT", x = 4L, overlap = 2L, count = T)
#' @export
get_xmers <- function(
    sequence,
    x = 15L,
    overlap = 11L,
    include_incomplete = FALSE,
    count = F) {

  if (missing(sequence) ||
      !is.character(sequence) ||
      length(sequence) != 1L ||
      is.na(sequence)) {
    stop("`sequence` must be a single non-missing character string.")
  }

  if (length(x) != 1L || is.na(x) || x <= 0L || x != as.integer(x)) {
    stop("`x` must be a single positive integer.")
  }

  if (length(overlap) != 1L ||
      is.na(overlap) ||
      overlap < 0L ||
      overlap != as.integer(overlap)) {
    stop("`overlap` must be a single non-negative integer.")
  }

  if (!is.logical(include_incomplete) ||
      length(include_incomplete) != 1L ||
      is.na(include_incomplete)) {
    stop("`include_incomplete` must be `TRUE` or `FALSE`.")
  }

  x <- as.integer(x)
  overlap <- as.integer(overlap)

  if (overlap >= x) {
    stop("`overlap` must be smaller than `x`.")
  }

  sequence <- gsub("\\s+", "", sequence)
  sequence_length <- nchar(sequence)

  if (sequence_length == 0L || (!include_incomplete && sequence_length < x)) {
    return(if (count) integer(0) else character(0))
  }

  step <- x - overlap
  final_start <- if (include_incomplete) {
    sequence_length
  } else {
    sequence_length - x + 1L
  }

  starts <- seq.int(1L, final_start, by = step)

  xmers <- substring(
    sequence,
    first = starts,
    last = pmin(starts + (x - 1), sequence_length)
  )

  if (count) {
    xmers_count <- c(sort(table(xmers)))
    return(xmers_count)
  } else {
    return(xmers)
  }

}
