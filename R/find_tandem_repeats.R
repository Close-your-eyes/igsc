#' Find tandem repeats with the most copies at each motif length
#'
#' A tandem repeat is a run of adjacent, identical copies of a motif.
#' The function removes whitespace, converts the input to uppercase, and
#' scans each starting offset for every retained motif length. A run must
#' contain at least two copies and meet \code{min_repeats}. Motifs made
#' entirely of \code{N} are excluded. All qualifying runs tied for the
#' highest copy count in the selected scope are retained.
#'
#' @param x A single character string containing the sequence to scan.
#' @param k A vector of positive integer motif lengths to scan. Defaults to
#'   3, 4, 5, 7, and 11. Duplicate lengths and lengths greater than the
#'   processed sequence length are ignored. Lengths that are
#'   multiples of smaller candidate lengths are removed with a message.
#' @param min_repeats The minimum number of consecutive motif copies
#'   required for a run to qualify. Defaults to 3.
#' @param mc.cores The number of parallel workers.
#' @param max_per_motif_length If \code{TRUE}, the default, select the
#'   highest copy count across the sequence for each motif length. If
#'   \code{FALSE}, group qualifying runs by overlap within each motif
#'   length and select the highest copy count separately in each group.
#'
#' @returns \code{NULL} if no runs qualify. Otherwise, a data frame
#'   sorted by decreasing motif length and then by left-to-right rank
#'   within each overlap group, with the following columns.
#'   \describe{
#'     \item{seq_tandem_repeat}{The uppercase motif sequence.}
#'     \item{repeats}{The number of consecutive motif copies.}
#'     \item{seq_tandem_len}{The motif length in characters.}
#'     \item{start, end}{One-based, inclusive character positions in the
#'       input after whitespace removal.}
#'     \item{seq_nth_occurrence}{The left-to-right occurrence number
#'       among retained rows for the same motif.}
#'     \item{range_group_per_seq_tandem_len}{The overlap group, numbered
#'       separately for each motif length. Runs linked by overlapping
#'       intervals share a group.}
#'     \item{range_group_unique}{A unique integer ID for each combination
#'       of motif length and overlap group, assigned in order of first
#'       appearance in the result.}
#'     \item{order_from_left_within_seq_tandem_len_and_group}{The left-to-right
#'       rank within the motif length and overlap group.}
#'     \item{is_longest_leftmost_tandem_in_group}{An asterisk for the
#'       leftmost retained row in each overlap group and an empty string
#'       for the other rows.}
#'   }
#'
#' @details
#' Punctuation is treated as literal sequence content.
#'
#' @export
#' @examples
#' \dontrun{
#' find_tandem_repeat("CAGCAGCAGTT", k = 3)
#' find_tandem_repeat("CAGCAGCAGTT", k = 3, min_repeats = 4)
#' find_tandem_repeat("AAAAAAAAAATCCCCCC", k = 3, min_repeats = 2,
#'                    max_per_motif_length = FALSE)
#'
#' # reasonable post-processing
#' tandems <- purrr::map_dfr(locus_seqs, find_tandem_repeat, .id = "fastaname")
#' # for every range_group filter the longest leftmost (first) repeat
#' # add sequences
#' tandems2 <- tandems |>
#'   dplyr::filter(is_longest_leftmost_tandem_in_group == "*") |>
#'   dplyr::filter(seq_tandem_len == max(seq_tandem_len), .by = fastaname) |>
#'   dplyr::mutate(sequence = unname(locus_seqs)) |>
#'   tidyr::separate(fastaname, into = c("locus", "locusdetail", "flanks"), sep = "_") |>
#'   dplyr::left_join(df, by = "locus") |>
#'   dplyr::mutate(
#'     start_genomic_adjusted = start_genomic + (start - 101L),
#'     end_genomic_adjusted = start_genomic_adjusted + repeats * seq_tandem_len - 1L,
#'     len_genomic_adjusted = end_genomic_adjusted-start_genomic_adjusted + 1,
#'     repeat_sequence = substr(sequence, start, end)
#'   )
#' tandems2$repeat_sequence
#'}
find_tandem_repeat <- function(x,
                               k = c(3, 4, 5, 7, 11),
                               min_repeats = 3,
                               mc.cores = min(length(k), max(1L, parallel::detectCores() - 1L,
                                                             na.rm = TRUE)),
                               max_per_motif_length = TRUE) {

  if (length(x) > 1) {
    stop("x must be length 1.")
  }
  if (!is.logical(max_per_motif_length) ||
      length(max_per_motif_length) != 1L ||
      is.na(max_per_motif_length)) {
    stop("max_per_motif_length must be TRUE or FALSE.")
  }

  # (*UCP) tells the regex engine to use Unicode character properties, so whitespace includes characters such as non-breaking spaces.
  # \\s is how R writes \s inside a string. The regex engine reads it as “one whitespace character.”
  # + means “one or more in a row.”
  x <- toupper(gsub("(*UCP)\\s+", "", x, perl = TRUE))
  sequence_length <- nchar(x)
  k <- unique(k)
  k <- k[which(k <= sequence_length)]
  if (length(k) == 0L) {
    return(NULL)
  }

  k2 <- remove_multiples(k)
  kdiff <- setdiff(k, k2)

  if (length(kdiff)>0) {
    message("removed from k as they are multiples of smaller k: ", paste(kdiff, collapse = ","))
  }
  k <- k2

  tandem_reps <- parallel::mclapply(k, function(y) {
    if (y > sequence_length %/% 2L) {
      return(NULL)
    }

    tandem_reps <- purrr::map_dfr(1:y, function(frame) {
        runs <- find_equal_runs(get_xmers(
          sequence = stringi::stri_sub(x, from = frame),
          x = y,
          overlap = 0
        ))
        dplyr::mutate(
          runs,
          start = as.integer(frame + (start_index - 1L) * y),
          end   = as.integer(frame + end_index * y - 1L)
        )
    })

    tandem_reps <- dplyr::filter(
      tandem_reps,
      repeats >= min_repeats,
      !grepl("^N+$", seq)
    )

    if (nrow(tandem_reps) == 0L) {
      return(NULL)
    }

    if (max_per_motif_length) {
      tandem_reps <- dplyr::filter(tandem_reps, repeats == max(repeats))
    }

    tandem_reps <- tandem_reps |>
      dplyr::mutate(seq_tandem_len = y, .before = start) |>
      dplyr::arrange(start)

    groups <- find_overlap_ranges(starts = tandem_reps$start,
                                  ends = tandem_reps$end)
    tandem_reps$range_group_per_seq_tandem_len <- groups$group
    if (!max_per_motif_length) {
      tandem_reps <- dplyr::filter(
        tandem_reps,
        repeats == max(repeats),
        .by = range_group_per_seq_tandem_len
      )
    }

    tandem_reps |>
      dplyr::mutate(
        seq_nth_occurrence = dplyr::row_number(),
        .by = seq,
        .before = range_group_per_seq_tandem_len
      ) |>
      dplyr::mutate(
        order_from_left_within_seq_tandem_len_and_group = dplyr::row_number(),
        .by = range_group_per_seq_tandem_len
      )
  }, mc.cores = mc.cores)



  tandem_reps_df <- dplyr::bind_rows(tandem_reps)
  if (nrow(tandem_reps_df) == 0L) {
    return(NULL)
  }

  tandem_reps_df <- tandem_reps_df |>
    dplyr::select(-start_index, -end_index) |>
    #dplyr::mutate(sequence = x, .before = "seq") |>
    dplyr::rename(seq_tandem_repeat = seq) |>
    dplyr::arrange(dplyr::desc(seq_tandem_len), order_from_left_within_seq_tandem_len_and_group) |>
    dplyr::mutate(
      range_group_unique = dplyr::cur_group_id(),
      .by = c(seq_tandem_len, range_group_per_seq_tandem_len),
      .after = range_group_per_seq_tandem_len
    ) |>
    dplyr::mutate(
      is_longest_leftmost_tandem_in_group = ifelse(
        order_from_left_within_seq_tandem_len_and_group == 1L &
          seq_tandem_len == max(seq_tandem_len),
        "*",
        ""
      ),
      .by = range_group_unique
    ) |>
    dplyr::mutate(seq_tandem_diversity = purrr::map_int(strsplit(seq_tandem_repeat, ""), dplyr::n_distinct))

  return(tandem_reps_df)
}

find_equal_runs <- function(x) {
  runs <- rle(x)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  keep <- runs$lengths > 1L

  df <- data.frame(
    start_index = starts[keep],
    end_index = ends[keep],
    seq = runs$values[keep],
    repeats = runs$lengths[keep]
  )

  return(df)
}

remove_multiples <- function(x) {
  is_multiple <- vapply(x, function(n) {
    divisors <- x[x != n & x != 0L]
    any(n %% divisors == 0L)
  }, logical(1))

  x[!is_multiple]
}

find_overlap_ranges <- function(starts, ends) {

  igsc:::.ensure_packages(c("S4Vectors", "IRanges"))

  x <- IRanges::IRanges(start = starts, end = ends)
  merged <- IRanges::reduce(x, min.gapwidth = 0L, with.revmap = TRUE)
  groups <- as.list(S4Vectors::mcols(merged)$revmap)

  tibble::enframe(groups, name = "group", value = "index") |>
    tidyr::unnest(index) |>
    dplyr::arrange(index)
}
