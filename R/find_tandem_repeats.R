#' Find tandem repeats with the most copies at each motif length
#'
#' A tandem repeat is a run of adjacent, identical copies of a motif.
#' The function converts the input to uppercase and scans each starting
#' offset for every retained motif length. A run must contain at least
#' two copies and meet \code{min_repeats}. For each motif length, all
#' runs tied for the highest copy count are retained.
#'
#' @param x A single character string containing the sequence to scan.
#' @param k A vector of positive integer motif lengths to scan. Defaults to
#'   3, 4, 5, 7, and 11. Lengths greater than the sequence length are
#'   ignored. Lengths that are multiples of smaller candidate lengths
#'   are removed with a message.
#' @param min_repeats The minimum number of consecutive motif copies
#'   required for a run to qualify. Defaults to 3.
#'
#' @returns \code{NULL} if no runs qualify. Otherwise, a data frame
#'   sorted by decreasing motif length and then by left-to-right rank
#'   within each overlap group, with the following columns.
#'   \describe{
#'     \item{start_index, end_index}{One-based indices of the first and
#'       last motif copies within the frame where the run was found.}
#'     \item{seq}{The uppercase motif sequence.}
#'     \item{repeats}{The number of consecutive motif copies.}
#'     \item{seq_tandem_len}{The motif length in characters.}
#'     \item{start, end}{One-based, inclusive character positions in
#'       \code{x}.}
#'     \item{seq_nth_occurrence}{The left-to-right occurrence number
#'       among retained rows for the same motif.}
#'     \item{range_group}{The overlap group, assigned separately for
#'       each motif length. Runs linked by overlapping intervals share
#'       a group.}
#'     \item{order_from_left_within_seq_len_and_group}{The left-to-right
#'       rank within the motif length and overlap group.}
#'     \item{is_longest_leftmost_tandem_in_group}{An asterisk for the
#'       leftmost row in each overlap group at the largest motif length
#'       reported overall, and an empty string for all other rows.}
#'   }
#'
#' @details
#' The function locates the retained repeat sequences using regular
#' expressions and pairs the resulting coordinates with runs by row
#' order. A difference in row order can misassign coordinates, and
#' incompatible row counts can cause an error.
#'
#' @export
#' @examples
#' find_tandem_repeat("CAGCAGCAGTT", k = 3)
#' find_tandem_repeat("CAGCAGCAGTT", k = 3, min_repeats = 4)
find_tandem_repeat <- function(x,
                               k = c(3,4,5,7,11),
                               min_repeats = 3) {

  if (length(x) > 1) {
    stop("x must be length 1.")
  }
  x <- toupper(x)
  k <- unique(k)
  k <- k[which(k<=nchar(x))]

  k2 <- remove_multiples(k)
  kdiff <- setdiff(k, k2)

  if (length(kdiff)>0) {
    message("removed from k as they are multiples of smaller k: ", paste(kdiff, collapse = ","))
  }
  k <- k2

  tandem_reps <- purrr::map(k, function(y) {
    mers <- get_xmers(x, y, y-1)
    frame_indices <- brathering::seq2(c(1:y), c(length(mers)-c((y-1):0)), by = y)
    names(frame_indices) <- paste0("frame", c(1:y))
    mers_by_frame <- purrr::map(frame_indices, ~mers[.x])
    tandem_reps <- purrr::map_dfr(mers_by_frame, find_equal_runs)

    if (nrow(tandem_reps) == 0) {
      return(NULL)
    }

    tandem_reps <- tandem_reps |> dplyr::filter(repeats>=min_repeats)

    if (nrow(tandem_reps) == 0) {
      return(NULL)
    }

    tandem_reps <- tandem_reps |>
      dplyr::filter(repeats == max(repeats)) |>
      dplyr::mutate(seq_tandem_len = y)
    tandem_reps_un <- dplyr::distinct(tandem_reps, seq, repeats)

    z <- purrr::pmap_chr(tandem_reps_un, function(seq, repeats) {
      paste(rep(seq, repeats), collapse = "")
    })
    names(z) <- tandem_reps_un$seq
    locations <- stringr::str_locate_all(x, z)
    names(locations) <- names(z)
    locations <- purrr::map_dfr(locations, as.data.frame)

    tandem_reps <- dplyr::bind_cols(tandem_reps, locations) |>
      dplyr::arrange(start) |>
      dplyr::mutate(seq_nth_occurrence = dplyr::row_number(), .by = seq)


    groups <- find_overlap_ranges(starts = tandem_reps$start,
                                  ends = tandem_reps$end)
    tandem_reps <- tandem_reps |>
      dplyr::mutate(range_group = groups$group) |>
      dplyr::mutate(order_from_left_within_seq_tandem_len_and_group = dplyr::row_number(), .by = range_group)
    # dplyr::mutate(is_leftmost_tandem = ifelse(rank == 1, "*", ""))
    return(tandem_reps)
  })

  tandem_reps_df <- dplyr::bind_rows(purrr::discard(tandem_reps, is.null)) |>
    dplyr::select(-start_index, -end_index) |>
    dplyr::mutate(sequence = x, .before = "seq") |>
    dplyr::rename("seq_tandem_repeat" = seq)


  if (nrow(tandem_reps_df) == 0L) {
    return(NULL)
  } else {
    tandem_reps_df <- tandem_reps_df |>
      dplyr::mutate(is_longest_leftmost_tandem_in_group = ifelse(order_from_left_within_seq_tandem_len_and_group == 1 & seq_tandem_len == max(seq_tandem_len), "*", "")) |>
      dplyr::arrange(-seq_tandem_len, order_from_left_within_seq_tandem_len_and_group)
  }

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
  x <- IRanges::IRanges(start = starts, end = ends)
  merged <- IRanges::reduce(x, min.gapwidth = 0L, with.revmap = TRUE)
  groups <- as.list(S4Vectors::mcols(merged)$revmap)

  tibble::enframe(groups, name = "group", value = "index") |>
    tidyr::unnest(index) |>
    dplyr::arrange(index)
}
