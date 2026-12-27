#' Compare sequences to reference in a long data frame format
#'
#' @param df Data frame in long format. When comparing sequences, one row
#'   per sequence name and position is required. Identical duplicate rows are
#'   removed; conflicting rows are rejected.
#' @param ref reference name (in name_col), e.g. the alignment subject
#' @param pos_col name of position column
#' @param seq_col name of sequence column
#' @param name_col name of sequence name column
#' @param seq_original Column in which to preserve the input sequence values.
#'   Use `NULL` to omit this column. The name must differ from the position,
#'   sequence, and sequence-name columns.
#' @param match_symbol symbol for matching positions
#' @param mismatch_symbol symbol for mismatching positions
#' @param change_nonref Replace matching and (optionally) mismatching
#'   non-reference bases.
#' @param nonref_mismatch_as replacement for nonref mismatches
#' @param change_ref Replace a reference base with the match symbol when all
#'   non-missing non-reference bases at that position match. Reference bases
#'   without any observed non-reference base are unchanged.
#' @param ref_mismatch_as replacement for ref mismatches
#' @param insertion_as Replacement for a non-gap base opposite a gap in the
#'   other sequence(s), or `"base"` to use ordinary comparison rules.
#' @param keep_gaps Keep gap characters (`-`) when replacing bases?
#' may be required for when xstringset_print is used subsequently and ref is
#' defined in function call (correct counting of gaps for correct position
#' labels)
#'
#' @return data frame
#' @export
#'
#' @examples
#' df <- data.frame(
#'   stringsAsFactors = FALSE,
#'   sub = rep(c("A","C","T","G","A","C","T","C"),
#'             times = c(4,4,4,4,2,2,2,2)),
#'   position = 1:24,
#'   subject.position = 1:24,
#'   pat5 = c(rep("A",4), rep(NA,20)),
#'   pat2 = c(rep(NA,4), rep("C",4), rep(NA,16)),
#'   pat3 = c(rep(NA,8), rep("T",4), rep(NA,12)),
#'   pat4 = c(rep(NA,12), rep("G",4), rep(NA,8)),
#'   pat1 = c(rep(NA,20), "T","T","C","C")
#' )
#' df = tidyr::pivot_longer(df,
#'                          cols = c(sub, dplyr::starts_with("pat")),
#'                          names_to = "seq.name",
#'                          values_to = "seq")
#' df2 <- compare_seq_df_long(df,
#'                            change_ref = TRUE)
#' igsc::aln_plot(df2)
#' df3 <- compare_seq_df_long(df,
#'                            change_ref = TRUE,
#'                            change_nonref = TRUE)
#' igsc::aln_plot(df3)
#' igsc::aln_plot(df)
#' df$seq.name <- factor(df$seq.name, levels = c("sub", paste0("pat", 1:5)))
#' igsc::aln_plot(df)
compare_seq_df_long <- function(df,
                                ref = NULL,
                                pos_col = "position",
                                seq_col = "seq",
                                name_col = "seq.name",
                                seq_original = "seq_original",
                                match_symbol = ".",
                                mismatch_symbol = "x",
                                change_nonref = FALSE,
                                nonref_mismatch_as = c("base", "mismatch_symbol"),
                                change_ref = FALSE,
                                ref_mismatch_as = c("base", "mismatch_symbol"),
                                insertion_as = "base",
                                keep_gaps = TRUE) {

  nonref_mismatch_as <- rlang::arg_match(nonref_mismatch_as)
  ref_mismatch_as <- rlang::arg_match(ref_mismatch_as)

  if (!is.null(seq_original)) {
    if (!is.character(seq_original) || length(seq_original) != 1L ||
        is.na(seq_original) || !nzchar(seq_original) ||
        seq_original %in% c(pos_col, seq_col, name_col)) {
      stop("seq_original must be NULL or a distinct output column name.",
           call. = FALSE)
    }
    if (!seq_col %in% names(df)) {
      stop(seq_col, " not found in df.")
    }
  }

  if (!change_nonref && !change_ref) {
    if (!is.null(seq_original)) {
      df[[seq_original]] <- df[[seq_col]]
    }
    return(df)
  }

  for (col in c(seq_col, pos_col, name_col)) {
    if (!col %in% names(df)) {
      stop(col, " not found in df.")
    }
  }

  if (is.null(ref)) {
    ref <- get_ref_as_longest_seq(
      df = df,
      name_col = name_col,
      seq_col = seq_col,
      shape = "long"
    )
  }
  if (!is.character(ref) || length(ref) != 1L || is.na(ref) ||
      !ref %in% df[[name_col]]) {
    stop("ref must identify one sequence in the ", name_col, " column of df.",
         call. = FALSE)
  }

  if (anyDuplicated(df[c(pos_col, name_col)])) {
    df <- dplyr::distinct(df)
    if (anyDuplicated(df[c(pos_col, name_col)])) {
      stop("Multiple different rows have the same sequence name and position.",
           call. = FALSE)
    }
    message("Removed duplicate rows from df.")
  }

  if (!is.null(seq_original)) {
    df[[seq_original]] <- df[[seq_col]]
  }

  df <- compare_nonref_cpp(
    df = df,
    ref = ref,
    pos_col = pos_col,
    seq_col = seq_col,
    name_col = name_col,
    match_symbol = match_symbol,
    mismatch_symbol = mismatch_symbol,
    keep_gaps = keep_gaps,
    nonref_mismatch_as = nonref_mismatch_as,
    change_nonref = change_nonref,
    change_ref = change_ref,
    ref_mismatch_as = ref_mismatch_as,
    insertion_as = insertion_as
  )

  attr(df, "subject_name") <- ref
  attr(df, "ref") <- ref

  return(df)
}

coalesce_other_cols_with_unique_vals <- function(df,
                                                 name_col,
                                                 pos_col,
                                                 seq_col) {
  unique_add_cols <- df |>
    dplyr::group_by(!!rlang::sym(name_col)) |>
    dplyr::summarise(dplyr::across(-c(!!rlang::sym(pos_col), !!rlang::sym(seq_col)), dplyr::n_distinct)) |>
    tidyr::pivot_longer(cols = -pattern) |>
    dplyr::filter(value == 1)
  add_cols_vals <- df |>
    dplyr::select(pattern, unique(unique_add_cols$name)) |>
    dplyr::distinct() |>
    tidyr::pivot_longer(cols = -pattern)
  add_cols_vals_unique_wide <- unique_add_cols |>
    dplyr::select(-value) |>
    dplyr::left_join(add_cols_vals, by = dplyr::join_by(pattern, name)) |>
    dplyr::distinct() |>
    tidyr::pivot_wider(names_from = name, values_from = value)
  return(add_cols_vals_unique_wide)
}

get_ref_as_longest_seq <- function(df, name_col, seq_col, shape = c("long", "wide")) {
  shape <- rlang::arg_match(shape)

  if (shape == "long") {
    temp <- df |>
      dplyr::summarise(n_non_na = sum(!is.na(!!rlang::sym(seq_col))),
                       .by = !!rlang::sym(name_col)) |>
      dplyr::slice_max(n_non_na, n = 1)
    if (nrow(temp) == 1) {
      ref <- as.character(temp[[name_col]])
      message("ref: ", ref)
    } else {
      stop("ref could not be guessed based on seq length. name it explicitly.")
    }
  } else if (shape == "wide") {
    inds <- brathering::which.max2(dplyr::summarise(df, dplyr::across(dplyr::where(is.character), ~sum(!is.na(.)))))
    if (length(inds) > 1) {
      stop("ref could not be guessed based on seq length. name it explicitly.")
    } else {
      return(names(df)[inds])
    }

  }

  return(ref)
}
