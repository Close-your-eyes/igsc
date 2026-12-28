#' Compare CDR3 of TCR from sequencing to known CDR3 in the VDJdb
#'
#' Matching CDR3 sequences with references of known antigen specificity may help
#' narrow potential antigen specificity. Distinct chain/CDR3 pairs are compared
#' by Levenshtein distance (lv) and optionally by amino acid alignment scores.
#' Export a TSV of selected entries at https://vdjdb.cdr3.net/search and provide
#' it as a data frame. Sequence similarity alone does not establish antigen
#' specificity.
#'
#' @param tcrs Data frame of sequenced TCR CDR3 sequences. Two columns are
#'    minimally required: chain and aa acid.
#' @param vdjdb Reference data frame from VDJdb. If `NULL`, the bundled
#'   `vdjdb.tsv.gz` (downloaded 23/09/2025) is used. Two columns are
#'    minimally required: chain and aa acid.
#' @param vdj_tr_col Chain column in `vdjdb` (TRA or TRB). If `NULL`, guessed.
#' @param tcr_tr_col Chain column in `tcrs` (TRA or TRB). If `NULL`, guessed.
#' @param vdj_cdr3_col CDR3 column in `vdjdb`. If `NULL`, guessed.
#' @param tcr_cdr3_col CDR3 column in `tcrs`. If `NULL`, guessed.
#' @param TRAxTRB `FALSE` compares matching chains; `TRUE` compares opposite
#'   chains in both directions. Use `c(FALSE, TRUE)` for both.
#' @param max_lvdist Maximum Levenshtein distance for returned matches.
#' @param BLOSUM62_similarity Whether to calculate pairwise alignment scores.
#'   BLOSUM62 is used by default; another matrix can be specified in
#'   `pairwiseAlignment_args`.
#' @param lapply_fun Function with an `lapply()`-like interface, e.g. [base::lapply()],
#'   [pbapply::pblapply()] or [parallel::mclapply()].
#' @param pairwiseAlignment_args Named list of arguments passed to
#'   [pwalign::pairwiseAlignment()] through [get_alignment_scores()]. The
#'   substitution matrix defaults to BLOSUM62 when omitted.
#' @param ... Additional arguments passed to `lapply_fun`, e.g. `mc.cores` with
#'   `parallel::mclapply`. Do not pass `mc.cores` to base `lapply`. The
#'   stringdist thread count is controlled by `getOption("sd_num_thread")`.
#'
#' @return A tibble with character columns `cdr3_vdjdb`, `cdr3_tcr`, `chain_tcr`
#'   and `chain_vdjdb`, and numeric `lv`. Optional score columns are named as
#'   specified by [get_alignment_scores()] (e.g. `BLOSUM62`, `BLOSUM62_rel`).
#'   Missing or empty CDR3 sequences are omitted; empty inputs or no matches
#'   return a zero-row tibble with the same columns and types.
#' @export
#'
#' @examples
#' \dontrun{
#' vdjdb_complete <- as.data.frame(vroom::vroom(
#'   system.file("extdata", "vdjdb.tsv.gz", package = "igsc"),
#'   .name_repair = make.names
#' ))
#' tcr_data <- as.data.frame(vroom::vroom(
#'   system.file("extdata", "example_TCR.tsv.gz", package = "igsc")
#' ))
#' vdjdb_hs <- vdjdb_complete |>
#'   dplyr::filter(Species == "HomoSapiens") |>
#'   dplyr::rename(chain = Gene)
#'
#' uni_res <- vdjdb_hits(tcr_data, vdjdb_hs,
#'                       TRAxTRB = c(FALSE, TRUE), max_lvdist = 8)
#' res <- uni_res |>
#'   dplyr::left_join(vdjdb_hs,
#'     by = c("chain_vdjdb" = "chain", "cdr3_vdjdb" = "CDR3"),
#'     relationship = "many-to-many"
#'   )
#' res2 <- res |>
#'   dplyr::group_by(cdr3_vdjdb, cdr3_tcr, lv, chain_tcr, chain_vdjdb,
#'                   MHC.class, Epitope, Epitope.gene, Epitope.species) |>
#'   dplyr::summarise(Score = paste(unique(Score), collapse = ","),
#'                    count = dplyr::n(), .groups = "drop") |>
#'   dplyr::add_count(cdr3_tcr)
#'
#' ggplot2::ggplot(res2, ggplot2::aes(x = Epitope.gene)) +
#'   ggplot2::geom_bar(ggplot2::aes(fill = Epitope.species), color = "black") +
#'   ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
#'   colrr::scale_fill_custom() +
#'   ggplot2::facet_wrap(ggplot2::vars(MHC.class), scales = "free")
#' }
vdjdb_hits <- function(tcrs,
                       vdjdb = NULL,
                       vdj_tr_col = NULL,
                       tcr_tr_col = NULL,
                       vdj_cdr3_col = NULL,
                       tcr_cdr3_col = NULL,
                       TRAxTRB = FALSE,
                       max_lvdist = 3,
                       BLOSUM62_similarity = FALSE,
                       lapply_fun = lapply,
                       pairwiseAlignment_args = list(substitutionMatrix = "BLOSUM62"),
                       ...) {
  if (missing(tcrs) || !is.data.frame(tcrs)) {
    stop("Please provide a tcrs data frame.")
  }
  if (is.null(vdjdb)) {
    vdjdb <- as.data.frame(vroom::vroom(
      system.file("extdata", "vdjdb.tsv.gz", package = "igsc"),
      show_col_types = FALSE, progress = FALSE, .name_repair = make.names
    ))
  }
  if (!is.data.frame(vdjdb)) {
    stop("vdjdb must be a data frame.")
  }
  if (!is.logical(TRAxTRB) || !length(TRAxTRB) || anyNA(TRAxTRB)) {
    stop("`TRAxTRB` must be a non-empty logical vector without missing values.")
  }
  TRAxTRB <- unique(TRAxTRB)
  if (!is.numeric(max_lvdist) || length(max_lvdist) != 1L ||
      is.na(max_lvdist) || max_lvdist < 0) {
    stop("`max_lvdist` must be a single non-negative number.")
  }
  if (!is.logical(BLOSUM62_similarity) || length(BLOSUM62_similarity) != 1L ||
      is.na(BLOSUM62_similarity)) {
    stop("`BLOSUM62_similarity` must be TRUE or FALSE.")
  }

  lapply_fun <- match.fun(lapply_fun)
  dots <- list(...)
  ncores <- 1L
  if ("mc.cores" %in% names(dots)) {
    ncores <- dots[["mc.cores"]]
    if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
        ncores < 1 || ncores != floor(ncores)) {
      stop("`mc.cores` must be a positive whole number.")
    }
    if (identical(lapply_fun, base::lapply)) {
      stop("`mc.cores` is not supported by base lapply; use parallel::mclapply.")
    }
  }

  empty <- empty_vdjdb_matches()
  if (BLOSUM62_similarity) {
    pairwiseAlignment_args <- normalize_pairwise_args(pairwiseAlignment_args)
    score_names <- alignment_score_names(pairwiseAlignment_args)
    empty[[score_names[[1L]]]] <- numeric(0)
    empty[[score_names[[2L]]]] <- numeric(0)
  }

  if (!nrow(tcrs) || !nrow(vdjdb)) {
    return(empty)
  }

  # Resolve names before extracting columns into a stable, ungrouped schema.
  if (is.null(vdj_tr_col)) {
    vdj_tr_col <- guess_vdjdb_col(prop_TRA_TRB(vdjdb), "vdj_tr_col")
  }
  if (is.null(vdj_cdr3_col)) {
    vdj_cdr3_col <- guess_vdjdb_col(prop_CDR3_start(vdjdb), "vdj_cdr3_col")
  }
  if (is.null(tcr_tr_col)) {
    tcr_tr_col <- guess_vdjdb_col(prop_TRA_TRB(tcrs), "tcr_tr_col")
  }
  if (is.null(tcr_cdr3_col)) {
    tcr_cdr3_col <- guess_vdjdb_col(prop_CDR3_start(tcrs), "tcr_cdr3_col")
  }

  check_vdjdb_columns(vdjdb, vdj_tr_col, vdj_cdr3_col, "vdjdb")
  check_vdjdb_columns(tcrs, tcr_tr_col, tcr_cdr3_col, "tcrs")

  vdjdb <- data.frame(
    chain_vdjdb = toupper(vdjdb[[vdj_tr_col]]),
    cdr3_vdjdb = toupper(vdjdb[[vdj_cdr3_col]]),
    stringsAsFactors = FALSE
  )
  tcrs <- data.frame(
    chain_tcr = toupper(tcrs[[tcr_tr_col]]),
    cdr3_tcr = toupper(tcrs[[tcr_cdr3_col]]),
    stringsAsFactors = FALSE
  )

  if (!all(vdjdb$chain_vdjdb %in% c("TRA", "TRB"))) {
    stop(vdj_tr_col, " column should only contain TRA and/or TRB.")
  }
  if (!all(tcrs$chain_tcr %in% c("TRA", "TRB"))) {
    stop(tcr_tr_col, " column should only contain TRA and/or TRB.")
  }

  vdjdb <- unique(vdjdb[!is.na(vdjdb$cdr3_vdjdb) & nzchar(vdjdb$cdr3_vdjdb), , drop = FALSE])
  tcrs <- unique(tcrs[!is.na(tcrs$cdr3_tcr) & nzchar(tcrs$cdr3_tcr), , drop = FALSE])
  if (!nrow(vdjdb) || !nrow(tcrs)) {
    return(empty)
  }

  igsc:::.ensure_package("stringdist")
  matches <- dplyr::bind_rows(lapply(TRAxTRB, vdjdb_tcrs_match_fun,
    vdjdb = vdjdb, tcrs = tcrs, max_lvdist = max_lvdist,
    lapply_fun = lapply_fun, ncores = ncores, lapply_args = dots
  ))

  if (!nrow(matches)) {
    message("No matches found with given max_lvdist.")
    return(empty)
  }

  if (BLOSUM62_similarity) {
    alnscore <- get_alignment_scores(
      x = matches$cdr3_vdjdb,
      y = matches$cdr3_tcr,
      return = "df",
      make_unique = TRUE,
      pairwiseAlignment_args = pairwiseAlignment_args
    )
    names(alnscore)[match(c("x", "y"), names(alnscore))] <-
      c("cdr3_vdjdb", "cdr3_tcr")
    matches <- dplyr::left_join(
      matches, alnscore,
      by = c("cdr3_vdjdb", "cdr3_tcr"), relationship = "many-to-one"
    )
  }

  matches
}

#' Calculate Pairwise Alignment Scores
#'
#' Aligns corresponding elements of `x` and `y` and optionally normalizes each
#' alignment score by the mean of the two sequences' self-alignment scores. If
#' `y` is `NULL`, all ordered pairs of sequences in `x` are aligned.
#'
#' @param x A non-empty character vector or sequence-set object. Missing and
#'   empty sequences are not allowed.
#' @param y A character vector or sequence-set object, or `NULL`. If supplied,
#'   the shorter vector is recycled to the length of the longer vector, with a
#'   warning when the longer length is not an exact multiple of the shorter.
#' @param score_col Name of the raw-score result. If `NULL`, the substitution
#'   matrix name is used when available; otherwise `"score"` is used.
#' @param normalized_col Name of the normalized-score result. If `NULL`,
#'   `"_rel"` is appended to `score_col`. Score names must be distinct,
#'   non-empty strings and must not be `"x"` or `"y"`.
#' @param return `"mat"` returns a named list of matrices; `"df"` returns a data
#'   frame. Matrix rows represent `x` sequences, columns represent `y`
#'   sequences, and unobserved combinations are `NA`.
#' @param return_score One or both of `"score"` and `"normalized"`.
#' @param make_unique If `TRUE`, calculate each distinct ordered sequence pair
#'   only once, after recycling (or after expanding all pairs when `y` is `NULL`).
#' @param pairwiseAlignment_args Named list of arguments passed to
#'   [pwalign::pairwiseAlignment()] for both pairwise and self-alignment scores,
#'   e.g. `substitutionMatrix`, `type`, `gapOpening`, and `gapExtension`.
#'   The default substitution matrix is `"BLOSUM62"` if omitted. The matrix
#'   can be a built-in name or a custom matrix. `pattern`, `subject`, and
#'   `scoreOnly` are set internally and must not be supplied.
#'   Built-in matrices: BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80, BLOSUM100,
#'   PAM30, PAM40, PAM70, PAM120, PAM250.
#'
#' @return A data frame with `x`, `y` and the requested score columns, or a
#'   named list containing one matrix per requested score type. Normalized
#'   scores are `NA` when the mean self-alignment score is zero or non-finite.
#' @export
#'
#' @examples
#' get_alignment_scores(
#'   x = c("CASSLGQETQYF", "CASSPGQGDNEQFF"),
#'   y = c("CASSIRSSYEQYF", "CASSPGQGTNEQFF"),
#'   return = "df"
#' )
#' get_alignment_scores(
#'   x = c("CASSLGQETQYF", "CASSIRSSYEQYF"),
#'   return_score = "normalized",
#'   pairwiseAlignment_args = list(substitutionMatrix = "BLOSUM80",
#'                                 gapOpening = 10, gapExtension = 0.5)
#' )
#' d <- data(package = "pwalign")$results
#' cat(d[d[, "Title"] == "Predefined scoring matrices", "Item"])
get_alignment_scores <- function(
    x,
    y = NULL,
    score_col = NULL,
    normalized_col = NULL,
    return = c("mat", "df"),
    return_score = c("score", "normalized"),
    make_unique = FALSE,
    pairwiseAlignment_args = list(substitutionMatrix = "BLOSUM62")) {
  return <- rlang::arg_match(return)
  return_score <- rlang::arg_match(return_score, multiple = TRUE)
  if (!length(return_score)) {
    rlang::abort("`return_score` must request at least one score type.")
  }
  if (!is.logical(make_unique) || length(make_unique) != 1L || is.na(make_unique)) {
    rlang::abort("`make_unique` must be TRUE or FALSE.")
  }
  pairwiseAlignment_args <- normalize_pairwise_args(pairwiseAlignment_args)
  score_names <- alignment_score_names(pairwiseAlignment_args, score_col, normalized_col)
  score_col <- score_names[[1L]]
  normalized_col <- score_names[[2L]]

  x <- as.character(x)
  if (!length(x) || anyNA(x) || any(!nzchar(x))) {
    rlang::abort("`x` must contain non-missing, non-empty sequences.")
  }
  if (is.null(y)) {
    if (make_unique) {
      x <- unique(x)
    }
    grid <- expand.grid(x = x, y = x, stringsAsFactors = FALSE)
    x <- grid$x
    y <- grid$y
  } else {
    y <- as.character(y)
    if (!length(y) || anyNA(y) || any(!nzchar(y))) {
      rlang::abort("`y` must contain non-missing, non-empty sequences.")
    }
    if (length(x) != length(y)) {
      n <- max(length(x), length(y))
      if (n %% min(length(x), length(y)) != 0L) {
        warning("Longer vector length is not a multiple of shorter vector length.",
                call. = FALSE)
      }
      x <- rep_len(x, n)
      y <- rep_len(y, n)
    }
  }
  if (make_unique) {
    pairs <- unique(data.frame(x, y, stringsAsFactors = FALSE))
    x <- pairs$x
    y <- pairs$y
  }

  igsc:::.ensure_package("pwalign")
  if (return == "mat") {
    igsc:::.ensure_package("brathering")
  }

  # Use exactly the same settings for cross- and self-alignments.
  align <- function(a, b) {
    do.call(pwalign::pairwiseAlignment, c(
      list(pattern = a, subject = b, scoreOnly = TRUE), pairwiseAlignment_args
    ))
  }
  score <- align(x, y)
  scores <- list()
  if ("score" %in% return_score) {
    scores[[score_col]] <- score
  }
  if ("normalized" %in% return_score) {
    reference_score <- (align(x, x) + align(y, y)) / 2
    normalized <- rep(NA_real_, length(score))
    ok <- is.finite(reference_score) & reference_score != 0
    normalized[ok] <- score[ok] / reference_score[ok]
    scores[[normalized_col]] <- normalized
  }

  if (return == "df") {
    return(as.data.frame(c(scores, list(x = x, y = y)),
                         stringsAsFactors = FALSE, check.names = FALSE))
  }
  lapply(scores, function(s) {
    brathering::df_long_to_mat(data.frame(x, y, score = s))
  })
}

normalize_pairwise_args <- function(args) {
  if (!is.list(args) || (length(args) &&
      (is.null(names(args)) || anyNA(names(args)) || any(!nzchar(names(args))) ||
       anyDuplicated(names(args))))) {
    rlang::abort("`pairwiseAlignment_args` must be a named list with unique names.")
  }
  if (any(names(args) %in% c("pattern", "subject", "scoreOnly"))) {
    rlang::abort("`pattern`, `subject`, and `scoreOnly` are set internally.")
  }
  if (!"substitutionMatrix" %in% names(args)) {
    args$substitutionMatrix <- "BLOSUM62"
  }
  args
}

alignment_score_names <- function(args, score_col = NULL, normalized_col = NULL) {
  if (is.null(score_col)) {
    substitution_matrix <- args[["substitutionMatrix"]]
    score_col <- if (rlang::is_string(substitution_matrix)) substitution_matrix else "score"
  }
  if (is.null(normalized_col)) {
    normalized_col <- paste0(score_col, "_rel")
  }
  for (arg in c("score_col", "normalized_col")) {
    value <- get(arg)
    if (!rlang::is_string(value) || !nzchar(value)) {
      rlang::abort(paste0("`", arg, "` must be a single, non-empty string."))
    }
  }
  if (score_col == normalized_col) {
    rlang::abort("`score_col` and `normalized_col` must be different.")
  }
  if (any(c(score_col, normalized_col) %in% c("x", "y"))) {
    rlang::abort("`score_col` and `normalized_col` must not be 'x' or 'y'.")
  }
  c(score_col, normalized_col)
}

empty_vdjdb_matches <- function() {
  tibble::tibble(cdr3_vdjdb = character(), cdr3_tcr = character(),
                 lv = numeric(), chain_tcr = character(), chain_vdjdb = character())
}

vdjdb_tcrs_match_fun <- function(TRAxTRB, vdjdb, tcrs, max_lvdist,
                                lapply_fun, ncores, lapply_args) {
  chunks <- split_min100(tcrs, n = ncores)
  chains <- c("TRA", "TRB")
  matches <- lapply(chains, function(chain_tcr) {
    chain_vdjdb <- if (TRAxTRB) setdiff(chains, chain_tcr) else chain_tcr
    refs <- vdjdb$cdr3_vdjdb[vdjdb$chain_vdjdb == chain_vdjdb]
    queries <- lapply(chunks, function(chunk) {
      chunk$cdr3_tcr[chunk$chain_tcr == chain_tcr]
    })
    queries <- queries[lengths(queries) > 0L]
    if (!length(refs) || !length(queries)) {
      return(empty_vdjdb_matches())
    }

    search_chunk <- function(x) {
      distances <- stringdist::stringdistmatrix(
        a = refs, b = x, method = "lv", useNames = FALSE,
        nthread = getOption("sd_num_thread", 1L)
      )
      idx <- which(distances <= max_lvdist, arr.ind = TRUE)
      tibble::tibble(
        cdr3_vdjdb = refs[idx[, 1L]],
        cdr3_tcr = x[idx[, 2L]],
        lv = distances[idx],
        chain_tcr = rep(chain_tcr, nrow(idx)),
        chain_vdjdb = rep(chain_vdjdb, nrow(idx))
      )
    }
    dplyr::bind_rows(do.call(lapply_fun, c(list(queries, search_chunk), lapply_args)))
  })
  dplyr::bind_rows(matches)
}

check_vdjdb_columns <- function(df, chain_col, cdr3_col, label) {
  for (col in list(chain_col, cdr3_col)) {
    if (!rlang::is_string(col) || sum(names(df) == col) != 1L) {
      stop("Chain and CDR3 columns in ", label, " must each name one existing column.")
    }
    if (!is.character(df[[col]]) && !is.factor(df[[col]])) {
      stop("Column '", col, "' in ", label, " must be character or factor.")
    }
  }
  if (chain_col == cdr3_col) {
    stop("Chain and CDR3 columns in ", label, " must be different.")
  }
}

guess_vdjdb_col <- function(props, arg) {
  props <- props[is.finite(props) & props > 0]
  if (!length(props)) {
    stop("Could not guess `", arg, "`; specify it explicitly.")
  }
  best <- names(props)[props == max(props)]
  if (length(best) != 1L) {
    stop("Ambiguous column for `", arg, "`: ", paste(best, collapse = ", "),
         ". Specify it explicitly.")
  }
  best
}

prop_TRA_TRB <- function(df, minrow = 100L) {
  df <- utils::head(df, minrow)
  vapply(df, function(col) {
    if (!is.character(col) && !is.factor(col)) return(0)
    mean(toupper(col) %in% c("TRA", "TRB"))
  }, numeric(1))
}

prop_CDR3_start <- function(df, minrow = 100L) {
  CDR3_start <- readRDS(system.file("extdata", "cdr3starts.rds", package = "igsc"))
  df <- utils::head(df, minrow)
  charcols <- vapply(df, function(x) is.character(x) || is.factor(x), logical(1))
  df <- lapply(df[charcols], as.character)
  candidatecols <- vapply(df, function(x) mean(nchar(x), na.rm = TRUE) > 9, logical(1))
  df <- df[which(candidatecols)]
  pattern <- paste0("^(", paste(names(CDR3_start), collapse = "|"), ")")
  vapply(df, function(col) {
    col <- col[!is.na(col)]
    mean(grepl(pattern, col, ignore.case = TRUE))
  }, numeric(1))
}

split_min100 <- function(df, n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n)) {
    stop("`n` must be a positive whole number.")
  }
  total <- nrow(df)
  if (!total) {
    return(list())
  }
  n <- max(1, min(n, floor(total / 100)))
  groups <- ceiling(seq_len(total) * n / total)
  split(df, groups)
}
