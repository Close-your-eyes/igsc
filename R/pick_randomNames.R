#' Pick n random names from the randomNames package
#'
#' The randomNames function from randomNames does not necessarily provide unique names (https://github.com/CenterForAssessment/randomNames/issues/55).
#' Hence this function has been written to fix that issue as elegant as possible.
#'
#' @param n Numeric (integer) of how many unique names to return.
#' @param names_to_avoid A vector of names to avoid.
#' @param max_iter Maximum number of while-loop iterations to avoid an infinite loop.
#' @param min_name_nchar Minimum length of name returned by randomNames.
#' @param avoid_chars Optional character vector of literal forbidden characters
#'   or substrings, or `NULL` for no additional restrictions. Retained for
#'   compatibility: if explicitly supplied without `letters_only`,
#'   letters-only filtering is disabled.
#' @param randomNames_args Arguments to `randomNames::randomNames()`.
#' @param number_duplicates Allow duplicate names first, then make them unique
#'   by appending numbers. Requires `letters_only = FALSE`.
#' @param number_duplicates_pad Pad trailing numbers with
#'   `brathering::pad_num_in_str()`.
#' @param letters_only Logical. If `TRUE` (the default), accept only
#'   Unicode letters (including accented letters). Spaces, hyphens,
#'   apostrophes, digits and all other symbols
#'   are not permitted. If `FALSE`, names may contain these characters
#'   unless explicitly prohibited by `avoid_chars`.
#'
#' @details
#' Letters-only filtering applies to each entire sampled name before
#' deduplication, without silently stripping non-letter characters.
#' Full names joined by a non-letter separator (such as a space) require
#' `letters_only = FALSE`. Numbered duplicate names also require
#' `letters_only = FALSE`, because their suffixes contain digits.
#'
#' @return A character vector of `n` unique random names.
#' @export
#'
#' @examples
#' pick_randomNames(n = 10, letters_only = TRUE,
#'                  names_to_avoid = c("Chris", "Diana", "Leonie"),
#'                  randomNames_args = list(which.names = "first"))
#' pick_randomNames(n = 10, letters_only = FALSE,
#'                  randomNames_args = list(which.names = "both",
#'                                          name.order = "first.last",
#'                                          name.sep = " "))
pick_randomNames <- function(n,
                             names_to_avoid = NULL,
                             max_iter = 500,
                             min_name_nchar = 3,
                             avoid_chars = NULL,
                             randomNames_args = list(which.names = "first"),
                             number_duplicates = FALSE,
                             number_duplicates_pad = TRUE,
                             letters_only = TRUE) {

  # Preserve older calls that explicitly supply a character blacklist.
  if (missing(letters_only) && !missing(avoid_chars)) {
    letters_only <- FALSE
  }
  if (!is.logical(letters_only) || length(letters_only) != 1L ||
      is.na(letters_only)) {
    stop("letters_only must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(number_duplicates) || length(number_duplicates) != 1L ||
      is.na(number_duplicates)) {
    stop("number_duplicates must be TRUE or FALSE.", call. = FALSE)
  }
  if (letters_only && number_duplicates) {
    stop("Numbered duplicate names require letters_only = FALSE.",
         call. = FALSE)
  }
  if (!is.null(avoid_chars) && !is.character(avoid_chars)) {
    stop("avoid_chars must be a character vector or NULL.", call. = FALSE)
  }
  avoid_chars <- avoid_chars[!is.na(avoid_chars) & nzchar(avoid_chars)]

  igsc:::.ensure_packages(c("brathering", "randomNames"))

  # Treat legacy exclusions as literal strings, not regular expressions.
  has_forbidden <- function(x) {
    Reduce(`|`, lapply(avoid_chars, function(ch) grepl(ch, x, fixed = TRUE)),
           init = rep(FALSE, length(x)))
  }

  # Full names are impossible under letters-only filtering when the
  # separator itself includes spaces, punctuation or other symbols.
  which_names <- randomNames_args$which.names
  if (is.null(which_names)) which_names <- formals(randomNames::randomNames)$which.names
  if (identical(which_names, "both")) {
    sep <- randomNames_args$name.sep
    if (is.null(sep)) sep <- formals(randomNames::randomNames)$name.sep
    if (letters_only && !grepl("\\A\\p{L}*\\z", sep, perl = TRUE)) {
      stop("name.sep contains non-letter characters; use letters_only = FALSE for full names with separators.",
           call. = FALSE)
    }
    if (any(has_forbidden(sep))) {
      stop("name.sep contains a forbidden avoid_chars value. Change name.sep or avoid_chars.",
           call. = FALSE)
    }
  }

  names_to_avoid <- trimws(names_to_avoid[!is.na(names_to_avoid)])

  filter_names <- function(x) {
    x <- as.character(x)
    x <- x[!is.na(x)]
    if (letters_only) {
      # Absolute start/end anchors reject trailing line breaks as well.
      # Unicode property L allows letters such as accented and non-Latin letters.
      x <- x[grepl("\\A\\p{L}+\\z", x, perl = TRUE)]
    } else {
      x <- trimws(x)
    }
    x <- x[nchar(x) >= min_name_nchar & nzchar(x) & !has_forbidden(x)]
    unique(x[!x %in% names_to_avoid])
  }

  sample_names <- function(size) {
    filter_names(Gmisc::fastDoCall(
      randomNames::randomNames,
      args = c(randomNames_args, list(n = size))
    ))
  }

  if (n == 0L) return(character())
  names <- sample_names(n)
  iters <- 0L
  while (length(names) < n && iters < max_iter) {
    temp <- sample_names(n - length(names))
    if (!number_duplicates) temp <- temp[!temp %in% names]
    names <- c(names, temp)
    iters <- iters + 1L
  }

  if (length(names) < n) {
    stop(paste0("max_iter reached before n unique random names could be picked. ",
                length(names), " unique names were reached. Either increase ",
                "max_iter or reduce stringency of name selection (more genders, ",
                "more ethnicities etc.)."), call. = FALSE)
  }

  names <- names[seq_len(n)]
  if (number_duplicates) {
    names <- make.unique(names, sep = "")
    if (number_duplicates_pad) {
      names <- brathering::pad_num_in_str(names)
    }
  }
  return(names)
}

# pick_random_names <- function(
    #     n,
#     names_to_avoid = NULL,
#     max_iter = 500L,
#     min_name_nchar = 3L,
#     avoid_chars = c(" ", "-", "'", ",", ";"),
#     randomNames_args = list(which.names = "first"),
#     oversample = 1.5,
#     case_sensitive = TRUE,
#     number_duplicates = FALSE
# ) {
#   stopifnot(
#     length(n) == 1L,
#     is.numeric(n),
#     is.finite(n),
#     n >= 0,
#     n == as.integer(n),
#     length(max_iter) == 1L,
#     is.numeric(max_iter),
#     is.finite(max_iter),
#     max_iter >= 1,
#     length(min_name_nchar) == 1L,
#     is.numeric(min_name_nchar),
#     is.finite(min_name_nchar),
#     min_name_nchar >= 0,
#     length(oversample) == 1L,
#     is.numeric(oversample),
#     is.finite(oversample),
#     oversample >= 1,
#     length(case_sensitive) == 1L,
#     is.logical(case_sensitive),
#     !is.na(case_sensitive),
#     length(number_duplicates) == 1L,
#     is.logical(number_duplicates),
#     !is.na(number_duplicates)
#   )
#
#   n <- as.integer(n)
#   max_iter <- as.integer(max_iter)
#   min_name_nchar <- as.integer(min_name_nchar)
#
#   if (n == 0L) {
#     return(character())
#   }
#
#   if ("n" %in% names(randomNames_args)) {
#     stop("Do not supply `n` in `randomNames_args`.")
#   }
#
#   compare_names <- function(x) {
#     if (case_sensitive) x else tolower(x)
#   }
#
#   normalize <- function(x) {
#     if (is.null(x)) {
#       return(character())
#     }
#
#     x <- trimws(as.character(x))
#     x <- x[!is.na(x) & nzchar(x)]
#     compare_names(x)
#   }
#
#   avoided <- unique(normalize(names_to_avoid))
#   browser()
#   # Check whether the separator used for full names is forbidden.
#   if (
#     identical(randomNames_args$which.names, "both") &&
#     length(avoid_chars) > 0L
#   ) {
#     sep <- randomNames_args$name.sep
#
#     if (is.null(sep)) {
#       sep <- eval(formals(randomNames::randomNames)$name.sep)
#     }
#
#     checked_chars <- avoid_chars[
#       !is.na(avoid_chars) & nzchar(avoid_chars)
#     ]
#
#     collisions <- checked_chars[
#       vapply(
#         checked_chars,
#         function(ch) grepl(ch, sep, fixed = TRUE),
#         logical(1)
#       )
#     ]
#
#     if (length(collisions) > 0L) {
#       stop(
#         "`name.sep` contains forbidden character(s): ",
#         paste(shQuote(unique(collisions)), collapse = ", "),
#         ". Change `name.sep` or remove the character(s) from ",
#         "`avoid_chars`."
#       )
#     }
#   }
#
#   filter_candidates <- function(x) {
#     x <- trimws(as.character(x))
#
#     valid <- !is.na(x) &
#       nzchar(x) &
#       nchar(x, type = "chars") >= min_name_nchar
#
#     checked_chars <- avoid_chars[
#       !is.na(avoid_chars) & nzchar(avoid_chars)
#     ]
#
#     if (length(checked_chars) > 0L) {
#       contains_forbidden <- Reduce(
#         `|`,
#         lapply(
#           checked_chars,
#           function(ch) grepl(ch, x, fixed = TRUE)
#         ),
#         init = rep(FALSE, length(x))
#       )
#
#       valid <- valid & !contains_forbidden
#     }
#
#     x[valid]
#   }
#
#   # Add trailing numbers only after sampling is complete.
#   #
#   # Existing sampled names are reserved so, for example:
#   # c("James", "James", "James2") becomes
#   # c("James", "James3", "James2"), not
#   # c("James", "James2", "James2").
#   make_unique_numbered <- function(x, unavailable = character()) {
#     original_keys <- compare_names(x)
#     reserved <- unique(c(original_keys, unavailable))
#     used <- character()
#     result <- character(length(x))
#
#     for (i in seq_along(x)) {
#       base <- x[[i]]
#       base_key <- original_keys[[i]]
#
#       if (!(base_key %in% used)) {
#         candidate <- base
#         candidate_key <- base_key
#       } else {
#         suffix <- 2L
#
#         repeat {
#           candidate <- paste0(base, suffix)
#           candidate_key <- compare_names(candidate)
#
#           if (
#             !(candidate_key %in% reserved) &&
#             !(candidate_key %in% used)
#           ) {
#             break
#           }
#
#           suffix <- suffix + 1L
#         }
#       }
#
#       result[[i]] <- candidate
#       used <- c(used, candidate_key)
#     }
#
#     result
#   }
#
#   # Sample valid names until n is reached. Duplicates are retained.
#   sampled <- character()
#
#   for (iteration in seq_len(max_iter)) {
#     needed <- n - length(sampled)
#
#     if (needed <= 0L) {
#       break
#     }
#
#     batch_size <- max(
#       needed,
#       as.integer(ceiling(needed * oversample))
#     )
#
#     candidates <- do.call(
#       randomNames::randomNames,
#       c(randomNames_args, list(n = batch_size))
#     )
#
#     candidates <- filter_candidates(candidates)
#
#     # Exclude prohibited names, but retain duplicates in the sample.
#     candidate_keys <- compare_names(candidates)
#     candidates <- candidates[!(candidate_keys %in% avoided)]
#
#     if (length(candidates) > 0L) {
#       sampled <- c(sampled, candidates)
#     }
#   }
#
#   if (length(sampled) < n) {
#     stop(
#       sprintf(
#         paste0(
#           "Could only sample %d of %d valid names after %d iterations. ",
#           "Increase `max_iter` or relax the name-selection constraints."
#         ),
#         length(sampled),
#         n,
#         max_iter
#       )
#     )
#   }
#
#   # Remove any excess names introduced by oversampling.
#   sampled <- sampled[seq_len(n)]
#
#   # Apply uniqueness only after all n names have been sampled.
#   if (number_duplicates) {
#     sampled <- make_unique_numbered(
#       sampled,
#       unavailable = avoided
#     )
#   }
#
#   sampled
# }
