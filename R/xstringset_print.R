#' Print XStringSet to console
#'
#' XStringSet may contain multiple sequence alignment from DECIPHER::AlignSeqs
#'
#' @param set XStringSet
#' @param ref name of reference sequence
#' @param linewidth print width
#' @param print_pos print position above
#' @param print_pos_end print position of each sequence at lineend (gaps excluded);
#' requires keep_match_gaps incompare_seq_df_wide
#' @param pos_by_ref above positions in reference to ref (considering its gaps),
#' or just total position
#' @param col_out colored output?
#' @param call_compare_seq_df_wide call igsc::compare_seq_df_wide to optionally
#' replace matches and/or mismatches
#' @param compare_seq_df_wide_args arguments to compare_seq_df_wide
#'
#' @returns xstringset
#' @export
#'
#' @importFrom zeallot %<-%
#'
#' @examples
#' granzymes <- c("GZMA","GZMB","GZMH","GZMK","GZMM")
#' out <- get_sequences_from_biomart(granzymes)
#' msaln <- DECIPHER::AlignSeqs(Biostrings::DNAStringSet(setNames(out$coding,
#'                                                                out$hgnc_symbol)))
#' # print as is
#' xstringset_print(msaln)
#' # print with call_compare_seq_df_wide anf GZMB as reference
#' xstringset_print(msaln, call_compare_seq_df_wide = T,
#'                  ref = "GZMB", print_pos_end = T)
#' # run compare_seq_df_wide  yourself
#' df <- igsc:::xstringset_to_df(msaln, format = "wide")
#' msalndf <- compare_seq_df_wide(df, ref = "GZMB",
#'                                change_nonref = T)
#' msalnx <- df_to_xstringset(msalndf)
#' # print
#' xstringset_print(msalnx)
xstringset_print <- function(set,
                             ref = NULL,
                             linewidth = 100,
                             print_pos = T,
                             print_pos_end = F,
                             pos_by_ref = T,
                             col_out = T,
                             call_compare_seq_df_wide = F,
                             compare_seq_df_wide_args = list(change_nonref = T,
                                                             change_ref = F,
                                                             keep_match_gaps = T)) {

  igsc:::.ensure_package("Biostrings")

  if (call_compare_seq_df_wide) {
    df <- xstringset_to_df(set, format = "wide")
    if ("ref" %in% names(compare_seq_df_wide_args)) {
      ref <- compare_seq_df_wide_args[["ref"]]
      compare_seq_df_wide_args[["ref"]] <- NULL
    }
    type <- igsc:::guess_type2(df[,1,drop=T]) # known from igsc:::xstringset_to_df
    df <- Gmisc::fastDoCall(compare_seq_df_wide,
                            args = c(list(df = df, ref = ref), compare_seq_df_wide_args))

    set <- df_to_xstringset(df, type = type, format = "wide")
    ref <- attr(df, "ref")
  }

  set <- as.character(set)
  if (is.null(names(set))) {
    names(set) <- paste0("seq", stringr::str_pad(seq_along(set), width = 2, pad = "0"))
    ref <- NULL
  }
  if (!is.null(ref) && !ref %in% names(set)) {
    message("ref mot found in names of set.")
    ref <- NULL
  }

  ## order set: ref first
  if (!is.null(ref)) {
    set <- set[c(ref, setdiff(names(set), ref))]
  }

  seq_compared <- ifelse(any(grepl("\\.", set)), T, F)

  # in compare_seq_df_wide gaps may be converted to "." if they match the ref
  # in this case they cannot be counted by get_symbols and the sym_line is wrong
  # if such sequence becomes the ref here.
  # that actually requires to call compare_seq_df_wide appropriately
  message_printed <- F
  if (!is.null(ref) && pos_by_ref) {
    # when there is ref && pos_by_ref: make sym_line according to it
    if (seq_compared && !call_compare_seq_df_wide) {
      message_printed <- T
      message("'.' found in reference seq. when compare_seq_df_wide was called, keep_match_gaps = T may be required to allow counting of gaps in reference herein.")
    }
    sym_line <- paste(igsc:::get_symbols(s = strsplit(set[[ref]], "")[[1]], start.pos = 1), collapse = "")
  } else {
    # just a dummy seq w/o gaps
    sym_line <- paste(igsc:::get_symbols(s = rep("A", nchar(set[1])), start.pos = 1), collapse = "")
  }

  # make seq names equal in length
  names(set) <- igsc:::pad_strings(names(set))
  linewidth <- min(c(linewidth, nchar(set[1])))

  # save names which are lost below
  pa_names <- names(set)

  # vectorized string split for every row
  starts <- seq(1, nchar(set[1]), by = linewidth)
  sym_line <- stringr::str_sub_all(sym_line, starts, starts+linewidth-1)[[1]]
  set <- stringr::str_sub_all(set, starts, starts+linewidth-1)

  # end pos after every line, only needed when print_pos_end
  res <- 0
  res <- purrr::map(set, ~res + cumsum(linewidth - stringr::str_count(.x, "-")))

  # add name spacing to symline
  sym_line2 <- purrr::map_chr(sym_line, ~paste0(paste(rep(" ", nchar(pa_names[1])), collapse = ""), .x))


  if (col_out) {
    type <- igsc:::guess_type(unname(unlist(purrr::map(set, strsplit, split = ""))))
    set <- purrr::map(set, ~purrr::map_chr(.x, igsc:::col_letters, type = type, mc.cores = 1))
  }
  # add name before seq lines
  set <- purrr::map2(set, pa_names, ~paste0(.y, .x, "  "))

  # add position at end
  if (print_pos_end) {
    if (seq_compared && !call_compare_seq_df_wide && !message_printed) {
      message("'.' found in reference seq. when compare_seq_df_wide was called, keep_match_gaps = T may be required to allow counting of gaps in reference herein.")
    }
    set <- purrr::map2(set, res, ~paste0(.x, .y))
  }

  pos <- 0
  for (i in seq_along(sym_line)) {
    # did not know how to vectorize, so: loop
    c(sym_line[i], pos) %<-% igsc:::.get_pos_line(name = pa_names[1], chunk = sym_line[i], pos = pos)
  }

  for (i in seq_along(sym_line)) {
    if (print_pos) {
      cat(sym_line[i], "\n")
      cat(sym_line2[i], "\n")
    }
    for (j in seq_along(set)) {
      cat(set[[j]][i], "\n")
    }
    cat(paste(" "), "\n")
  }
  cat(paste(" "), "\n")
  cat(paste(" "), "\n")
  cat(paste(" "), "\n")

  message("use xstringset_save_html or xstringset_save_ansi to save results to file.")

  invisible(set)
}




#' Save XStringSet alignment as an HTML file
#'
#' Captures the output of \code{\link{xstringset_print}} and saves it
#' as a self-contained HTML file, preserving colors, spacing,
#' sequence alignment and position indicators.
#'
#' @param ... Arguments passed to \code{\link{xstringset_print}}.
#' @param file Character string specifying the output file path.
#'   If the file name does not end in `.html`, the suffix is appended.
#'
#' @returns Path to the saved HTML file, invisibly.
#' @seealso \code{\link{xstringset_print}}
#' @export
#'
#' @examples
#' \dontrun{
#' xstringset_save_html(msaln, ref = "GZMB",
#'                 print_pos_end = TRUE, file = "alignment")
#' }
xstringset_save_html <- function(..., file) {

  igsc:::.ensure_packages(c("fansi", "withr"))

  if (!grepl("\\.html$", file, ignore.case = TRUE)) {
    file <- paste0(file, ".html")
  }

  out <- withr::with_options(
    list(
      crayon.enabled = TRUE,
      crayon.colors = 256,
      cli.num_colors = 256
    ),
    capture.output(xstringset_print(...))
  )

  out <- fansi::sgr_to_html(fansi::html_esc(out))

  writeLines(
    c(
      "<!DOCTYPE html>",
      "<html>",
      "<head>",
      '<meta charset="UTF-8">',
      "<style>",
      "pre {",
      "  font-family: Menlo, Consolas, monospace;",
      "  font-size: 13px;",
      "  white-space: pre;",
      "  font-variant-ligatures: none;",
      "}",
      "</style>",
      "</head>",
      "<body>",
      paste0("<pre>", paste(out, collapse = "\n"), "</pre>"),
      "</body>",
      "</html>"
    ),
    con = file
  )

  invisible(file)
}


#' Save XStringSet alignment as an ANSI text file
#'
#' Captures the output of \code{\link{xstringset_print}} and saves it
#' as a text file containing ANSI escape codes, preserving colors,
#' spacing, sequence alignment and position indicators.
#'
#' The file can be displayed in an ANSI-compatible terminal using
#' the shell command \code{cat}.
#'
#' @param ... Arguments passed to \code{\link{xstringset_print}}.
#' @param file Character string specifying the output file path.
#'   If the file name does not end in `.ansi`, the suffix is appended.
#'
#' @returns Path to the saved ANSI file, invisibly.
#' @seealso \code{\link{xstringset_print}}, \code{\link{xstringset_save_html}}
#' @export
#'
#' @examples
#' \dontrun{
#' xstringset_save_html_ansi(msaln, ref = "GZMB",
#'                      print_pos_end = TRUE, file = "alignment.ansi")
#' # in terminal use cat alignment.ansi to show results
#' }
xstringset_save_html_ansi <- function(..., file) {

  igsc:::.ensure_package(c("withr"))

  if (!grepl("\\.ansi$", file, ignore.case = TRUE)) {
    file <- paste0(file, ".ansi")
  }

  out <- withr::with_options(
    list(
      crayon.enabled = TRUE,
      crayon.colors = 256,
      cli.num_colors = 256
    ),
    capture.output(xstringset_print(...))
  )

  writeLines(out, con = file)

  invisible(file)
}
