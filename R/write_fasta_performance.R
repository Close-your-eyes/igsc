#' Write sequences to a FASTA file
#'
#' Write character sequences as FASTA records, with one header per sequence and
#' sequence text wrapped to a configurable line width. A buffered C++ writer
#' streams records without materializing the wrapped lines in memory.
#'
#' Names of `seqs` become FASTA headers. If `seqs` is unnamed, headers are
#' generated as `seq_1`, `seq_2`, and so on, and a message is emitted. Empty
#' sequences produce a header without sequence lines. Missing values and
#' embedded line breaks in headers or sequences are not permitted.
#'
#' The output is first written to a temporary file in the destination
#' directory and then renamed to the requested path. Existing destination
#' files may be replaced. The parent directory must already exist.
#'
#' When `gzip = TRUE`, the file is compressed directly as it is written, with
#' a `.gz` suffix added if necessary. A `.gz` extension also enables compression
#' when `gzip = FALSE`; `.bz2` and `.xz` also select the corresponding
#' compression format. No external compressor is required. Existing
#' uncompressed files are not removed when writing a gzip file.
#'
#' @param seqs Character vector or list of scalar character sequences.
#'   Names, when present, are used as FASTA headers.
#' @param file Output-file path. Extensions such as `.fa` or `.fasta` are
#'   recommended but not required.
#' @param linewidth Positive integer giving the maximum number of sequence
#'   characters per output line. Header lines are not wrapped.
#' @param mc.cores Retained for backward compatibility; no longer used.
#' @param gzip Logical; write gzip-compressed output directly.
#' @param verbose Logical; report the actual output path after writing.
#'
#' @return `NULL`, invisibly. This function is called for its file-writing side
#'   effect.
#' @export
#'
#' @examples
#' sequences <- c(
#'   alpha = "AACCGGTTAACCGGTT",
#'   beta = "TTTTCCCCAAAAGGGG"
#' )
#' fasta_file <- tempfile(fileext = ".fa")
#'
#' write_fasta(
#'   seqs = sequences,
#'   file = fasta_file,
#'   linewidth = 8,
#'   verbose = FALSE
#' )
#' readLines(fasta_file)
#'
#' unlink(fasta_file)
write_fasta_rcpp <- function(seqs,
                             file,
                             linewidth = 60,
                             mc.cores = 1L,
                             gzip = FALSE,
                             verbose = TRUE) {

  if (missing(file) || !is.character(file) || length(file) != 1L ||
      is.na(file) || !nzchar(file)) {
    stop("Provide a single non-empty output file path.", call. = FALSE)
  }
  if (!is.numeric(linewidth) || length(linewidth) != 1L ||
      !is.finite(linewidth) || linewidth < 1 ||
      linewidth > .Machine$integer.max || linewidth != floor(linewidth)) {
    stop("linewidth must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(gzip) || length(gzip) != 1L || is.na(gzip) ||
      !is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("gzip and verbose must each be TRUE or FALSE.", call. = FALSE)
  }

  headers <- names(seqs)
  if (is.list(seqs)) {
    seqs <- vapply(seqs, function(x) {
      if (!is.character(x) || length(x) != 1L) {
        stop("Each list entry must contain one character sequence.", call. = FALSE)
      }
      x
    }, character(1), USE.NAMES = FALSE)
  }
  if (!is.character(seqs) || !is.null(dim(seqs))) {
    stop("seqs must be a character vector or a list of character sequences.", call. = FALSE)
  }

  if (is.null(headers)) {
    message("seqs have no names. Will name as 'seq_i' in order provided.")
    headers <- if (length(seqs)) paste0("seq_", seq_along(seqs)) else character()
  }

  file <- path.expand(file)
  if (gzip && !grepl("\\.gz$", file, ignore.case = TRUE)) {
    file <- paste0(file, ".gz")
  }
  extension <- tolower(tools::file_ext(file))
  if (grepl("\\.(zip|tar|tgz|tar\\.(gz|bz2|xz))$", file, ignore.case = TRUE)) {
    stop("FASTA archive containers are not supported.", call. = FALSE)
  }

  if (!dir.exists(dirname(file)) || dir.exists(file)) {
    stop("The output must name a file in an existing directory.", call. = FALSE)
  }
  tmp <- tempfile(".igsc-fasta-", tmpdir = dirname(file))
  con <- NULL
  on.exit({
    if (!is.null(con)) try(close(con), silent = TRUE)
    unlink(tmp)
  }, add = TRUE)

  con <- switch(extension,
                gz = gzfile(tmp, "wb"),
                bz2 = bzfile(tmp, "wb"),
                xz = xzfile(tmp, "wb"),
                base::file(tmp, "wb"))
  # A connection can signal a short write with a warning. Do not publish a
  # partial file in that case, or when finalizing compression fails.
  withCallingHandlers({
    write_fasta_cpp(seqs, headers, con, as.integer(linewidth))
    close(con)
    con <- NULL
  }, warning = function(w) stop(conditionMessage(w), call. = FALSE))

  if (!file.rename(tmp, file)) {
    stop("Could not move the completed FASTA file to: ", file, call. = FALSE)
  }

  if (verbose) message(file)
  invisible(NULL)
}
