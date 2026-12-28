# Normalize old IMGT reference column names at the input boundary.
# Keep the current snake_case schema internally without modifying the caller's data.
.imgt_reference_columns <- function(ref, required) {
  if (!is.data.frame(ref)) {
    stop("IMGT reference must be a data frame.", call. = FALSE)
  }

  cols <- tolower(gsub(".", "_", names(ref), fixed = TRUE))
  cols[cols == "accnum"] <- "accession"
  if (anyDuplicated(cols)) {
    stop("IMGT reference has ambiguous column names after normalization: ",
         paste(unique(cols[duplicated(cols)]), collapse = ", "), call. = FALSE)
  }
  names(ref) <- cols

  missing <- setdiff(required, names(ref))
  if (length(missing)) {
    stop("IMGT reference is missing required columns: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  ref
}
