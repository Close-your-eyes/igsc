test_that("compact IMGT coordinates preserve the start and end positions", {
  for (dep in c("Biostrings", "pwalign", "openxlsx", "janitor", "brathering")) {
    skip_if_not_installed(dep)
  }

  for (organism in c("human", "mouse")) {
    full <- suppressWarnings(tcr_prep_imgt_segments(organism))
    compact <- suppressWarnings(tcr_prep_imgt_segments(organism, collapse_positions = TRUE))

    regions <- c("leader", "fr1", "cdr1", "fr2", "cdr2", "fr3")
    old_cols <- character()
    new_cols <- character()

    for (region in regions) {
      for (unit in c("aa", "nt")) {
        start <- paste(region, "start", unit, sep = "_")
        end <- paste(region, "end", unit, sep = "_")
        pos <- paste(region, "pos", unit, sep = "_")
        expected <- ifelse(is.na(full[[start]]) | is.na(full[[end]]),
                           NA_character_, paste(full[[start]], full[[end]], sep = "_"))
        expect_identical(compact[[pos]], expected)
        old_cols <- c(old_cols, start, end)
        new_cols <- c(new_cols, pos)
      }
    }

    expect_false(any(old_cols %in% names(compact)))
    expect_identical(full[, setdiff(names(full), old_cols)],
                     compact[, setdiff(names(compact), new_cols)])
  }
})
