test_that("long comparison leaves the input and original sequence column intact", {
  df <- data.frame(
    position = rep(1:2, 2),
    seq.name = rep(c("ref", "query"), each = 2),
    seq = c("A", "C", "A", "T")
  )
  original <- unserialize(serialize(df, NULL))

  result <- compare_seq_df_long(df, ref = "ref", change_nonref = TRUE)
  expect_identical(df, original)
  expect_identical(result$seq, c("A", "C", ".", "T"))
  expect_identical(result$seq_original, original$seq)

  result <- compare_seq_df_long(df, ref = "ref", change_nonref = TRUE,
                                seq_original = NULL)
  expect_false("seq_original" %in% names(result))
  expect_identical(df, original)

  # The native routine must also be safe when called directly.
  result <- igsc:::compare_nonref_cpp(df, ref = "ref")
  expect_identical(df, original)
  expect_identical(result$seq, c("A", "C", ".", "T"))
})

test_that("change_ref and change_nonref work independently", {
  df <- data.frame(position = rep(1:2, 2),
                   seq.name = rep(c("ref", "query"), each = 2),
                   seq = c("A", "C", "A", "T"))
  df$seq.name <- factor(df$seq.name)

  expect_no_warning(result <- compare_seq_df_long(df, ref = "ref"))
  expect_identical(result$seq, df$seq)
  expect_identical(result$seq_original, df$seq)

  result <- compare_seq_df_long(df, ref = "ref", change_ref = TRUE)
  expect_identical(result$seq, c(".", "C", "A", "T"))
  expect_identical(result$seq_original, c("A", "C", "A", "T"))

  result <- compare_seq_df_long(df, ref = "ref", change_ref = TRUE,
                                change_nonref = TRUE,
                                ref_mismatch_as = "mismatch_symbol",
                                nonref_mismatch_as = "mismatch_symbol")
  expect_identical(result$seq, c(".", "x", ".", "x"))
  expect_identical(result$seq_original, c("A", "C", "A", "T"))
  expect_identical(df$seq, c("A", "C", "A", "T"))
  expect_identical(result$seq.name, df$seq.name)
  expect_identical(attr(result, "ref"), "ref")
})

test_that("comparison handles gaps, insertions and missing coverage", {
  df <- data.frame(
    coordinate = rep(1:6, 3),
    id = rep(c("ref", "query1", "query2"), each = 6),
    base = c("A", "-", "-", "C", "G", NA,
             "A", "-", "T", "-", NA, "A",
             "C", NA, NA, "C", NA, NA)
  )
  result <- compare_seq_df_long(
    df, ref = "ref", pos_col = "coordinate", seq_col = "base",
    name_col = "id", seq_original = "old_base",
    change_ref = TRUE, change_nonref = TRUE,
    ref_mismatch_as = "mismatch_symbol",
    nonref_mismatch_as = "mismatch_symbol",
    insertion_as = "+", keep_gaps = TRUE
  )

  expect_identical(result$base,
                   c("x", "-", "-", "+", "G", NA,
                     ".", "-", "+", "-", NA, "A",
                     "x", NA, NA, ".", NA, NA))
  expect_identical(result$old_base, df$base)

  result <- compare_seq_df_long(
    df, ref = "ref", pos_col = "coordinate", seq_col = "base",
    name_col = "id", change_ref = TRUE, change_nonref = TRUE,
    keep_gaps = FALSE
  )
  expect_identical(result$base[2], ".")
  expect_identical(result$base[8], ".")
  expect_identical(result$base[5], "G")
  expect_identical(result$base[6], NA_character_)
})

test_that("long comparison handles duplicate keys explicitly", {
  df <- data.frame(position = c(1L, 1L), seq.name = c("ref", "query"),
                   seq = c("A", "A"))
  duplicate <- rbind(df, df[1, ])
  expect_message(
    result <- compare_seq_df_long(duplicate, ref = "ref", change_nonref = TRUE),
    "Removed duplicate rows"
  )
  expect_identical(result$seq, c("A", "."))

  duplicate$seq[3] <- "C"
  expect_error(compare_seq_df_long(duplicate, ref = "ref", change_nonref = TRUE),
               "same sequence name and position")
})
