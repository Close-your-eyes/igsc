test_that("tandem repeat scans include the final complete motif in each frame", {
  skip_if_not_installed("IRanges")
  skip_if_not_installed("S4Vectors")

  result <- find_tandem_repeat("CAGCAGCAGCAG")
  expect_identical(result$seq_tandem_repeat, "CAG")
  expect_identical(result$repeats, 4L)
  expect_identical(result$start, 1L)
  expect_identical(result$end, 12L)

  shifted <- find_tandem_repeat("TCAGCAGCAG", k = c(3, 3))
  expect_identical(shifted$repeats, 3L)
  expect_identical(shifted$start, 2L)
  expect_identical(shifted$end, 10L)
})

test_that("tandem repeat scans return NULL when no runs qualify", {
  expect_null(find_tandem_repeat("CAG"))
  expect_null(find_tandem_repeat("CA", k = 3))
  expect_null(find_tandem_repeat("CAGTTC", k = 3, min_repeats = 2))
  expect_null(find_tandem_repeat("CAGCAGCAGTT", k = 3, min_repeats = 4))
  expect_null(find_tandem_repeat(" \t\n\u00a0"))
  expect_null(find_tandem_repeat(" nNN \t", k = 1))
})

test_that("tandem repeat coordinates refer to the sequence with whitespace removed", {
  skip_if_not_installed("IRanges")
  skip_if_not_installed("S4Vectors")

  result <- find_tandem_repeat(" \ttcag\ncag\u00a0CAG ", k = 3)
  expect_identical(result, find_tandem_repeat("TCAGCAGCAG", k = 3))
  expect_identical(result$start, 2L)
  expect_identical(result$end, 10L)
})

test_that("all-N motifs are ignored before ranking runs", {
  skip_if_not_installed("IRanges")
  skip_if_not_installed("S4Vectors")

  sequence <- paste0(strrep("N", 12), "ACNACNACG", strrep("N", 15), "GNNN")
  result <- find_tandem_repeat(sequence, k = 3)
  expect_identical(result$seq_tandem_repeat, "NAC")
  expect_identical(result$repeats, 3L)
  expect_identical(result$start, 12L)
  expect_identical(result$end, 20L)
})

test_that("overlap group IDs are unique across motif lengths", {
  skip_if_not_installed("IRanges")
  skip_if_not_installed("S4Vectors")

  sequence <- "ACACACTTCAGCAGCAGCTTCAGCAGCAGC"
  result <- find_tandem_repeat(sequence, k = c(2, 3))
  expect_identical(result$seq_tandem_len, c(3, 3, 3, 3, 2))
  expect_identical(result$range_group_per_seq_tandem_len, c(1L, 2L, 1L, 2L, 1L))
  expect_identical(result$range_group_unique, c(1L, 2L, 1L, 2L, 3L))
})

test_that("maximum repeat counts can be selected within overlap groups", {
  skip_if_not_installed("IRanges")
  skip_if_not_installed("S4Vectors")

  sequence <- "AAAAAAAAAATCCCCCC"
  global <- find_tandem_repeat(sequence, k = 3, min_repeats = 2)
  expect_identical(global$start, c(1L, 2L))
  expect_identical(global$repeats, c(3L, 3L))

  local <- find_tandem_repeat(sequence, k = 3, min_repeats = 2,
                              max_per_motif_length = FALSE)
  expect_identical(local$start, c(1L, 12L, 2L))
  expect_identical(local$repeats, c(3L, 2L, 3L))
  expect_identical(local$range_group_unique, c(1L, 2L, 1L))
  expect_identical(local$seq_nth_occurrence, c(1L, 1L, 2L))
})
