make_test_imgt_reference <- function() {
  tibble::tibble(
    seq_nt = c("ATGGCTCTGTGTGCTTCTTCT",
               "CTCCTACGAGCAGTACTTCGGGCCGGGCACCAGGCTCACGGTCACAG",
               "GAGGACCTG"),
    meta = c("V|TRBV7-9*01|Homo sapiens|F|L-PART1+V-EXON|1..21|21 nt|1",
             "J|TRBJ2-7*01|Homo sapiens|F|J-REGION|1..47|47 nt|2",
             "C|TRBC2*01|Homo sapiens|F|EX1+EX2+EX3+EX4|1..8|8 nt|1|+1"),
    allele = c("TRBV7-9*01", "TRBJ2-7*01", "TRBC2*01"),
    gene = c("TRBV7-9", "TRBJ2-7", "TRBC2"),
    functionality = rep("F", 3L),
    seq_aa = c("MALCASS", "SYEQYFGPGTRLTVT", "EDL"),
    cdr3 = c("ASS", NA_character_, NA_character_)
  )
}

legacy_test_imgt_reference <- function(ref) {
  ref <- as.data.frame(ref)
  names(ref) <- c("seq.nt", "meta", "Allele", "Gene",
                  "Functionality", "seq.aa", "CDR3")
  ref
}

test_that("legacy reference columns normalize without changing the input", {
  ref <- make_test_imgt_reference()
  legacy <- legacy_test_imgt_reference(ref)
  expect_equal(
    igsc:::.imgt_reference_columns(legacy, names(ref)),
    as.data.frame(ref)
  )
  expect_true("seq.nt" %in% names(legacy))
  expect_error(
    igsc:::.imgt_reference_columns(ref[, -1L], "seq_nt"),
    "missing required columns: seq_nt"
  )
  ref$seq.nt <- ref$seq_nt
  expect_error(igsc:::.imgt_reference_columns(ref, "seq_nt"),
               "ambiguous column names")
})

test_that("tcr_attach_imgt_alleles accepts current and legacy reference schemas", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("pwalign")
  ref <- make_test_imgt_reference()
  seq <- stats::setNames(paste0(ref$seq_nt[1:2], collapse = ""),
                         "TRBV7-9___TRBJ2-7")
  current <- tcr_attach_imgt_alleles(seq, ref, pick.by = "random")
  legacy <- tcr_attach_imgt_alleles(seq, legacy_test_imgt_reference(ref),
                                pick.by = "random")
  named_vector <- tcr_attach_imgt_alleles(
    seq, stats::setNames(ref$seq_nt, ref$allele), pick.by = "random"
  )
  expect_identical(current, legacy)
  expect_identical(current, named_vector)
  expect_identical(as.character(current$VJ_IMGT), "TRBV7-9*01___TRBJ2-7*01")
})

test_that("tcr_build_protein accepts current and legacy reference schemas", {
  ref <- make_test_imgt_reference()
  build <- function(ref) {
    tcr_build_protein(ref, "TRBV7-9*01", "TRBJ2-7*01", "CASSYEQYF")
  }
  current <- build(ref)
  legacy <- build(legacy_test_imgt_reference(ref))
  expect_identical(current, legacy)
  expect_identical(current$sequence, "MALCASSYEQYFGPGTRLTVTEDL")
})

test_that("tcr_align_imgt_ref handles current tibble and legacy references", {
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("DECIPHER")
  skip_if_not_installed("ggplot2")
  ref <- make_test_imgt_reference()
  cl_long <- data.frame(
    chain = "TRB", cl_name = "example", V_imgt = ref$allele[1],
    J_imgt = ref$allele[2], consensus_seq = paste0(ref$seq_nt, collapse = "")
  )
  # Exercise reference selection and ensure the aligner receives DNA sequences,
  # rather than tibble list-columns; avoid the plotting pipeline in this test.
  local_mocked_bindings(
    pwalign_multi = function(subject, patterns, ...) {
      list(patterns = as.character(patterns),
           subject_limits = c(1L, nchar(as.character(subject))))
    },
    .package = "igsc"
  )
  align <- function(ref, constant = NULL) {
    tcr_align_imgt_ref("TRB", c(cl_name = "example"), cl_long,
                             ref, C_allele = constant)
  }
  current <- align(ref)
  expect_identical(current, align(legacy_test_imgt_reference(ref)))
  expect_identical(current, align(ref, "TRBC2*01"))
  expect_identical(unname(current$VJC.alignments[[1]]$patterns), ref$seq_nt)
})

test_that("matching returns a list when a gene has multiple candidate alleles", {
  matches <- igsc:::.match_imgt_str("TRBV7-9",
                                     c("TRBV7-9*01", "TRBV7-9*02"))
  expect_identical(matches[["TRBV7-9"]], c("TRBV7-9*01", "TRBV7-9*02"))
})
