.vdjdb_dependencies <- function(scoring = FALSE, matrix_output = FALSE) {
  testthat::skip_if_not_installed("stringdist")
  if (scoring) testthat::skip_if_not_installed("pwalign")
  if (matrix_output) testthat::skip_if_not_installed("brathering")
}

.vdjdb_fixture <- function() {
  seq <- "CASSLGQETQYF"
  list(
    tcrs = data.frame(chain = c("TRA", "TRB"), CDR3 = rep(seq, 2)),
    vdjdb = data.frame(Gene = c("TRA", "TRB"), cdr3 = rep(seq, 2))
  )
}

test_that("matching returns a stable schema for same and cross-chain hits", {
  .vdjdb_dependencies(scoring = TRUE)
  f <- .vdjdb_fixture()
  a <- vdjdb_hits(f$tcrs, f$vdjdb, max_lvdist = 0)
  b <- vdjdb_hits(f$tcrs, f$vdjdb, max_lvdist = 0, BLOSUM62_similarity = TRUE)
  expect_identical(names(a), c("cdr3_vdjdb", "cdr3_tcr", "lv", "chain_tcr", "chain_vdjdb"))
  expect_identical(b[names(a)], a)
  expect_identical(b$BLOSUM62_rel, c(1, 1))
  expect_equal(nrow(a), 2)
  expect_identical(a$chain_tcr, a$chain_vdjdb)
  expect_type(a$cdr3_tcr, "character")

  cross <- vdjdb_hits(f$tcrs, f$vdjdb, TRAxTRB = TRUE, max_lvdist = 0)
  expect_true(all(cross$chain_tcr != cross$chain_vdjdb))
  both <- vdjdb_hits(f$tcrs, f$vdjdb, TRAxTRB = c(FALSE, TRUE, FALSE),
                     max_lvdist = 0, BLOSUM62_similarity = TRUE)
  expect_equal(nrow(both), 4)
  expect_equal(nrow(unique(both)), 4)
})

test_that("input column collisions and grouped inputs cannot create duplicate hits", {
  .vdjdb_dependencies()
  f <- .vdjdb_fixture()
  r <- setNames(f$vdjdb, c("CDR3", "cdr3"))
  grouped <- dplyr::group_by(rbind(
    transform(f$tcrs, group = 1L), transform(f$tcrs, group = 2L)
  ), group)
  a <- vdjdb_hits(grouped, r, vdj_tr_col = "CDR3", vdj_cdr3_col = "cdr3",
                  tcr_tr_col = "chain", tcr_cdr3_col = "CDR3")
  b <- vdjdb_hits(f$tcrs, f$vdjdb)
  expect_identical(a, b)
  expect_true(all(a$cdr3_tcr == f$tcrs$CDR3[1L]))
  same_names <- setNames(f$vdjdb, c("chain", "CDR3"))
  expect_identical(vdjdb_hits(f$tcrs, same_names), b)
})

test_that("no hits, empty inputs and missing CDR3s have a typed empty schema", {
  .vdjdb_dependencies(scoring = TRUE)
  f <- .vdjdb_fixture()
  full <- vdjdb_hits(f$tcrs, f$vdjdb, BLOSUM62_similarity = TRUE,
                    pairwiseAlignment_args = list(substitutionMatrix = "PAM30"))
  empty <- full[0, ]
  expect_identical(vdjdb_hits(f$tcrs[0, ], f$vdjdb,
                             BLOSUM62_similarity = TRUE,
                             pairwiseAlignment_args = list(substitutionMatrix = "PAM30")),
                   empty)
  expect_identical(vdjdb_hits(f$tcrs, f$vdjdb[0, ],
                             BLOSUM62_similarity = TRUE,
                             pairwiseAlignment_args = list(substitutionMatrix = "PAM30")),
                   empty)
  no_match <- transform(f$vdjdb, cdr3 = "CAAAAAAAAAAF")
  expect_identical(suppressMessages(vdjdb_hits(f$tcrs, no_match, max_lvdist = 0,
    BLOSUM62_similarity = TRUE, pairwiseAlignment_args = list(substitutionMatrix = "PAM30"))),
    empty)
  missing_seqs <- transform(f$tcrs, CDR3 = c(NA_character_, ""))
  expect_identical(vdjdb_hits(missing_seqs, f$vdjdb, tcr_cdr3_col = "CDR3",
    BLOSUM62_similarity = TRUE, pairwiseAlignment_args = list(substitutionMatrix = "PAM30")),
    empty)
  single <- vdjdb_hits(f$tcrs[1, ], f$vdjdb[1, ], max_lvdist = 0)
  expect_equal(nrow(single), 1)
  expect_equal(nrow(suppressMessages(vdjdb_hits(f$tcrs[1, ], f$vdjdb[2, ],
                                               max_lvdist = 0))), 0)
})

test_that("column guessing works with mixed types, factors and missing values", {
  .vdjdb_dependencies()
  f <- .vdjdb_fixture()
  q <- data.frame(id = seq_len(2), chain = factor(f$tcrs$chain),
                  seq = factor(f$tcrs$CDR3))
  expect_identical(vdjdb_hits(q, f$vdjdb), vdjdb_hits(f$tcrs, f$vdjdb))
  expect_error(vdjdb_hits(transform(q, seq2 = seq), f$vdjdb), "Ambiguous column")
  expect_error(vdjdb_hits(transform(q, seq = "ZZZZZZZZZZZZ"), f$vdjdb), "Could not guess")
  expect_error(vdjdb_hits(transform(q, chain = "IGH"), f$vdjdb), "Could not guess")
  q$seq[2] <- NA
  expect_equal(nrow(vdjdb_hits(q, f$vdjdb)), 1)
})

test_that("invalid search parameters fail clearly", {
  f <- .vdjdb_fixture()
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, TRAxTRB = logical()), "TRAxTRB")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, TRAxTRB = NA), "TRAxTRB")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, max_lvdist = -1), "max_lvdist")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, BLOSUM62_similarity = NA), "BLOSUM62_similarity")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, mc.cores = 0), "positive whole number")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, mc.cores = 2), "lapply")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, tcr_cdr3_col = "missing"), "existing column")
  expect_error(vdjdb_hits(f$tcrs, f$vdjdb, tcr_cdr3_col = "chain"), "must be different")
})

test_that("parallel and serial calls agree over multiple chunks", {
  .vdjdb_dependencies(scoring = TRUE)
  skip_on_os("windows")
  suffixes <- apply(expand.grid(rep(list(c("A", "C", "D", "E")), 4)), 1, paste0, collapse = "")
  q <- data.frame(chain = "TRB", CDR3 = paste0("CASS", suffixes, "QYF"))
  r <- data.frame(Gene = "TRB", cdr3 = q$CDR3[c(1, 100, 256)])
  a <- vdjdb_hits(q, r, max_lvdist = 1, BLOSUM62_similarity = TRUE)
  b <- vdjdb_hits(q, r, max_lvdist = 1, BLOSUM62_similarity = TRUE,
                  lapply_fun = parallel::mclapply, mc.cores = 2)
  sort_hits <- function(x) dplyr::arrange(x, cdr3_vdjdb, cdr3_tcr, chain_tcr, chain_vdjdb)
  expect_equal(sort_hits(a), sort_hits(b))
  expect_true(nrow(a) > 0)
})

test_that("matrix index extraction agrees with exhaustive Levenshtein matching", {
  .vdjdb_dependencies()
  q <- data.frame(chain = c("TRA", "TRB", "TRB"), CDR3 =
                    c("CASSLGQETQYF", "CASSLGQDTQYF", "CASRLGQETQYF"))
  r <- data.frame(Gene = c("TRA", "TRB"), cdr3 = c("CASSLGQETQYF", "CASSLGQDTQYF"))
  expected <- expand.grid(q = q$CDR3, r = r$cdr3, stringsAsFactors = FALSE)
  expected$lv <- stringdist::stringdist(expected$r, expected$q, method = "lv")
  expected <- expected[expected$lv <= 1, ]
  actual <- vdjdb_hits(q, r, TRAxTRB = c(FALSE, TRUE), max_lvdist = 1)
  expect_setequal(paste(actual$cdr3_vdjdb, actual$cdr3_tcr, actual$lv),
                  paste(expected$r, expected$q, expected$lv))
  expect_equal(nrow(actual), nrow(expected))
})

test_that("alignment options are identical for raw and normalized scores", {
  .vdjdb_dependencies(scoring = TRUE)
  x <- "CASSAAAAAQYF"
  y <- "CASSAQYF"
  args <- list(type = "local", gapOpening = 2, gapExtension = 1)
  direct <- function(a, b) do.call(pwalign::pairwiseAlignment,
    c(list(pattern = a, subject = b, scoreOnly = TRUE,
           substitutionMatrix = "BLOSUM62"), args))
  result <- get_alignment_scores(x, y, return = "df", pairwiseAlignment_args = args)
  expect_equal(result$BLOSUM62, direct(x, y))
  expect_equal(result$BLOSUM62_rel, direct(x, y) / mean(c(direct(x, x), direct(y, y))))
})

test_that("alignment recycles before deduplication and expands unique all-pairs", {
  .vdjdb_dependencies(scoring = TRUE)
  x <- c("CASS", "CASR", "CASS")
  a <- get_alignment_scores(x, "CASS", return = "df")
  b <- get_alignment_scores(x, "CASS", return = "df", make_unique = TRUE)
  expect_identical(a$x, x)
  expect_identical(a$y, rep("CASS", 3))
  expect_identical(b$x, unique(x))
  expect_warning(c <- get_alignment_scores(x, c("CASS", "CASR"), return = "df"),
                 "not a multiple")
  expect_identical(c$y, c("CASS", "CASR", "CASS"))
  grid <- get_alignment_scores(x, return = "df", make_unique = TRUE)
  expect_equal(nrow(grid), 4)
  expect_identical(anyDuplicated(grid[c("x", "y")]), 0L)
})

test_that("matrix orientation and requested result types agree with the data frame", {
  .vdjdb_dependencies(scoring = TRUE, matrix_output = TRUE)
  x <- c("CASS", "CASR")
  y <- c("CARD", "CARD")
  raw <- get_alignment_scores(x, y, return = "df")
  mat <- get_alignment_scores(x, y, return_score = "score")
  expect_named(mat, "BLOSUM62")
  expect_identical(rownames(mat$BLOSUM62), x)
  expect_identical(colnames(mat$BLOSUM62), "CARD")
  expect_equal(unname(mat$BLOSUM62[, 1]), raw$BLOSUM62)
  norm <- get_alignment_scores(x, y, return_score = "normalized")
  expect_named(norm, "BLOSUM62_rel")
  expect_equal(unname(norm$BLOSUM62_rel[, 1]), raw$BLOSUM62_rel)
  sparse <- get_alignment_scores(x, c("CARD", "CASS"))
  expect_true(is.na(sparse$BLOSUM62["CASS", "CASS"]))
})

test_that("custom matrices, score names and zero reference scores are handled", {
  .vdjdb_dependencies(scoring = TRUE)
  matrix_zero <- matrix(0, 2, 2, dimnames = list(c("A", "C"), c("A", "C")))
  z <- get_alignment_scores("AC", "CA", return = "df",
                            pairwiseAlignment_args = list(substitutionMatrix = matrix_zero))
  expect_named(z, c("score", "score_rel", "x", "y"))
  expect_equal(z$score, 0)
  expect_identical(z$score_rel, NA_real_)
  named <- get_alignment_scores("CASS", "CASR", return = "df",
                                score_col = "raw", normalized_col = "relative",
                                pairwiseAlignment_args = list(substitutionMatrix = "PAM70"))
  expect_named(named, c("raw", "relative", "x", "y"))
  expect_error(get_alignment_scores("CASS", score_col = "x"), "must not be")
  expect_error(get_alignment_scores("CASS", score_col = "z", normalized_col = "z"), "different")
  expect_error(get_alignment_scores("CASS", pairwiseAlignment_args = list("PAM70")), "named list")
  expect_error(get_alignment_scores("CASS", pairwiseAlignment_args = list(scoreOnly = FALSE)), "set internally")
  expect_error(get_alignment_scores(""), "non-empty")
})
