test_that("FASTA records are wrapped, ordered and written with LF", {
  directory <- tempfile("igsc fasta ")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "genome ' $literal.fa")
  seqs <- c("alpha alpha" = "ACGTAGT", b = "NNN", empty = "", c = "aCgT")
  expected <- ">alpha alpha\nACG\nTAG\nT\n>b\nNNN\n>empty\n>c\naCg\nT\n"

  expect_identical(withVisible(write_fasta(seqs, path, linewidth = 3,
                                           mc.cores = 2, verbose = FALSE)),
                   list(value = NULL, visible = FALSE))
  expect_identical(readBin(path, "raw", n = file.info(path)$size),
                   charToRaw(expected))
  expect_identical(readLines(path), strsplit(expected, "\n", fixed = TRUE)[[1]])
})

test_that("FASTA writing supports named lists, anonymous and empty input", {
  path <- tempfile()
  on.exit(unlink(path))
  write_fasta(list(z = "AC", a = "T"), path, linewidth = 1, verbose = FALSE)
  expect_identical(readLines(path), c(">z", "A", "C", ">a", "T"))
  expect_message(write_fasta(c("AC", "T"), path, verbose = FALSE), "seqs have no names")
  expect_identical(readLines(path), c(">seq_1", "AC", ">seq_2", "T"))
  expect_message(write_fasta(character(), path, verbose = FALSE), "seqs have no names")
  expect_equal(file.info(path)$size, 0)
})

test_that("gzip is streamed directly with literal filenames", {
  directory <- tempfile("igsc fasta gzip ")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "genome ' $literal.fa")
  seqs <- c(alpha = "AACCGG", beta = "")
  expected <- c(">alpha", "AAC", "CGG", ">beta")

  write_fasta(seqs, path, linewidth = 3, gzip = TRUE, verbose = FALSE)
  expect_false(file.exists(path))
  gz <- paste0(path, ".gz")
  expect_true(file.exists(gz))
  con <- gzfile(gz, "rt")
  expect_identical(readLines(con), expected)
  close(con)
  write_fasta(seqs, gz, linewidth = 3, gzip = FALSE, verbose = FALSE)
  con <- gzfile(gz, "rt")
  expect_identical(readLines(con), expected)
  close(con)
  write_fasta(seqs, gz, linewidth = 3, gzip = TRUE, verbose = FALSE)
  expect_false(file.exists(paste0(gz, ".gz")))
})

test_that("UTF-8 headers and sequence characters are not split", {
  path <- tempfile()
  on.exit(unlink(path))
  seqs <- setNames("A\u00e9\U0001f600T\u00f6", "\u03b1\u03b2")
  write_fasta(seqs, path, linewidth = 2, verbose = FALSE)
  expect_identical(readLines(path, encoding = "UTF-8"),
                   c(">\u03b1\u03b2", "A\u00e9", "\U0001f600T", "\u00f6"))
})

test_that("buffer boundaries do not change output", {
  path <- tempfile()
  on.exit(unlink(path))
  seq <- paste(rep("ACGTN", 500000), collapse = "")
  write_fasta(c(chr = seq), path, linewidth = 61, verbose = FALSE)
  lines <- readLines(path)
  expect_identical(lines[1], ">chr")
  expect_true(all(nchar(lines[-c(1, length(lines))]) == 61L))
  expect_identical(paste(lines[-1], collapse = ""), seq)
})

test_that("invalid data is rejected without replacing the old file", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "genome.fa")
  writeLines("old", path)
  for (width in list(0, -1, NA_real_, Inf, 1.5, c(1, 2))) {
    expect_error(write_fasta(c(a = "AC"), path, linewidth = width), "linewidth")
  }
  expect_error(write_fasta(c(a = NA_character_), path), "Missing")
  expect_error(write_fasta(setNames("AC", NA_character_), path), "Missing")
  expect_error(write_fasta(c(a = "AC\nGT"), path), "line break")
  expect_error(write_fasta(setNames("AC", "a\nb"), path), "line break")
  expect_error(write_fasta(list(a = c("A", "C")), path), "list entry")
  expect_error(write_fasta(c(a = "AC"), file.path(directory, "missing", "out.fa")),
               "existing directory")
  expect_identical(readLines(path), "old")
  expect_identical(list.files(directory, all.files = TRUE, no.. = TRUE), "genome.fa")
})

test_that("bzip2 and xz extension compression remain supported", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  for (ext in c("bz2", "xz")) {
    path <- file.path(directory, paste0("genome.fa.", ext))
    write_fasta(c(a = "AACCGG"), path, linewidth = 3, verbose = FALSE)
    con <- if (ext == "bz2") bzfile(path, "rt") else xzfile(path, "rt")
    expect_identical(readLines(con), c(">a", "AAC", "CGG"))
    close(con)
  }
})
