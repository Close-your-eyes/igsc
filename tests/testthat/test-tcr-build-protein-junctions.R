# A J with an earlier F and a conserved FR4 F, followed by one leftover G.
make_junction_test_ref <- function() {
  tibble::tibble(
    seq_nt = c("ATGGCTCTGTGTGCTTCTTCT",
               "TTCTCTTATTTCGGTCCAGGTG", "NATATC"),
    meta = c("V|TRAV12-2*01|Homo sapiens|F|L-PART1+V-EXON|1..21|21 nt|1",
             "J|TRAJ33*01|Homo sapiens|F|J-REGION|1..22|22 nt|1",
             "C|TRAC*01|Homo sapiens|F|EX1+EX2+EX3|1..5|5 nt|1|+1"),
    allele = c("TRAV12-2*01", "TRAJ33*01", "TRAC*01"),
    gene = c("TRAV12-2", "TRAJ33", "TRAC"),
    functionality = rep("F", 3L),
    seq_aa = c("MALCASS", "FSYFGPG", "XI"),
    fr3_end_aa = c(4L, NA_integer_, NA_integer_),
    cdr3 = c("incorrect", NA_character_, NA_character_)
  )
}

test_that("builder uses V coordinates, the J FR4 anchor and the J-C splice codon", {
  ref <- make_junction_test_ref()
  build <- function(ref) tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CF")
  p <- build(ref)
  expect_identical(p$sequence, "MALCFGPGDI")
  expect_equal(p$v_anchor_aa, 4L)
  expect_identical(p$v_boundary_source, "fr3_end_aa")
  expect_equal(p$j_anchor_aa, 4L)
  expect_identical(p$j_translation_source, "seq_aa")
  expect_identical(p$j_tail_nt, "G")
  expect_identical(p$jc_codon, "GAT")
  expect_identical(p$jc_residue, "D")
  expect_identical(unname(p$components["constant"]), "DI")

  compact <- ref
  compact$fr3_pos_aa <- c("1_4", NA_character_, NA_character_)
  compact$fr3_end_aa <- NULL
  expect_identical(build(compact)$sequence, p$sequence)
  expect_identical(build(compact)$v_boundary_source, "fr3_pos_aa")

  ref$seq_aa[2] <- NA_character_
  p_legacy <- build(ref)
  expect_identical(p_legacy$sequence, p$sequence)
  expect_identical(p_legacy$j_translation_source, "annotated_frame")

  expect_error(tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CW"),
               "conserved J/FR4 anchor")
})

test_that("invalid V annotations or absent J frame fail explicitly", {
  ref <- make_junction_test_ref()
  ref$fr3_end_aa[1] <- 3L
  expect_error(tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CF"),
               "No valid annotated V cysteine")
  expect_warning(p <- tcr_build_protein(
    ref, "TRAV12-2*01", "TRAJ33*01", "CF", strict = FALSE
  ), "last C near the V tail")
  expect_identical(p$sequence, "MALCFGPGDI")

  ref <- make_junction_test_ref()
  ref$meta[2] <- "J|TRAJ33*01|Homo sapiens|F|J-REGION"
  expect_error(tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CF"),
               "Missing or invalid IMGT codon start")

  ref <- make_junction_test_ref()
  ref$meta[3] <- sub("\\+1$", "+2", ref$meta[3])
  expect_error(tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CF"),
               "splice phase")
})

test_that("the bundled human reference resolves known alpha and beta J-C codons", {
  for (dep in c("Biostrings", "pwalign", "openxlsx", "janitor", "brathering")) {
    skip_if_not_installed(dep)
  }
  ref <- suppressWarnings(tcr_prep_imgt_segments("human", collapse_positions = TRUE))
  alpha <- tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CAVNDSNYQLIW")
  beta <- tcr_build_protein(ref, "TRBV7-9*01", "TRBJ2-7*01", "CASSLSYEQYF")
  expect_identical(alpha$jc_codon, "GAT")
  expect_identical(alpha$jc_residue, "D")
  expect_equal(alpha$length_aa, 272L)
  expect_identical(beta$jc_codon, "GAG")
  expect_identical(beta$jc_residue, "E")
  expect_equal(beta$length_aa, 309L)

  gamma <- tcr_build_protein(ref, "TRGV9*01", "TRGJP*01", "CALWEVGQELGKKIKVF",
                             c_gene = "TRGC1*01")
  delta <- tcr_build_protein(ref, "TRDV1*01", "TRDJ1*01", "CALGETDKLIF")
  expect_identical(gamma$constant_features, c("EX1", "EX2", "EX3"))
  expect_identical(gamma$jc_codon, "GAT")
  expect_identical(delta$constant_features, c("EX1", "EX2", "EX3", "EX4UTR"))
  expect_identical(delta$jc_codon, "AGA")
  rare <- tcr_build_protein(ref, "TRAV12-2*01", "TRAJ35*01", "CAVNIGFGNVLHC")
  expect_identical(rare$jc_codon, "CAT")
  expect_identical(rare$jc_residue, "H")
})

test_that("constant region can be omitted without constant reference rows", {
  ref <- make_junction_test_ref()
  build <- function(ref, ...) {
    tcr_build_protein(ref, "TRAV12-2*01", "TRAJ33*01", "CF", ...)
  }
  full <- build(ref)
  variable <- build(ref, include_constant = FALSE)
  expect_true(full$include_constant)
  expect_false(variable$include_constant)
  expect_identical(variable$sequence, "MALCFGPG")
  expect_equal(variable$length_aa, 8L)
  expect_identical(full$sequence, paste0(variable$sequence, full$components[["constant"]]))
  expect_identical(variable$components[["constant"]], "")
  expect_true(is.na(variable$segments[["C"]]))
  expect_false(variable$inferred_alleles[["C"]])
  expect_identical(variable$constant_features, character())
  expect_true(is.na(variable$jc_codon))
  expect_true(is.na(variable$jc_residue))
  expect_identical(variable$j_tail_nt, full$j_tail_nt)
  expect_identical(build(ref[-3L, ], include_constant = FALSE), variable)
  expect_identical(build(ref, c_gene = "not-a-gene", include_constant = FALSE), variable)
  expect_error(build(ref, include_constant = NA), "include_constant must be TRUE or FALSE")
  expect_output(print(variable), "V(D)J-only alpha TCR protein", fixed = TRUE)
})

test_that("V and J resolution prefers *01 when allele selection is needed", {
  ref <- make_junction_test_ref()
  other <- ref[1:2, ]
  other$allele <- sub("\\*01$", "*02", other$allele)
  other$meta <- sub("\\*01", "*02", other$meta)
  ref <- rbind(other, ref)

  selected <- tcr_build_protein(ref, "TRAV12-2", "TRAJ33", "CF")
  expect_identical(unname(selected$segments[c("V", "J")]),
                   c("TRAV12-2*01", "TRAJ33*01"))
  explicit <- tcr_build_protein(ref, "TRAV12-2*02", "TRAJ33*02", "CF")
  expect_identical(unname(explicit$segments[c("V", "J")]),
                   c("TRAV12-2*02", "TRAJ33*02"))

  expect_warning(v <- tcr_build_protein(ref, "TRAV12-3*02", "TRAJ33", "CF"),
                 "using closest match TRAV12-2")
  expect_identical(v$segments[["V"]], "TRAV12-2*01")
  expect_warning(j <- tcr_build_protein(ref, "TRAV12-2", "TRAJ34*02", "CF"),
                 "using closest match TRAJ33")
  expect_identical(j$segments[["J"]], "TRAJ33*01")

  no_01 <- ref[-c(3L, 4L), ]
  p <- tcr_build_protein(no_01, "TRAV12-2", "TRAJ33", "CF")
  expect_identical(unname(p$segments[c("V", "J")]),
                   c("TRAV12-2*02", "TRAJ33*02"))
})

test_that("a unique *01 candidate breaks a closest V or J gene-name tie", {
  ref <- make_junction_test_ref()
  other <- ref[1:2, ]
  other$gene <- c("TRAV12-3", "TRAJ34")
  other$allele <- paste0(other$gene, "*02")
  ref <- rbind(other, ref)

  expect_warning(v <- tcr_build_protein(ref, "TRAV12-4", "TRAJ33", "CF"),
                 "using closest match TRAV12-2")
  expect_identical(v$segments[["V"]], "TRAV12-2*01")
  expect_warning(j <- tcr_build_protein(ref, "TRAV12-2", "TRAJ35", "CF"),
                 "using closest match TRAJ33")
  expect_identical(j$segments[["J"]], "TRAJ33*01")

  ref$allele[1:2] <- paste0(ref$gene[1:2], "*01")
  expect_error(tcr_build_protein(ref, "TRAV12-4", "TRAJ33", "CF"),
               "No unique closest TRAV")
  expect_error(tcr_build_protein(ref, "TRAV12-2", "TRAJ35", "CF"),
               "No unique closest TRAJ")
})
