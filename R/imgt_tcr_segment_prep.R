#' Prepare a data frame with TCR gene segment reference data from IMGT
#'
#' Immunoglobulin (IG) reference data from IMGT do not come in a handy format for processing in R.
#' For T cell receptor (TCR) gene segments, this functions uses data from IMGT (fasta files and one manually prepared table) to
#' create a data frame that can be used subsequently to align TCR sequences from scRNAseq (or other).
#' All necessary files (human or mouse) are included in this package (Oct-2021) but may be downloaded manually from IMGT in case there are major updates.
#' The files included can be retrieved with file.copy(list.files(system.file("extdata", "IMGT_ref", package = "igsc")), 'path to your folder').
#' These files demonstrate the required file names and formats in case you want to provide updated data from IMGT.
#'
#' To skip this function and immediately obtain its output, ready made data frames are available with
#' imgt_ref <- readRDS(system.file("extdata", "IMGT_ref/human/hs.rds", package = "igsc")) or
#' imgt_ref <- readRDS(system.file("extdata", "IMGT_ref/mouse/mm.rds", package = "igsc")).
#'
#' Sources and how to prepare the data yourself. Data for the xlsx-files are from:
#' http://www.imgt.org/IMGTrepertoire/Proteins/proteinDisplays.php?species=human&latin=Homo%20sapiens&group=TRAV,
#' http://www.imgt.org/IMGTrepertoire/Proteins/proteinDisplays.php?species=human&latin=Homo%20sapiens&group=TRBV,
#' http://www.imgt.org/IMGTrepertoire/Proteins/proteinDisplays.php?species=house%20mouse&latin=Mus%20musculus&group=TRAV,
#' http://www.imgt.org/IMGTrepertoire/Proteins/proteinDisplays.php?species=house%20mouse&latin=Mus%20musculus&group=TRBV.
#' Fasta-files are made from the data found here:
#' http://www.imgt.org/vquest/refseqh.html.
#' Leader sequences are from "L-PART1+L-PART2" artificially spliced sets, nucleotides (F+ORF+all P).
#' Others are from "L-PART1+V-EXON" artificially spliced sets and Constant gene artificially spliced exons sets.
#' Fasta-formatted sequences from there have to be copied manually and saved as .fasta files in a folder. This folder then becomes the path argument.
#'
#' @param path path to a folder with all necessary files from IMGT;
#'   if not provided human or mouse data downloaded roughly Oct-2021
#'   will be used
#' @param organism if no path is provided data will be taken from this package,
#'    either human or mouse
#' @param collapse_positions logical. If TRUE, combine each region's start and end
#'   into a string separated by an underscore (e.g. `fr1_pos_aa = "20_45"`).
#'   Amino acid and nucleotide ranges remain separate, and missing ranges are NA.
#'   The CDR3 start positions remain separate because no end position is available.
#'
#' @return A data frame with lowercase, underscore-separated column names.
#' The seq_aa column contains the translated sequences of
#' functional V segments and J and C segments with an annotated codon start.
#' Partial codons at the end of J and C segments are omitted. Ambiguous codons
#' are represented by X; for C segments this may include the first codon spanning
#' the J-C boundary. Translations of ORF and pseudogene records need not represent
#' functional proteins.
#' @export
#'
#' @examples
#' \dontrun{
#' imgt_df <- tcr_prep_imgt_segments()
#' openxlsx::write.xlsx(imgt_df, "imgt_ref_df.xlsx")
#' saveRDS(imgt_df, "imgt_ref_df.rds")
#' }
tcr_prep_imgt_segments <- function(organism = c("human", "mouse"),
                                   path = NULL,
                                   collapse_positions = TRUE) {

  igsc:::.ensure_packages(c("Biostrings", "pwalign", "janitor"))

  if (!is.logical(collapse_positions) || length(collapse_positions) != 1L ||
      is.na(collapse_positions)) {
    stop("collapse_positions must be TRUE or FALSE")
  }

  organism <- rlang::arg_match(organism)
  if (is.null(path)) {
    path <- system.file("extdata", file.path("IMGT_ref", organism), package = "igsc")
  }
  if (!is.character(path) || length(path) != 1L || is.na(path) || !dir.exists(path)) {
    stop("path must be an existing directory")
  }

  files <- list.files(path, "\\.fasta$", recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("leader", basename(files))]
  ts <- purrr::map_dfr(files, ~tibble::enframe(read_fasta(.x), name = "meta", value = "seq.nt"))

  ## Parse the IMGT header once; field 8 gives the first complete codon.
  meta <- stringr::str_split_fixed(ts$meta, stringr::fixed("|"), 15L)
  ts$allele <- stringr::str_remove(meta[, 2L], stringr::fixed("/"))
  allele <- stringr::str_split_fixed(ts$allele, stringr::fixed("*"), 2L)
  ts$gene <- allele[, 1L]
  ts$allele.number <- allele[, 2L]
  ts$accession <- stringr::str_remove(meta[, 1L], stringr::fixed("/"))
  ts$functionality <- stringr::str_remove(meta[, 4L], stringr::fixed("/"))
  ts$codon.start <- suppressWarnings(as.integer(meta[, 8L]))

  ## Translate functional, 5'-complete V segments and all J/C segments in one batch.
  is_v <- grepl("^TR[ABDG]V", ts$gene) & ts$functionality == "F" & !grepl("partial\\s*in\\s*5", ts$meta)
  is_jc <- grepl("^TR[ABDG][JC]", ts$gene)
  idx <- which((is_v | is_jc) & ts$codon.start %in% 1:3 & nchar(ts$seq.nt) >= ts$codon.start + 2L)

  ts$seq.aa <- NA_character_
  start <- ts$codon.start[idx]
  end <- start + (nchar(ts$seq.nt[idx]) - start + 1L) %/% 3L * 3L - 1L
  ts$seq.aa[idx] <- as.character(Biostrings::translate(
    Biostrings::DNAStringSet(substring(ts$seq.nt[idx], start, end)),
    if.fuzzy.codon = "X"
  ))

  ## Read duplicate-tolerant leader FASTA, then remove identical records.
  leader.aa <- Biostrings::readAAStringSet(
    list.files(path, "TRV_leader_aa\\.fasta$", recursive = TRUE, full.names = TRUE)
  )
  leader.seq <- tibble::tibble(meta = names(leader.aa), LEADER = unname(as.character(leader.aa))) |>
    dplyr::distinct() |>
    dplyr::transmute(
      allele = stringr::str_remove(
        stringr::str_split_fixed(meta, stringr::fixed("|"), 15L)[, 2L],
        stringr::fixed("/")), LEADER)

  imgt_cdr_fr <- purrr::map_dfr(list.files(path, "\\.tsv$", recursive = TRUE, full.names = TRUE), vroom::vroom, col_types = vroom::cols(.default = vroom::col_character())) |>
    dplyr::mutate(dplyr::across(c(FR1, FR2, FR3, CDR1, CDR2),
                                ~ stringr::str_remove_all(.x, stringr::fixed(".")))) |>
    dplyr::select(-c(Species, Allele, AccNum, Functionality, Domain.label)) |>
    dplyr::rename(gene = Gene) |>
    dplyr::mutate(gene = gsub("/", "", gene))

  ts <- ts |>
    dplyr::left_join(leader.seq, by = "allele") |>
    dplyr::left_join(imgt_cdr_fr, by = "gene")

  format_range <- function(start, end) {
    ifelse(is.na(start) | is.na(end), NA_character_, paste(start, end, sep = "_"))
  }

  ## Align each region in a single vectorized call.
  for (region in c("LEADER", "FR1", "CDR1", "FR2", "CDR2", "FR3")) {
    idx <- which(grepl("^TR[ABDG]V", ts$gene) & ts$functionality == "F" &
                   !is.na(ts[[region]]) & !is.na(ts$seq.aa))
    start <- end <- rep(NA_integer_, nrow(ts))

    if (length(idx)) {
      aln <- pwalign::pairwiseAlignment(
        subject = ts$seq.aa[idx], pattern = ts[[region]][idx], type = "local"
      )
      start[idx] <- pwalign::start(pwalign::subject(aln))
      end[idx] <- pwalign::end(pwalign::subject(aln))
    }

    start_nt <- (start - 1L) * 3L + ts$codon.start
    end_nt <- end * 3L + ts$codon.start - 1L

    if (collapse_positions) {
      ts[[paste0(region, ".pos.aa")]] <- format_range(start, end)
      ts[[paste0(region, ".pos.nt")]] <- format_range(start_nt, end_nt)
    } else {
      ts[[paste0(region, ".start.aa")]] <- start
      ts[[paste0(region, ".end.aa")]] <- end
      ts[[paste0(region, ".start.nt")]] <- start_nt
      ts[[paste0(region, ".end.nt")]] <- end_nt
    }

    if (region == "FR3") {
      ts$CDR3.start.aa <- end + 1L
      ts$CDR3.start.nt <- end_nt + 1L
    }
  }
  ts$codon.start <- NULL

  ts <- dplyr::distinct(ts)
  names(ts) <- janitor::make_clean_names(names(ts))

  return(ts)
}


