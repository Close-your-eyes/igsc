#' Generate protein sequences for a TCR–peptide–MHC complex
#'
#' The resulting file can be supplied to TCRmodel2, 10.1093/nar/gkad356.
#' Reconstructs T-cell receptor (TCR) alpha and beta chain protein sequences
#' from V and J gene segments and CDR3 sequences, retrieves MHC protein
#' sequences, and combines them with a peptide antigen. The resulting
#' sequences can optionally be written to a FASTA file.
#'
#' @param tcra_v Character string specifying the TCR alpha chain V gene
#'   or allele.
#' @param tcra_j Character string specifying the TCR alpha chain J gene
#'   or allele.
#' @param tcra_cdr3 Character string specifying the TCR alpha chain CDR3
#'   amino acid sequence.
#' @param tcrb_v Character string specifying the TCR beta chain V gene
#'   or allele.
#' @param tcrb_j Character string specifying the TCR beta chain J gene
#'   or allele.
#' @param tcrb_cdr3 Character string specifying the TCR beta chain CDR3
#'   amino acid sequence.
#' @param mhca Character string specifying the first MHC allele.
#'   The optional `HLA-` prefix is removed before matching.
#' @param mhcb Character string specifying the second MHC allele, or
#'   `NULL` for complexes with a single MHC chain. Defaults to `NULL`.
#' @param peptide Character string specifying the peptide antigen amino
#'   acid sequence.
#' @param tcr_ref TCR reference gene segments compatible with
#'   [tcr_build_protein()]. If `NULL`, human IMGT reference segments
#'   are obtained using [tcr_prep_imgt_segments()].
#' @param mhc_ref Data frame containing HLA nucleotide sequences and exon
#'   annotations created with [hla_df_from_xml()], compatible with
#'   [hla_get_cds()]. If `NULL`, the HLA protein reference distributed with
#'   the package is used. This was made with [hla_translate_unique_protein()].
#' @param savepath Character string specifying the output FASTA file path.
#'   If `NULL`, no file is written. Defaults to `NULL`.
#'
#' @details
#' TCR protein sequences are reconstructed using [tcr_build_protein()].
#' When a custom MHC reference is supplied, records without an annotated
#' first exon are excluded and the coding DNA sequences are translated
#' using [hla_get_cds()].
#'
#' MHC alleles are identified by literal substring matching against the
#' `allele_protein` column. If multiple records match an allele, the first
#' matching record is used. An error is raised if no matching record
#' is found.
#'
#' @returns A named character vector containing the protein sequences
#'   of the complex:
#'   \describe{
#'     \item{TCRa}{TCR alpha chain.}
#'     \item{TCRb}{TCR beta chain.}
#'     \item{pep}{Peptide antigen.}
#'     \item{MHC}{MHC chain when `mhcb` is `NULL`.}
#'     \item{MHC1}{First MHC chain when `mhcb` is supplied.}
#'     \item{MHC2}{Second MHC chain when `mhcb` is supplied.}
#'   }
#'
#' @seealso [tcr_build_protein()], [tcr_prep_imgt_segments()],
#'   [hla_get_cds()], [hla_translate_unique_protein()], [hla_df_from_xml()]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' tcr_write_mhc_complex_seqs(
#'   tcra_v = "TRAV12-2*01",
#'   tcra_j = "TRAJ33*01",
#'   tcra_cdr3 = "CAVRDSNYQLIW",
#'   tcrb_v = "TRBV6-5*01",
#'   tcrb_j = "TRBJ2-7*01",
#'   tcrb_cdr3 = "CASSLGQETQYF",
#'   mhca = "HLA-A*02:01",
#'   peptide = "GILGFVFTL",
#'   savepath = "complex.fasta")
#'
#' # from human VDJdb, https://github.com/antigenomics/vdjdb-db/releases
#' vdjdb_hs <- igsc:::read_vdjdb_fixed("~/vdjdb-2026-06-03/vdjdb.txt")
#' dbsub <- vdjdb_hs |> dplyr::filter(mhc.class == "MHCII") |> dplyr::filter(complex.id == 374)
#' dbsuba <- dbsub |> dplyr::filter(chain == "TRA")
#' dbsubb <- dbsub |> dplyr::filter(chain == "TRB")
#'
#' out3 <- tcr_write_mhc_complex_seqs(tcra_v = dbsuba$v.segm,
#'                                    tcra_j = dbsuba$j.segm,
#'                                    tcra_cdr3 = dbsuba$cdr3,
#'                                    tcrb_v = dbsubb$v.segm,
#'                                    tcrb_j = dbsubb$j.segm,
#'                                    tcrb_cdr3 = dbsubb$cdr3,
#'                                    mhca = dbsub$mhc.a[1],
#'                                    mhcb = dbsub$mhc.b[1],
#'                                    peptide = dbsuba$antigen.epitope)
#' }
tcr_write_mhc_complex_seqs <- function(tcra_v,
                                       tcra_j,
                                       tcra_cdr3,
                                       tcrb_v,
                                       tcrb_j,
                                       tcrb_cdr3,
                                       mhca,
                                       mhcb = NULL,
                                       peptide,
                                       tcr_ref = NULL,
                                       mhc_ref = NULL,
                                       savepath = NULL) {

  if (is.null(tcr_ref)) {
    tcr_ref <- tcr_prep_imgt_segments("human")
  }

  if (is.null(mhc_ref)) {
    mhc_ref <- readRDS(system.file("extdata", "hlaprotein.rds", package = "igsc"))
    mhc_ref_vers <- "prot"
  } else {
    mhc_ref <- dplyr::filter(mhc_ref, !is.na(Exon1))
    mhc_ref_vers <- "dna"
  }


  traseq <- tcr_build_protein(ref = tcr_ref,
                              v_gene = tcra_v,
                              j_gene = tcra_j,
                              cdr3 = tcra_cdr3)
  trbseq <- tcr_build_protein(ref = tcr_ref,
                              v_gene = tcrb_v,
                              j_gene = tcrb_j,
                              cdr3 = tcrb_cdr3)

  mhca <- gsub("HLA-", "", mhca)
  mhc_ref_sub <- dplyr::filter(mhc_ref, grepl(mhca, allele_protein, fixed = T))

  if (nrow(mhc_ref_sub) == 0) {
    stop("mhca with annotated Exon1 not found in mhc_ref.")
  }

  if (mhc_ref_vers == "dna") {
    mhcaseq <- hla_get_cds(data = dplyr::slice_head(mhc_ref_sub, n = 1),
                           translate = T)
  } else {
    mhcaseq <- dplyr::slice_head(mhc_ref_sub, n = 1)[["protein"]]
  }


  mhcbseq <- NULL
  if (!is.null(mhcb)) {
    mhcb <- gsub("HLA-", "", mhcb)
    mhc_ref_sub <- dplyr::filter(mhc_ref, grepl(mhcb, allele_protein, fixed = T))

    if (nrow(mhc_ref_sub) == 0) {
      stop("mhcb with annotated Exon1 not found in mhc_ref.")
    }

    if (mhc_ref_vers == "dna") {
      mhcbseq <- hla_get_cds(data = dplyr::slice_head(mhc_ref_sub, n = 1),
                             translate = T)
    } else {
      mhcbseq <- dplyr::slice_head(mhc_ref_sub, n = 1)[["protein"]]
    }
  }

  seqs <- c(TCRa = traseq$sequence,
            TCRb = trbseq$sequence,
            pep = peptide)

  if (is.null(mhcb)) {
    seqs <- c(seqs, c(MHC = mhcaseq))
  } else {
    seqs <- c(seqs, c(MHC1 = mhcaseq, MHC2 = mhcbseq))
  }

  if (!is.null(savepath)) {
    write_fasta(seqs = seqs,
                file = savepath,
                linewidth = 2e4)
  }

  return(seqs)
}
