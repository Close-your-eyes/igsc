#' Generate a V-J consensus sequence from TCR contigs
#'
#' Aligns and clusters T-cell receptor (TCR) contigs, selects the consensus
#' sequence of the largest cluster, and trims it to the boundaries defined
#' by local alignments against the supplied V and J reference sequences.
#'
#' @param contigs A character vector of nucleotide contig sequences belonging
#'   to the same TCR chain (TRA or TRB). Missing and empty sequences are
#'   removed before alignment.
#' @param v_seq A character string containing the reference V gene segment
#'   nucleotide sequence.
#' @param j_seq A character string containing the reference J gene segment
#'   nucleotide sequence.
#' @param alignseqs_args A named list of additional alignment arguments passed
#'   to `align_sequences_clusterwise()`. Defaults to
#'   `list(gapOpening = -500000)`.
#'
#' @details
#' The consensus sequence of the cluster containing the largest number of
#' contigs is selected. Its V-J boundaries are determined by local pairwise
#' alignment against the supplied reference sequences.
#'
#' If the trimmed nucleotide sequence starts with the start codon (`ATG`),
#' it is translated into an amino acid sequence using `igsc::translate2()`,
#' with incomplete terminal codons discarded.
#'
#' @returns A named list containing:
#'   \describe{
#'     \item{nt}{The trimmed V-J consensus nucleotide sequence.}
#'     \item{aa}{The translated amino acid sequence, or `NULL` if the
#'       nucleotide sequence does not start with `ATG`.}
#'   }
#'   Returns `NA_character_` if no valid contigs are supplied.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # clwidesplit is a list of wide annotated clonotype data frames with contigs in two columns
#' # first extract contigs and annotated v and j gene segments
#' imgt_ref <- igsc::tcr_prep_imgt_segments()
#' contigdata <- purrr::map(clwidesplit, function(x) {
#'   purrr::map(purrr::set_names(c("TRA", "TRB")), function(TR) {
#'     contigs <- c(dplyr::filter(x, contig_chain_1 == TR)[["contig_1"]],
#'                  dplyr::filter(x, contig_chain_2 == TR)[["contig_2"]])
#'     v <- dplyr::filter(imgt_ref, gene == names(which.max(table(x[[paste0("v_gene_", TR)]]))))[["seq_nt"]]
#'     j <- dplyr::filter(imgt_ref, gene == names(which.max(table(x[[paste0("j_gene_", TR)]]))))[["seq_nt"]]
#'     return(list(contigs = contigs, v_seq = v, j_seq = j))
#'   })
#' })
#' contigdata <- purrr::list_flatten(contigdata)
#'
#' # then get consensus of contigs
#' out <- purrr::pmap(purrr::list_transpose(contigdata[1:5]), tcr_contigs_get_vj_consensus)
#' }
tcr_contigs_get_vj_consensus <- function(contigs,
                                         v_seq,
                                         j_seq,
                                         alignseqs_args = list(gapOpening = -500000)) {

  contigs <- contigs[!is.na(contigs) & nzchar(contigs)]

  if (length(contigs) == 0L) {
    return(NA_character_)
  }

  # Align and cluster contigs
  aln <- align_sequences_clusterwise(contigs, alignseqs_args = alignseqs_args)

  # Select consensus of the largest cluster
  largest_cluster <- names(which.max(table(aln$clusters)))
  consensus <- aln$clustconsensuses[largest_cluster]

  # Align V and J reference sequences to the consensus
  multialn <- tryCatch(expr = {
    pwalign_multi(consensus, patterns = c(v_seq, j_seq), type = "local")
  }, error = function(err){
    NULL
  })

  if (is.null(multialn)) {
    return(NULL)
  }

  # Trim consensus to V-J boundaries
  limits <- multialn$subject_limits

  nt <- stringr::str_sub(as.character(consensus), limits[1], limits[2])[[1]]
  aa <- NULL
  if (grepl("^ATG", nt)) {
    aa <- translate2(nt, incomplete = "trim")
  }
  return(list(nt = nt, aa = aa))
}
