#' Prepare NetMHCpan prediction output
#'
#' From original xls file: delete first row and first column and save as xlsx.
#' Core peptide is extended by 1 aa on both ends to meet TCR2model requirements.
#' However, some extended cores will only have 10, not 11 aa.
#' Also a long format is created from the original wide format.
#'
#' @param file A character string specifying the path to a NetMHCpan xlsx file.
#'
#' @returns A tibble with one row per peptide–allele prediction,
#'   sorted by ascending EL rank, and standardized column names.
#'   Key columns include:
#'   \describe{
#'     \item{id}{Peptide or sequence identifier.}
#'     \item{peptide}{Input peptide sequence.}
#'     \item{allele}{MHC allele identifier.}
#'     \item{core}{Extended peptide-binding core.}
#'     \item{score_el}{Eluted ligand prediction score.}
#'     \item{rank_el}{Eluted ligand percentile rank.}
#'     \item{core_len}{Length of the extended binding core.}
#'     \item{core_orig}{Binding core with the first and last residues removed.}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' predictions <- netmhcpan_prep_output("netmhcpan_output.xlsx")
#' }
netmhcpan_prep_output <- function(file) {

  message("only tested for MHC-II yet.")

  df <- openxlsx::read.xlsx(file, colNames = F)[1,,drop = T]
  alleles <- purrr::list_c(purrr::discard(df, is.na))

  df2 <- openxlsx::read.xlsx(file, startRow = 2)
  lastcol <- 3+length(alleles)*4
  names(df2)[4:lastcol] <- paste0(names(df2)[4:lastcol], "__", sort(rep(alleles, 4)))


  df2 <- df2 |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("Core__"), ~extend_core(Peptide, .x))) |>
    dplyr::select(-dplyr::contains("Inverted"), -dplyr::any_of(c("Target", "NB", "Ave"))) |>
    tidyr::pivot_longer(
      cols = matches("^(Core|Score_EL|Rank_EL)__"),
      names_to = c(".value", "allele"),
      names_sep = "__") |>
    dplyr::mutate(allele = gsub("_", "*", allele)) |>
    dplyr::arrange(Rank_EL) |>
    dplyr::mutate(core_len = nchar(Core)) |>
    dplyr::rename("core" = Core, "peptide" = Peptide, "id" = ID) |>
    dplyr::mutate(core_orig = stringr::str_sub(core, 2, -2))
  names(df2) <- janitor::make_clean_names(names(df2))

  return(df2)
}

extend_core <- function(peptide, core) {
  pos <- stringr::str_locate(peptide, stringr::fixed(core))

  stringr::str_sub(
    peptide,
    start = pmax(1, pos[, 1] - 1),
    end = pmin(stringr::str_length(peptide), pos[, 2] + 1))
}
