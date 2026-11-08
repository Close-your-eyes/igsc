## code to prepare `acp` dataset goes here
acp <- c("A" = "lightpink",
         "T" = "moccasin",
         "U" = "moccasin", # other col?
         "C" = "darkseagreen1",
         "G" = "lightblue1",
         "match" = "grey80",
         "." = "grey80",
         "mismatch" = "tomato2",
         "x" = "tomato2",
         "gap" = "plum1",
         "-" = "plum1",
         "insertion" = "grey30",
         "ambiguous" = "cornsilk2")

## credit to ggmsa for collecting the color scales NT and AA
## to give credit color scales are integrated with dependency

if (!requireNamespace("BiocManager", quietly = T)) {
  utils::install.packages("BiocManager")
}
if (!requireNamespace("ggmsa", quietly = T)) {
  BiocManager::install("ggmsa")
}
if (!requireNamespace("Biostrings", quietly = T)) {
  BiocManager::install("Biostrings")
}
if (!requireNamespace("dplyr", quietly = T)) {
  utils::install.packages("dplyr")
}
if (!requireNamespace("usethis", quietly = T)) {
  utils::install.packages("usethis")
}
if (!requireNamespace("devtools", quietly = T)) {
  utils::install.packages("devtools")
}
if (!requireNamespace("HDMD", quietly = T)) {
  devtools::install_github("cran/HDMD")
}

scheme_NT <- merge(data.frame(ggmsa:::scheme_NT, rowname = rownames(ggmsa:::scheme_NT)),
                   tibble::enframe(acp, name = "rowname", value = "biostrings"),
                   by = "rowname",
                   all = T)
scheme_NT[1,2:5] <- NA # have the gap replace by our own defined color
for (i in 1:nrow(scheme_NT)) {
  for (j in 1:ncol(scheme_NT)) {
    if (is.na(scheme_NT[i,j])) {
      scheme_NT[i,j] <- scheme_NT[i,"biostrings"]
    }
  }
}
rownames(scheme_NT) <- scheme_NT$rowname
scheme_NT <- scheme_NT[,-which(colnames(scheme_NT) == "rowname")]
for (i in unique(c(Biostrings::DNA_ALPHABET, Biostrings::RNA_ALPHABET, "N"))[!unique(c(Biostrings::DNA_ALPHABET, Biostrings::RNA_ALPHABET, "N")) %in% rownames(scheme_NT)]) {
  scheme_NT <- rbind(scheme_NT, "grey90")
  rownames(scheme_NT)[nrow(scheme_NT)] <- i
}

scheme_AA <- rbind(ggmsa:::scheme_AA, "*" = do.call(grDevices::rgb, c(maxColorValue = 255, as.list(grDevices::col2rgb("grey70")[,1]))))
for (i in unique(c(Biostrings::AA_ALPHABET, "N"))[!unique(c(Biostrings::AA_ALPHABET, "N")) %in% rownames(scheme_AA)]) {
  scheme_AA <- rbind(scheme_AA, "grey90")
  rownames(scheme_AA)[nrow(scheme_AA)] <- i
}


scheme_AA <- as.matrix(scheme_AA)
scheme_NT <- as.matrix(scheme_NT)

## aa properties
aa_polar <- c("S","T","N","Q", "C")
aa_pos_charge <- c("K","R","H")
stop_codon <- c("*")
aa_non_polar <- c("A","V","L","I","M","G","P")
aa_neg_charge <- c("D","E")
aromatic_non_polar <- c("W","F","Y")
aa_main_prop <- c(stats::setNames(rep("polar", length(aa_polar)), aa_polar),
                  stats::setNames(rep("non polar", length(aa_non_polar)), aa_non_polar),
                  stats::setNames(rep("basic pos charge", length(aa_pos_charge)), aa_pos_charge),
                  stats::setNames(rep("acidic neg charge", length(aa_neg_charge)), aa_neg_charge),
                  stats::setNames(rep("stop", length(stop_codon)), stop_codon),
                  stats::setNames(rep("non polar aromtic", length(aromatic_non_polar)), aromatic_non_polar))

## from Peptides::aaComp
aa_list <- list(tiny = c("A", "C", "G", "S", "T"),
                small = c("A", "B", "C", "D", "G", "N", "P", "S", "T", "V"), # tiny included
                aliphatic = c("A", "I", "L", "V"),
                aromatic = c("F", "H", "W", "Y"),
                nonpolar = c("A", "C", "F", "G", "I", "L", "M", "P", "V", "W", "Y"),
                polar = c("D", "E", "H", "K", "N", "Q", "R", "S", "T", "Z"),
                charged = c("B", "D", "E", "H", "K", "R", "Z"), ## all that are basic or acidic
                basic = c("H", "K", "R"),
                acidic = c("B", "D", "E", "Z"))

# https://www.cryst.bbk.ac.uk/education/AminoAcid/the_twenty.html
#Sometimes it is not possible two differentiate two closely related amino acids, therefore we have the special cases:
#asparagine/aspartic acid - asx - B
#glutamine/glutamic acid - glx - Z


# colors as used in print alignment fun
cols = RColorBrewer::brewer.pal(7, "Set2")[-c(4,5)]
group_names <- c(
  "Non-polar",
  "Polar",
  "Positive charge",
  "Negative charge",
  "Special"
)
aa_group_cols <- purrr::map_chr(seq_along(group_names), function(i) {
  crayon::make_style(cols[i])(group_names[i])
})
# cat(aa_group_cols)

aa_names <- data.frame(
  aa = c(
    "A", "R", "N", "D", "C", "E", "Q", "G", "H", "I",
    "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V",
    "*"
  ),
  name = c(
    "Alanine", "Arginine", "Asparagine", "Aspartic acid", "Cysteine",
    "Glutamic acid", "Glutamine", "Glycine", "Histidine", "Isoleucine",
    "Leucine", "Lysine", "Methionine", "Phenylalanine", "Proline",
    "Serine", "Threonine", "Tryptophan", "Tyrosine", "Valine", "stop"
  )
)


aa_df_long <- tibble::enframe(aa_list, name = "aa", value = "property")
aa_df_nest <- dplyr::summarise(dplyr::group_by(aa_df_long, aa), properties = list(property), .groups = "drop")
aa_df_nest2 <-  dplyr::summarise(dplyr::group_by(aa_df_nest, properties), aa = list(aa))
aa_info <- list(aa_main_prop = aa_main_prop,
                aa_list = aa_list,
                aa_df_long = aa_df_long,
                aa_df_nest = aa_df_nest,
                aa_df_nest2 = aa_df_nest2,
                aa_names = tibble::enframe(c(Biostrings::AMINO_ACID_CODE, stats::setNames("stop", "*"))[c(Biostrings::AA_STANDARD, "*")], name = "aa", value = "triplet") |>
                  dplyr::left_join(aa_names, by = "aa"),
                aa_group_cols = aa_group_cols)

# chem_col <- stack(igsc:::scheme_AA[,"Chemistry_AA"]) |> dplyr::group_by(values) |> dplyr::summarise(aa = paste(ind, collapse = ","))

dna_codes_iupac <- data.frame(
  code = c("A", "C", "G", "T",
           "R", "Y", "S", "W", "K", "M",
           "B", "D", "H", "V", "N"),

  bases = c("A", "C", "G", "T",
            "A, G", "C, T", "C, G", "A, T", "G, T", "A, C",
            "C, G, T", "A, G, T", "A, C, T", "A, C, G",
            "A, C, G, T"),

  n_bases = c(1, 1, 1, 1,
              2, 2, 2, 2, 2, 2,
              3, 3, 3, 3, 4),

  mnemonic = c(
    "Adenine",
    "Cytosine",
    "Guanine",
    "Thymine",
    "puRines: A and G",
    "pYrimidines: C and T",
    "Strong: G-C pairs have three hydrogen bonds",
    "Weak: A-T pairs have two hydrogen bonds",
    "Keto: G and T have keto groups",
    "aMino: A and C have amino groups",
    "Not A: B follows A in the alphabet",
    "Not C: D follows C in the alphabet",
    "Not G: H follows G in the alphabet",
    "Not T: V follows T when U is skipped in the DNA alphabet",
    "aNy base: A, C, G or T"
  )
)
dna_codes_iupac2 <- Biostrings::IUPAC_CODE_MAP
# knitr::kable(dna_codes_iupac)

# from here https://pmc.ncbi.nlm.nih.gov/articles/PMC9372565/
# table for homo sapiens (9606)
hs_codon_freq <- vroom::vroom(system.file('extdata', 'nuclear_codon_statistics_homo_sapiens.tsv', package = 'igsc'), skip = 7) |>
  dplyr::select(CODON, `Preferred Codon`, Fraction, RSCU) |>
  dplyr::rename("codon" = CODON, preferred = `Preferred Codon`, "usage_fraction" = Fraction)

# RSCU means “Relative Synonymous Codon Usage.” It describes how often a codon is
# used compared with what you would expect if all codons encoding the same amino
# acid were used equally.
# - RSCU of 1: used as often as expected under equal usage.
# - Above 1: used more often than expected.
# - Below 1: used less often than expected.
# - RSCU of 2: used twice as often as expected.
#
# The reason for this scaling is that different amino acids have different numbers
# of synonymous codons. A frequency of 50% represents equal use for an amino acid
# with two codons, but strong overrepresentation for one with six codons. RSCU
# gives both cases the same reference point: 1 always means equal-use expectation.
# So, within one amino acid, frequency and RSCU give exactly the same ranking of
# codons.

# preferred label:
# For species with over 1,000 genes, we also compared genes inferred to be highly
# expressed (bottom 10% ENC values) with genes inferred to be lowly expressed (top
# 10% ENC values). Codons with significantly higher RSCU values in the highly
# expressed gene set (according to a Mann–Whitney U test) were considered
# preferred/optimal. We then computed the F_op for each gene.

# The link is that highly expressed genes often use a narrower selection of
# synonymous codons, which gives them a lower ENC. The database uses this
# tendency to infer expression.
#
# ENC means “effective number of codons.” It measures how evenly a gene uses
# synonymous alternatives:
#
# - High ENC: the gene uses alternatives fairly evenly. - Low ENC: the
# gene relies strongly on particular codons.
#
# For the standard genetic code, the ideal extremes are about 61 for equal
# synonymous usage and 20 for using just one codon per amino acid. “Effective”
# describes the diversity of usage, rather than a literal count of distinct
# codons. [ENC methods](https://academic.oup.com/mbe/article/30/1/191/1019148)
#
# The biological reasoning is evolutionary: when a gene produces large amounts of
# protein, even small improvements in translation efficiency or accuracy can
# provide a substantial benefit. Selection therefore often favors codons that work
# well with the cell’s available tRNAs. Over generations, those codons become
# enriched, making usage more biased and lowering ENC. This relationship is
# particularly well established in organisms such as *E. coli*. [Biological
# evidence](https://www.pure.ed.ac.uk/ws/files/7617556/PTRSB_2010_2_Sharp.pdf)
#
# “Bottom 10%” is the database’s chosen cutoff. It ranks genes within a
# species by ENC and treats the tenth with the lowest values as candidates for
# high expression. For 10,000 genes, that would mean approximately 1,000 genes.
# The cutoff is a methodological choice, rather than a biological boundary.
# [Database
#   methods](https://academic.oup.com/mbe/article-pdf/39/8/msac157/45350111/msac157.
#            pdf)
#
# The limitation is that low ENC alone does not establish high expression. GC
# content and mutation bias can also produce strong codon bias. These genes are
# therefore *inferred* to be highly expressed; their expression was not measured
# for this classification. [Other influences on codon
# bias](https://www.sciencedirect.com/science/article/pii/S0303264722001186)

codon_long <- tibble::enframe(Biostrings::GENETIC_CODE, name = "codon", value = "aa") |>
  dplyr::arrange(aa) |>
  dplyr::left_join(aa_info$aa_names, by = "aa") |>
  dplyr::left_join(hs_codon_freq, by = "codon")
codons_wide <- codon_long |>
  dplyr::summarise(codon = paste(sort(codon), collapse = ","),
                   n = dplyr::n(), .by = aa)  |>
  dplyr::left_join(aa_info$aa_names, by = "aa")
stop_codons <- data.frame(
  name = c("Amber", "Ochre", "Opal"),
  codon = c("TAG", "TAA", "TGA")
)



codons <- list(long = codon_long,
               wide = codons_wide,
               stop = stop_codons)

dna_codes_iupac = list(df = dna_codes_iupac, char = dna_codes_iupac2)

usethis::use_data(
  scheme_AA,
  scheme_NT,
  acp,
  aa_info,
  dna_codes_iupac,
  codons = codons,
  overwrite = T,
  internal = T
)



