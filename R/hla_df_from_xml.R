#' Prepare an HLA allele data frame from an XML file
#'
#' Reads allele information from an IPD-IMGT/HLA XML file. The input may be
#' uncompressed (`.xml`), gzip-compressed (`.xml.gz`), or ZIP-compressed
#' (`.xml.zip`).
#'
#' ZIP archives must contain a file named `hla.xml`, or exactly one XML file.
#'
#' @param file_path Path to an `.xml`, `.xml.gz`, or `.xml.zip` file.
#' @param lapply_fun Function used to process allele nodes. Suitable choices
#'   include [base::lapply()], `pbapply::pblapply`, and
#'   `parallel::mclapply`.
#' @param replace_none_pg Logical. Replace `"None"` in `p_group` and `g_group`
#'   with `allele_protein` and `allele_coding`, respectively.
#' @param ... Additional arguments passed to `lapply_fun`, such as `mc.cores`.
#' @param rm_hgg_entries filter entries with HGG-prefix in g_group. these are
#'  some kind of duplicates.
#' @param unique_exon2_3 filter for unique sequences in Exon 2-3
#' @param rm_intron_exon_bounds remove columns with Intron, Exon, UTR boundaries
#' to save memory
#' @param rev_comp_minus Logical; reverse complement `seq` and `seq_Exon2_3`
#'   for minus-strand genes B, C, DMA, DMB, DOA, DOB, DPA1, DQB1, DQB2,
#'   DRB1, and DRB5. Defaults to `FALSE`, retaining the XML orientation.
#'   When `TRUE`, retained exon, intron, and UTR coordinates are updated to
#'   refer to the reversed full sequence. A message reports either choice.
#'   The gene strand assignments follow the supplied GRCh38 annotation.
#' @return A data frame with one row per allele.
#' @export
#'
#' @examples
#' \dontrun{
#' hla <- hla_df_from_xml("hla.xml")
#' hla <- hla_df_from_xml("hla.xml.gz")
#' hla <- hla_df_from_xml("hla.xml.zip")
#' hla <- hla_df_from_xml("hla.xml.gz", rev_comp_minus = TRUE)
#'
#' tt <- hla_df_from_xml("/Volumes/CMS_SSD_2TB/hla.xml.gz", lapply_fun = parallel::mclapply, mc.cores = 8)
#'
#' hla <- hla_df_from_xml(
#'   "hla.xml.zip",
#'   lapply_fun = parallel::mclapply,
#'   mc.cores = parallel::detectCores()
#' )
#' }
hla_df_from_xml <- function(file_path,
                            lapply_fun = lapply,
                            replace_none_pg = TRUE,
                            rm_hgg_entries = T,
                            unique_exon2_3 = F,
                            rm_intron_exon_bounds = F,
                            rev_comp_minus = FALSE,
                            ...) {

  igsc:::.ensure_packages("xml2")

  if (length(file_path) != 1L || is.na(file_path) || !nzchar(file_path)) {
    stop("`file_path` must be a single, non-empty path.", call. = FALSE)
  }
  file_path <- path.expand(file_path)
  if (!file.exists(file_path)) {
    stop("File does not exist: ", file_path, call. = FALSE)
  }

  if (!is.logical(replace_none_pg) || length(replace_none_pg) != 1L || is.na(replace_none_pg)) {
    stop("`replace_none_pg` must be TRUE or FALSE.", call. = FALSE)
  }

  validate_logical(rev_comp_minus, "rev_comp_minus")

  lapply_fun <- match.fun(lapply_fun)
  document <- read_hla_xml(file_path)

  alleles <- xml2::xml_find_all(document, ".//*[local-name() = 'allele']", ns = character())

  if (!length(alleles)) {
    stop("The XML document contains no allele nodes.", call. = FALSE)
  }

  rows <- lapply_fun(alleles, read_child, ...)

  if (!is.list(rows)) {
    stop("`lapply_fun` must return a list.", call. = FALSE)
  }

  rows <- purrr::discard(rows, is.null)

  if (!length(rows)) {
    stop("No allele records could be parsed.", call. = FALSE)
  }

  df <- dplyr::bind_rows(rows)
  rownames(df) <- NULL

  if (rm_hgg_entries) {
    df <- dplyr::filter(df, !grepl("^HGG", g_group))
  }

  # Normalize to four allele fields while preserving expression suffixes,
  # e.g. HLA-A*01:01N -> HLA-A*01:01:01:01N.
  df$allele <- pad_hla_allele(df$allele)

  allele_name <- sub("^HLA-", "", df$allele)
  mic <- grepl("^MIC[^*]*\\*", allele_name)
  allele_name[mic] <- sub("^MIC", "", allele_name[mic])

  # Remove the fourth allele field and any expression suffix.
  df$allele_coding <- sub(":[[:digit:]]+[[:alpha:]]*$", "", df$allele)
  df$allele_coding <- sub("^HLA-", "", df$allele_coding)
  df$allele_coding <- sub("^MIC", "", df$allele_coding)

  fields <- strsplit(df$allele_coding, ":", fixed = TRUE)

  df$allele_group <- vapply(fields, function(x) x[[1L]], character(1))
  df$allele_protein <- vapply(fields, function(x) paste(x[seq_len(min(2L, length(x)))], collapse = ":"), character(1))
  df$seq_length <- nchar(df$seq)

  if (replace_none_pg) {
    replace_g <- !is.na(df$g_group) & df$g_group == "None"
    replace_p <- !is.na(df$p_group) & df$p_group == "None"

    df$g_group[replace_g] <- df$allele_coding[replace_g]
    df$p_group[replace_p] <- df$allele_protein[replace_p]
  }

  df$seq_Exon2_3 <- hla_get_cds(df, exons = c(2,3))
  df$seq_length_Exon2_3 <- nchar(df$seq_Exon2_3)

  minus_genes <- c("B", "C", "DMA", "DMB", "DOA", "DOB", "DPA1",
                   "DQB1", "DQB2", "DRB1", "DRB5")
  genes <- sub("[*].*$", "", sub("^HLA-", "", df$allele))
  minus <- genes %in% minus_genes

  if (rev_comp_minus) {
    for (column in c("seq", "seq_Exon2_3")) {
      rows <- which(minus & !is.na(df[[column]]))
      if (length(rows)) {
        df[[column]][rows] <- revcomp_dna(
          df[[column]][rows], fun = "Biostrings"
        )
      }
    }

    # Keep feature locations consistent with the reversed full sequence.
    boundary_columns <- grep("^Intron|^Exon|UTR", names(df), value = TRUE)
    for (column in boundary_columns) {
      rows <- which(minus & !is.na(df$seq_length) &
                      !is.na(df[[column]]) &
                      grepl("^[0-9]+_[0-9]+$", df[[column]]))
      if (length(rows)) {
        bounds <- strsplit(df[[column]][rows], "_", fixed = TRUE)
        starts <- as.integer(vapply(bounds, `[[`, character(1), 1L))
        ends <- as.integer(vapply(bounds, `[[`, character(1), 2L))
        df[[column]][rows] <- paste(
          df$seq_length[rows] - ends + 1L,
          df$seq_length[rows] - starts + 1L, sep = "_"
        )
      }
    }
    message("`rev_comp_minus = TRUE`: reverse complemented sequences for ",
            sum(minus), " minus-strand HLA alleles",
            if (any(minus)) paste0(" (", paste(unique(paste0("HLA-", genes[minus])),
                                               collapse = ", "), ")") else "",
            ".")
  } else {
    message("`rev_comp_minus = FALSE`: minus-strand HLA sequences were not ",
            "reverse complemented; retaining the XML orientation.")
  }

  if (unique_exon2_3) {
    df <- df[!duplicated(df$seq_Exon2_3),]
  }

  if (rm_intron_exon_bounds) {
    df <- df[,which(!grepl("^Intron|^Exon|UTR", names(df)))]
  }

  return(df)
}

# Read an XML document from .xml, .xml.gz, or .xml.zip.
read_hla_xml <- function(file_path) {
  lower_path <- tolower(file_path)

  if (grepl("\\.xml$", lower_path)) {
    return(xml2::read_xml(file_path))
  }

  if (grepl("\\.xml\\.gz$", lower_path)) {
    connection <- gzfile(file_path, open = "rb")
    on.exit(close(connection), add = TRUE)
    return(xml2::read_xml(connection))
  }

  if (grepl("\\.xml\\.zip$", lower_path)) {
    archive <- utils::unzip(file_path, list = TRUE)

    xml_members <- archive$Name[grepl("\\.xml$", archive$Name, ignore.case = TRUE)]
    preferred <- xml_members[tolower(basename(xml_members)) == "hla.xml"]

    member <- if (length(preferred) == 1L) {
      preferred
    } else if (length(xml_members) == 1L) {
      xml_members
    } else if (!length(xml_members)) {
      stop("The ZIP archive contains no XML file.", call. = FALSE)
    } else {
      stop(
        paste0("The ZIP archive contains multiple XML files and no unique ", "`hla.xml`: ", paste(xml_members, collapse = ", ")),
        call. = FALSE
      )
    }

    connection <- unz(file_path, member, open = "rb")
    on.exit(close(connection), add = TRUE)

    return(xml2::read_xml(connection))
  }

  stop("`file_path` must end in .xml, .xml.gz, or .xml.zip.", call. = FALSE)
}


# Parse a single allele node.
read_child <- function(x) {
  allele <- xml2::xml_attr(x, "name")

  if (is.na(allele) || !nzchar(allele)) {
    message("Encountered an allele node without a name.", call. = FALSE)
    return(NULL)
  }

  sequence_node <- xml2::xml_find_first(x, "./*[local-name() = 'sequence']", ns = character())

  if (is_xml_missing(sequence_node)) {
    sequence <- NA_character_
    features <- list()
  } else {
    nucleotide_node <- xml2::xml_find_first(sequence_node, "./*[local-name() = 'nucsequence']", ns = character())

    sequence <- if (is_xml_missing(nucleotide_node)) {
      NA_character_
    } else {
      gsub("[[:space:]]+", "", xml2::xml_text(nucleotide_node))
    }

    features <- xml2::xml_find_all(sequence_node, "./*[local-name() = 'feature']", ns = character())
  }

  result <- data.frame(
    allele = allele,
    seq = sequence,
    g_group = read_hla_group(x, "hla_g_group"),
    p_group = read_hla_group(x, "hla_p_group"),
    stringsAsFactors = FALSE
  )

  if (length(features)) {
    feature_names <- xml2::xml_attr(features, "name")

    keep <- !is.na(feature_names) & feature_names != "Translation"

    features <- features[keep]
    feature_names <- gsub("[[:space:]]+", "", feature_names[keep])

    for (i in seq_along(features)) {
      # Keep the first occurrence if a feature name is duplicated.
      if (!feature_names[[i]] %in% names(result)) {
        result[[feature_names[[i]]]] <-
          read_feature_bounds(features[[i]])
      }
    }
  }

  result
}


read_hla_group <- function(allele_node, group_name) {
  node <- xml2::xml_find_first(allele_node, sprintf("./*[local-name() = '%s']", group_name), ns = character())

  if (is_xml_missing(node)) {
    return("None")
  }

  attributes <- xml2::xml_attrs(node)

  value <- if ("name" %in% names(attributes)) {
    unname(attributes[["name"]])
  } else if (length(attributes)) {
    unname(attributes[[1L]])
  } else {
    trimws(xml2::xml_text(node))
  }

  if (!length(value) || is.na(value) || !nzchar(value)) {
    "None"
  } else {
    value
  }
}


read_feature_bounds <- function(feature) {
  coordinates <- xml2::xml_find_first(
    feature, "./*[local-name() = 'SequenceCoordinates']", ns = character()
  )
  if (is_xml_missing(coordinates)) {
    coordinates <- xml2::xml_find_first(
      feature, "./*[local-name() = 'coordinates']", ns = character()
    )
  }

  if (is_xml_missing(coordinates)) {
    return(NA_character_)
  }

  start <- xml2::xml_attr(coordinates, "start")
  end <- xml2::xml_attr(coordinates, "end")

  if (!is.na(start) && !is.na(end)) {
    return(paste(start, end, sep = "_"))
  }

  attributes <- unname(xml2::xml_attrs(coordinates))

  if (length(attributes) >= 2L) {
    paste(attributes[[1L]], attributes[[2L]], sep = "_")
  } else {
    NA_character_
  }
}


pad_hla_allele <- function(x) {
  result <- x
  valid <- !is.na(x)

  suffix <- ifelse(grepl("[NLSCAQ]$", x[valid]), sub("^.*([NLSCAQ])$", "\\1", x[valid]), "")

  stem <- ifelse(nzchar(suffix), substr(x[valid], 1L, nchar(x[valid]) - 1L), x[valid])

  colon_count <- nchar(gsub("[^:]", "", stem))
  missing_fields <- pmax.int(0L, 3L - colon_count)

  padding <- vapply(missing_fields, function(n) paste(rep(":01", n), collapse = ""), character(1))

  result[valid] <- paste0(stem, padding, suffix)
  result
}


is_xml_missing <- function(x) {
  length(x) == 0L || inherits(x, "xml_missing")
}


#' Extract and optionally translate concatenated exon sequences
#'
#' Extracts specified exons from genomic sequences, removes intervening
#' introns, and concatenates the exon sequences. The resulting nucleotide
#' sequence can optionally be restricted to a subsequence and translated.
#'
#' @param data A data frame containing a character column named `seq` and exon
#'   coordinate columns named `Exon1`, `Exon2`, etc. Coordinates must use the
#'   one-based inclusive format `"start_end"`.
#' @param exons An optional positive integer vector specifying the exons to
#'   extract. Exons are concatenated in the supplied order. If `NULL`, all
#'   available exons are used in numeric order.
#' @param cds_start An optional positive integer giving the first nucleotide
#'   to retain from the concatenated sequence.
#' @param cds_end An optional positive integer giving the last nucleotide
#'   to retain from the concatenated sequence.
#' @param translate A single logical value indicating whether the extracted
#'   sequence should be translated.
#' @param no.init.codon A logical value passed to [Biostrings::translate()].
#'   When Exon1 is missing and the reading frame is inferred, `TRUE` is used
#'   because the extracted sequence is an internal CDS fragment.
#' @param if.fuzzy.codon Controls how [Biostrings::translate()] handles fuzzy
#'   codons. The default, `"X"`, translates fuzzy codons to `"X"`.
#' @param missing_exons A character string specifying how missing requested
#'   exons are handled when `translate = FALSE`:
#'   \describe{
#'     \item{`"strict"`}{Return `NA` if any requested exon is missing
#'       (default).}
#'     \item{`"first"`}{Return `NA` if the first requested exon is missing;
#'       otherwise concatenate all available requested exons.}
#'     \item{`"leading"`}{Concatenate consecutive available requested exons
#'       up to the first missing exon. Return `NA` if the first requested
#'       exon is missing.}
#'   }
#'   Exon order is determined by the order supplied in `exons`.
#'   Ignored when `translate = TRUE` or `exons = NULL`.
#'
#' @return A character vector containing one nucleotide or amino-acid sequence
#'   per row of `data`.
#'
#' @details
#' A missing Exon1 is allowed. When `translate = TRUE` and Exon1 is missing,
#' all three possible reading frames are tested. Frames containing a stop codon
#' before the final translated position are rejected. Among acceptable frames,
#' a frame ending in a terminal stop codon is preferred; otherwise, the longest
#' translation is selected. Ties are resolved using the smallest nucleotide
#' offset and generate a warning.
#'
#' When `exons` is supplied and `translate = FALSE`, missing requested
#' exons are handled according to `missing_exons`. When `translate = TRUE`,
#' a row returns `NA` if any explicitly requested exon column or coordinate
#' is missing.
#'
#' When `exons = NULL`, missing trailing exon annotations are allowed.
#' However, a missing exon from Exon2 through the highest available exon
#' is treated as an internal gap and returns `NA` for that row.
#'
#' @export
#'
#' @examples
#' alleles <- data.frame(
#'   seq = "ATGAAAGGGCCCTAA",
#'   Exon1 = "1_6",
#'   Exon2 = "10_15"
#' )
#'
#' hla_get_cds(alleles)
#'
#' hla_get_cds(
#'   alleles,
#'   translate = TRUE,
#'   no.init.codon = FALSE
#' )
hla_get_cds <- function(data,
                        exons = NULL,
                        cds_start = NULL,
                        cds_end = NULL,
                        translate = FALSE,
                        no.init.codon = TRUE,
                        if.fuzzy.codon = "X",
                        missing_exons = c("strict", "first", "leading")) {

  if (translate) {
    igsc:::.ensure_package("Biostrings")
  }

  missing_exons <- match.arg(missing_exons)

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  if (!"seq" %in% names(data)) {
    stop("`data` must contain a column named `seq`.", call. = FALSE)
  }

  if (!is.character(data$seq)) {
    stop("`data$seq` must be a character vector.", call. = FALSE)
  }

  validate_logical(translate, "translate")
  validate_logical(no.init.codon, "no.init.codon")
  validate_position(cds_start, "cds_start")
  validate_position(cds_end, "cds_end")

  explicit_exons <- !is.null(exons)
  if (explicit_exons) {
    if (!is.numeric(exons) ||
        !length(exons) ||
        anyNA(exons) ||
        any(!is.finite(exons)) ||
        any(exons < 1) ||
        any(exons != floor(exons))) {
      stop(
        "`exons` must be NULL or a vector of positive integers.",
        call. = FALSE
      )
    }

    if (anyDuplicated(exons)) {
      stop("`exons` must not contain duplicates.", call. = FALSE)
    }
  }

  exon_cols <- grep("^Exon[0-9]+$", names(data), value = TRUE)

  if (!length(exon_cols)) {
    if (explicit_exons) {
      return(rep(NA_character_, nrow(data)))
    }

    stop("No exon columns were found.", call. = FALSE)
  }

  exon_numbers <- as.integer(sub("^Exon", "", exon_cols))
  exon_order <- order(exon_numbers)

  exon_cols <- exon_cols[exon_order]
  exon_numbers <- exon_numbers[exon_order]

  if (anyDuplicated(exon_numbers)) {
    stop("Duplicate exon numbers were found.", call. = FALSE)
  }

  if (explicit_exons) {
    exon_cols_req <- paste0("Exon", as.integer(exons))
  } else {
    exon_cols_req <- exon_cols
  }

  extract_one <- function(i) {
    sequence <- data$seq[[i]]

    # Create a complete coordinate vector so absent exon columns can also
    # be detected as internal gaps.
    maximum_exon <- max(c(exon_numbers, if (explicit_exons) as.integer(exons) else integer()))
    all_ranges <- stats::setNames(rep(NA_character_, maximum_exon), paste0("Exon", seq_len(maximum_exon)))
    available_columns <- intersect(names(all_ranges), exon_cols)
    all_ranges[available_columns] <- unlist(data[i, available_columns, drop = FALSE], use.names = FALSE)

    available <- !is.na(all_ranges) & nzchar(all_ranges)
    available_numbers <- which(available)

    requested_ranges <- all_ranges[exon_cols_req]
    requested_unavailable <- is.na(requested_ranges) |
      !nzchar(requested_ranges)

    if (explicit_exons && any(requested_unavailable)) {

      # Preserve existing behavior when translating.
      if (translate ||
          missing_exons == "strict" ||
          requested_unavailable[1L]) {
        return(NA_character_)
      }

      # Retain only consecutive available leading exons.
      if (missing_exons == "leading") {
        first_missing <- which(requested_unavailable)[1L]
        requested_ranges <- requested_ranges[seq_len(first_missing - 1L)]
      }
    }

    if (is.na(sequence) || !nzchar(sequence)) {
      stop("Missing or empty sequence in row ", i, ".", call. = FALSE)
    }

    if (!length(available_numbers)) {
      return(NA_character_)
    }

    # With exons = NULL, reject gaps in the complete annotated exon series.
    # With an explicit exon list, unrequested exons are outside the extraction
    # scope and must not affect the result.
    if (!explicit_exons) {
      highest_available <- max(available_numbers)
      required_internal <- if (highest_available >= 2L) {
        seq.int(2L, highest_available)
      } else {
        integer()
      }

      missing_internal <- required_internal[!available[required_internal]]

      if (length(missing_internal)) {
        return(NA_character_)
      }
    }

    exon1_missing <- !available[1L]
    requested_ranges <- requested_ranges[!is.na(requested_ranges) & nzchar(requested_ranges)]
    if (!length(requested_ranges)) {
      stop("No extractable exon sequence remains in row ", i, ".", call. = FALSE)
    }

    exon_sequences <- vapply(
      names(requested_ranges),
      function(exon_name) {
        range <- requested_ranges[[exon_name]]
        if (!grepl("^[0-9]+_[0-9]+$", range)) {
          stop("Invalid coordinate for ", exon_name, " in row ", i, ": ", range, ".", call. = FALSE)
        }

        coordinate <- as.integer(strsplit(range, "_", fixed = TRUE)[[1]])

        start <- coordinate[1]
        end <- coordinate[2]
        sequence_length <- nchar(sequence)

        if (start < 1L ||
            end < start ||
            end > sequence_length) {
          stop(
            "Coordinate ", range, " for ", exon_name,
            " is outside the sequence in row ", i,
            " (sequence length: ", sequence_length, ").",
            call. = FALSE
          )
        }

        substr(sequence, start, end)
      },
      character(1),
      USE.NAMES = TRUE
    )

    cds <- paste0(exon_sequences, collapse = "")

    from <- if (is.null(cds_start)) {
      1L
    } else {
      as.integer(cds_start)
    }

    to <- if (is.null(cds_end)) {
      nchar(cds)
    } else {
      as.integer(cds_end)
    }

    if (to < from || to > nchar(cds)) {
      stop(
        "Requested CDS positions ", from, "-", to,
        " are outside the concatenated sequence in row ", i,
        " (length: ", nchar(cds), ").",
        call. = FALSE
      )
    }

    cds <- substr(cds, from, to)

    if (!translate) {
      return(cds)
    }

    if (exon1_missing) {
      return(translate_inferred_frame(
        cds = cds,
        row_number = i,
        if.fuzzy.codon = if.fuzzy.codon
      ))
    }

    # if (nchar(cds) %% 3L != 0L) {
    #   stop(
    #     "Cannot translate row ", i, ": extracted sequence length ",
    #     nchar(cds), " is not divisible by three.",
    #     call. = FALSE
    #   )
    # }

    as.character(
      Biostrings::translate(
        Biostrings::DNAString(toupper(cds)),
        no.init.codon = no.init.codon,
        if.fuzzy.codon = if.fuzzy.codon
      )
    )
  }

  vapply(seq_len(nrow(data)), extract_one, character(1), USE.NAMES = FALSE)
}


validate_logical <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
}

validate_position <- function(x, name) {
  if (is.null(x)) {
    return(invisible(NULL))
  }

  if (!is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x) ||
      x < 1 ||
      x != floor(x)) {
    stop(
      "`", name, "` must be NULL or one positive integer.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

translate_inferred_frame <- function(cds, row_number,
                                     if.fuzzy.codon = "X") {
  translate_candidate <- function(offset) {
    available_length <- nchar(cds) - offset
    translated_width <- available_length -
      (available_length %% 3L)

    if (translated_width < 3L) {
      return(NULL)
    }

    candidate_dna <- substr(
      cds,
      offset + 1L,
      offset + translated_width
    )

    candidate_aa <- as.character(Biostrings::translate(
      Biostrings::DNAString(toupper(candidate_dna)),
      no.init.codon = TRUE,
      if.fuzzy.codon = if.fuzzy.codon))

    aa_letters <- strsplit(candidate_aa, "", fixed = TRUE)[[1]]

    stop_positions <- which(aa_letters == "*")
    terminal_position <- length(aa_letters)
    premature_stop <- any(stop_positions < terminal_position)
    terminal_stop <- (length(aa_letters) > 0L && aa_letters[[terminal_position]] == "*")

    list(
      offset = offset,
      aa = candidate_aa,
      length = length(aa_letters),
      premature_stop = premature_stop,
      terminal_stop = terminal_stop
    )
  }

  candidates <- lapply(0:2, translate_candidate)

  acceptable <- which(vapply(candidates, function(candidate) {
    !is.null(candidate) && !candidate$premature_stop
  }, logical(1)))

  if (!length(acceptable)) {
    stop("Cannot infer a reading frame in row ", row_number, ": all three frames contain a premature stop codon.", call. = FALSE)
  }

  terminal_candidates <- acceptable[vapply(
    candidates[acceptable],
    function(candidate) candidate$terminal_stop,
    logical(1)
  )]

  candidate_pool <- if (length(terminal_candidates)) {
    terminal_candidates
  } else {
    acceptable
  }

  candidate_lengths <- vapply(
    candidates[candidate_pool],
    function(candidate) candidate$length,
    integer(1))

  longest_candidates <- candidate_pool[candidate_lengths == max(candidate_lengths)]

  candidate_offsets <- vapply(
    candidates[longest_candidates],
    function(candidate) candidate$offset,
    integer(1))

  selected <- longest_candidates[which.min(candidate_offsets)]

  if (length(candidate_pool) > 1L) {
    warning(
      "Multiple acceptable reading frames were found in row ",
      row_number, "; selected nucleotide offset ",
      candidates[[selected]]$offset, ".",
      call. = FALSE
    )
  }

  candidates[[selected]]$aa
}

#' Prepare a data frame from a xml file containing hla allele information
#'
#' The xml file required for this function may be downloaded from the GitHub repository of the IMGT/HLA organization:
#' https://github.com/ANHIG/IMGTHLA/blob/Latest/xml/hla.xml.zip. The function then creates a dataframe from this xml
#' which can be used subsequently to match reads of HLA-loci from bulk or single cell RNA seq. By default the sequence
#' of the 2nd + 3rd exon are returned in an extra column as these will most likely be used to infer the HLA type in case of MHC-I.
#'
#' HLA nomenclature: http://hla.alleles.org/nomenclature/naming.html
#'
#' @param file_path path to the xml file, may be in zipped format
#' @param lapply_fun function name without quotes; lapply, pbapply::pblapply or parallel::mclapply are suggested
#' @param replace_none_pg replace "None" in p_group and g_group with allele_protein and allele_coding, respectively
#' @param ... additional argument to the lapply function; e.g. mc.cores may be passed when parallel::mclapply is chosen above
#'
#' @return a data frame
#' @export
#'
#' @examples
#' \dontrun{
#' hla_df_from_xml(file_path = "path/hla.xml", lapply_fun = parallel::mclapply,
#' mc.cores = parallel::detectCores())
#' }
hla_df_from_xml_legacy <- function(file_path,
                                   lapply_fun = lapply,
                                   replace_none_pg = T,
                                   ...) {

  igsc:::.ensure_package("xml2")

  if (grepl("zip$", file_path)) {
    utils::unzip(file_path, exdir = tempdir())
    file_path <- file.path(tempdir(), "hla.xml")
  }

  lapply_fun <- match.fun(lapply_fun)
  children <- xml2::xml_children(xml2::xml_child(xml2::read_xml(file_path)))
  df <- dplyr::bind_rows(lapply_fun(children, read_child_legacy, ...))
  rownames(df) <- NULL

  df$allele <- unlist(lapply(df$allele, function(x) {
    while(stringr::str_count(x, ":") < 3) {
      x <- paste0(x, ":01")
    }
    return(x)
  }))

  df$prefix <- substr(df$allele, 1,3)
  df$gene <- stringr::str_sub(stringr::str_extract(df$allele, "-.{1,}\\*"), 2, -2)
  df$gene[which(is.na(df$gene))] <- substr(gsub("-", "", df$allele[which(is.na(df$gene))]), 4,4) # for MIC

  df$allele_coding <- gsub(":[[:digit:]]{2}[[:alpha:]]{0,}$", "", df$allele)
  df$allele_coding <- gsub("MIC", "", gsub("HLA-", "", df$allele_coding))
  df$allele_group <- sapply(strsplit(df$allele_coding, ":"), "[", 1)
  df$allele_protein <- paste0(df$allele_group, ":", sapply(strsplit(df$allele_coding, ":"), "[", 2))
  df$seq_length <- nchar(df$seq)

  df$seq_Exon2_3 <- substr(df$seq, as.numeric(sapply(strsplit(df$Exon2, "_"), "[", 1)), as.numeric(sapply(strsplit(df$Exon3, "_"), "[", 2)))
  df$seq_length_Exon2_3 <- nchar(df$seq_Exon2_3)

  if (replace_none_pg) {
    df$g_group <- ifelse(df$g_group == "None", df$allele_coding, df$g_group)
    df$p_group <- ifelse(df$p_group == "None", df$allele_protein, df$p_group)
  }

  return(df)
}

read_child_legacy <- function(x) {
  cc <- xml2::xml_children(x)
  attrs <- xml2::xml_attrs(x)
  tryCatch({
    seq <- as.character(xml2::xml_contents(xml2::xml_children(cc[[which(xml2::xml_name(cc) == "sequence")]]))[1])
    g_group <- xml2::xml_attrs(cc[[which(xml2::xml_name(cc) == "hla_g_group")]])
    p_group <- xml2::xml_attrs(cc[[which(xml2::xml_name(cc) == "hla_p_group")]])

    # features
    ff <- xml2::xml_children(cc[[which(xml2::xml_name(cc) == "sequence")]])[which(xml2::xml_name(xml2::xml_children(cc[[which(xml2::xml_name(cc) == "sequence")]])) == "feature")]
    type <- sapply(xml2::xml_attrs(ff), function(x) x[["name"]])
    bounds <- sapply(ff, function(x) xml2::xml_attrs(xml2::xml_child(x, 1)))[which(type != "Translation")]
    bounds <- sapply(bounds, function(x) paste(x, collapse = "_"))
    type <- gsub(" ", "", (type[which(type != "Translation")]))
    df <- data.frame(allele = attrs[["name"]], seq = seq, g_group = g_group, p_group = p_group)
    df <- cbind(df, tidyr::pivot_wider(data.frame(type, bounds), names_from = type, values_from = bounds))
    return(df)
  }, error = function(e) {
    return(NULL)
  })
}


#' Translate unique HLA protein sequences from XML
#'
#' Extracts coding DNA sequences (CDS) from an HLA XML file, translates
#' them into amino acid sequences, and identifies unique combinations
#' of HLA protein allele names and protein sequences.
#'
#' @param hla_xml_path A character string specifying the path to the HLA
#'   XML file.
#' @param savepath A character string specifying the optional output file
#'   path. Supported file formats are RDS (`.rds`) and TSV (`.tsv`).
#'   If no file extension is provided, `.rds` is appended automatically.
#'   Defaults to `NULL`, in which case no file is saved.
#'
#' @details
#' Only alleles with non-missing sequences for exons 1 through 4 are
#' retained. Missing CDS and duplicate CDS–allele combinations are removed
#' before translation. Incomplete terminal codons are trimmed.
#'
#' @return A data frame containing the following columns:
#' \describe{
#'   \item{allele_protein}{HLA protein-level allele name.}
#'   \item{protein}{Translated amino acid sequence.}
#' }
#' Each row represents a unique combination of allele name and protein
#' sequence.
#'
#' @examples
#' \dontrun{
#' hla_translate_unique_protein("hla.xml")
#' hla_translate_unique_protein("hla.xml", savepath = "hla_proteins.rds")
#' hla_translate_unique_protein("hla.xml", savepath = "hla_proteins.tsv")
#'
#' hla_translate_unique_protein("~/hla.xml.gz",
#'                              savepath = "~/igsc/inst/extdata/hlaprotein.rds")
#'
#'   # |gene |mhc_class | n_exons|
#'   # |:----|:---------|-------:|
#'   # |A    |I         |       8|
#'   # |B    |I         |       8|
#'   # |C    |I         |       8|
#'   # |E    |I         |       8|
#'   # |F    |I         |       7|
#'   # |G    |I         |       6|
#'   # |DRB1 |II        |       6|
#'   # |DRB3 |II        |       6|
#'   # |DRB4 |II        |       6|
#'   # |DRB5 |II        |       6|
#'   # |DQB1 |II        |       6|
#'   # |DMB  |II        |       6|
#'   # |DOB  |II        |       6|
#'   # |DPB1 |II        |       5|
#'   # |DMA  |II        |       5|
#'   # |DOA  |II        |       5|
#'   # |DRA  |II        |       4|
#'   # |DPA1 |II        |       4|
#'   # |DQA1 |II        |       4|
#'}
#' @export
hla_translate_unique_protein <- function(hla_xml_path,
                                         savepath = NULL) {

  hla <- hla_df_from_xml(hla_xml_path)

  hla <- dplyr::filter(hla, !is.na(Exon1) & !is.na(Exon2) & !is.na(Exon3) & !is.na(Exon4))
  hla$cds <- hla_get_cds(hla)

  hla <- hla |>
    tidyr::drop_na(cds) |>
    dplyr::distinct(cds, allele_protein)
  hla$protein <- translate2(hla$cds, incomplete = "trim")

  hla <- dplyr::distinct(hla, allele_protein, protein)

  if (!is.null(savepath)) {
    ext <- tolower(tools::file_ext(savepath))

    if (ext == "") {
      savepath <- paste0(savepath, ".rds")
      ext <- "rds"
    }

    switch(
      ext,
      rds = brathering::saverds2(hla, savepath, compression = 9),
      tsv = vroom::vroom_write(hla, savepath),
      stop(
        sprintf("Unsupported file extension '.%s'. Use '.rds' or '.tsv'.", ext),
        call. = FALSE
      )
    )
  }

  return(hla)
}

