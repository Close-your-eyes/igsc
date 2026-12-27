#' Align multiple pattern sequences to one subject
#'
#' Align each pattern independently to a common subject with
#' [pwalign::pairwiseAlignment()], combine the individual alignments into wide
#' and long data frames, and create an alignment plot. This is useful for
#' visualizing where multiple features align along one reference sequence.
#'
#' Character and XStringSet inputs are converted to DNA, RNA, or amino-acid
#' string sets before alignment. Missing subject and pattern names are generated,
#' and duplicate pattern names are made unique. A list of multi-sequence pattern
#' groups is also accepted; group members are displayed on the same plot row.
#'
#' Alignments that introduce gaps into the subject require special handling when
#' another pattern overlaps the gap. By default, an unhandled overlap raises an
#' error. Such patterns can instead be removed with
#' `rm_indel_inducing_pattern = TRUE`, or experimental truncation can be enabled
#' with `fix_subject_indels = TRUE`. Alignment modes also differ in how they
#' trim input sequences and introduce gaps; `"local-global"` is often useful
#' when gaps in the subject should be avoided.
#'
#' @param subject One subject sequence supplied as a character vector of length
#'   one or a length-one `DNAStringSet`, `RNAStringSet`, or `AAStringSet`. A
#'   missing name is replaced with `"subject"`.
#' @param patterns Pattern sequences supplied as a character vector, a
#'   `DNAStringSet`, `RNAStringSet`, or `AAStringSet`, or a list containing such
#'   objects. A list with multi-sequence elements is treated as named pattern
#'   groups; unnamed groups and patterns receive generated names.
#' @param type Alignment mode passed to [pwalign::pairwiseAlignment()]: one of
#'   `"global-local"`, `"global"`, `"local"`, `"overlap"`, or
#'   `"local-global"`.
#' @param max_mismatch `NA` or a non-negative integer. For DNA input, retain only
#'   patterns found in the subject with at most this many mismatches before
#'   computing pairwise alignments. Patterns containing non-DNA characters are
#'   removed during this filtering step and returned separately. This filter
#'   does not apply to amino-acid or RNA input.
#' @param order_patterns Logical; order ungrouped patterns by the start of their
#'   aligned subject range in the long data and plot. Otherwise, preserve their
#'   original order.
#' @param fix_subject_indels Logical; experimentally truncate patterns when a
#'   subject gap induced by one alignment overlaps another pattern's subject
#'   range, then recalculate the alignments.
#' @param rm_indel_inducing_pattern Logical; remove patterns whose alignment
#'   introduces a gap in the subject. Removed sequences are returned in
#'   `pattern_indel_inducing`.
#' @param seq_type Optional sequence type, either `"NT"` or `"AA"`. When
#'   `NULL`, the type is inferred from the characters in `subject` and
#'   `patterns`. Nucleotide input containing `U` is represented as RNA.
#' @param return_max_mismatch_info_only Logical; return mismatch-filtering
#'   information immediately, without calculating alignments, data frames, or a
#'   plot. This is primarily useful when `max_mismatch` is not `NA`.
#' @param compare_seq_df_wide_args Named list of arguments passed to
#'   [compare_seq_df_wide()] when preparing the long plotting data.
#' @param pair_aln_args Named list of additional arguments passed to
#'   [pwalign::pairwiseAlignment()]. `subject`, `pattern`, and `type` are
#'   supplied by `pwalign_multi()`.
#' @param aln_plot_args Named list of additional arguments passed to
#'   `aln_plot()` when creating the plot.
#' @param order_subject_ranges Logical; order the returned `subject_ranges` list
#'   by increasing start position. This does not control plot order; use
#'   `order_patterns` for that.
#' @param verbose Logical; emit informational messages about inferred sequence
#'   types, duplicate patterns, mismatch filtering, and indels.
#'
#' @return Unless `return_max_mismatch_info_only = TRUE`, a named list with:
#'   \describe{
#'     \item{data}{Long-format alignment data used for plotting.}
#'     \item{plot}{The generated ggplot alignment object.}
#'     \item{subject_limits}{The minimum and maximum aligned subject positions.}
#'     \item{data_wide}{Wide-format combined subject and pattern alignment data.}
#'     \item{pairwise_alignments}{The underlying pairwise-alignment object.}
#'     \item{subject_ranges}{A named list of aligned subject-position vectors,
#'       one per retained pattern.}
#'     \item{pattern_invalid}{Patterns removed during DNA mismatch filtering
#'       because they contained unsupported characters, or `NULL`.}
#'     \item{pattern_indel_inducing}{Patterns removed because they introduced
#'       subject gaps, or `NULL`.}
#'     \item{pattern_mismatching}{A named list recording patterns found at each
#'       mismatch threshold, or `NULL` when mismatch filtering was not used.}
#'   }
#'   With `return_max_mismatch_info_only = TRUE`, a two-element list containing
#'   `patterns_invalid` and `pattern_mismatching` is returned instead.
#' @export
#'
#' @examples
#' subject <- Biostrings::DNAStringSet(
#'   stats::setNames("AAAACCCCTTTTGGGGAACCTTCC", "subject")
#' )
#' patterns <- Biostrings::DNAStringSet(stats::setNames(
#'   c("TTCC", "CCCC", "TTTT", "GGGG", "AAAA"),
#'   paste0("pattern_", 1:5)
#' ))
#'
#' alignments <- pwalign_multi(subject = subject, patterns = patterns)
#' alignments$data
#' alignments$plot
#'
#' alignments_ordered <- pwalign_multi(
#'   subject = subject,
#'   patterns = patterns,
#'   order_patterns = TRUE,
#'   compare_seq_df_wide_args = list(
#'     match_symbol = ".",
#'     change_nonref = TRUE,
#'     nonref_mismatch_as = "base",
#'     change_ref = FALSE,
#'     ref_mismatch_as = "base",
#'     insertion_as = "base"
#'   )
#' )
pwalign_multi <- function(subject,
                          patterns,
                          type = c(
                            "local-global",
                            "global-local",
                            "global",
                            "local",
                            "overlap"
                          ),
                          max_mismatch = NA,
                          order_patterns = F,
                          fix_subject_indels = F,
                          rm_indel_inducing_pattern = F,
                          seq_type = NULL,
                          return_max_mismatch_info_only = F,
                          compare_seq_df_wide_args = list(
                            match_symbol = ".",
                            change_nonref = T,
                            nonref_mismatch_as = "base",
                            change_ref = T,
                            ref_mismatch_as = "base",
                            insertion_as = "base",
                            rm_pure_NA_non_ref = F
                          ),
                          pair_aln_args = list(),
                          aln_plot_args = list(
                            add_length_suffix = T,
                            pattern_lim_size = 2,
                            verbose = F
                          ),
                          order_subject_ranges = F,
                          verbose = T) {

  ## if a pattern has no mismatches, or only a maximum number of them, then could be used to find multiple matches
  # restrict that to type = "local" or type = "global-local"
  #y <- joined_TCR_data[19,"values"]
  #y <- "GCGGCCGCGCCACCATGGACTCCTGGACCCTCTGCTGTGTGTCCCTTTGCATCCTGGTAGCAAAGCACACAGATGCTGGAGTTATCCAGTCACCCCGGCACGAGGTGACAGAGATGGGACAAGAAGTGACTCTGAGATGTAAACCAATTTCAGGACACGACTACCTTTTCTGGTACAGACAGACCATGATGCGGGGACTGGAGTTGCTCATTTACTTTAACAACAACGTTCCGATAGATGATTCAGGGATGCCCGAGGATCGATTCTCAGCTAAGATGCCTAATGCATCATTCTCCACTCTGAAGATCCAGCCCTCAGAACCCAGGGACTCAGCTGTGTACTTCTGTGCCAGCCGGGGCGGGGACAATGAGCAGTTCTTCGGGCCAGGGACACGGCTCACCGTGCTAGAGGATCTGAGAAATGTGACTCCACCCAAGGTCTCCTTGTTTGAGCCATCAAAAGCAGAGATTGCAAACAAACAAAAGGCTACCCTCGTGTGCTTGGCCAGGGGCTTCTTCCCTGACCACGTGGAGCTGAGCTGGTGGGTGAATGGCAAGGAGGTCCACAGTGGGGTCTGCACGGACCCTCAGGCCTACAAGGAGAGCAATTATAGCTACTGCCTGAGCAGCCGCCTGAGGGTCTCTGCTACCTTCTGGCACAATCCTCGAAACCACTTCCGCTGCCAAGTGCAGTTCCATGGGCTTTCAGAGGAGGACAAGTGGCCAGAGGGCTCACCCAAACCTGTCACACAGAACATCAGTGCAGAGGCCTGGGGCCGAGCAGACTGTGGAATCACTTCAGCATCCTATCATCAGGGGGTTCTGTCTGCAACCATCCTCTATGAGATCCTACTGGGGAAGGCCACCCTATATGCTGTGCTGGTCAGTGGCCTGGTGCTGATGGCCATGGTCAAGAAAAAAAATTCCGGCAGCGGCGCCACCAACTTCAGCCTGCTGAAGCAGGCCGGCGACGTGGAAGAGAACCCCGGGCCCATGGAAACTCTCCTGGGAGTGTCTTTGGTGATTCTATGGCTTCAACTGGCTAGGGTGAACAGTCAACAGGGAGAAGAGGATCCTCAGGCCTTGAGCATCCAGGAGGGTGAAAATGCCACCATGAACTGCAGTTACAAAACTAGTATAAACAATTTACAGTGGTATAGACAAAATTCAGGTAGAGGCCTTGTCCACCTAATTTTAATACGTTCAAATGAAAGAGAGAAACACAGTGGAAGATTAAGAGTCACGCTTGACACTTCCAAGAAAAGCAGTTCCTTGTTGATCACGGCTTCCCGGGCAGCAGACACTGCTTCTTACTTCTGTGCTACGAAAGATGGCCAGAAGCTGCTCTTTGCAAGGGGAACCATGTTAAAGGTGGATCTTAACATCCAGAACCCAGAACCTGCTGTGTACCAGTTAAAAGATCCTCGGTCTCAGGACAGCACCCTCTGCCTGTTCACCGACTTTGACTCCCAAATCAATGTGCCGAAAACCATGGAATCTGGAACGTTCATCACTGACAAATGCGTGCTGGACATGAAAGCTATGGATTCCAAGAGCAATGGGGCCATTGCCTGGAGCAACCAGACAAGCTTCACCTGCCAAGATATCTTCAAAGAGACCAACGCCACCTACCCCAGTTCAGACGTTCCCTGTGATGCCACGTTGACTGAGAAAAGCTTTGAAACAGATATGAACCTAAACTTTCAAAACCTGTCAGTTATGGGACTCCGAATCCTCCTGCTGAAAGTAGCCGGATTTAACCTGCTCATGACGCTGAGGCTGTGGTCCAGTTGAGAATTC"
  #tt <- Biostrings::matchPattern(subject = y, max.mismatch=2, pattern = Biostrings::DNAString(igsc::read_fasta(system.file("extdata", "TCR_cassette_elements.fasta", package = "igsc"))[["Kozak_sequence"]]))
  #Biostrings::countPattern(subject = y, pattern = Biostrings::DNAString(igsc::read_fasta(system.file("extdata", "TCR_cassette_elements.fasta", package = "igsc"))[["Kozak_sequence"]]))


  # have optionally pattern removed that have (i) mismatches, or (ii) do not align full length ?!

  ## obtain sequences of pattern and subject with gap correction etc differently?
  #nchar(as.character(pa@subject))
  #nchar(as.character(pa@pattern))

  # how to use IRanges?
  #IRanges::IRanges(subject.ranges[[1]])

  # remove pattern that do not align full length?

  igsc:::.ensure_packages(c("Biostrings", "brathering", "pwalign"))

  type <- rlang::arg_match(type)

  c(subject, patterns, seq_type, original_names, pattern_original_order, pattern_groups) %<-%
    prep_subject_and_patterns(subject = subject,
                              patterns = patterns,
                              seq_type = seq_type,
                              verbose = verbose)

  # check for non-DNA characters first
  c(patterns, pattern_mismatching_return, patterns_invalid, max_mismatch) %<-%
    check_for_invalid_chars(subject = subject,
                            patterns = patterns,
                            max_mismatch = max_mismatch)
  if (return_max_mismatch_info_only) {
    return(list(patterns_invalid = patterns_invalid,
                pattern_mismatching = pattern_mismatching_return))
  }

  # calculate all alignments
  # fastDoCall does not work here, maybe due to method written in C
  pa <- do.call(pwalign::pairwiseAlignment, args = c(list(
    subject = subject,
    pattern = patterns,
    type = type
  ),
  pair_aln_args))

  # make pa a list once and then iterate over list entries with purrr/furrr which is quicker!
  # use multiple threads to speed up?!
  # pal <- stats::setNames(as.list(pa), patnames(patterns)terns.names)
  # pal <- stats::setNames(purrr::flatten(parallel::mclapply(split(c(1:length(pa)), ceiling(seq_along(c(1:length(pa)))/10)), function(x) as.list(pa[x]), mc.cores = parallel::detectCores()-1)), names(patterns))

  c(pa, patterns, pattern_indel_inducing, subject_inds_indel) %<-%
    check_for_indel_induction(pa = pa,
                              patterns = patterns,
                              max_mismatch = max_mismatch,
                              rm_indel_inducing_pattern = rm_indel_inducing_pattern)

  c(pa, patterns, subject_indels, indel_ranges) %<-%
    check_for_overlapping_indels(pa = pa,
                                 patterns = patterns,
                                 subject_inds_indel = subject_inds_indel,
                                 fix_subject_indels = fix_subject_indels,
                                 pair_aln_args = pair_aln_args,
                                 type = type,
                                 subject = subject)

  # subject.ranges are defined herein
  # here also overlapping subject.ranges within groups are checked for
  c(subject.ranges, pa) %<-%
    order_pa_and_check_groups(pa = pa, pattern_groups = pattern_groups)

  # Gap rows were computed before sorting; remap their alignment indices once.
  if (!is.null(subject_indels)) {
    subject_indels$group <- match(subject_indels$pattern_name,
                                  pa@pattern@unaligned@ranges@NAMES)
  }
  df <- paste_subject_seq(subject = subject, gaps = subject_indels)

  # pattern_order is defined here
  c(df, subject_indels) %<-%
    paste_patterns_to_subject(subject_indels = subject_indels,
                              pa = pa,
                              df = df)


  if (!is.null(pattern_groups)) {
    aln_plot_args <- c(aln_plot_args, list(y_group_col = "pattern.group"))
  }
  # fix aln_plot_args: remove duplicate args
  # write original names into alignments; when the object cycles through C-code (with altered names) certain symbols (maybe like asterisk (*)) may cause problems.
  pa@pattern@unaligned@ranges@NAMES <- original_names[pa@pattern@unaligned@ranges@NAMES]

  df2 <- prep_df_for_algnmt_plot(df = df,
                                 subject_name = names(subject),
                                 pattern_names = names(patterns),
                                 original_names = original_names,
                                 order_patterns = order_patterns,
                                 subject.ranges = subject.ranges,
                                 pattern_order = pattern_original_order,
                                 pattern_groups = pattern_groups,
                                 compare_seq_df_wide_args)

  if (!"subject_name" %in% names(aln_plot_args)) {
    aln_plot_args[["subject_name"]] <- unname(original_names[1])
  }
  plot <- Gmisc::fastDoCall(aln_plot, args = c(list(aln = df2,
                                                    aln_type = seq_type,
                                                    pairwise_alignment = pa),
                                               aln_plot_args))


  # c(min(sapply(names(patterns), function(x) min(df[which(!is.na(df[,x,drop=T])),c("subject.position", x)][,"subject.position",drop=T])), na.rm = T), max(sapply(names(patterns), function(x) max(df[which(!is.na(df[,x,drop=T])),c("subject.position", x)][,"subject.position",drop=T])), na.rm = T)),
  # c(min(sapply(subject.ranges, min), na.rm = T), max(sapply(subject.ranges, max), na.rm = T))
  # alignment can be so bad, that these two information do not match
  return(list(data = df2,
              plot = plot,
              subject_limits = c(min(sapply(subject.ranges, min), na.rm = T), max(sapply(subject.ranges, max), na.rm = T)),
              data_wide = df,
              pairwise_alignments = pa,
              subject_ranges = if (order_subject_ranges) {subject.ranges[order(sapply(subject.ranges, min))]} else {subject.ranges},
              pattern_invalid = patterns_invalid,
              pattern_indel_inducing = pattern_indel_inducing,
              pattern_mismatching = pattern_mismatching_return))
}


prep_df_for_algnmt_plot <- function(df,
                                    subject_name,
                                    pattern_names,
                                    original_names,
                                    order_patterns,
                                    subject.ranges,
                                    pattern_order,
                                    pattern_groups,
                                    compare_seq_df_wide_args) {

  # gap
  # match
  # mismatch
  # insertion


  df <- Gmisc::fastDoCall(compare_seq_df_wide,
                          args = c(compare_seq_df_wide_args,
                                   list(df = df,
                                        ref = subject_name,
                                        pos_col = "position",
                                        return_as_long = T)))
  # original names restored
  df <- dplyr::mutate(df, seq.name = original_names[seq.name])

  names(subject.ranges) <- unname(original_names[pattern_names][names(subject.ranges)])

  if (is.null(pattern_groups)) {
    ## no groups - order single pattern
    ## can always be done, with or w/o groups ??
    if (order_patterns) {
      pattern_lvls <- names(sort(purrr::map_int(subject.ranges, min)))
    } else {
      pattern_lvls <- unname(original_names[pattern_names]) # [order(pattern_order)] #pattern_order
    }
    df <- dplyr::mutate(df, seq.name = factor(seq.name,
                                              levels = c(unname(original_names[subject_name]),
                                                         pattern_lvls)))
  } else {
    # order groups not single pattern
    order_df <- utils::stack(pattern_groups) |>
      dplyr::rename("group" = values) |>
      dplyr::mutate(ind = as.character(ind)) |>
      dplyr::left_join(utils::stack(purrr::map_int(subject.ranges, min)) |>
                         dplyr::rename("min" = values) |>
                         dplyr::mutate(ind = as.character(ind)), by = "ind") |>
      dplyr::mutate(min = brathering::pad_num_in_str(as.character(min)))
    pattern_order <- names(sort(purrr::map_chr(split(order_df$min, order_df$group), paste, collapse = "")))

    pattern_groups <- c(purrr::set_names(subject_name), pattern_groups)
    df$pattern.group <- unname(pattern_groups[df$seq.name])
    df$pattern.group <- factor(df$pattern.group, levels = c(subject_name, pattern_order))
  }

  return(df)
}



prep_subject_and_patterns <- function(subject,
                                      patterns,
                                      seq_type,
                                      verbose) {

  if (length(subject) > 1) {
    stop("Please provide only one subject as DNAString, DNAStringSet or character.")
  }
  if (is.list(subject)) {
    stop("Please provide one subject only.")
  }

  if (is.list(patterns)) {
    if (all(!sapply(patterns, methods::is, class2 = "RNAStringSet")) && all(!sapply(patterns, methods::is, class2 = "DNAStringSet")) && all(!sapply(patterns, methods::is, class2 = "AAStringSet")) && all(!sapply(patterns, methods::is, class2 = "character"))) {
      stop("patterns has to be a XStringSet or character vector.")
    }
  } else {
    if (!methods::is(patterns, "RNAStringSet") && !methods::is(patterns, "DNAStringSet") && !methods::is(patterns, "AAStringSet") && !methods::is(patterns, "character")) {
      stop("patterns has to be a XStringSet or character vector.")
    }
  }
  if (!methods::is(subject, "RNAStringSet") && !methods::is(subject, "DNAStringSet") && !methods::is(subject, "AAStringSet") && !methods::is(subject, "character")) {
    stop("subject has to be a XStringSet or character vector.")
  }

  # handle list of patterns
  pattern_groups <- NULL
  # why was && length(patterns) > 1 needed? why not have one pattern group only?
  if (is.list(patterns) && !all(lengths(patterns) == 1)) { # && length(patterns) > 1
    # renaming patterns okay as only groups are relevant
    patterns <- patterns[which(!sapply(patterns, is.null))]
    patterns <- patterns[which(!sapply(sapply(patterns, is.na, simplify = F), all))]
    patterns <- lapply(patterns, function(x) x[which(!is.na(x))])
    patterns <- lapply(patterns, as.character)
    if (is.null(names(patterns))) {
      names(patterns) <- paste0("Group_", seq_along(patterns))
    }
    for (i in names(patterns)) {
      names(patterns[[i]]) <- paste0(i, "___", seq_along(patterns[[i]]))
    }
    pattern_groups <- lapply(patterns, names)
    pattern_groups <- stats::setNames(as.character(utils::stack(pattern_groups)$ind), utils::stack(pattern_groups)$values)
    patterns <- purrr::list_c(patterns)

    # patterns_list <- patterns
    # # will this be slow for many patterns? - is needed if list of DNAStringsSets - very hypothetical; maybe restrict what data types can be passed as patterns
    #
    # patterns <- unlist(lapply(patterns_list, as.character))
    # # patterns <- unlist(lapply(names(patterns_list), function(n) {
    # #   stats::setNames(patterns_list[[n]], paste(n, names(patterns_list[[n]]), sep = "___"))
    # # }))

  } else if (is.list(patterns) && all(lengths(patterns) == 1)) { # && length(patterns) > 1

    # each list entry if length = 1
    patterns <- unlist(patterns)

  } else if (is.list(patterns)) {

    patterns <- patterns[[1]]
    if (is.null(patterns) || all(is.na(patterns))) {
      stop("patterns is NULL or NA.")
    }

  }

  if (verbose) {
    if (anyDuplicated(patterns)) {
      ## less informative for grouped patterns
      message("pattern at these indices are duplicates: ", paste(which(duplicated(patterns)), collapse = ", "))
    }
  }

  ## pull seqs from subject and patterns, then run guess_type
  unique_letters <- unique(toupper(c(unlist(strsplit(as.character(subject), "")), unlist(strsplit(as.character(patterns), "")))))
  if (is.null(seq_type)) {
    seq_type <- igsc:::guess_type(unique_letters)
  } else {
    seq_type <- match.arg(seq_type, c("NT", "AA"))
  }

  if (seq_type == "NT") {
    if ("U" %in% unique_letters) {
      if (!methods::is(patterns, "RNAStringSet")) {
        patterns <- Biostrings::RNAStringSet(patterns)
      }
      if (!methods::is(subject, "RNAStringSet")) {
        subject <- Biostrings::RNAStringSet(subject)
      }
    } else {
      if (!methods::is(patterns, "DNAStringSet")) {
        patterns <- Biostrings::DNAStringSet(patterns)
      }
      if (!methods::is(subject, "DNAStringSet")) {
        subject <- Biostrings::DNAStringSet(subject)
      }
    }
  } else if (seq_type == "AA") {
    if (!methods::is(patterns, "AAStringSet")) {
      patterns <- Biostrings::AAStringSet(patterns)
    }
    if (!methods::is(subject, "AAStringSet")) {
      subject <- Biostrings::AAStringSet(subject)
    }
  }

  if (is.null(names(subject))) {
    names(subject) <- "subject"
  }

  if (is.null(names(patterns))) {
    names(patterns) <- paste0("pattern_", seq(1,length(patterns)))
  }
  names(patterns) <- make.unique(names(patterns))

  # TODO:
  # do not allow certain names for subject or pattern?
  # e.g. no pattern name identical to subject name
  # or pattern name != "subject" if no subject name is given
  # or seq or position or subject.position - check data frame from later below



  ## save original names for replacement later
  ### avoid using names from pa then
  original_names <- c(names(subject), names(patterns))
  names(subject) <- make.names(names(subject))
  names(patterns) <- make.names(names(patterns), unique = TRUE)
  names(original_names) <- c(names(subject), names(patterns))

  # save original order in case filterings below shuffles it
  pattern_original_order <- names(patterns)

  return(list(subject = subject,
              patterns = patterns,
              seq_type = seq_type,
              original_names = original_names,
              pattern_original_order = pattern_original_order,
              pattern_groups = pattern_groups))
}


check_for_invalid_chars <- function(subject,
                                    patterns,
                                    max_mismatch) {

  if (!is.na(max_mismatch) && max_mismatch < 0) {
    message("max_mismatch has to be NA or >= 0. Is set to NA now.")
    max_mismatch <- NA
  }

  patterns_invalid <- NULL
  pattern_mismatching_return <- NULL
  if (!is.na(max_mismatch) && methods::is(subject, "DNAStringSet") && methods::is(patterns, "DNAStringSet")) {
    if (grepl("[^ACTGU]", subject)) {
      message("subject contains non-DNA or non-RNA characters. To check for max_mismatch currenly only ACTGU are allowed. max_mismatch is now set to NA.")
      return(list(patterns = patterns,
                  pattern_mismatching_return = NULL,
                  patterns_invalid = NULL,
                  max_mismatch = NA))
    }
    inds <- grepl("[^ACTGU]", patterns)
    if (any(inds)) {
      message(length(which(inds)), " patterns with non-DNA or non-RNA characters detected. Those patterns are removed in order to allow checking for max_mismatch. They are returned as patterns_invalid.")
      patterns_invalid <- patterns[which(inds)]
      patterns <- patterns[which(!inds)]

      if (length(patterns) == 0) {
        stop("No patterns left after filtering for ones with valid DNA/RNA characters only. Please fix the sequences or set max_mismatch = NA.")
      }
    }

    # Reuse length groups at every threshold, preserving first-seen order.
    pattern_lengths <- nchar(as.character(patterns))
    length_groups <- split(seq_along(patterns),
                           factor(pattern_lengths, levels = unique(pattern_lengths)))
    patterns_by_length <- unname(lapply(length_groups, function(indices) patterns[indices]))
    pattern_mismatching <- purrr::map(stats::setNames(0:max_mismatch, 0:max_mismatch), function(x) {
      pattern_names <- purrr::map(patterns_by_length, function(patterns_temp) {
        inds <- Biostrings::vwhichPDict(subject = subject,
                                        pdict = Biostrings::PDict(x = patterns_temp, max.mismatch = x),
                                        max.mismatch = x)[[1]]
        names(patterns_temp[inds])
      })
      return(unlist(pattern_names))
    })
    # last index of pattern_mismatching contains all patterns with the amount of mismatches at this index or less
    message(length(pattern_mismatching[[length(pattern_mismatching)]]), " of ", length(patterns), " patterns found to have less or equal to ",  max_mismatch, " mismatches with the subject.")

    print_pattern_mismatching <- utils::stack(lengths(pattern_mismatching))
    names(print_pattern_mismatching) <- c("n patterns", "mismatches")
    print(print_pattern_mismatching)

    pattern_mismatching_return <- purrr::map(stats::setNames(pattern_mismatching, paste0("max_mis_", names(pattern_mismatching))), function(x) patterns[x])
    patterns <- patterns[pattern_mismatching[[length(pattern_mismatching)]]]
    if (length(patterns) == 0) {
      stop("No pattern left after filtering for max_mismatch.")
    }
  } else if (!is.na(max_mismatch)) {
    message("!is.na(max_mismatch) can only be applied for DNA.")
    max_mismatch <- NA
  }

  return(list(patterns = patterns,
              pattern_mismatching_return = pattern_mismatching_return,
              patterns_invalid = patterns_invalid,
              max_mismatch = max_mismatch))
}

check_for_indel_induction <- function(pa,
                                      patterns,
                                      max_mismatch,
                                      rm_indel_inducing_pattern) {

  # caution: leading gaps are not considered as indels!
  #indel_list <- 0
  pattern_indel_inducing <- NULL
  subject_inds_indel <- NULL
  if (is.na(max_mismatch) || max_mismatch > 0) { # why this condition?
    # based on pa, not pal!!
    #indel_lists <- Biostrings::nindel(pa) # this does not discriminate pattern and subject
    #indel_list <- stats::setNames(apply(cbind(indel_lists@insertion, indel_lists@deletion), 1, sum), names(patterns))
    # loop over pa elements to create list of matrices, then tell which pattern had gap in subject or pattern


    ## how to speed up ???
    if (nrow(as.matrix(pa@pattern@indel@unlistData)) > 0) {
      pattern_indel_list <- pa@pattern@indel
      indel_mat_pattern <- purrr::map(seq_along(pattern_indel_list), function(z) as.matrix(pattern_indel_list[z]@unlistData), .progress = F)
      # this if FYI
      pattern_inds_indel <- which(unlist(lapply(indel_mat_pattern, nrow)) > 0)
      if (length(pattern_inds_indel) > 0) {
        message(sum(pattern_inds_indel > 0), " patterns got indels. Indices: ", paste(pattern_inds_indel, collapse = ", "))
      }
    }

    if (nrow(as.matrix(pa@subject@indel@unlistData)) > 0) {
      subject_indel_list <- pa@subject@indel
      indel_mat_subject <- purrr::map(seq_along(subject_indel_list), function(z) as.matrix(subject_indel_list[z]@unlistData), .progress = F)

      subject_inds_indel <- which(unlist(lapply(indel_mat_subject, nrow)) > 0)
      subject_inds_indel_pass <- which(unlist(lapply(indel_mat_subject, nrow)) == 0)
      if (any(subject_inds_indel > 0)) {
        message(sum(subject_inds_indel > 0), " patterns caused indels in subject. Indices: ", paste(subject_inds_indel, collapse = ", "))
        if (rm_indel_inducing_pattern) {
          message("Those are removed as rm_indel_inducing_pattern = T. They are returned as pattern_indel_inducing.")
          pattern_indel_inducing <- patterns[subject_inds_indel]
          patterns <- patterns[subject_inds_indel_pass]
          pa <- pa[subject_inds_indel_pass]
          subject_inds_indel <- NULL
          if (!length(patterns)) {
            stop("No patterns left after removing subject-indel-inducing patterns.")
          }
        }
      }
    }

    #indel_mat_pattern <- purrr::map(seq_along(pa), function(z) as.matrix(pa[z]@pattern@indel@unlistData))
    #indel_mat_subject <- lapply(seq_along(pa), function(z) as.matrix(pa[z]@subject@indel@unlistData))

  }

  return(list(pa = pa,
              patterns = patterns,
              pattern_indel_inducing = pattern_indel_inducing,
              subject_inds_indel = subject_inds_indel))
}

# Gap starts are subject coordinates of the next base, independent of earlier
# insertions in the same alignment. column retains the alignment coordinate.
.pwalign_subject_gaps <- function(pa) {
  gaps <- data.frame(group = integer(), pattern_name = character(),
                     start = integer(), width = integer(), column = integer())
  aligned_subjects <- as.character(pa@subject)
  for (i in seq_along(aligned_subjects)) {
    bases <- strsplit(aligned_subjects[i], "", fixed = TRUE)[[1]]
    runs <- rle(bases == "-")
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L
    columns <- starts[runs$values]
    if (length(columns)) {
      preceding_bases <- c(0L, cumsum(bases != "-"))
      gaps <- rbind(gaps, data.frame(
        group = i,
        pattern_name = pa@pattern@unaligned@ranges@NAMES[i],
        start = pa@subject@range@start[i] + preceding_bases[columns],
        width = runs$lengths[runs$values],
        column = columns
      ))
    }
  }
  gaps
}

check_for_overlapping_indels <- function(pa,
                                         patterns,
                                         subject_inds_indel,
                                         fix_subject_indels,
                                         pair_aln_args,
                                         type,
                                         subject) {
  # Recompute from pa: removal or truncation can invalidate earlier indices.
  repeat {
    subject_indels <- .pwalign_subject_gaps(pa)
    conflicts <- logical(nrow(subject_indels))
    starts <- pa@subject@range@start
    ends <- starts + pa@subject@range@width - 1L
    for (i in seq_len(nrow(subject_indels))) {
      gap <- subject_indels[i, ]
      # A pattern starting at the next base does not span this insertion.
      others <- which(seq_along(pa) != gap$group &
                        starts < gap$start & ends >= gap$start)
      same_gap <- subject_indels$group[
        subject_indels$start == gap$start &
          subject_indels$width == gap$width]
      different_gap <- subject_indels$group[
        subject_indels$start == gap$start &
          subject_indels$width != gap$width]
      conflicts[i] <- any(!others %in% same_gap) ||
        any(different_gap != gap$group)
    }
    if (!any(conflicts)) {
      break
    }
    if (!fix_subject_indels) {
      stop("Overlapping indel and subject alignment range found for pattern(s): ",
           paste(unique(subject_indels$pattern_name[conflicts]), collapse = ", "),
           ". Set fix_subject_indels = TRUE to truncate the inducing patterns, ",
           "or rm_indel_inducing_pattern = TRUE to remove them.")
    }

    # Truncate in original pattern coordinates, before the first conflicting
    # insertion. Subject coordinates cannot be used to slice the pattern.
    for (k in unique(subject_indels$group[conflicts])) {
      column <- min(subject_indels$column[conflicts & subject_indels$group == k])
      aligned_pattern <- strsplit(as.character(pa@pattern[k]), "", fixed = TRUE)[[1]]
      last_base <- pa@pattern@range@start[k] - 1L +
        sum(aligned_pattern[seq_len(column - 1L)] != "-")
      if (last_base < 1L || last_base >= nchar(as.character(patterns[k]))) {
        stop("Cannot safely truncate pattern '", names(patterns)[k],
             "' before its overlapping subject gap. ",
             "Use rm_indel_inducing_pattern = TRUE instead.")
      }
      message(names(patterns)[k], " is cut at pattern position ", last_base,
              " to avoid an overlapping subject gap. Experimental, yet.")
      patterns[k] <- Biostrings::subseq(patterns[k], start = 1L, end = last_base)
    }
    pa <- do.call(pwalign::pairwiseAlignment,
                  args = c(list(subject = subject, pattern = patterns, type = type),
                           pair_aln_args))
  }

  indel_ranges <- lapply(seq_len(nrow(subject_indels)), function(i) {
    seq.int(subject_indels$start[i], length.out = subject_indels$width[i])
  })
  if (!nrow(subject_indels)) {
    subject_indels <- NULL
    indel_ranges <- NULL
  }
  list(pa = pa, patterns = patterns, subject_indels = subject_indels,
       indel_ranges = indel_ranges)
}


order_pa_and_check_groups <- function(pa, pattern_groups) {
  starts <- pa@subject@range@start
  ends <- starts + pa@subject@range@width - 1L
  order1 <- order(starts)
  pa <- pa[order1]
  starts <- starts[order1]
  ends <- ends[order1]
  pattern_names <- pa@pattern@unaligned@ranges@NAMES

  if (!is.null(pattern_groups)) {
    groups <- split(seq_along(pa), pattern_groups[pattern_names])
    overlaps <- vapply(groups, function(indices) {
      if (length(indices) < 2L) {
        return(FALSE)
      }
      # Each group is already sorted by start. The furthest preceding end
      # catches contained intervals as well as one-base overlaps.
      any(starts[indices[-1L]] <= utils::head(cummax(ends[indices]), -1L))
    }, logical(1))
    if (any(overlaps)) {
      stop("These groups have patterns with overlapping alignment ranges in subject: ",
           paste(names(which(overlaps)), collapse = ", "))
    }
  }

  # Expand ranges only for the public return value and plotting metadata.
  subject.ranges <- brathering::seq2(starts, ends)
  names(subject.ranges) <- pattern_names
  list(subject.ranges = subject.ranges, pa = pa)
}

paste_subject_seq <- function(subject, gaps) {
  # Start with the complete reference, then insert each shared gap once.
  # Using every alignment also preserves gaps in contained alignments.
  bases <- strsplit(as.character(subject), "", fixed = TRUE)[[1]]
  gap_widths <- integer(length(bases) + 1L)
  for (i in seq_len(NROW(gaps))) {
    anchor <- gaps$start[i]
    gap_widths[anchor] <- max(gap_widths[anchor], gaps$width[i])
  }
  base_positions <- seq_along(bases) + cumsum(gap_widths[seq_along(bases)])
  total_bases <- rep("-", length(bases) + sum(gap_widths))
  total_bases[base_positions] <- bases
  df <- data.frame(total_bases, stringsAsFactors = FALSE)
  names(df) <- names(subject)
  df$position <- seq_along(total_bases)
  df$subject.position <- NA_integer_
  df$subject.position[base_positions] <- seq_along(bases)
  df
}

paste_patterns_to_subject <- function(subject_indels,
                                      pa,
                                      df) {
  # Map every alignment column directly onto the expanded reference. This
  # handles one or many gaps without counting shared insertions twice.
  gaps <- subject_indels
  # Index by subject position directly; slot one represents position zero so
  # leading gap columns retain their place until the gap mapping fills them.
  base_rows <- which(!is.na(df$subject.position))
  position_lookup <- rep(NA_integer_, length(base_rows) + 2L)
  position_lookup[df$subject.position[base_rows] + 1L] <- base_rows
  position_lookup[length(position_lookup)] <- nrow(df) + 1L
  for (i in seq_along(pa)) {
    subject_bases <- strsplit(as.character(pa@subject[i]), "", fixed = TRUE)[[1]]
    pattern_bases <- strsplit(as.character(pa@pattern[i]), "", fixed = TRUE)[[1]]
    subject_positions <- pa@subject@range@start[i] - 1L +
      cumsum(subject_bases != "-")
    positions <- position_lookup[subject_positions + 1L]
    for (j in which(gaps$group == i)) {
      next_base <- position_lookup[gaps$start[j] + 1L]
      columns <- seq.int(gaps$column[j], length.out = gaps$width[j])
      positions[columns] <- next_base - gaps$width[j] + seq_along(columns) - 1L
    }
    if (anyNA(positions) || anyDuplicated(positions)) {
      stop("Could not map pattern '", pa@pattern@unaligned@ranges@NAMES[i],
           "' onto the subject alignment.")
    }
    values <- rep(NA_character_, nrow(df))
    values[positions] <- pattern_bases
    df[[pa@pattern@unaligned@ranges@NAMES[i]]] <- values
  }
  list(df = df, subject_indels = subject_indels)
}

join_chunkwise <- function(data_frame_list,
                           join_fun = dplyr::full_join,
                           join_by,
                           chunks = 10,
                           max_final_size = 20) {

  # check for chunks and max_final_size to avoid having an infinite while loop?

  # chunk wise joining can be much faster

  # maybe data.table is even faster
  # but conversion to a data.table takes time
  # dt <- data.table::data.table(dfs[[1]])

  join_fun <- match.fun(join_fun)
  while (length(data_frame_list) > max_final_size) {
    data_frame_list <- purrr::map(split(c(1:length(data_frame_list)), ceiling(seq_along(c(1:length(data_frame_list)))/chunks)),
                                  function(x) purrr::reduce(data_frame_list[x], join_fun, by = join_by))
  }
  return(data_frame_list)
}

coalesce_join <- function(x, y,
                          by = NULL, suffix = c(".x", ".y"),
                          join = dplyr::left_join, ...) {

  # copied originally from: https://alistaire.rbind.io/blog/coalescing-joins/
  # ideas:
  # https://stackoverflow.com/questions/33954292/merge-two-data-frame-and-replace-the-na-value-in-r#33954334
  # https://community.rstudio.com/t/merging-2-dataframes-and-replacing-na-values/32123/2
  # https://github.com/WinVector/rqdatatable

  joined <- join(x, y, by = by, suffix = suffix, ...)
  # names of desired output
  cols <- union(names(x), names(y))

  to_coalesce <- names(joined)[!names(joined) %in% cols]
  if (length(to_coalesce) > 0) {
    suffix_used <- suffix[ifelse(endsWith(to_coalesce, suffix[1]), 1, 2)]
    # remove suffixes and deduplicate
    to_coalesce <- unique(substr(to_coalesce, 1, nchar(to_coalesce) - nchar(suffix_used)))

    coalesced <- purrr::map(to_coalesce, ~dplyr::coalesce(joined[[paste0(.x, suffix[1])]], joined[[paste0(.x, suffix[2])]]))
    names(coalesced) <- to_coalesce
    coalesced <- dplyr::bind_cols(coalesced)

    # only remove cols when they have different names in x and y; because then the col name from y disappears; this is irrespective of left_join and right_join
    # what about other way of specifying join columns?
    cols2 <- if(is.null(names(by))) {
      cols
    } else {
      by2 <- by[which(names(by) != by)]
      cols[which(!cols %in% by2)]
    }
    return(dplyr::bind_cols(joined, coalesced)[cols2]) # modified from dplyr::bind_cols(joined, coalesced)[cols]; needed if by = c("xyz" = "abc") and "abc" becomes "xyz" in joined df
  } else {
    return(joined)
  }
}

any_false <- function(x) {
  if (all(is.na(x))) {
    return(T)
  } else if (any(!x[which(!is.na(x))])) {
    return(F)
  } else if (all(x[which(!is.na(x))])) {
    return(T)
  } else {
    stop("Logical error.")
  }
}

compare_seq_previous <- function(df,
                                 subject_name,
                                 pattern_names,
                                 matches_to_subject,
                                 matches_to_pattern) {
  # previous procedure of comparing subject and pattern

  # "-" in subject is a gap
  ## if is.na(subject.position) --> always gap in subject and always insertion in pattern
  if (matches_to_pattern || matches_to_subject) {
    df_original <- df
    # is.na(subject.position) --> always gap in subject and always insertion in pattern
    subject_gap <- which(is.na(df[,"subject.position"]))
    for (i in pattern_names) {
      df[subject_gap, i][which(!is.na(df[subject_gap, i]))] <- "insertion"
    }
    df[subject_gap, subject_name] <- "gap"
    # "-" in any pattern --> gap in pattern, insertion in subject
    pattern_gap <- apply(df[,pattern_names,drop=F], 1, function(x) which(x == "-"))
    pattern_gap_rows <- which(lengths(pattern_gap) > 0)
    df[pattern_gap_rows, subject_name] <- "insertion"
    # write "gap" to patterns individually
    for (i in pattern_names) {
      df[which(lengths(apply(df[,i,drop=F], 1, function(x) which(x == "-"))) > 0), i] <- "gap"
    }
    # then find matches and mismatches
    # pattern first
    match_mismatch_list <- lapply(stats::setNames(pattern_names, pattern_names), function(x) df_original[,x] == df_original[,subject_name]) # subject seq in df (not df.original) may already contain "insertion"; for overlapping pattern where one receives an insertion and the other not, this is relevant
    for (i in names(match_mismatch_list)) {
      df[which(!df[,i] %in% c("gap", "insertion")),i] <- ifelse(match_mismatch_list[[i]][which(!df[,i] %in% c("gap", "insertion"))], "match", "mismatch")
    }
    # then subject
    # find if any pattern has mismatch to subject
    matches <- purrr::pmap_lgl(match_mismatch_list, function(...) any_false(unlist(list(...))))
    df[intersect(which(!df[,subject_name] %in% c("gap", "insertion")), which(matches)),subject_name] <- "match"
    df[intersect(which(!df[,subject_name] %in% c("gap", "insertion")), which(!matches)),subject_name] <- "mismatch"

    if (!matches_to_subject) {
      df[,subject_name] <- df_original[,subject_name]
    }
    if (!matches_to_pattern) {
      for (i in pattern_names) {
        df[,i] <- df_original[,i]
      }
    }
  }
  return(df)
}
