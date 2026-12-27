#include <Rcpp.h>
#include <unordered_map>
using namespace Rcpp;

// [[Rcpp::export]]
DataFrame compare_nonref_cpp(
    DataFrame df,
    std::string ref,
    std::string pos_col = "position",
    std::string seq_col = "seq",
    std::string name_col = "seq.name",
    std::string match_symbol = ".",
    std::string mismatch_symbol = "x",
    bool keep_gaps = true,
    std::string nonref_mismatch_as = "base",
    bool change_nonref = true,
    bool change_ref = false,
    std::string ref_mismatch_as = "base",
    std::string insertion_as = "base"
) {
  // Read only from the input; all replacements go into a separate vector.
  // Clone the data frame before assigning the replacement column, too.
  NumericVector pos = df[pos_col];
  CharacterVector seq = df[seq_col];
  CharacterVector names = df[name_col];
  CharacterVector out = clone(seq);
  const R_xlen_t n = seq.size();

  struct RefPosition {
    R_xlen_t row;
    std::string base;
    bool observed;
    bool all_match;
    bool any_gap;
  };
  std::unordered_map<double, RefPosition> ref_map;

  for (R_xlen_t i = 0; i < n; ++i) {
    if (CharacterVector::is_na(names[i]) ||
        CharacterVector::is_na(seq[i]) ||
        NumericVector::is_na(pos[i])) {
      continue;
    }
    if (as<std::string>(names[i]) == ref) {
      RefPosition entry = {i, as<std::string>(seq[i]), false, true, false};
      ref_map[pos[i]] = entry;
    }
  }

  for (R_xlen_t i = 0; i < n; ++i) {
    if (CharacterVector::is_na(names[i]) ||
        CharacterVector::is_na(seq[i]) ||
        NumericVector::is_na(pos[i]) ||
        as<std::string>(names[i]) == ref) {
      continue;
    }
    auto it = ref_map.find(pos[i]);
    if (it == ref_map.end()) continue;

    RefPosition& entry = it->second;
    const std::string base = as<std::string>(seq[i]);
    const bool match = base == entry.base;
    entry.observed = true;
    entry.all_match = entry.all_match && match;
    entry.any_gap = entry.any_gap || base == "-";

    if (!change_nonref) continue;

    if (insertion_as != "base" && entry.base == "-" && base != "-") {
      out[i] = insertion_as;
    } else if (base != "-" || !keep_gaps) {
      if (match) {
        out[i] = match_symbol;
      } else if (nonref_mismatch_as == "mismatch_symbol") {
        out[i] = mismatch_symbol;
      }
    }
  }

  if (change_ref) {
    for (const auto& item : ref_map) {
      const RefPosition& entry = item.second;
      // Do not turn uncovered reference positions into matches.
      if (!entry.observed) continue;

      if (insertion_as != "base" && entry.base != "-" && entry.any_gap) {
        out[entry.row] = insertion_as;
      } else if (entry.base != "-" || !keep_gaps) {
        if (entry.all_match) {
          out[entry.row] = match_symbol;
        } else if (ref_mismatch_as == "mismatch_symbol") {
          out[entry.row] = mismatch_symbol;
        }
      }
    }
  }

  DataFrame result = clone(df);
  result[seq_col] = out;
  return result;
}
