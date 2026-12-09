
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <cmath>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace Rcpp;

// ---------------------------------------------------------------------------
// BEGIN_CORE  (plain C++, no Rcpp types)
// ---------------------------------------------------------------------------

// Multiplier applied to the sampling weight of nuclear transcripts in a cell
// whose target damage level is `damage`.
//
//   damage <  start : 0       (nuclear genes excluded from the sampling set)
//   start <= damage < full : rises linearly from `penalty` to 1
//   damage >= full  : 1       (nuclear genes as vulnerable as cytoplasmic RNA)
static inline double nuclear_factor(
    double damage, double penalty, double start, double full
) {
  if (damage < start) return 0.0;
  if (damage >= full) return 1.0;
  return penalty + (1.0 - penalty) * (damage - start) / (full - start);
}

// Weighted sampling without replacement of `total_loss` transcripts.
//
// Gene j contributes counts[j] transcripts, each carrying weight weights[j].
// Successive draws are proportional to weight among the transcripts that
// have not yet been removed (Efraimidis-Spirakis keys: log(u)/w, keep the
// largest). Transcripts with zero weight can never be removed, so the loss
// is capped at the number of removable transcripts (`capped` is set).
//
// Returns the number of transcripts removed from each gene.
static std::vector<int> sample_removals(
    const std::vector<int>& counts,
    const std::vector<double>& weights,
    int total_loss,
    std::mt19937& rng,
    bool& capped
) {
  const size_t n_genes = counts.size();
  std::vector<int> removed(n_genes, 0);
  std::uniform_real_distribution<double> unif(0.0, 1.0);

  std::vector<std::pair<double, int> > keys;
  for (size_t j = 0; j < n_genes; ++j) {
    if (weights[j] <= 0.0) continue;
    for (int k = 0; k < counts[j]; ++k) {
      double u = 1.0 - unif(rng);  // (0, 1]
      keys.push_back(std::make_pair(std::log(u) / weights[j],
                                    static_cast<int>(j)));
    }
  }

  int n_remove = std::min(total_loss, static_cast<int>(keys.size()));
  if (n_remove < total_loss) capped = true;
  if (n_remove <= 0) return removed;

  if (n_remove < static_cast<int>(keys.size())) {
    std::nth_element(
      keys.begin(), keys.begin() + n_remove, keys.end(),
      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        return a.first > b.first;
      }
    );
  }
  for (int t = 0; t < n_remove; ++t) {
    removed[keys[t].second] += 1;
  }
  return removed;
}

// ---------------------------------------------------------------------------
// END_CORE
// ---------------------------------------------------------------------------

//' Perturb cells by depleting cytoplasmic transcripts
//'
//' For each selected cell, a number of transcripts proportional to the cell's
//' damage level is removed by weighted sampling without replacement from the
//' non-mitochondrial gene pool.
//'
//' Transcript weights are built from three ingredients:
//'
//' * a base weight: gene abundance (`abun_*`) or 1 (`unf_*`);
//' * a ribosomal multiplier, `ribosome_penalty` (`*_ribo` and `abun_random`);
//' * a nuclear multiplier that depends on the cell's own damage level (all
//'   depletion types): nuclear genes are excluded from the sampling set below
//'   `nuclear_start`, enter at weight `nuclear_penalty` at `nuclear_start`, and
//'   rise linearly to full weight at `nuclear_full`.
//'
//' Depletion types:
//'
//' * "abun_random": abundance-weighted, with ribosomal penalty
//' * "unf_random": uniform, no ribosomal penalty
//' * "unf_random_ribo": uniform, with ribosomal penalty
//'
//' @keywords internal
// [[Rcpp::export]]
IntegerMatrix perturb_cells_cpp(
    IntegerMatrix count_matrix,
    IntegerVector damaged_cell_selections,
    NumericVector damage_levels,
    IntegerVector non_mito_idx,
    IntegerVector ribo_idx,
    IntegerVector nuclear_idx,
    double ribosome_penalty,
    double nuclear_penalty,
    double nuclear_start,
    double nuclear_full,
    int seed,
    std::string depletion_type
) {
  // Decode depletion type
  bool use_abundance;
  bool use_ribo_penalty;

  if (depletion_type == "abun_random") {
    use_abundance = true;  use_ribo_penalty = true;
  } else if (depletion_type == "unf_random") {
    use_abundance = false; use_ribo_penalty = false;
  } else if (depletion_type == "unf_random_ribo") {
    use_abundance = false; use_ribo_penalty = true;
  } else {
    stop(
      "depletion_type must be one of 'abun_random', "
      "'unf_random' or 'unf_random_ribo'."
    );
  }

  if (ribosome_penalty < 0.0 || ribosome_penalty > 1.0) {
    stop("ribosome_penalty must lie between 0 and 1.");
  }
  if (nuclear_penalty < 0.0 || nuclear_penalty > 1.0) {
    stop("nuclear_penalty must lie between 0 and 1.");
  }
  if (nuclear_start < 0.0 || nuclear_full > 1.0 ||
      nuclear_start > nuclear_full) {
    stop("nuclear_start and nuclear_full must satisfy 0 <= start <= full <= 1.");
  }

  // Work on a copy so the caller's matrix is never modified in place
  IntegerMatrix out = clone(count_matrix);

  std::mt19937 rng(seed);

  std::unordered_set<int> ribo_set(ribo_idx.begin(), ribo_idx.end());
  std::unordered_set<int> nuclear_set(nuclear_idx.begin(), nuclear_idx.end());

  bool capped = false;

  for (int i = 0; i < damaged_cell_selections.size(); ++i) {
    int cell = damaged_cell_selections[i];
    double damage = damage_levels[cell];

    // Nuclear multiplier for this cell (0 = nuclear genes left out entirely)
    double nuc_f = nuclear_factor(
      damage, nuclear_penalty, nuclear_start, nuclear_full
    );

    // Build this cell's sampling set from non-zero genes
    std::vector<int> gene_indices;
    std::vector<int> gene_counts;
    std::vector<double> gene_weights;
    int total_count = 0;

    for (int j = 0; j < non_mito_idx.size(); ++j) {
      int gene_idx = non_mito_idx[j];

      bool is_nuclear = nuclear_set.find(gene_idx) != nuclear_set.end();
      if (is_nuclear && nuc_f <= 0.0) continue;  // protected: not sampled

      int count = out(gene_idx, cell);
      if (count <= 0) continue;

      // Base weight (the common scale cancels in sampling)
      double weight = use_abundance ? static_cast<double>(count) : 1.0;

      if (use_ribo_penalty && ribo_set.find(gene_idx) != ribo_set.end()) {
        weight *= ribosome_penalty;
      }
      if (is_nuclear) {
        weight *= nuc_f;
      }

      gene_indices.push_back(gene_idx);
      gene_counts.push_back(count);
      gene_weights.push_back(weight);
      total_count += count;
    }

    if (total_count == 0) continue;

    // Number of transcripts to remove
    int total_loss = static_cast<int>(std::round(damage * total_count));
    total_loss = std::max(0, std::min(total_loss, total_count));
    if (total_loss == 0) continue;

    // Transcripts removed per gene
    std::vector<int> removed(gene_indices.size(), 0);

    if (total_loss == total_count) {
      // Everything in the sampling set is lost
      removed = gene_counts;
    } else {
      removed = sample_removals(
        gene_counts, gene_weights, total_loss, rng, capped
      );
    }

    // Write back only the genes that were in the sampling set, so protected
    // nuclear genes keep their original counts
    for (size_t j = 0; j < gene_indices.size(); ++j) {
      out(gene_indices[j], cell) = gene_counts[j] - removed[j];
    }
  }

  if (capped) {
    warning(
      "In some cells the requested RNA loss exceeded the number of removable "
      "transcripts (zero-weight genes cannot be sampled); loss was capped."
    );
  }

  return out;
}
