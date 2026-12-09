# Perturb cells by depleting cytoplasmic transcripts

For each selected cell, a number of transcripts proportional to the
cell's damage level is removed by weighted sampling without replacement
from the non-mitochondrial gene pool.

## Usage

``` r
perturb_cells_cpp(
  count_matrix,
  damaged_cell_selections,
  damage_levels,
  non_mito_idx,
  ribo_idx,
  nuclear_idx,
  ribosome_penalty,
  nuclear_penalty,
  nuclear_start,
  nuclear_full,
  seed,
  depletion_type
)
```

## Details

Transcript weights are built from three ingredients:

- a base weight: gene abundance (`abun_*`) or 1 (`unf_*`);

- a ribosomal multiplier, `ribosome_penalty` (`*_ribo` and
  `abun_random`);

- a nuclear multiplier that depends on the cell's own damage level (all
  depletion types): nuclear genes are excluded from the sampling set
  below `nuclear_start`, enter at weight `nuclear_penalty` at
  `nuclear_start`, and rise linearly to full weight at `nuclear_full`.

Depletion types:

- "abun_random": abundance-weighted, with ribosomal penalty

- "unf_random": uniform, no ribosomal penalty

- "unf_random_ribo": uniform, with ribosomal penalty
