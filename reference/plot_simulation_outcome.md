# plot_simulation_outcome

Function to generate quality control plots for the altered counts.

## Usage

``` r
plot_simulation_outcome(
  qc_summary,
  target_damage = c(0.1, 0.8),
  palette = c("grey", "#7023FD", "#E60006"),
  base_size = 14,
  count_matrix = NULL,
  organism = "Hsap"
)
```

## Arguments

- qc_summary:

  A data frame containing the quality control summary for cells.

- target_damage:

  Numeric vector specifying the target damage levels for colour scaling.

- palette:

  A character vector specifying the colour gradient used for colouring
  the damage levels.

- base_size:

  Numeric base font size for the plots.

- count_matrix:

  The altered count matrix (genes in rows, cells in columns; a base
  matrix or sparse Matrix) used to compute gene dropout. If NULL, the
  dropout panel is omitted.

- organism:

  String ("Hsap" or "Mmus") or a named list, as accepted by
  [`simulate_counts()`](https://alicenjoyhenning.github.io/DamageDetective/reference/simulate_counts.md),
  defining the mitochondrial, ribosomal and nuclear genes used to color
  the dropout panel.

## Value

A `ggplot2`/`patchwork` object containing the altered-count plots.

## Details

This function generates a combined plot of the altered (post-simulation)
data only, made up of three panels:

1.  mitochondrial proportion against the number of features, with cells
    coloured by their damage level;

2.  mitochondrial proportion against ribosomal proportion, with cells
    coloured by their damage level;

3.  gene dropout (percentage of cells in which a gene is not detected)
    against mean gene expression, showing the data points only, colored
    by gene group (mitochondrial, ribosomal, nuclear or other).
