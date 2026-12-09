# plot_gene_dropout

Function to generate a scatter plot of gene dropout against gene
abundance for altered data.

## Usage

``` r
plot_gene_dropout(count_matrix, base_size = 14, organism = "Hsap")
```

## Arguments

- count_matrix:

  Matrix or sparse Matrix of counts with genes in rows and cells in
  columns.

- base_size:

  Numeric base font size for the plot.

- organism:

  String ("Hsap" or "Mmus") or a named list defining the mitochondrial,
  ribosomal and nuclear genes, as accepted by
  [`simulate_counts()`](https://alicenjoyhenning.github.io/DamageDetective/reference/simulate_counts.md).

## Value

A `ggplot2` object.

## Details

For every gene detected in at least one cell, dropout is the percentage
of cells in which the gene has a count of zero, and abundance is the
mean count across all cells (shown on a log1p scale). Only the data
points are drawn; no smoothed line or reference line is added. Points
are colored by gene group: mitochondrial, ribosomal, nuclear (the
nuclear-retained genes defined by `organism`) or other. A gene matching
more than one group is assigned in the order mitochondrial, ribosomal,
nuclear.
