# Changelog

## phylograftR 1.0.0.9000 (development version)

- Cooking new stuff. Available on GitHub.
- New argument `same_seed_across_maps` in
  [`graft_missing_taxa()`](https://maeldore.github.io/phylograftR/reference/graft_missing_taxa.md),
  [`graft_missing_clades()`](https://maeldore.github.io/phylograftR/reference/graft_missing_clades.md)
  and
  [`graft_missing_taxa_and_clades()`](https://maeldore.github.io/phylograftR/reference/graft_missing_taxa_and_clades.md).
  - By default (`FALSE`), each map of a `multiSimmap` uses its own
    seeds, so that grafted taxa and clades also differ among maps when
    `nb_simulations = 1`.
  - Use `TRUE` to apply the same seeds to every map, so differences only
    stem from the maps for a given simulation. The first map always uses
    `seed`.

## phylograftR 1.0.0

- First release on CRAN.
