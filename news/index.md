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
- Parallel runs now schedule one task per map and simulation, handed to
  the workers as they become free, instead of one block of consecutive
  maps per worker. This balances the load better.
  - With `verbose = TRUE`, the progress lines of the workers are relayed
    live to the console (as messages), instead of all at once when a
    worker has finished its block of maps. Warnings are still relayed at
    the end.
- New function
  [`flatten_grafted_simmaps()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_simmaps.md)
  to extract the updated simmaps (`$simmap`) of the grafted phylogenies
  into a single flat list, named and ordered by map, then by simulation.
  - As in `flatten_grated_phylogenies()`, you can use `maps`,
    `simulations` and `trait` to select a subset.

## phylograftR 1.0.0

- First release on CRAN.
