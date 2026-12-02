# Flatten the updated simmaps of grafted phylogenies into a single list

Extracts the **updated stochastic maps** (simmaps) stored in the
`$simmap` element of the grafted phylogenies and returns them as a
single flat list, named after their grafted phylogenies and ordered by
map, then by simulation within each map (the same names and order as the
phylogenies returned by
[`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md)).

The updated simmaps are only available if the phylogenies were grafted
with the argument `simmap` and `return_simmap = TRUE`. The arguments
`maps` and `simulations` can be used to keep only specific maps and/or
simulations, as in
[`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md),
and `trait` can be used to keep the simmaps of some of the traits when
the phylogenies were grafted with the maps of several traits.

With the maps of **several traits**, the output is a list with one
element per trait, named after the traits, each element being a list of
simmaps named after the phylogenies, as for a single trait.

## Usage

``` r
flatten_grafted_simmaps(
  phy_grafted,
  maps = NULL,
  simulations = NULL,
  trait = NULL
)
```

## Arguments

- phy_grafted:

  The output of
  [`phylograftR::graft_missing_taxa()`](https://maeldore.github.io/phylograftR/reference/graft_missing_taxa.md),
  [`phylograftR::graft_missing_clades()`](https://maeldore.github.io/phylograftR/reference/graft_missing_clades.md)
  or
  [`phylograftR::graft_missing_taxa_and_clades()`](https://maeldore.github.io/phylograftR/reference/graft_missing_taxa_and_clades.md)
  with the elements `$simmap`: a list with one element per stochastic
  map (each a `"phylo"` or a `"multiPhylo"`), a `"multiPhylo"`, or a
  `"phylo"`.

- maps:

  Character vector. Names of the maps to keep (the names of the elements
  of the list, as in the column `map` of the attribute `"phylogenies"`).
  Default is `NULL`, which keeps all the maps.

- simulations:

  Integer vector. Indices of the simulations to keep (the numbers in the
  names `"sim_k"` of the phylogenies, which are the same in each map:
  `1` for the first simulation of each map, etc.). Default is `NULL`,
  which keeps all the simulations.

- trait:

  Integer or character vector. With the maps of **several traits**
  (their `$simmap` is a list of simmaps named after the traits):
  positions or names of the traits whose simmaps are extracted. The
  traits are returned in the order given. Default is `NULL`, which
  extracts the simmaps of **all the traits** available.

## Value

- With the map of a **single trait**: a named list with one element per
  phylogeny selected, in the order of the input, each being its updated
  simmap (an object of class `"simmap"`).

- With the maps of **several traits**: a named list with one element per
  trait selected (named after the traits, with `"trait_<i>"` if the
  simmaps are not named), each being a list of simmaps with one element
  per phylogeny selected, as for a single trait.

If `phy_grafted` is an object of class `"phylo"`, the lists of simmaps
have a single element. Each list of simmaps (and the top-level list with
several traits) has the following attributes, as the output of
[`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md):

- `"phylogenies"`: data.frame with one row per simmap, in the order of
  the list, with the columns `name`, `map` (`NA` if no map was used),
  `simulation` (index of the simulation) and `seed` (`NA` if unknown).

- `"seeds"`: named integer vector with the seed of each phylogeny
  (`NULL` if the seeds are unknown, i.e., if the grafting was run with
  `seed = NULL`).

- `"failed"`: data.frame with the simulations that failed in the maps
  kept, with the columns `map`, `seed` and `reason` (0 row if none). Not
  filtered by `simulations`.

- `"failed_maps"`: data.frame with the maps dropped from the output of
  the grafting function because none of their simulations could be
  obtained, with the columns `map` and `reason` (0 row if none).

## Details

The updated simmap of a grafted phylogeny maps the states along the
branches of **this phylogeny** (backbone and grafted lineages): it has
the same edges as the phylogeny. **The grafted phylogenies are expected
to differ in topology and/or branch lengths** (the grafted lineages are
not placed at the same position in each map and each simulation), so the
simmaps are returned as a plain list, and not as a `"multiSimmap"`,
which is a set of stochastic maps of a **single** phylogeny. Do not use
the list with functions that require the same phylogeny for all the maps
(e.g.,
[`phytools::densityMap()`](https://rdrr.io/pkg/phytools/man/densityMap.html)).
The simmaps are meant to be summarized one by one (e.g., the time spent
in each state, the states of the grafted tips) or plotted with
[`phytools::plotSimmap()`](https://rdrr.io/pkg/phytools/man/plotSimmap.html).

The phylogenies are taken in the order of the input (map by map, then
simulation by simulation). **If two phylogenies have the same name, the
names are made unique with a warning** (as in
[`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md)).

**The function stops if some selected phylogenies have no `$simmap`**:
use the argument `simmap` and `return_simmap = TRUE` (default) in the
grafting function, and do not remove the simmaps with
`keep_simmap = FALSE` in
[`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md)
beforehand. A warning is raised if a simmap does not match its phylogeny
(e.g., if tips were removed from the phylogeny after the grafting).

## See also

Other functions from phylograftR:

- [`phylograftR::flatten_grafted_phylogenies()`](https://maeldore.github.io/phylograftR/reference/flatten_grafted_phylogenies.md)
  to flatten the grafted phylogenies themselves into a single
  `"multiPhylo"`.

- [`phylograftR::plot_grafted()`](https://maeldore.github.io/phylograftR/reference/plot_grafted.md)
  to plot a grafted phylogeny with its updated simmap.

- [`phylograftR::extract_grafting_info()`](https://maeldore.github.io/phylograftR/reference/extract_grafting_info.md)
  to extract the grafting positions, ages, and the states of the grafted
  lineages.

## Author

Maël Doré

## Examples

``` r
# --- Prepare data --- #

# Load backbone phylogeny, associated simmap, and missing taxa list
data(toy_backbone)
data(toy_simmap)
data(toy_missing_taxa_list_with_allowed_states)

# Create a toy backbone phylogeny, with a set of 3 stochastic maps of a trait
set.seed(118)
tip_states <- phytools::getStates(toy_simmap, type = "tips")
toy_multiSimmap <- phytools::make.simmap(toy_backbone, tip_states,
                                         model = "ER", nsim = 3, message = FALSE)

# --- Graft missing taxa --- #

# Graft with the 3 maps and 2 simulations per map as constraints:
# the output is a list with one element per map hosting 2 simulations each.
grafted_list <- graft_missing_taxa(phy = toy_backbone,
                              missing_taxa_list = toy_missing_taxa_list_with_allowed_states,
                              simmap = toy_multiSimmap, allowed_states = c("blue", "green"),
                              method = "BD_clades", nb_simulations = 2,
                              verbose = FALSE, seed = 1234)
names(grafted_list)
#> [1] "map_1" "map_2" "map_3"

# --- Flatten the updated simmaps --- #

# Extract the 6 updated simmaps in a single list, named after the grafted phylogenies
grafted_simmaps <- flatten_grafted_simmaps(grafted_list)
names(grafted_simmaps)
#> [1] "map_1_sim_1" "map_1_sim_2" "map_2_sim_1" "map_2_sim_2" "map_3_sim_1"
#> [6] "map_3_sim_2"
# The map, simulation and seed of each simmap are stored as an attribute
attr(grafted_simmaps, "phylogenies")
#>          name   map simulation       seed
#> 1 map_1_sim_1 map_1          1       1234
#> 2 map_1_sim_2 map_1          2  488349520
#> 3 map_2_sim_1 map_2          1  165663361
#> 4 map_2_sim_2 map_2          2 1231432682
#> 5 map_3_sim_1 map_3          1  157564454
#> 6 map_3_sim_2 map_3          2  333546996

# The grafted phylogenies differ among maps and simulations (different grafting positions and ages),
# so the simmaps do not share the same branches (do not use the list as a "multiSimmap"):
# the branch lengths of the first two grafted phylogenies are not the same
isTRUE(all.equal(grafted_simmaps[[1]]$edge.length, grafted_simmaps[[2]]$edge.length))
#> [1] FALSE

# Time spent in each state in each grafted phylogeny
time_per_state <- t(sapply(grafted_simmaps, function (x) colSums(x$mapped.edge)))
round(time_per_state, 1)
#>              blue green   red
#> map_1_sim_1  85.2 114.1 111.0
#> map_1_sim_2  77.4 109.2  98.4
#> map_2_sim_1  68.0 109.1  83.4
#> map_2_sim_2  76.0 108.3  95.0
#> map_3_sim_1 104.1  90.0  75.4
#> map_3_sim_2 103.0  89.2  77.7

# --- Subset the simmaps --- #

# Keep the first simulation of two maps only
simmaps_subset <- flatten_grafted_simmaps(grafted_list, maps = c("map_1", "map_3"),
                                          simulations = 1)
names(simmaps_subset)
#> [1] "map_1_sim_1" "map_3_sim_1"

# Plot the updated simmap of the first grafted phylogeny
colors_per_state <- c(blue = "blue", green = "green3", red = "red")
phytools::plotSimmap(grafted_simmaps[[1]], colors = colors_per_state, fsize = 0.5, ftype = "i")


# --- Several traits --- #

# Graft with the maps of two traits: each phylogeny has one updated simmap per trait
data(toy_simmap_elevation)
data(toy_missing_taxa_list_with_two_traits)
grafted_two_traits <- graft_missing_taxa(phy = toy_backbone,
                                         missing_taxa_list = toy_missing_taxa_list_with_two_traits,
                                         simmap = list(color = toy_simmap,
                                                       elevation = toy_simmap_elevation),
                                         allowed_states = list(c("blue", "green"), NULL),
                                         nb_simulations = 2, verbose = FALSE, seed = 4)

# The output is a list with one element per trait, each a list of simmaps (one per phylogeny)
simmaps_two_traits <- flatten_grafted_simmaps(grafted_two_traits)
names(simmaps_two_traits)
#> [1] "color"     "elevation"
names(simmaps_two_traits$elevation)
#> [1] "sim_1" "sim_2"

# Extract the simmaps of one trait only, by name or by position
names(flatten_grafted_simmaps(grafted_two_traits, trait = "elevation"))
#> [1] "elevation"
names(flatten_grafted_simmaps(grafted_two_traits, trait = 1))
#> [1] "color"

```
